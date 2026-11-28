#!/usr/bin/env python3
import csv
import json
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pyscf
from pyscf import dft, gto, scf
from pyscf.scf import paper_jk_response

BASE = Path(__file__).resolve().parent
EXPECTED_SPIN_BLOCKS = {
    'response.coulomb.matrix': ['aa+bb'],
    'response.exchange.matrix': ['aa', 'bb', 'ab', 'ba'],
}


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def load_cases():
    with (BASE / 'cases.csv').open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    cases = {row['case_id']: row for row in rows}
    assert len(cases) == len(rows)
    assert set(cases) == set(EXPECTED_SPIN_BLOCKS) == set(paper_jk_response.CASES)
    return cases


def jk_response(method, density):
    assert method.jk_route == 'paper'
    vj, exchange = method.get_jk(method.mol, density, hermi=1)
    nao = method.mol.nao
    return vj[:nao, :nao], exchange


def expected_shape(row, role, nao):
    shape = row[f'{role}_shape']
    if shape == 'scalar':
        return []
    extents = {'ao': nao}
    return [extents[name] for name in shape.split(',')]


def expected_dtype(case_id, role):
    if case_id == 'response.exchange.matrix' and role != 'A':
        return np.dtype('complex128')
    return np.dtype('float64')


def record_jk_response(method, density, cases):
    nao = method.mol.nao
    recording_errors = []
    with tempfile.TemporaryDirectory(prefix='.paper_route_', dir=BASE) as tmp:
        with method.record_binary(tmp, all_calls=True, print_calls=False) as rec:
            coulomb, exchange = jk_response(method, density)
        manifest = json.loads((Path(tmp) / 'manifest.json').read_text())
        calls = manifest['calls']
        expected_counts = {case_id: len(blocks)
                           for case_id, blocks in EXPECTED_SPIN_BLOCKS.items()}
        counts = Counter(call['case'] for call in calls)
        assert not rec.truncated and not manifest['truncated']
        assert rec.n_calls == manifest['n_contractions'] == len(rec.calls) == len(calls)
        assert dict(counts) == rec.n_calls_per_case == manifest['n_calls_per_case']
        assert dict(counts) == expected_counts
        expected_sequence = [(case_id, spin_block)
                             for case_id, blocks in EXPECTED_SPIN_BLOCKS.items()
                             for spin_block in blocks]
        assert [(call['case'], call['spin_block']) for call in calls] == expected_sequence

        recorded_error = 0.0
        for n_call, call in enumerate(calls, 1):
            case_id = call['case']
            row = cases[case_id]
            route_case = paper_jk_response.CASES[case_id]
            assert call['n_call'] == n_call
            assert call['corpus'] == paper_jk_response.CORPUS
            assert call['corpus_case'] == case_id
            assert call['equation'] == row['equation'] == route_case.equation
            assert call['coefficient'] == row['coefficient'] == route_case.coefficient
            assert call['macs'] == nao**4
            arrays = {}
            for role in ('A', 'B', 'C'):
                info = call[role]
                array = np.load(Path(tmp) / info['file'], allow_pickle=False)
                arrays[role] = array
                assert info['indices'] == row[f'{role}_indices']
                assert info['shape'] == list(array.shape) == expected_shape(row, role, nao)
                assert info['dtype'] == str(array.dtype)
                assert array.dtype == expected_dtype(case_id, role)
            assert call['dtype'] == str(arrays['C'].dtype)
            evaluated = np.einsum(row['equation'], arrays['A'], arrays['B'])
            call_error = maxdiff(evaluated, arrays['C'])
            if np.isfinite(call_error):
                recorded_error = max(recorded_error, call_error)
            else:
                recorded_error = float('inf')
                recording_errors.append(
                    f'{case_id} {call["spin_block"]}: non-finite recorded-binary error')
    return coulomb, exchange, {
        'n_contractions': manifest['n_contractions'],
        'n_calls_per_case': manifest['n_calls_per_case'],
        'binary_maxdiff': recorded_error,
        'recording_errors': recording_errors,
    }


def evaluate(method, density, coulomb, exchange):
    nao = coulomb.shape[0]
    ref_j, ref_k = method.get_jk(method.mol, density, hermi=1)
    j_error = max(maxdiff(coulomb, ref_j[:nao, :nao]),
                  maxdiff(coulomb, ref_j[nao:, nao:]))
    j_offdiag = max(maxdiff(ref_j[:nao, nao:], 0),
                    maxdiff(ref_j[nao:, :nao], 0))
    return {
        'coulomb_maxdiff': j_error,
        'coulomb_offdiagonal_maxabs': j_offdiag,
        'exchange_maxdiff': maxdiff(exchange, ref_k),
    }


def main():
    cases = load_cases()
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    nao = mol.nao
    rng = np.random.default_rng(20261105)
    z = rng.standard_normal((2 * nao, 2 * nao))
    z = z + 1j * rng.standard_normal((2 * nao, 2 * nao))
    density = z + z.conj().T

    ghf = scf.GHF(mol)
    route_ghf = scf.GHF(mol)
    route_ghf.jk_route = 'paper'
    coulomb, exchange, ghf_recording = record_jk_response(route_ghf, density, cases)
    ghf_errors = evaluate(ghf, density, coulomb, exchange)
    ghf_response = np.block([[coulomb - exchange[:nao, :nao], -exchange[:nao, nao:]],
                             [-exchange[nao:, :nao], coulomb - exchange[nao:, nao:]]])
    _, ref_k = ghf.get_jk(mol, density, hermi=1)
    ref_j, _ = ghf.get_jk(mol, density, hermi=1)
    ref_ghf_response = np.block([[ref_j[:nao, :nao] - ref_k[:nao, :nao], -ref_k[:nao, nao:]],
                                 [-ref_k[nao:, :nao], ref_j[nao:, nao:] - ref_k[nao:, nao:]]])

    gks = dft.GKS(mol, xc='b3lyp')
    route_gks = dft.GKS(mol, xc='b3lyp')
    route_gks.jk_route = 'paper'
    coulomb_gks, exchange_gks, gks_recording = record_jk_response(route_gks, density, cases)
    gks_errors = evaluate(gks, density, coulomb_gks, exchange_gks)
    hybrid = gks._numint.rsh_and_hybrid_coeff(gks.xc, mol.spin)[2]
    ref_j_gks, ref_k_gks = gks.get_jk(mol, density, hermi=1)
    gks_response = np.block([[coulomb_gks - hybrid * exchange_gks[:nao, :nao],
                              -hybrid * exchange_gks[:nao, nao:]],
                             [-hybrid * exchange_gks[nao:, :nao],
                              coulomb_gks - hybrid * exchange_gks[nao:, nao:]]])
    ref_gks_response = np.block([[ref_j_gks[:nao, :nao] - hybrid * ref_k_gks[:nao, :nao],
                                  -hybrid * ref_k_gks[:nao, nao:]],
                                 [-hybrid * ref_k_gks[nao:, :nao],
                                  ref_j_gks[nao:, nao:] - hybrid * ref_k_gks[nao:, nao:]]])

    recorded_counts = {case_id: ghf_recording['n_calls_per_case'][case_id]
                       + gks_recording['n_calls_per_case'][case_id]
                       for case_id in cases}
    recorded_error = max(ghf_recording['binary_maxdiff'],
                         gks_recording['binary_maxdiff'])
    recording_errors = ([f'ghf: {error}' for error in ghf_recording['recording_errors']]
                        + [f'gks: {error}' for error in gks_recording['recording_errors']])
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_jk_response.ROUTE,
        'case_count': len(cases),
        'system': 'H2O/cc-pVDZ with a general complex Hermitian spinor response matrix',
        'dimensions': {'nao': nao, 'nso': 2 * nao},
        'ghf_coulomb_maxdiff': ghf_errors['coulomb_maxdiff'],
        'ghf_coulomb_offdiagonal_maxabs': ghf_errors['coulomb_offdiagonal_maxabs'],
        'ghf_exchange_maxdiff': ghf_errors['exchange_maxdiff'],
        'ghf_response_maxdiff': maxdiff(ghf_response, ref_ghf_response),
        'gks_coulomb_maxdiff': gks_errors['coulomb_maxdiff'],
        'gks_exchange_maxdiff': gks_errors['exchange_maxdiff'],
        'gks_hybrid_hf_part_maxdiff': maxdiff(gks_response, ref_gks_response),
        'recorded_cases': sorted(cases),
        'recorded_n_contractions': sum(recorded_counts.values()),
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_n_calls_per_route': {
            'ghf': ghf_recording['n_contractions'],
            'gks': gks_recording['n_contractions'],
        },
        'recorded_binary_maxdiff': recorded_error,
        'recording_errors': recording_errors,
        'density_convention': 'Coulomb uses Re(P_aa+P_bb); exchange evaluates full complex aa, bb, ab, and ba blocks independently.',
        'scope': 'DEFK2021 Eqs. (15a)-(15b) at general perturbation order N; direct AO J/K response only, with no DF factorization, orbital transforms, response solver, derivative integrals, or XC kernel.',
        'full_gks_verified': False,
    }
    result['reference_passed'] = all(
        value < 1e-10 for key, value in result.items()
        if key.startswith(('ghf_', 'gks_')) and key.endswith('maxdiff'))
    result['reference_passed'] = bool(
        result['reference_passed']
        and result['ghf_coulomb_offdiagonal_maxabs'] < 1e-10)
    result['software_route_passed'] = bool(
        not recording_errors
        and np.isfinite(recorded_error)
        and recorded_error < 1e-10
        and recorded_counts == {case_id: 2 * len(blocks)
                                for case_id, blocks in EXPECTED_SPIN_BLOCKS.items()}
        and ghf_recording['n_contractions'] == gks_recording['n_contractions'] == 5)
    result['passed'] = result['reference_passed'] and result['software_route_passed']
    validation_path = BASE / 'validation.json'
    previous = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    result = {**previous, **result}
    validation_path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
