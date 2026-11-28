#!/usr/bin/env python3
import csv
import json
import tempfile
from pathlib import Path

import numpy as np
import pyscf
from pyscf import df, gto, scf
from pyscf.df import incore, paper_jk

BASE = Path(__file__).resolve().parent

EXPECTED_DTYPES = {
    'density.occupied': ('complex128', 'complex128', 'complex128'),
    'coulomb.aux_density': ('float64', 'float64', 'float64'),
    'coulomb.metric': ('float64', 'float64', 'float64'),
    'coulomb.matrix': ('float64', 'float64', 'float64'),
    'exchange.occupied_transform': ('float64', 'complex128', 'complex128'),
    'exchange.metric': ('complex128', 'float64', 'complex128'),
    'exchange.matrix': ('complex128', 'complex128', 'complex128'),
    'energy.trace': ('complex128', 'complex128', 'complex128'),
}


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def read_cases():
    with (BASE / 'cases.csv').open(newline='') as handle:
        return list(csv.DictReader(handle))


def check_recording(outdir, rec, cases, dimensions):
    errors = []
    expected = {row['case_id']: row for row in cases}
    expected_ids = sorted(expected)
    expected_counts = {case_id: 1 for case_id in expected_ids}

    def expect(condition, message):
        if not condition:
            errors.append(message)

    expect(set(expected) == set(paper_jk.CASES),
           'cases.csv and pyscf.df.paper_jk.CASES differ')
    expect(not rec.truncated, 'the recording was truncated')
    expect(rec.n_calls == len(cases),
           f'expected {len(cases)} contractions, recorded {rec.n_calls}')
    expect(dict(rec.n_calls_per_case) == expected_counts,
           f'expected one call per case, got {dict(rec.n_calls_per_case)}')
    expect(len(rec.calls) == rec.n_calls,
           'not every contraction was saved')
    expect(sorted(call.get('case') for call in rec.calls) == expected_ids,
           'recorded case coverage differs from cases.csv')

    manifest_path = Path(outdir) / 'manifest.json'
    manifest = json.loads(manifest_path.read_text())
    expect(manifest['n_contractions'] == rec.n_calls,
           'manifest contraction count differs from the recorder')
    expect(manifest['n_calls_per_case'] == dict(rec.n_calls_per_case),
           'manifest per-case counts differ from the recorder')
    expect(len(manifest['calls']) == len(rec.calls),
           'manifest does not contain every saved call')
    expect(not manifest['truncated'], 'manifest reports a truncated recording')

    recorded_error = 0.0
    case_errors = {}
    for call in rec.calls:
        case_id = call.get('case')
        row = expected.get(case_id)
        if row is None:
            continue
        expect(call.get('corpus') == paper_jk.CORPUS,
               f'{case_id}: wrong corpus')
        expect(call.get('corpus_case') == case_id,
               f'{case_id}: wrong corpus_case')
        expect(call.get('equation') == row['equation'],
               f'{case_id}: equation differs from cases.csv')
        expect(call.get('coefficient') == row['coefficient'],
               f'{case_id}: coefficient differs from cases.csv')

        arrays = {}
        for role, expected_dtype in zip(('A', 'B', 'C'), EXPECTED_DTYPES[case_id]):
            info = call[role]
            array = np.load(Path(outdir) / info['file'], allow_pickle=False)
            arrays[role] = array
            shape = row[f'{role}_shape']
            expected_shape = ([] if shape in ('', 'scalar') else
                              [dimensions[name] for name in shape.split(',')])
            expect(info['indices'] == row[f'{role}_indices'],
                   f'{case_id}: {role} indices differ from cases.csv')
            expect(list(array.shape) == expected_shape,
                   f'{case_id}: {role} shape {list(array.shape)} != {expected_shape}')
            expect(info['shape'] == list(array.shape),
                   f'{case_id}: {role} manifest shape differs from the array')
            expect(array.dtype == np.dtype(expected_dtype),
                   f'{case_id}: {role} dtype {array.dtype} != {expected_dtype}')
            expect(info['dtype'] == str(array.dtype),
                   f'{case_id}: {role} manifest dtype differs from the array')

        evaluated = np.einsum(call['equation'], arrays['A'], arrays['B'])
        error = maxdiff(evaluated, arrays['C'])
        case_errors[case_id] = error
        if np.isfinite(error):
            recorded_error = max(recorded_error, error)
        else:
            recorded_error = float('inf')
            expect(False, f'{case_id}: non-finite recorded-binary error')

    expect(np.isfinite(recorded_error) and recorded_error < 1e-9,
           f'reloaded binary error {recorded_error} exceeds 1e-9')
    return {
        'recorded_cases': sorted(call.get('case') for call in rec.calls),
        'recorded_n_contractions': rec.n_calls,
        'recorded_n_calls_per_case': dict(rec.n_calls_per_case),
        'recorded_binary_maxdiff': recorded_error,
        'recorded_case_maxdiff': case_errors,
        'recording_errors': errors,
        'software_route_passed': not errors,
    }


def paper_route(mf, coefficients):
    assert mf.with_df.jk_route == 'paper'
    density_in = mf.make_rdm1(mo_coeff=coefficients,
                              mo_occ=np.ones(coefficients.shape[1]))
    result = paper_jk.paper_route(mf.with_df, density_in, hermi=1)
    hcore = mf.get_hcore()
    fock = hcore + result.vj - result.vk
    energy_raw = mf.with_df.energy_elec_paper_route(
        result.density, hcore, result.vj - result.vk)
    return (result.density, result.aux_density, result.coulomb_weights,
            result.coulomb, result.vj, result.occupied_transform,
            result.exchange_factors, result.vk, fock,
            energy_raw.real, energy_raw.imag)


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='sto-3g', symmetry=False, verbose=0)
    rhf = scf.RHF(mol).run(conv_tol=1e-12)
    nao = mol.nao_nr()
    nso = 2 * nao
    nocc = 2 * int(np.count_nonzero(rhf.mo_occ > 0))
    spinor_mo = np.zeros((nso, nso))
    spinor_mo[:nao, :nao] = rhf.mo_coeff
    spinor_mo[nao:, nao:] = rhf.mo_coeff
    rng = np.random.default_rng(20261103)
    q, _ = np.linalg.qr(rng.standard_normal((nso, nso))
                        + 1j * rng.standard_normal((nso, nso)))
    coefficients = spinor_mo @ q[:, :nocc]

    auxbasis = 'cc-pvdz-jkfit'
    auxmol = df.addons.make_auxmol(mol, auxbasis)
    three_center = np.asarray(incore.aux_e2(mol, auxmol, intor='int3c2e', aosym='s1'))
    metric = np.asarray(auxmol.intor('int2c2e'))
    naux = three_center.shape[2]
    assert not np.iscomplexobj(three_center)
    assert not np.iscomplexobj(metric)
    eigenvalues, eigenvectors = np.linalg.eigh(metric)
    assert np.min(eigenvalues) > 0
    metric_sqrt = (eigenvectors * np.sqrt(eigenvalues)) @ eigenvectors.T
    mf = scf.GHF(mol).density_fit(auxbasis=auxbasis)
    assert mf.with_df.jk_route == 'pyscf'
    route_mf = scf.GHF(mol).density_fit(auxbasis=auxbasis)
    route_mf.with_df.jk_route = 'paper'

    cases = read_cases()
    dimensions = {'ao': nao, 'nso': nso, 'o': nocc, 'naux': naux}
    with tempfile.TemporaryDirectory(prefix='complex_ri_ghf_gks_recording_') as tmp:
        with route_mf.with_df.record_binary(
                tmp, all_calls=True, print_calls=False,
                system={'basis': 'sto-3g', 'auxbasis': auxbasis}) as rec:
            (density, aux_density, coulomb_weights, coulomb, coulomb_spinor,
             occupied_transform, exchange_factors, exchange, fock,
             energy, energy_imag) = paper_route(route_mf, coefficients)
        recording = check_recording(tmp, rec, cases, dimensions)

    reference_density = mf.make_rdm1(mo_coeff=coefficients,
                                    mo_occ=np.ones(nocc))
    reference_particle_density = (
        reference_density[:nao, :nao] + reference_density[nao:, nao:]).real
    reference_aux_density = np.tensordot(
        three_center, reference_particle_density, axes=([0, 1], [0, 1]))
    reference_coulomb_weights = np.linalg.solve(metric, reference_aux_density)
    reference_j, reference_k = mf.get_jk(mol, reference_density, hermi=1)

    three_center_spinor = np.zeros((nso, nso, naux))
    three_center_spinor[:nao, :nao] = three_center
    three_center_spinor[nao:, nao:] = three_center
    reference_occupied_transform = np.tensordot(
        three_center_spinor, coefficients, axes=([1], [0])).transpose(2, 0, 1)
    reference_exchange_factors = np.linalg.solve(
        metric_sqrt, reference_occupied_transform.reshape(-1, naux).T
    ).T.reshape(reference_occupied_transform.shape)

    hcore = mf.get_hcore()
    reference_energy = mf.energy_elec(
        dm=reference_density, h1e=hcore, vhf=reference_j - reference_k)[0]
    overlap = np.kron(np.eye(2), mol.intor('int1e_ovlp'))
    blocks = {
        'aa': (slice(0, nao), slice(0, nao)),
        'ab': (slice(0, nao), slice(nao, nso)),
        'ba': (slice(nao, nso), slice(0, nao)),
        'bb': (slice(nao, nso), slice(nao, nso)),
    }
    block_errors = {
        name: maxdiff(exchange[rows, cols], reference_k[rows, cols])
        for name, (rows, cols) in blocks.items()
    }
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_jk.ROUTE,
        'paper': 'Armbruster, Weigend, van Wüllen, and Klopper, PCCP 10, 1748 (2008)',
        'doi': '10.1039/b717719d',
        'url': 'https://doi.org/10.1039/b717719d',
        'pdf_pages': 9,
        'system': 'water/STO-3G with complex generalized spinors and cc-pVDZ-JKFIT',
        'case_count': len(cases),
        'dimensions': dimensions,
        'coulomb_metric_condition': float(np.max(eigenvalues) / np.min(eigenvalues)),
        'density_maxdiff': maxdiff(density, reference_density),
        'coulomb_aux_density_maxdiff': maxdiff(aux_density, reference_aux_density),
        'coulomb_metric_maxdiff': maxdiff(coulomb_weights, reference_coulomb_weights),
        'coulomb_matrix_maxdiff': maxdiff(coulomb_spinor, reference_j),
        'coulomb_spatial_maxdiff': max(
            maxdiff(coulomb, reference_j[:nao, :nao]),
            maxdiff(coulomb, reference_j[nao:, nao:])),
        'coulomb_offdiagonal_maxabs': max(
            maxdiff(reference_j[:nao, nao:], 0),
            maxdiff(reference_j[nao:, :nao], 0)),
        'exchange_occupied_transform_maxdiff': maxdiff(
            occupied_transform, reference_occupied_transform),
        'exchange_metric_maxdiff': maxdiff(exchange_factors,
                                           reference_exchange_factors),
        'exchange_matrix_maxdiff': maxdiff(exchange, reference_k),
        **{f'exchange_{name}_maxdiff': value
           for name, value in block_errors.items()},
        'fock_hermiticity_maxdiff': maxdiff(fock, fock.conj().T),
        'energy_absdiff': abs(complex(energy - reference_energy)),
        'energy_imag_abs': abs(float(energy_imag)),
        'spinor_overlap_maxdiff': maxdiff(
            coefficients.conj().T @ overlap @ coefficients, np.eye(nocc)),
        'coefficient_imag_maxabs': float(np.max(np.abs(coefficients.imag))),
        'density_ab_maxabs': float(np.max(np.abs(density[:nao, nao:]))),
        'exchange_ab_maxabs': float(np.max(np.abs(exchange[:nao, nao:]))),
        'exchange_ba_maxabs': float(np.max(np.abs(exchange[nao:, :nao]))),
        'exchange_imag_maxabs': float(np.max(np.abs(exchange.imag))),
        'scope': 'Armbruster two-component RI-JK, pure-HF energy; no XC quadrature or SCF solver',
        'energy_trace': 'Derived from Eqs. (11), (13), and (19); not a verbatim printed equation',
        'fig1_lowering': 'Fig. 1 real/imaginary assembly is the complex iuP,ivP->uv product with the second factor conjugated',
        **recording,
    }
    error_keys = (
        'density_maxdiff', 'coulomb_aux_density_maxdiff',
        'coulomb_metric_maxdiff', 'coulomb_matrix_maxdiff',
        'coulomb_spatial_maxdiff', 'coulomb_offdiagonal_maxabs',
        'exchange_occupied_transform_maxdiff', 'exchange_metric_maxdiff',
        'exchange_matrix_maxdiff', 'exchange_aa_maxdiff', 'exchange_ab_maxdiff',
        'exchange_ba_maxdiff', 'exchange_bb_maxdiff',
        'fock_hermiticity_maxdiff', 'energy_absdiff', 'energy_imag_abs',
        'spinor_overlap_maxdiff',
    )
    nonzero_keys = ('coefficient_imag_maxabs', 'density_ab_maxabs',
                    'exchange_ab_maxabs', 'exchange_ba_maxabs',
                    'exchange_imag_maxabs')
    result['reference_passed'] = bool(
        all(result[key] < 1e-9 for key in error_keys)
        and all(result[key] > 1e-8 for key in nonzero_keys))
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    previous = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    merged = {**previous, **result}
    validation_path.write_text(json.dumps(merged, indent=2) + '\n')
    print(json.dumps(merged, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
