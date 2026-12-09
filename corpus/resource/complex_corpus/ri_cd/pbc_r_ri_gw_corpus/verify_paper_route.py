#!/usr/bin/env python3
import csv
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyscf
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.pbc.gw import krgw_ac, paper_krgw_ac
from pyscf.pbc.gw.krgw_ac import _conc_mos

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff

AO2MO_CASES = tuple(case_id for case_id, case in paper_krgw_ac.CASES.items()
                    if case.corpus == paper_krgw_ac.AO2MO_CORPUS)


def make_gw(mf, route):
    gw = krgw_ac.KRGWAC(mf)
    gw.gw_route = route
    gw.fc = False
    gw.nw = 12
    gw.ac_pade_npts = 8
    gw.qpe_linearized = True
    gw.fullsigma = True
    gw.rdm = True
    return gw


def case_expectations(dimensions):
    with (BASE / 'cases.csv').open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    assert len({row['case_id'] for row in rows}) == len(rows)
    label_sizes = {
        'P': dimensions['naux'], 'Q': dimensions['naux'],
        'i': dimensions['o'], 'j': dimensions['o'],
        'a': dimensions['v'], 'b': dimensions['v'],
        'r': dimensions['nk'],
        **{label: dimensions['ao'] for label in 'mnpql'},
    }
    domain_sizes = {'naux': dimensions['naux'], 'o': dimensions['o'],
                    'v': dimensions['v'], 'ao': dimensions['ao'],
                    'nk': dimensions['nk']}
    expected = {}
    for row in rows:
        case_id = row['case_id']
        case = paper_krgw_ac.CASES[case_id]
        assert case.corpus == paper_krgw_ac.CORPUS
        assert row['equation'] == case.equation
        assert row['coefficient'] == case.coefficient
        roles = {}
        for role in ('A', 'B', 'C'):
            indices = row[f'{role}_indices']
            assert indices == getattr(case, role.lower())
            shape_name = row[f'{role}_shape']
            shape = (() if shape_name == 'scalar' else
                     tuple(domain_sizes[domain] for domain in shape_name.split(',')))
            assert shape == tuple(label_sizes[label] for label in indices)
            roles[role] = (indices, shape)
        expected[case_id] = (row['equation'], row['coefficient'], roles)
    for case_id in AO2MO_CASES:
        case = paper_krgw_ac.CASES[case_id]
        roles = {}
        for role in ('A', 'B', 'C'):
            indices = getattr(case, role.lower())
            roles[role] = (indices, tuple(label_sizes[label] for label in indices))
        expected[case_id] = (case.equation, case.coefficient, roles)
    assert set(expected) == set(paper_krgw_ac.CASES)
    return rows, expected


def expected_call_counts(nkpts, nw):
    counts = {
        'ao2mo.occ_left': 2 * nkpts**2,
        'ao2mo.vir_left': nkpts**2,
        'ao2mo.oo_right': 2 * nkpts**2,
        'ao2mo.ov_right': 2 * nkpts**2,
        'ao2mo.vo_right': nkpts**2,
        'ao2mo.vv_right': nkpts**2,
        'response.polarizability': nkpts * nw,
        'screened.left': nkpts * nw,
        'sigma.contract': nkpts**2 * nw,
        'sigma.green': nkpts**2 * nw * (nw + 1),
        'sigma.exchange': nkpts,
    }
    assert set(counts) == set(paper_krgw_ac.CASES)
    return counts


def recorded_binary_error(outdir, calls, expected):
    error = 0.0
    errors = []
    for sequence, call in enumerate(calls, 1):
        assert call['n_call'] == sequence
        equation, coefficient, roles = expected[call['case']]
        assert call['equation'] == equation
        assert call['coefficient'] == coefficient
        arrays = {}
        for role in ('A', 'B', 'C'):
            info = call[role]
            indices, shape = roles[role]
            assert info['indices'] == indices
            array = np.load(os.path.join(outdir, info['file']), allow_pickle=False)
            assert array.dtype == np.dtype('complex128')
            assert array.shape == shape
            assert info['dtype'] == str(array.dtype)
            assert info['shape'] == list(shape)
            arrays[role] = array
        assert call['dtype'] == str(arrays['C'].dtype)
        evaluated = np.einsum(equation, arrays['A'], arrays['B'])
        call_error = maxdiff(evaluated, arrays['C'])
        if np.isfinite(call_error):
            error = max(error, call_error)
        else:
            error = float('inf')
            errors.append(f'call {sequence} ({call["case"]}): '
                          f'non-finite recorded-binary error {call_error}')
    return error, errors


def main():
    cell, mf, factors, _ = make_reference()
    nkpts = len(mf.kpts)
    nocc = cell.nelectron // 2
    dimensions = {'o': nocc, 'v': mf.mo_coeff[0].shape[1] - nocc,
                  'ao': mf.mo_coeff[0].shape[1], 'naux': factors.shape[2],
                  'nk': nkpts}
    case_rows, expectations = case_expectations(dimensions)
    native_gw = make_gw(mf, 'pyscf')
    native_gw.kernel()
    paper_gw = make_gw(mf, 'paper')
    with tempfile.TemporaryDirectory(prefix='pbc_r_ri_gw_recording_') as tmp:
        with paper_gw.record_binary(tmp, kptij='all', print_calls=False,
                                    system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as rec:
            paper_gw.kernel()
        recorded_error, recording_errors = recorded_binary_error(tmp, rec.calls, expectations)
        recorded_cases = sorted({call['case'] for call in rec.calls
                                 if call['corpus'] == paper_krgw_ac.CORPUS})
        recorded_ao2mo_cases = sorted({call['case'] for call in rec.calls
                                       if call['corpus'] == paper_krgw_ac.AO2MO_CORPUS})
        recorded_counts = dict(rec.n_calls_per_case)
        expected_counts = expected_call_counts(nkpts, paper_gw.nw)
        manifest = json.loads((Path(tmp) / 'manifest.json').read_text())
        recording_passed = bool(
            not recording_errors
            and paper_gw.gw_route == 'paper'
            and not rec.truncated and not manifest['truncated']
            and manifest['route'] == paper_krgw_ac.ROUTE
            and len(rec.calls) == rec.n_calls == len(manifest['calls'])
            and rec.n_calls == manifest['n_contractions'] == sum(expected_counts.values())
            and recorded_counts == manifest['n_calls_per_case'] == expected_counts
            and recorded_cases == sorted(row['case_id'] for row in case_rows)
            and recorded_ao2mo_cases == sorted(AO2MO_CASES))

    mo_energy = np.array(mf.mo_energy, copy=True)
    freqs = paper_gw.freqs
    ef = paper_gw.ef
    lov = np.empty((nkpts, nkpts), dtype=object)
    response_error = 0.0
    for q in range(nkpts):
        factors_q, kidx, _ = paper_krgw_ac.load_q_factors(paper_gw, q)
        for k in range(nkpts):
            lov[k, kidx[k]] = factors_q[k]
        lia = np.ascontiguousarray(factors_q[:, :, :nocc, nocc:])
        for freq in freqs:
            paper = paper_krgw_ac.get_rho_response(
                paper_gw, freq, mo_energy, lia, kidx, q)
            reference = krgw_ac.get_rho_response(freq, mo_energy, lia, kidx)
            response_error = max(response_error, maxdiff(2 * paper, reference))

    factor_error = 0.0
    for km in range(nkpts):
        for kn in range(nkpts):
            raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
            if raw.shape[-1] == cell.nao_nr() * (cell.nao_nr() + 1) // 2:
                raw = lib.unpack_tril(raw)
            raw = raw.reshape(-1, cell.nao_nr()**2).astype(complex)
            moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
            reference = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
            reference = reference.reshape(factors.shape[2], mf.mo_coeff[0].shape[1],
                                          mf.mo_coeff[0].shape[1])
            factor_error = max(factor_error, maxdiff(lov[km, kn], reference))

    sigma_c = paper_gw.sigmaI
    reference_sigma_c = native_gw.sigmaI
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_krgw_ac.ROUTE,
        'case_count': len(case_rows),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': dimensions,
        'nk': nkpts,
        'nw': len(freqs),
        'df_factor_maxdiff': factor_error,
        'response_maxdiff': response_error,
        'response_normalization': 'paper 2/Nk; PySCF get_rho_response 4/Nk; compare 2*Pi_paper',
        'sigma_exchange_maxdiff': maxdiff(paper_gw.vk, native_gw.vk),
        'sigma_correlation_maxdiff': maxdiff(sigma_c, reference_sigma_c),
        'sigma_correlation_norm': float(np.linalg.norm(sigma_c)),
        'reference_sigma_correlation_norm': float(np.linalg.norm(reference_sigma_c)),
        'sigma_static_norm': float(np.linalg.norm(sigma_c[:, :, :, 0])),
        'reference_static_norm': float(np.linalg.norm(reference_sigma_c[:, :, :, 0])),
        'sigma_correlation_maxdiff_by_k': [maxdiff(sigma_c[k], reference_sigma_c[k])
                                           for k in range(nkpts)],
        'sigma_correlation_maxdiff_by_frequency': [maxdiff(sigma_c[:, :, :, w],
                                                            reference_sigma_c[:, :, :, w])
                                                   for w in range(len(freqs) + 1)],
        'quasiparticle_energy_maxdiff': maxdiff(paper_gw.mo_energy, native_gw.mo_energy),
        'recorded_cases': recorded_cases,
        'recorded_shared_ao2mo_cases': recorded_ao2mo_cases,
        'recorded_n_contractions': rec.n_calls,
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'recording_errors': recording_errors,
        'finite_size_corrections': False,
        'full_sigma': True,
    }
    reference_error_keys = ('df_factor_maxdiff', 'response_maxdiff',
                            'sigma_exchange_maxdiff', 'sigma_correlation_maxdiff',
                            'quasiparticle_energy_maxdiff')
    result['reference_passed'] = bool(all(result[key] < 1e-9
                                          for key in reference_error_keys))
    result['software_route_passed'] = bool(recording_passed
                                           and recorded_error < 1e-9)
    result['passed'] = bool(result['reference_passed']
                            and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    previous = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation = {**previous, **result}
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))
    if not validation['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
