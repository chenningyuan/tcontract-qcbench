#!/usr/bin/env python3
import csv
import json
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pyscf
from scipy.linalg import eigh
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.pbc.gw import paper_krbse
from pyscf.pbc.gw.krgw_ac import _conc_mos

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff

AXIS_DOMAINS = {**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                **{x: 'ao' for x in 'mn'}, **{x: 'naux' for x in 'PQR'},
                'r': 'nk', 's': 'nk'}


def reference_factors(cell, mf, naux):
    nkpts = len(mf.kpts)
    nao = cell.nao_nr()
    result = np.empty((nkpts, nkpts), dtype=object)
    for km in range(nkpts):
        for kn in range(nkpts):
            raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
            if raw.shape[-1] == nao * (nao + 1) // 2:
                raw = lib.unpack_tril(raw)
            raw = raw.reshape(-1, nao**2).astype(complex)
            moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
            block = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
            result[km, kn] = block.reshape(naux, nao, nao)
    return result


def reference_response(mf, lov, nocc, naux):
    nkpts = len(mf.kpts)
    chi = np.zeros((nkpts, naux, naux), dtype=complex)
    for q in range(nkpts):
        for k in range(nkpts):
            kq = (k + q) % nkpts
            delta = mf.mo_energy[kq, :nocc, None] - mf.mo_energy[k, None, nocc:]
            chi[q] += np.einsum(
                'Pia,Qai->PQ', lov[kq, k][:, :nocc, nocc:],
                lov[k, kq].transpose(0, 2, 1)[:, nocc:, :nocc]
                * (1 / delta).T[None]) / nkpts
    return chi


def recording_specs(case_rows):
    specs = {row['case_id']: row for row in case_rows}
    for case_id, case in paper_krbse.CASES.items():
        if case.corpus != paper_krbse.AO2MO_CORPUS:
            continue
        spec = {'equation': case.equation, 'coefficient': case.coefficient}
        for role, labels in (('A', case.a), ('B', case.b), ('C', case.c)):
            spec[f'{role}_indices'] = labels
            spec[f'{role}_shape'] = ','.join(AXIS_DOMAINS[label] for label in labels)
        specs[case_id] = spec
    return specs


def expected_call_counts(nkpts):
    counts = {case_id: 2 * nkpts**2 for case_id, case in paper_krbse.CASES.items()
              if case.corpus == paper_krbse.AO2MO_CORPUS}
    counts.update({
        'response.static': nkpts,
        'screened.left': nkpts,
        'screened.right': nkpts,
        'bse.coulomb': 1,
        'bse.screened_left': nkpts,
        'bse.screened': nkpts**2,
        'bse.sigma': 1,
    })
    return counts


def validate_recording(outdir, manifest, specs, dimensions, expected_counts):
    errors = []
    calls = manifest.get('calls', [])
    if manifest.get('truncated'):
        errors.append('the recording was truncated')
    if manifest.get('n_contractions') != len(calls):
        errors.append('not every contraction was saved')
    counts = Counter()
    error = 0.0
    for position, call in enumerate(calls, 1):
        case_id = call.get('case')
        counts[case_id] += 1
        if call.get('n_call') != position:
            errors.append(f'call {position}: unexpected n_call {call.get("n_call")}')
        spec = specs.get(case_id)
        if spec is None:
            errors.append(f'call {position}: unexpected case {case_id}')
            continue
        if call.get('equation') != spec['equation']:
            errors.append(f'call {position} ({case_id}): equation mismatch')
        if call.get('coefficient') != spec['coefficient']:
            errors.append(f'call {position} ({case_id}): coefficient mismatch')
        if call.get('dtype') != 'complex128':
            errors.append(f'call {position} ({case_id}): output dtype mismatch')
        arrays = {}
        for role in ('A', 'B', 'C'):
            metadata = call.get(role, {})
            expected_shape = tuple(dimensions[domain]
                                   for domain in spec[f'{role}_shape'].split(','))
            if metadata.get('indices') != spec[f'{role}_indices']:
                errors.append(f'call {position} ({case_id}): {role} indices mismatch')
            if metadata.get('shape') != list(expected_shape):
                errors.append(f'call {position} ({case_id}): {role} shape metadata mismatch')
            if metadata.get('dtype') != 'complex128':
                errors.append(f'call {position} ({case_id}): {role} dtype metadata mismatch')
            try:
                array = np.load(Path(outdir) / metadata.get('file', ''))
            except (OSError, ValueError) as exc:
                errors.append(f'call {position} ({case_id}): cannot load {role}: {exc}')
                continue
            arrays[role] = array
            if array.shape != expected_shape:
                errors.append(f'call {position} ({case_id}): saved {role} shape mismatch')
            if array.dtype != np.dtype('complex128'):
                errors.append(f'call {position} ({case_id}): saved {role} dtype mismatch')
        if len(arrays) == 3:
            try:
                evaluated = np.einsum(spec['equation'], arrays['A'], arrays['B'])
                call_error = maxdiff(evaluated, arrays['C'])
                if np.isfinite(call_error):
                    error = max(error, call_error)
                else:
                    error = float('inf')
                    errors.append(f'call {position} ({case_id}): non-finite recorded-binary error')
            except (ValueError, TypeError) as exc:
                errors.append(f'call {position} ({case_id}): numerical evaluation failed: {exc}')
    actual_counts = dict(counts)
    if actual_counts != expected_counts:
        errors.append(f'call counts mismatch: {actual_counts} != {expected_counts}')
    if manifest.get('n_calls_per_case') != expected_counts:
        errors.append('manifest call counts do not match the expected route call counts')
    return error, errors


def main():
    with (BASE / 'cases.csv').open(newline='') as handle:
        case_rows = list(csv.DictReader(handle))
    case_ids = [row['case_id'] for row in case_rows]
    if len(case_ids) != len(set(case_ids)):
        raise ValueError('cases.csv contains duplicate case ids')
    specs = recording_specs(case_rows)

    cell, mf, factors, _ = make_reference()
    nocc = cell.nelectron // 2
    nvir = mf.mo_coeff[0].shape[1] - nocc
    naux = factors.shape[2]
    dimensions = {'o': nocc, 'v': nvir, 'ao': mf.mo_coeff[0].shape[1],
                  'naux': naux, 'nk': len(mf.kpts)}
    route = paper_krbse.KRBSE(mf)
    expected_counts = expected_call_counts(route.nkpts)
    rng = np.random.default_rng(20261101)
    with tempfile.TemporaryDirectory() as tmp:
        with route.record_binary(tmp, kptij='all', print_calls=False,
                                 system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as rec:
            evaluated = paper_krbse.paper_route(route)
            flat = evaluated.a_matrix.reshape(route.nkpts * nocc * nvir, -1)
            x = rng.standard_normal(flat.shape[1]) + 1j * rng.standard_normal(flat.shape[1])
            xv = x.reshape(route.nkpts, nocc, nvir)
            sigma = paper_krbse.sigma_response(route, evaluated.a_matrix, xv)
        manifest = json.loads((Path(tmp) / 'manifest.json').read_text())
        recorded_error, recording_errors = validate_recording(
            tmp, manifest, specs, dimensions, expected_counts)
        if rec.n_calls != manifest.get('n_contractions'):
            recording_errors.append('recorder and manifest contraction counts differ')
        if rec.n_calls_per_case != manifest.get('n_calls_per_case'):
            recording_errors.append('recorder and manifest per-case counts differ')
        calls = manifest['calls']
        recorded_cases = sorted({call['case'] for call in calls
                                 if call['corpus'] == paper_krbse.CORPUS})
        recorded_ao2mo_cases = sorted({call['case'] for call in calls
                                       if call['corpus'] == paper_krbse.AO2MO_CORPUS})
        recorded_counts = dict(manifest['n_calls_per_case'])
        recorded_n_contractions = manifest['n_contractions']

    route_bse_cases = {case_id for case_id, case in paper_krbse.CASES.items()
                       if case.corpus == paper_krbse.CORPUS}
    if set(case_ids) != route_bse_cases:
        recording_errors.append('cases.csv and the BSE route case table differ')

    lov = reference_factors(cell, mf, naux)
    factor_error = 0.0
    for q in range(route.nkpts):
        factors_q, kidx, _ = route.load_q_factors(q)
        for k in range(route.nkpts):
            factor_error = max(factor_error, maxdiff(factors_q[k], lov[k, kidx[k]]))
    response_ref = reference_response(mf, lov, nocc, naux)
    v_ref = np.einsum('Pia,Pjb->iajb', lov[0, 0][:, :nocc, nocc:].conj(),
                      lov[0, 0][:, :nocc, nocc:])
    w_ref = -np.einsum(
        'Pij,PQ,Qab->ijab', lov[0, 0][:, :nocc, :nocc].conj(),
        evaluated.screened[0], lov[0, 0][:, nocc:, nocc:]).transpose(0, 2, 1, 3)
    eigenvalues = eigh(flat, eigvals_only=True)
    route_exci, _, _ = route.kernel()
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_krbse.ROUTE,
        'case_count': len(case_rows),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': dimensions,
        'nk': route.nkpts,
        'spin_channel_alpha': route.alpha,
        'df_factor_maxdiff': factor_error,
        'response_maxdiff': maxdiff(evaluated.response, response_ref),
        'coulomb_kernel_maxdiff': maxdiff(evaluated.coulomb_kernel[0, :, :, 0], v_ref),
        'screened_kernel_maxdiff': maxdiff(evaluated.screened_kernel[0, :, :, 0], w_ref),
        'sigma_maxdiff': maxdiff(sigma.reshape(-1), flat @ x),
        'eigenvalue_maxdiff': maxdiff(route_exci[:3], eigenvalues[:3]),
        'tda_eigenvalues_first3': route_exci[:3].tolist(),
        'recorded_cases': recorded_cases,
        'recorded_shared_ao2mo_cases': recorded_ao2mo_cases,
        'recorded_n_contractions': recorded_n_contractions,
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'software_route_errors': recording_errors,
        'independent_package': None,
        'scope': 'static RI-BSE response, screened kernels, and TDA spectrum',
    }
    reference_error_keys = ('df_factor_maxdiff', 'response_maxdiff', 'coulomb_kernel_maxdiff',
                            'screened_kernel_maxdiff', 'sigma_maxdiff', 'eigenvalue_maxdiff')
    expected_ao2mo_cases = sorted(case_id for case_id, case in paper_krbse.CASES.items()
                                  if case.corpus == paper_krbse.AO2MO_CORPUS)
    result['reference_passed'] = bool(all(result[key] < 1e-9
                                          for key in reference_error_keys))
    result['software_route_passed'] = bool(
        not recording_errors and recorded_error < 1e-9
        and recorded_cases == sorted(case_ids)
        and recorded_ao2mo_cases == expected_ao2mo_cases
        and recorded_counts == expected_counts
        and recorded_n_contractions == sum(expected_counts.values()))
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))
    if not validation['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
