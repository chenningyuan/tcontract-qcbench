#!/usr/bin/env python3
import csv
import json
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pyscf
from pyscf import lib
from pyscf.pbc.df import paper_jk

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff

PAIR_CASES = frozenset(('ao2mo.occupied',))
SINGLE_K_CASES = frozenset(('density.occupied', 'exchange.matrix'))


def load_cases():
    with (BASE / 'cases.csv').open(newline='') as handle:
        return {row['case_id']: row for row in csv.DictReader(handle)}


def tensordot_contract(equation, a, b):
    lhs, output = equation.split('->')
    a_labels, b_labels = [labels.strip() for labels in lhs.split(',')]
    assert not (set(a_labels) & set(b_labels) & set(output))
    a_axes = [i for i, label in enumerate(a_labels)
              if label in b_labels and label not in output]
    b_axes = [b_labels.index(a_labels[i]) for i in a_axes]
    result = np.tensordot(a, b, axes=(a_axes, b_axes))
    if not output:
        return np.asarray(result).reshape(())
    remaining = ([label for i, label in enumerate(a_labels) if i not in a_axes]
                 + [label for i, label in enumerate(b_labels) if i not in b_axes])
    return result.transpose([remaining.index(label) for label in output])


def expected_execution_counts(nkpts):
    counts = {}
    for case_id in paper_jk.CASES:
        if case_id in PAIR_CASES:
            counts[case_id] = nkpts**2
        elif case_id in paper_jk.FULL_MESH_CASES:
            counts[case_id] = 1
        else:
            counts[case_id] = nkpts
    return counts


def expected_saved_counts(nkpts):
    counts = {}
    for case_id in paper_jk.CASES:
        if case_id in PAIR_CASES or case_id in paper_jk.FULL_MESH_CASES:
            counts[case_id] = 1
        else:
            counts[case_id] = min(2, nkpts)
    return counts


def verify_recording(outdir, recorder, rows, nao, nocc, naux, nkpts):
    errors = []
    with open(os.path.join(outdir, 'manifest.json')) as handle:
        manifest = json.load(handle)

    local_cases = {case_id: case for case_id, case in paper_jk.CASES.items()
                   if case.corpus == paper_jk.PBC_CORPUS}
    if set(rows) != set(local_cases):
        errors.append(f'CSV cases {sorted(rows)} do not match route cases {sorted(local_cases)}')
    for case_id, row in rows.items():
        case = local_cases.get(case_id)
        if case is None:
            continue
        expected = {
            'equation': case.equation,
            'A_indices': case.a,
            'B_indices': case.b,
            'C_indices': case.c,
            'coefficient': case.corpus_coefficient or case.coefficient,
        }
        for column, value in expected.items():
            if row[column] != value:
                errors.append(f'{case_id}: CSV {column}={row[column]!r}, expected {value!r}')

    expected_counts = expected_execution_counts(nkpts)
    actual_counts = dict(recorder.n_calls_per_case)
    if actual_counts != expected_counts:
        errors.append(f'executed call counts {actual_counts} != {expected_counts}')
    if recorder.n_calls != sum(expected_counts.values()):
        errors.append(f'executed contraction count {recorder.n_calls} != {sum(expected_counts.values())}')
    if manifest.get('n_contractions') != recorder.n_calls:
        errors.append('manifest contraction count differs from the recorder')
    if manifest.get('n_calls_per_case') != actual_counts:
        errors.append('manifest per-case counts differ from the recorder')
    if len(manifest.get('calls', [])) != len(recorder.calls):
        errors.append('manifest saved-call count differs from the recorder')
    if recorder.truncated or manifest.get('truncated'):
        errors.append('recording was truncated')

    saved_counts = Counter(call['case'] for call in recorder.calls)
    if dict(saved_counts) != expected_saved_counts(nkpts):
        errors.append(f'saved call counts {dict(saved_counts)} != {expected_saved_counts(nkpts)}')
    if set(saved_counts) != set(paper_jk.CASES):
        errors.append('not every software-route case was saved')

    sizes = {'P': naux, 'i': nocc, 'u': nao, 'v': nao, 'r': nkpts}
    recorded_error = 0.0
    seen = {case_id: [] for case_id in paper_jk.CASES}
    density_outputs = {}
    for call in recorder.calls:
        case_id = call.get('case')
        case = paper_jk.CASES.get(case_id)
        if case is None:
            errors.append(f'unknown recorded case {case_id!r}')
            continue
        kptij = tuple(call['kptij'])
        seen[case_id].append(kptij)
        if call.get('equation') != case.equation:
            errors.append(f'{case_id} {kptij}: wrong equation')
        if call.get('coefficient') != case.coefficient:
            errors.append(f'{case_id} {kptij}: wrong route coefficient')
        if call.get('corpus_coefficient') != case.corpus_coefficient:
            errors.append(f'{case_id} {kptij}: wrong corpus coefficient override')
        if call.get('corpus') != case.corpus or call.get('corpus_case') != case.case_id:
            errors.append(f'{case_id} {kptij}: wrong corpus mapping')

        arrays = {}
        valid = True
        for role, labels in (('A', case.a), ('B', case.b), ('C', case.c)):
            info = call[role]
            array = np.load(os.path.join(outdir, info['file']), allow_pickle=False)
            arrays[role] = array
            expected_shape = [sizes[label] for label in labels]
            if info.get('indices') != labels:
                errors.append(f'{case_id} {kptij} {role}: wrong indices')
                valid = False
            if info.get('shape') != expected_shape or list(array.shape) != expected_shape:
                errors.append(f'{case_id} {kptij} {role}: wrong shape')
                valid = False
            if array.dtype != np.complex128:
                errors.append(f'{case_id} {kptij} {role}: wrong dtype {array.dtype}')
                valid = False
        if call.get('dtype') != str(arrays['C'].dtype):
            errors.append(f'{case_id} {kptij}: manifest dtype differs from C')
            valid = False
        if valid:
            evaluated = tensordot_contract(call['equation'], arrays['A'], arrays['B'])
            call_error = maxdiff(evaluated, arrays['C'])
            if np.isfinite(call_error):
                recorded_error = max(recorded_error, call_error)
                if call_error >= 1e-12:
                    errors.append(f'{case_id} {kptij}: recorded product error {call_error:.6e}')
            else:
                recorded_error = float('inf')
                errors.append(f'{case_id} {kptij}: non-finite recorded product error {call_error:.6e}')
        if case_id == 'density.occupied':
            kpt = kptij[0]
            if kpt in density_outputs:
                errors.append(f'duplicate density recording for k-point {kpt}')
            density_outputs[kpt] = 2 * arrays['C']

    for case_id in paper_jk.CASES:
        if case_id in PAIR_CASES:
            expected_tuples = [(0, 1)]
        elif case_id in paper_jk.FULL_MESH_CASES:
            expected_tuples = [()]
        else:
            expected_tuples = [(kpt,) for kpt in range(min(2, nkpts))]
        if sorted(seen[case_id]) != expected_tuples:
            errors.append(f'{case_id}: recorded k-point tuples {seen[case_id]} != {expected_tuples}')
    if set(density_outputs) != set(range(nkpts)):
        errors.append('fresh recording does not contain every route density')
        route_dm = None
    else:
        route_dm = np.stack([density_outputs[kpt] for kpt in range(nkpts)])

    recorded_corpus_cases = sorted({call['corpus_case'] for call in recorder.calls
                                    if call.get('corpus') == paper_jk.PBC_CORPUS})
    if recorded_corpus_cases != sorted(rows):
        errors.append('recorded local corpus cases do not cover cases.csv')
    result = {
        'recorded_cases': sorted(saved_counts),
        'recorded_corpus_cases': recorded_corpus_cases,
        'recorded_n_contractions': recorder.n_calls,
        'recorded_n_calls_per_case': dict(sorted(actual_counts.items())),
        'recorded_saved_calls': len(recorder.calls),
        'recorded_saved_n_calls_per_case': dict(sorted(saved_counts.items())),
        'recorded_binary_maxdiff': recorded_error,
        'recorded_truncated': bool(recorder.truncated),
        'recording_errors': errors,
    }
    return result, route_dm


def write_validation(updates):
    path = BASE / 'validation.json'
    try:
        result = json.loads(path.read_text())
    except FileNotFoundError:
        result = {}
    result.update(updates)
    path.write_text(json.dumps(result, indent=2) + '\n')
    return result


def main():
    rows = load_cases()
    cell, mf, factors, _ = make_reference()
    mydf = mf.with_df
    reference_dm = mf.make_rdm1()
    reference_j, reference_k = mydf.get_jk(reference_dm, hermi=1, exxdiv=None)
    hcore = mf.get_hcore()
    reference_e = mf.energy_elec(dm_kpts=reference_dm, h1e_kpts=hcore,
                                 vhf_kpts=reference_j - reference_k * .5)
    reference_total = cell.energy_nuc() + reference_e[0]

    previous_route = mydf.jk_route
    with tempfile.TemporaryDirectory(prefix='.paper_jk_', dir=BASE) as tmp:
        assert not os.listdir(tmp)
        mydf.jk_route = 'paper'
        try:
            with mydf.record_binary(
                    tmp, kptij=(0, 1), print_calls=False,
                    system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as recorder:
                tagged_dm = lib.tag_array(reference_dm, mo_coeff=mf.mo_coeff,
                                          mo_occ=mf.mo_occ)
                route_j, route_k = mydf.get_jk(tagged_dm, hermi=1, exxdiv=None)
                eh, ej, ek = mydf.energy_elec_paper_route(
                    reference_dm, hcore, route_j, route_k)
        finally:
            mydf.jk_route = previous_route
        assert mydf._binary_recorder is None
        recording, route_dm = verify_recording(
            tmp, recorder, rows, cell.nao_nr(), cell.nelectron // 2,
            mydf.get_naoaux(), len(mf.kpts))

    result = {
        'pyscf': pyscf.__version__,
        'route': paper_jk.ROUTE,
        'case_count': len(rows),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'ao': cell.nao_nr(), 'o': cell.nelectron // 2,
                       'naux': mydf.get_naoaux(), 'nk': len(mf.kpts)},
        'max_abs_imag_mo_coeff': float(np.max(np.abs(mf.mo_coeff.imag))),
        'max_abs_imag_df_factor': float(np.max(np.abs(factors.imag))),
        'density_maxdiff': maxdiff(route_dm, reference_dm),
        'coulomb_maxdiff': maxdiff(route_j, reference_j),
        'exchange_maxdiff': maxdiff(route_k, reference_k),
        'electronic_energy_absdiff': abs(complex(eh + ej + ek - reference_e[0])),
        'total_energy_absdiff': abs(complex(cell.energy_nuc() + eh + ej + ek
                                            - reference_total)),
        'two_electron_energy_absdiff': abs(complex(ej + ek - reference_e[1])),
        'scf_total_energy_difference_with_finite_size_correction': abs(complex(
            cell.energy_nuc() + eh + ej + ek - mf.e_tot)),
        'source_scope': 'Direct-k-space GDF-HF; no local-RI schedule, no XC quadrature',
    }
    reference_keys = ('density_maxdiff', 'coulomb_maxdiff', 'exchange_maxdiff',
                      'electronic_energy_absdiff', 'total_energy_absdiff',
                      'two_electron_energy_absdiff')
    reference_passed = all(result[key] < 1e-9 for key in reference_keys)
    software_route_passed = (not recording['recording_errors']
                             and recording['recorded_binary_maxdiff'] < 1e-12)
    result.update(reference_passed=reference_passed,
                  **recording,
                  software_route_passed=software_route_passed,
                  passed=bool(reference_passed and software_route_passed))
    result = write_validation(result)
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
