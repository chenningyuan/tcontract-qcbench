#!/usr/bin/env python3
import csv
import json
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pyscf
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.ao2mo.incore import _conc_mos
from pyscf.pbc.df import paper_ao2mo

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff


def reference_pair(cell, mf, km, kn):
    nao = cell.nao_nr()
    raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
    if raw.shape[-1] == nao * (nao + 1) // 2:
        raw = lib.unpack_tril(raw)
    raw = raw.reshape(-1, nao**2).astype(complex)
    moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
    block = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
    return block.reshape(mf.with_df.get_naoaux(), nao, nao)


def load_cases():
    with (BASE / 'cases.csv').open(newline='') as handle:
        return list(csv.DictReader(handle))


def verify_recording(outdir, manifest, cases, dimensions):
    errors = []
    calls = manifest.get('calls', [])
    expected = {row['case_id']: row for row in cases}
    if len(expected) != len(cases):
        errors.append('cases.csv contains duplicate case ids')
    recorded_cases = sorted(call['corpus_case'] for call in calls)
    if recorded_cases != sorted(expected):
        errors.append(f'case coverage mismatch: {recorded_cases} != {sorted(expected)}')
    if manifest.get('route') != paper_ao2mo.ROUTE:
        errors.append('recording route mismatch')
    if manifest.get('n_contractions') != len(cases):
        errors.append(f"expected {len(cases)} contractions, got {manifest.get('n_contractions')}")
    if manifest.get('truncated'):
        errors.append('recording was truncated')
    recorded_counts = manifest.get('n_calls_per_case', {})
    saved_counts = dict(Counter(call['case'] for call in calls))
    if recorded_counts != saved_counts:
        errors.append(f'call counts do not match saved calls: {recorded_counts} != {saved_counts}')
    if sum(recorded_counts.values()) != manifest.get('n_contractions'):
        errors.append('per-case call counts do not sum to the contraction count')

    recorded_error = 0.0
    for case_id, row in expected.items():
        matches = [call for call in calls if call['corpus_case'] == case_id]
        if len(matches) != 1:
            errors.append(f'{case_id}: expected one recorded call, got {len(matches)}')
            continue
        call = matches[0]

        def check(condition, message):
            if not condition:
                errors.append(f'{case_id}: {message}')

        check(call.get('equation') == row['equation'],
              f"equation {call.get('equation')} != {row['equation']}")
        check(call.get('coefficient') == row['coefficient'],
              f"coefficient {call.get('coefficient')} != {row['coefficient']}")
        arrays = {}
        for role in ('A', 'B', 'C'):
            metadata = call.get(role, {})
            expected_shape = [dimensions[domain]
                              for domain in row[f'{role}_shape'].split(',')]
            check(metadata.get('indices') == row[f'{role}_indices'],
                  f'{role} indices do not match cases.csv')
            check(metadata.get('shape') == expected_shape,
                  f"{role} shape {metadata.get('shape')} != {expected_shape}")
            check(metadata.get('dtype') == 'complex128',
                  f"{role} dtype {metadata.get('dtype')} != complex128")
            path = Path(outdir) / metadata.get('file', '')
            if not path.is_file():
                errors.append(f'{case_id}: missing fresh {role} array {path.name}')
                continue
            array = np.load(path, allow_pickle=False)
            arrays[role] = array
            check(list(array.shape) == expected_shape,
                  f'{role} array shape {list(array.shape)} != {expected_shape}')
            check(array.dtype == np.dtype(np.complex128),
                  f'{role} array dtype {array.dtype} != complex128')
            check(metadata.get('shape') == list(array.shape),
                  f'{role} manifest shape does not match its array')
            check(metadata.get('dtype') == str(array.dtype),
                  f'{role} manifest dtype does not match its array')
        if set(arrays) == {'A', 'B', 'C'}:
            check(call.get('dtype') == str(arrays['C'].dtype),
                  'top-level dtype does not match C')
            try:
                evaluated = np.einsum(row['equation'], arrays['A'], arrays['B'])
                error = maxdiff(evaluated, arrays['C'])
                if np.isfinite(error):
                    recorded_error = max(recorded_error, error)
                else:
                    recorded_error = float('inf')
                    errors.append(f'{case_id}: non-finite recorded-binary error')
            except (ValueError, TypeError) as exc:
                recorded_error = float('inf')
                errors.append(f'{case_id}: cannot evaluate recorded binary: {exc}')
    return {
        'recorded_cases': recorded_cases,
        'recorded_n_contractions': manifest.get('n_contractions'),
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'recording_errors': errors,
    }


def main():
    cases = load_cases()
    cell, mf, factors, _ = make_reference()
    route = paper_ao2mo.GDFAO2MO(mf)
    dimensions = {'o': route.nocc, 'v': route.nvir, 'ao': route.nmo, 'naux': route.naux}
    with tempfile.TemporaryDirectory(dir=BASE) as tmp:
        with route.record_binary(tmp, print_calls=False,
                                 system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}):
            paper_ao2mo.paper_route(route, (0, 1))
        manifest_path = Path(tmp) / 'manifest.json'
        if not manifest_path.is_file():
            raise RuntimeError('The software route did not generate a fresh recording manifest')
        manifest = json.loads(manifest_path.read_text())
        recording = verify_recording(tmp, manifest, cases, dimensions)

    factor_error = 0.0
    for km in range(route.nkpts):
        for kn in range(route.nkpts):
            evaluated = paper_ao2mo.paper_route(route, (km, kn))
            reference = reference_pair(cell, mf, km, kn)
            factor_error = max(factor_error, maxdiff(evaluated, reference))
    reference_passed = bool(np.isfinite(factor_error) and factor_error < 1e-9)
    software_route_passed = bool(
        not recording['recording_errors']
        and np.isfinite(recording['recorded_binary_maxdiff'])
        and recording['recorded_binary_maxdiff'] < 1e-9)
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_ao2mo.ROUTE,
        'case_count': len(cases),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': dimensions,
        'nk': route.nkpts,
        'dimensions_source': 'standalone canonical PBC GDFAO2MO reference; ao=nmo=o+v per k point',
        'df_factor_maxdiff': factor_error,
        **recording,
        'reference_passed': reference_passed,
        'software_route_passed': software_route_passed,
        'canonical_periodic_owner': True,
        'scope': 'shared Eq. (43)/Z2023(5,6) binary AO-to-MO setup; method-specific integral construction remains outside scope',
    }
    validation_path = BASE / 'validation.json'
    previous = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    result = {**previous, **result}
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
