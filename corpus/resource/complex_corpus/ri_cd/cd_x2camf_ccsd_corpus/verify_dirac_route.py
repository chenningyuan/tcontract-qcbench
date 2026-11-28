#!/usr/bin/env python3
import argparse
import csv
import json
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent


def shape_from_csv(row, role, dimensions):
    fields = row[f'{role}_shape']
    if fields == 'scalar':
        return ()
    return tuple(dimensions[domain] for domain in fields.split(','))


def verify(manifest_path):
    manifest_path = manifest_path.resolve()
    manifest = json.loads(manifest_path.read_text())
    with (BASE / 'cases.csv').open(newline='') as handle:
        cases = {row['case_id']: row for row in csv.DictReader(handle)}
    assert len(cases) == 49
    dimensions = manifest['dimensions']
    all_calls = manifest['calls']
    calls = [call for call in all_calls
             if call.get('route') != 'eom' and call.get('corpus_case') in cases]
    assert manifest['n_contractions'] == len(all_calls)
    assert len(calls) == len(cases), f'Expected one full call per case, got {len(calls)}'
    seen = set()
    components_by_case = {}
    recorded = {}
    projected = None
    binary_error = 0.0
    result = {'dirac_route_n_contractions': len(calls),
              'dirac_route_dimensions': dict(dimensions)}
    for call in calls:
        case_id = call['corpus_case']
        assert case_id in cases, f'Unknown corpus case: {case_id}'
        seen.add(case_id)
        components_by_case.setdefault(case_id, []).append(call.get('component', 'full'))
        row = cases[case_id]
        assert call['equation'] == row['equation'], case_id
        assert call['coefficient'] == row['coefficient'], case_id
        arrays = {}
        for role in 'ABC':
            metadata = call[role]
            expected_shape = shape_from_csv(row, role, dimensions)
            assert tuple(metadata['shape']) == expected_shape, (
                f'{case_id} {role}: recorded {metadata["shape"]}, expected {expected_shape}')
            assert metadata['dtype'] == 'complex128', (case_id, role)
            path = manifest_path.parent / metadata['file'].strip()
            assert path.is_file(), f'Missing operand file: {path}'
            array = np.fromfile(path, dtype=np.complex128)
            assert array.size == int(np.prod(expected_shape, dtype=int)), (case_id, role)
            arrays[role] = array.reshape(expected_shape, order='F')
        expected = np.einsum(row['equation'], arrays['A'], arrays['B'])
        error = float(np.max(np.abs(expected - arrays['C']))) if expected.size else 0.0
        binary_error = max(binary_error, error)
        assert error < 1e-10, f'{case_id}: binary error {error:.3e}'
        recorded[case_id] = arrays
        if case_id == 't2.ao_project_b':
            contribution = 0.5 * arrays['C']
            projected = contribution.copy() if projected is None else projected + contribution
    assert seen == set(cases), f'Missing cases: {sorted(set(cases) - seen)}'
    for case_id, components in components_by_case.items():
        assert components == ['full'], (case_id, components)
    print(f'Passed: {len(calls)} DIRAC binaries cover all 49 corpus equations')
    result['dirac_route_binary_maxdiff'] = binary_error
    input_names = ('input_chol_ao', 'input_chol_mo', 'input_coefficients')
    input_paths = [manifest_path.parent / f'{name}__000000__A.c8' for name in input_names]
    if all(path.is_file() for path in input_paths):
        o, v, ao, naux = (dimensions[key] for key in ('o', 'v', 'ao', 'naux'))
        nmo = o + v
        chol_ao, chol_mo, coefficients = [
            np.fromfile(path, dtype=np.complex128) for path in input_paths]
        chol_ao = chol_ao.reshape((naux, ao, ao), order='F')
        chol_mo = chol_mo.reshape((naux, nmo, nmo), order='F')
        coefficients = coefficients.reshape((ao, nmo), order='F')
        reconstructed = np.einsum('Puv,up->Pvp', chol_ao, coefficients.conj())
        reconstructed = np.einsum('Pvp,vq->Ppq', reconstructed, coefficients)
        cholesky_error = float(np.max(np.abs(reconstructed - chol_mo)))
        print(f'AO-to-MO Cholesky consistency: {cholesky_error:.6e}')
        assert cholesky_error < 1e-10, f'AO-to-MO Cholesky error {cholesky_error:.3e}'
        vv = chol_mo[:, o:, o:]
        vvvv = (np.einsum('Pae,Pbf->abef', vv, vv)
                - np.einsum('Paf,Pbe->abef', vv, vv))
        expected = 0.5 * np.einsum('ijef,abef->ijab', recorded['t2.oooo']['A'], vvvv)
        projection_error = float(np.max(np.abs(projected - expected)))
        print(f'AO virtual-projection consistency: {projection_error:.6e}')
        assert projection_error < 1e-10, f'AO virtual-projection error {projection_error:.3e}'
        result['dirac_route_ao_to_mo_cholesky_maxdiff'] = cholesky_error
        result['dirac_route_ao_virtual_projection_maxdiff'] = projection_error
    residual_paths = [manifest_path.parent / f'{name}__000000__A.c8'
                      for name in ('paper_r1', 'paper_r2', 'native_r1', 'native_r2')]
    if all(path.is_file() for path in residual_paths):
        o, v = dimensions['o'], dimensions['v']
        paper_r1, paper_r2, native_r1, native_r2 = [
            np.fromfile(path, dtype=np.complex128) for path in residual_paths]
        paper_r1 = paper_r1.reshape((o, v), order='F')
        paper_r2 = paper_r2.reshape((o, o, v, v), order='F')
        native_r1 = native_r1.reshape((v, o), order='F').T
        native_r2 = native_r2.reshape((v, v, o, o), order='F').transpose(2, 3, 0, 1)
        eo = np.diag(np.fromfile(manifest_path.parent / 'input_foo__000000__A.c8',
                                dtype=np.complex128).reshape((o, o), order='F'))
        ev = np.diag(np.fromfile(manifest_path.parent / 'input_fvv__000000__A.c8',
                                dtype=np.complex128).reshape((v, v), order='F'))
        d1 = ev[None, :] - eo[:, None]
        d2 = (ev[None, None, :, None] + ev[None, None, None, :]
              - eo[:, None, None, None] - eo[None, :, None, None])
        native_r1 += d1 * recorded['tau.outer']['A']
        native_r2 += d2 * recorded['t1.fov']['A']
        r1_error = float(np.max(np.abs(paper_r1 - native_r1)))
        r2_error = float(np.max(np.abs(paper_r2 - native_r2)))
        print(f'Native residual differences: T1 {r1_error:.6e}, T2 {r2_error:.6e}')
        print(f'Paper residual norms: T1 {np.linalg.norm(paper_r1):.6e}, '
              f'T2 {np.linalg.norm(paper_r2):.6e}')
        assert r1_error < 1e-6, f'T1 residual error {r1_error:.3e}'
        assert r2_error < 1e-6, f'T2 residual error {r2_error:.3e}'
        result['dirac_route_t1_residual_maxdiff'] = r1_error
        result['dirac_route_t2_residual_maxdiff'] = r2_error
    required = ('dirac_route_ao_to_mo_cholesky_maxdiff',
                'dirac_route_ao_virtual_projection_maxdiff',
                'dirac_route_t1_residual_maxdiff', 'dirac_route_t2_residual_maxdiff')
    result['dirac_route_passed'] = all(key in result for key in required)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('manifest', type=Path)
    args = parser.parse_args()
    result = verify(args.manifest)
    if result['dirac_route_passed']:
        validation_path = BASE / 'validation.json'
        validation = json.loads(validation_path.read_text())
        validation.update(result)
        validation_path.write_text(json.dumps(validation, indent=2) + '\n')


if __name__ == '__main__':
    main()
