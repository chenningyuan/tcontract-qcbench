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


def load_array(path, shape):
    return np.fromfile(path, dtype=np.complex128).reshape(shape, order='F')


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def energy_operands(connected, disconnected, mo_energy, nocc):
    nvir = mo_energy.size - nocc
    o = nocc
    den = (mo_energy[:o, None, None, None, None, None]
           + mo_energy[None, :o, None, None, None, None]
           + mo_energy[None, None, :o, None, None, None]
           - mo_energy[None, None, None, o:, None, None]
           - mo_energy[None, None, None, None, o:, None]
           - mo_energy[None, None, None, None, None, o:])
    cyc = (connected + connected.transpose(1, 2, 0, 3, 4, 5)
           + connected.transpose(2, 0, 1, 3, 4, 5))

    def roots(x):
        return x + x.transpose(0, 1, 2, 4, 5, 3) - x.transpose(0, 1, 2, 4, 3, 5)

    mask = np.zeros((nvir, nvir, nvir), dtype=bool)
    for a in range(nvir):
        for b in range(nvir):
            for c in range(nvir):
                mask[a, b, c] = a > b > c
    mask = np.broadcast_to(mask, connected.shape)
    w = np.where(mask, roots(cyc) / den, 0)
    v = np.conj(roots(connected + disconnected))
    return w, v


def verify(manifest_path):
    manifest_path = manifest_path.resolve()
    manifest = json.loads(manifest_path.read_text())
    with (BASE / 'cases.csv').open(newline='') as handle:
        cases = {row['case_id']: row for row in csv.DictReader(handle)}
    assert len(cases) == 11
    dimensions = manifest['dimensions']
    all_calls = manifest['calls']
    calls = [call for call in all_calls
             if call.get('route') != 'eom' and call.get('corpus_case') in cases]
    assert manifest['n_contractions'] == len(all_calls)
    assert len(calls) == len(cases), f'Expected 11 triples calls, got {len(calls)}'
    recorded = {}
    binary_error = 0.0
    for call in calls:
        case_id = call['corpus_case']
        row = cases[case_id]
        assert call['equation'] == row['equation'], case_id
        assert call['coefficient'] == row['coefficient'], case_id
        assert call.get('component', 'full') == 'full', case_id
        arrays = {}
        for role in 'ABC':
            metadata = call[role]
            expected_shape = shape_from_csv(row, role, dimensions)
            assert tuple(metadata['shape']) == expected_shape, (
                f'{case_id} {role}: recorded {metadata["shape"]}, expected {expected_shape}')
            assert metadata['dtype'] == 'complex128', (case_id, role)
            path = manifest_path.parent / metadata['file'].strip()
            assert path.is_file(), f'Missing operand file: {path}'
            arrays[role] = load_array(path, expected_shape)
        expected = np.einsum(row['equation'], arrays['A'], arrays['B'])
        error = maxdiff(expected, arrays['C']) if expected.size else 0.0
        binary_error = max(binary_error, error)
        assert error < 1e-10, f'{case_id}: binary error {error:.3e}'
        assert case_id not in recorded, f'Duplicate triples case: {case_id}'
        recorded[case_id] = arrays
    assert set(recorded) == set(cases), f'Missing cases: {sorted(set(cases) - set(recorded))}'
    print(f'Passed: {len(calls)} DIRAC binaries cover all 11 corpus equations')

    o, v, naux = (dimensions[key] for key in ('o', 'v', 'naux'))
    nmo = o + v
    directory = manifest_path.parent

    def input_array(name, shape):
        return load_array(directory / f'{name}__000000__A.c8', shape)

    t1 = input_array('input_triples_t1', (o, v))
    t2 = input_array('input_triples_t2', (o, o, v, v))
    chol = input_array('input_chol_mo', (naux, nmo, nmo))
    foo = input_array('input_foo', (o, o))
    fvv = input_array('input_fvv', (v, v))
    mo_energy = np.r_[np.diag(foo).real, np.diag(fvv).real]
    loo, lov = chol[:, :o, :o], chol[:, :o, o:]
    lvo, lvv = chol[:, o:, :o], chol[:, o:, o:]

    direct_inner = np.einsum('jkae,Pbe->jkabP', t2, lvv)
    direct_outer = np.einsum('jkabP,Pci->ijkabc', direct_inner, lvo)
    exchange_inner = np.einsum('jkae,Pce->jkacP', t2, lvv)
    exchange_outer = np.einsum('jkacP,Pbi->ijkabc', exchange_inner, lvo)
    e_jkma = (np.einsum('Pjm,Pka->jkma', loo, lov)
              - np.einsum('Pja,Pkm->jkma', lov, loo))
    e_bcjk = (np.einsum('Pbj,Pck->bcjk', lvo, lvo)
              - np.einsum('Pbk,Pcj->bcjk', lvo, lvo))
    occupied = np.einsum('imbc,jkma->ijkabc', t2, e_jkma.conj())
    connected = direct_outer - exchange_outer - occupied
    disconnected = np.einsum('ia,bcjk->ijkabc', t1, e_bcjk)

    assembly_error = max(
        maxdiff(direct_inner, recorded['T.connected.cd_direct_inner']['C']),
        maxdiff(exchange_inner, recorded['T.connected.cd_exchange_inner']['C']),
        maxdiff(direct_outer, recorded['T.connected.cd_direct_outer']['C']),
        maxdiff(exchange_outer, recorded['T.connected.cd_exchange_outer']['C']),
        maxdiff(e_jkma, recorded['T.integral.jkma_direct']['C']
                - recorded['T.integral.jkma_exchange']['C']),
        maxdiff(e_bcjk, recorded['T.integral.bcjk_direct']['C']
                - recorded['T.integral.bcjk_exchange']['C']),
        maxdiff(connected, recorded['T.connected.cd_direct_outer']['C']
                - recorded['T.connected.cd_exchange_outer']['C']
                - recorded['T.connected.occupied']['C']),
        maxdiff(disconnected, recorded['T.disconnected.t1_ovov']['C']))
    print(f'Triples whole-route assembly consistency: {assembly_error:.6e}')
    assert assembly_error < 1e-10, f'Triples assembly error {assembly_error:.3e}'

    w, v_conj = energy_operands(connected, disconnected, mo_energy, o)
    energy_call = recorded['T.energy.w_v']
    operand_error = max(maxdiff(w, energy_call['A']), maxdiff(v_conj, energy_call['B']))
    print(f'Triples energy-operand consistency: {operand_error:.6e}')
    assert operand_error < 1e-10, f'Triples energy-operand error {operand_error:.3e}'
    reference_energy = 0.5 * np.einsum('ijkabc,ijkabc->', w, v_conj)
    paper_energy = 0.5 * energy_call['C'].item()
    assembly_energy_error = abs(complex(paper_energy - reference_energy))
    assert assembly_energy_error < 1e-10, (
        f'Triples assembled-energy error {assembly_energy_error:.3e}')

    native_path = directory / 'native_T__000000__A.c8'
    assert native_path.is_file(), f'Missing native DIRAC (T) reference: {native_path}'
    native_energy = np.fromfile(native_path, dtype=np.complex128).item()
    native_error = abs(complex(paper_energy - native_energy))
    print(f'Paper (T) energy: {paper_energy:.15e}')
    print(f'Native DIRAC (T) energy: {native_energy:.15e}')
    print(f'Native DIRAC (T) difference: {native_error:.6e}')
    assert native_error < 1e-8, f'Native DIRAC (T) error {native_error:.3e}'
    return {
        'dirac_route_triples_n_contractions': len(calls),
        'dirac_route_triples_binary_maxdiff': binary_error,
        'dirac_route_triples_assembly_maxdiff': assembly_error,
        'dirac_route_triples_energy_operand_maxdiff': operand_error,
        'dirac_route_triples_route': [float(paper_energy.real), float(paper_energy.imag)],
        'dirac_route_triples_native': [float(native_energy.real), float(native_energy.imag)],
        'dirac_route_triples_native_absdiff': native_error,
        'dirac_route_triples_passed': True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('manifest', type=Path)
    args = parser.parse_args()
    result = verify(args.manifest)
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text())
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')


if __name__ == '__main__':
    main()
