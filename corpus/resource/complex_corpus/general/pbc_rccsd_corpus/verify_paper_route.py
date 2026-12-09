#!/usr/bin/env python3
import csv
import io
import json
import sys
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pyscf
from pyscf.pbc.cc import kccsd_rhf, paper_kccsd_rhf

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import maxdiff


class DummyRCC:
    def __init__(self, nkpts, nocc, nvir, mo_energy, kconserv):
        self.nkpts = nkpts
        self.nocc = nocc
        self.nmo = nocc + nvir
        self.khelper = SimpleNamespace(kconserv=kconserv)
        self.level_shift = 0.0
        self.max_memory = 4000
        self.direct = False
        self.stdout = io.StringIO()
        self.verbose = 0
        self.frozen = None
        self.mo_energy = np.tile(mo_energy, (nkpts, 1))
        self.mo_occ = np.tile(np.r_[np.full(nocc, 2), np.zeros(nvir)], (nkpts, 1))

    def get_nmo(self, per_kpoint=False):
        if per_kpoint:
            return np.full(self.nkpts, self.nmo)
        return self.nmo

    def get_nocc(self, per_kpoint=False):
        if per_kpoint:
            return np.full(self.nkpts, self.nocc)
        return self.nocc


def momentum_table(nkpts):
    table = np.empty((nkpts, nkpts, nkpts), dtype=int)
    for kp in range(nkpts):
        for kq in range(nkpts):
            for kr in range(nkpts):
                table[kp, kq, kr] = (kp + kr - kq) % nkpts
    return table


def make_fixture(nkpts=2, nocc=2, nvir=3):
    rng = np.random.default_rng(20261106)
    table = momentum_table(nkpts)
    nmo = nocc + nvir
    full = (rng.standard_normal((nkpts * nmo,) * 4)
            + 1j * rng.standard_normal((nkpts * nmo,) * 4)) * .015 / nkpts
    for kp in range(nkpts):
        for kq in range(nkpts):
            for kr in range(nkpts):
                for ks in range(nkpts):
                    if ks != table[kp, kq, kr]:
                        full[kp * nmo:(kp + 1) * nmo,
                             kq * nmo:(kq + 1) * nmo,
                             kr * nmo:(kr + 1) * nmo,
                             ks * nmo:(ks + 1) * nmo] = 0
    mo_energy = np.linspace(-1.1, .8, nmo)
    fock = np.zeros((nkpts * nmo, nkpts * nmo), dtype=complex)
    for k in range(nkpts):
        block = rng.standard_normal((nmo, nmo)) + 1j * rng.standard_normal((nmo, nmo))
        block = .002 * (block + block.conj().T)
        block[np.diag_indices(nmo)] = mo_energy
        fock[k * nmo:(k + 1) * nmo, k * nmo:(k + 1) * nmo] = block
    t1 = (rng.standard_normal((nkpts * nocc, nkpts * nvir))
          + 1j * rng.standard_normal((nkpts * nocc, nkpts * nvir))) * .01
    for ki in range(nkpts):
        for ka in range(nkpts):
            if ki != ka:
                t1[ki * nocc:(ki + 1) * nocc,
                   ka * nvir:(ka + 1) * nvir] = 0
    t2 = (rng.standard_normal((nkpts * nocc, nkpts * nocc, nkpts * nvir, nkpts * nvir))
          + 1j * rng.standard_normal((nkpts * nocc, nkpts * nocc, nkpts * nvir, nkpts * nvir))) * .01 / nkpts
    for ki in range(nkpts):
        for kj in range(nkpts):
            for ka in range(nkpts):
                for kb in range(nkpts):
                    if kb != table[ki, ka, kj]:
                        t2[ki * nocc:(ki + 1) * nocc,
                           kj * nocc:(kj + 1) * nocc,
                           ka * nvir:(ka + 1) * nvir,
                           kb * nvir:(kb + 1) * nvir] = 0
    return full, fock, t1, t2, mo_energy, table


def native_inputs(full, fock, t1, t2, mo_energy, table):
    nkpts = table.shape[0]
    nocc_total, nvir_total = t1.shape
    nocc = nocc_total // nkpts
    nvir = nvir_total // nkpts
    nmo = nocc + nvir

    def occ(k):
        return slice(k * nocc, (k + 1) * nocc)

    def full_occ(k):
        return slice(k * nmo, k * nmo + nocc)

    def vir(k):
        return slice(k * nmo + nocc, (k + 1) * nmo)

    def amp_vir(k):
        return slice(k * nvir, (k + 1) * nvir)

    eris = SimpleNamespace()
    eris.fock = np.array([fock[k * nmo:(k + 1) * nmo, k * nmo:(k + 1) * nmo]
                          for k in range(nkpts)])
    eris.mo_energy = np.tile(mo_energy, (nkpts, 1))
    eris.oooo = np.zeros((nkpts, nkpts, nkpts, nocc, nocc, nocc, nocc), dtype=complex)
    eris.ooov = np.zeros((nkpts, nkpts, nkpts, nocc, nocc, nocc, nvir), dtype=complex)
    eris.oovv = np.zeros((nkpts, nkpts, nkpts, nocc, nocc, nvir, nvir), dtype=complex)
    eris.ovov = np.zeros((nkpts, nkpts, nkpts, nocc, nvir, nocc, nvir), dtype=complex)
    eris.vovv = np.zeros((nkpts, nkpts, nkpts, nvir, nocc, nvir, nvir), dtype=complex)
    eris.voov = np.zeros((nkpts, nkpts, nkpts, nvir, nocc, nocc, nvir), dtype=complex)
    eris.vvvv = np.zeros((nkpts, nkpts, nkpts, nvir, nvir, nvir, nvir), dtype=complex)
    for kk in range(nkpts):
        for kl in range(nkpts):
            for ki in range(nkpts):
                kj = table[kk, ki, kl]
                eris.oooo[kk, kl, ki] = full[full_occ(kk), full_occ(kl), full_occ(ki), full_occ(kj)]
                eris.ooov[kk, kl, ki] = full[full_occ(kk), full_occ(kl), full_occ(ki), vir(kj)]
            for kc in range(nkpts):
                kd = table[kk, kc, kl]
                eris.oovv[kk, kl, kc] = full[full_occ(kk), full_occ(kl), vir(kc), vir(kd)]
        for ka in range(nkpts):
            for ki in range(nkpts):
                kc = table[ka, ki, kk]
                eris.ovov[kk, ka, ki] = full[full_occ(kk), vir(ka), full_occ(ki), vir(kc)]
                eris.voov[ka, kk, ki] = full[vir(ka), full_occ(kk), full_occ(ki), vir(kc)]
            for kc in range(nkpts):
                kd = table[ka, kc, kk]
                eris.vovv[ka, kk, kc] = full[vir(ka), full_occ(kk), vir(kc), vir(kd)]
        for kb in range(nkpts):
            for kc in range(nkpts):
                kd = table[kk, kc, kb]
                eris.vvvv[kk, kb, kc] = full[vir(kk), vir(kb), vir(kc), vir(kd)]
    nt1 = np.zeros((nkpts, nocc, nvir), dtype=complex)
    nt2 = np.zeros((nkpts, nkpts, nkpts, nocc, nocc, nvir, nvir), dtype=complex)
    for ki in range(nkpts):
        nt1[ki] = t1[occ(ki), amp_vir(ki)]
        for kj in range(nkpts):
            for ka in range(nkpts):
                kb = table[ki, ka, kj]
                nt2[ki, kj, ka] = t2[occ(ki), occ(kj), amp_vir(ka), amp_vir(kb)]
    cc = DummyRCC(nkpts, nocc, nvir, mo_energy, table)
    return cc, eris, nt1, nt2


def case_table():
    with (BASE / 'cases.csv').open(newline='') as fh:
        rows = list(csv.DictReader(fh))
    cases = {row['case_id']: row for row in rows}
    if len(cases) != len(rows):
        raise RuntimeError('cases.csv contains duplicate case IDs')
    return cases


def expected_call_counts(nkpts):
    k = nkpts
    return {
        'tau.t1_outer': 4,
        'fki.tau': k,
        'fac.tau': k,
        'fkc.t1': 1,
        'lki.fock_t1': k,
        'lki.w': 1,
        'lac.fock_t1': k,
        'lac.vovv': 1,
        'woooo.t1': 2 * k,
        'woooo.tau': k,
        'wvvvv.t1': 2 * k,
        'wvoov.t1_virtual': k,
        'wvoov.t1_occupied': k,
        'wvoov.tau': k,
        'wvoov.exchange': k,
        'wvovo.t1_virtual': k,
        'wvovo.t1_occupied': k,
        'wvovo.tau': k,
        't2.vvvv': k,
        't2.virtual_dress': k,
        't2.occupied_dress': k,
        't2.lvv': k,
        't2.loo': k,
        't2.virtual': k,
        't2.occupied': k,
        't2.wvoov_exchange': k,
        't2.wvovo_exchange': k,
        't2.oooo': k,
        't2.wvoov_wvovo': k,
        'energy.w': 1,
        'energy.t1_fov': 1,
        't1.outer_sv': 1,
        't1.outer_so': 1,
        't1.fock_t1t1': k,
        't1.fvv': k,
        't1.foo': k,
        't1.fov_theta': 1,
        't1.w': 1,
        't1.svovv': k,
        't1.sooov': k,
    }


def validate_recording(outdir, rec, cases, nkpts, expected_dtype):
    errors = []

    def check(condition, message):
        if not condition:
            errors.append(message)

    manifest_path = outdir / 'manifest.json'
    if not manifest_path.is_file():
        return {
            'recorded_cases': [],
            'recorded_n_contractions': 0,
            'recorded_n_calls_per_case': {},
            'recorded_binary_maxdiff': 0.0,
            'software_route_passed': False,
            'software_route_errors': ['Fresh recording did not produce manifest.json'],
        }
    manifest = json.loads(manifest_path.read_text())
    calls = manifest['calls']
    counts = Counter(call.get('case') for call in calls)
    recorded_counts = dict(counts)
    expected_counts = expected_call_counts(nkpts)
    dimensions = {'o': 2, 'v': 3, 'nk': nkpts}
    expected_dtype = np.dtype(expected_dtype)
    recorded_error = 0.0

    check(manifest.get('route') == paper_kccsd_rhf.ROUTE, 'Recording route mismatch')
    check(manifest.get('truncated') is False, 'Recording was truncated')
    check(not rec.truncated, 'Recorder was truncated')
    check(manifest.get('n_contractions') == rec.n_calls == len(calls),
          'Not every route call was saved in the fresh manifest')
    check(recorded_counts == manifest.get('n_calls_per_case'),
          'Manifest per-case call counts do not match the saved calls')
    check(recorded_counts == expected_counts,
          f'Per-case call counts differ from the Nk=2 contract: {recorded_counts}')
    check(set(cases) == set(paper_kccsd_rhf.CASES),
          'cases.csv and the software route define different case sets')
    check(set(counts) == set(cases), 'Recorded cases do not cover cases.csv exactly')

    for position, call in enumerate(calls, 1):
        case_id = call.get('case')
        label = f'call {position} ({case_id})'
        check(call.get('n_call') == position, f'{label}: non-sequential call number')
        row = cases.get(case_id)
        if row is None:
            check(False, f'{label}: case is absent from cases.csv')
            continue
        check(call.get('corpus') == paper_kccsd_rhf.CORPUS, f'{label}: corpus mismatch')
        check(call.get('corpus_case') == case_id, f'{label}: corpus_case mismatch')
        aliases = [x for x in row.get('also_equations', '').split('|') if '->' in x]
        check(call.get('equation') in {row['equation'], *aliases},
              f'{label}: equation is not declared in cases.csv')
        check(call.get('coefficient') == row['coefficient'],
              f'{label}: coefficient differs from cases.csv')

        arrays = {}
        for role in ('A', 'B', 'C'):
            metadata = call.get(role, {})
            shape = row[f'{role}_shape']
            expected_shape = (() if shape == 'scalar' else
                              tuple(dimensions[name] for name in shape.split(',') if name))
            check(metadata.get('indices', '') == row[f'{role}_indices'],
                  f'{label}: {role} indices differ from cases.csv')
            check(tuple(metadata.get('shape', [])) == expected_shape,
                  f'{label}: {role} metadata shape mismatch')
            try:
                array = np.load(outdir / metadata['file'], allow_pickle=False)
            except (KeyError, OSError, ValueError) as exc:
                check(False, f'{label}: cannot reload {role}: {exc}')
                continue
            arrays[role] = array
            check(array.shape == expected_shape, f'{label}: {role} array shape mismatch')
            check(array.dtype == expected_dtype, f'{label}: {role} dtype mismatch')
            check(metadata.get('dtype') == str(array.dtype),
                  f'{label}: {role} metadata dtype mismatch')
        if len(arrays) != 3:
            continue
        check(call.get('dtype') == str(arrays['C'].dtype), f'{label}: output dtype mismatch')
        try:
            evaluated = np.einsum(call['equation'], arrays['A'], arrays['B'])
        except (KeyError, TypeError, ValueError) as exc:
            check(False, f'{label}: cannot replay equation: {exc}')
            continue
        error = maxdiff(evaluated, arrays['C'])
        recorded_error = max(recorded_error, error)
        check(error < 1e-8, f'{label}: recorded numerical mismatch {error}')

    return {
        'recorded_cases': sorted(counts),
        'recorded_n_contractions': len(calls),
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'software_route_passed': not errors and recorded_error < 1e-8,
        'software_route_errors': errors,
    }


def check_fixture(nkpts, record=False, cases=None):
    full, fock, t1, t2, mo_energy, table = make_fixture(nkpts)
    cc, eris, nt1, nt2 = native_inputs(full, fock, t1, t2, mo_energy, table)
    cc.ccsd_route = 'pyscf'
    cc.binary_backend = None
    cc._binary_recorder = None
    cc._paper_route_info = {}
    ref1, ref2 = kccsd_rhf.update_amps(cc, nt1.copy(), nt2.copy(), eris)
    reference_energy = kccsd_rhf.energy(cc, nt1, nt2, eris)
    if record:
        if cases is None:
            raise ValueError('Recording validation requires cases.csv')
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            if (outdir / 'manifest.json').exists():
                raise RuntimeError('Recording directory is not fresh')
            with paper_kccsd_rhf.BinaryRecorder(cc, tmp, kptij='all',
                                                print_calls=False) as rec:
                new1, new2 = paper_kccsd_rhf.update_amps(cc, nt1, nt2, eris)
                energy = paper_kccsd_rhf.energy_complex(cc, nt1, nt2, eris)
            recording = validate_recording(outdir, rec, cases, nkpts, nt1.dtype)
    else:
        new1, new2 = paper_kccsd_rhf.update_amps(cc, nt1, nt2, eris)
        energy = paper_kccsd_rhf.energy_complex(cc, nt1, nt2, eris)
    result = {
        't1_update_maxdiff': maxdiff(new1, ref1),
        't2_update_maxdiff': maxdiff(new2, ref2),
        'ccsd_energy_real_absdiff': abs(energy.real - reference_energy.real),
        'ccsd_energy_absdiff': abs(complex(energy - reference_energy)),
        'dimensions': {'o': cc.nocc, 'v': cc.nmo - cc.nocc,
                       'naux': 0, 'nk': nkpts},
    }
    if record:
        result.update(recording)
    return result


def main():
    cases = case_table()
    unit = check_fixture(1)
    periodic = check_fixture(2, record=True, cases=cases)
    periodic3 = check_fixture(3)
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_kccsd_rhf.ROUTE,
        'case_count': len(cases),
        'system': 'synthetic closed-shell momentum-conserving full-integral tensors',
        'tensor_normalization': 'Hirata K scalings: ERIs and T2 ~ K^-1, T1 and Fock ~ K^0',
        'unit_weight_t1_update_maxdiff': unit['t1_update_maxdiff'],
        'unit_weight_t2_update_maxdiff': unit['t2_update_maxdiff'],
        'unit_weight_ccsd_energy_real_absdiff': unit['ccsd_energy_real_absdiff'],
        'kpoint_t1_update_maxdiff': periodic['t1_update_maxdiff'],
        'kpoint_t2_update_maxdiff': periodic['t2_update_maxdiff'],
        'kpoint_ccsd_energy_real_absdiff': periodic['ccsd_energy_real_absdiff'],
        'kpoint3_t1_update_maxdiff': periodic3['t1_update_maxdiff'],
        'kpoint3_t2_update_maxdiff': periodic3['t2_update_maxdiff'],
        'kpoint3_ccsd_energy_real_absdiff': periodic3['ccsd_energy_real_absdiff'],
        'ccsd_energy_absdiff': periodic['ccsd_energy_absdiff'],
        'dimensions': periodic['dimensions'],
        'recorded_cases': periodic['recorded_cases'],
        'recorded_n_contractions': periodic['recorded_n_contractions'],
        'recorded_n_calls_per_case': periodic['recorded_n_calls_per_case'],
        'recorded_binary_maxdiff': periodic['recorded_binary_maxdiff'],
        'software_route_errors': periodic['software_route_errors'],
        'reference_passed': False,
        'software_route_passed': periodic['software_route_passed'],
        'integral_route': 'direct full-integral evaluation without an RI/DF approximation',
        'scope': 'spin-restricted non-RI periodic CCSD residual and correlation energy',
        'literature_source': 'HPTB2004 Eqs. (23), (32), and (35)-(45)',
        'passed': False,
    }
    reference_error_keys = (
        'unit_weight_t1_update_maxdiff', 'unit_weight_t2_update_maxdiff',
        'unit_weight_ccsd_energy_real_absdiff', 'kpoint_t1_update_maxdiff',
        'kpoint_t2_update_maxdiff', 'kpoint_ccsd_energy_real_absdiff',
        'kpoint3_t1_update_maxdiff', 'kpoint3_t2_update_maxdiff',
        'kpoint3_ccsd_energy_real_absdiff',
    )
    result['reference_passed'] = bool(all(result[key] < 1e-8
                                          for key in reference_error_keys))
    result['passed'] = result['reference_passed'] and result['software_route_passed']
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
