#!/usr/bin/env python3
import io
import json
import os
import sys
import tempfile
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


def recorded_binary_error(outdir, calls):
    error = 0.0
    for call in calls:
        arrays = [np.load(os.path.join(outdir, call[role]['file']))
                  for role in ('A', 'B', 'C')]
        evaluated = np.einsum(call['equation'], arrays[0], arrays[1])
        error = max(error, maxdiff(evaluated, arrays[2]))
    return error


def check_fixture(nkpts, record=False):
    full, fock, t1, t2, mo_energy, table = make_fixture(nkpts)
    cc, eris, nt1, nt2 = native_inputs(full, fock, t1, t2, mo_energy, table)
    cc.ccsd_route = 'pyscf'
    cc.binary_backend = None
    cc._binary_recorder = None
    cc._paper_route_info = {}
    ref1, ref2 = kccsd_rhf.update_amps(cc, nt1.copy(), nt2.copy(), eris)
    reference_energy = kccsd_rhf.energy(cc, nt1, nt2, eris)
    if record:
        with tempfile.TemporaryDirectory() as tmp:
            with paper_kccsd_rhf.BinaryRecorder(cc, tmp, print_calls=False) as rec:
                new1, new2 = paper_kccsd_rhf.update_amps(cc, nt1, nt2, eris)
                energy = paper_kccsd_rhf.energy_complex(cc, nt1, nt2, eris)
            recorded_error = recorded_binary_error(tmp, rec.calls)
            recorded_cases = sorted(call['case'] for call in rec.calls)
            recorded_counts = dict(rec.n_calls_per_case)
    else:
        new1, new2 = paper_kccsd_rhf.update_amps(cc, nt1, nt2, eris)
        energy = paper_kccsd_rhf.energy_complex(cc, nt1, nt2, eris)
    result = {
        't1_update_maxdiff': maxdiff(new1, ref1),
        't2_update_maxdiff': maxdiff(new2, ref2),
        'ccsd_energy_real_absdiff': abs(energy.real - reference_energy.real),
        'ccsd_energy_absdiff': abs(complex(energy - reference_energy)),
        'dimensions': {'o': nkpts * cc.nocc, 'v': nkpts * (cc.nmo - cc.nocc),
                       'naux': 0, 'nk': nkpts},
    }
    if record:
        result.update(recorded_cases=recorded_cases,
                      recorded_n_contractions=rec.n_calls,
                      recorded_n_calls_per_case=recorded_counts,
                      recorded_binary_maxdiff=recorded_error)
    return result


def main():
    unit = check_fixture(1)
    periodic = check_fixture(2, record=True)
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_kccsd_rhf.ROUTE,
        'case_count': len(paper_kccsd_rhf.CASES),
        'system': 'synthetic closed-shell momentum-conserving full-integral tensors',
        'tensor_normalization': 'Hirata K scalings: ERIs and T2 ~ K^-1, T1 and Fock ~ K^0',
        'unit_weight_t1_update_maxdiff': unit['t1_update_maxdiff'],
        'unit_weight_t2_update_maxdiff': unit['t2_update_maxdiff'],
        'unit_weight_ccsd_energy_real_absdiff': unit['ccsd_energy_real_absdiff'],
        'kpoint_t1_update_maxdiff': periodic['t1_update_maxdiff'],
        'kpoint_t2_update_maxdiff': periodic['t2_update_maxdiff'],
        'kpoint_ccsd_energy_real_absdiff': periodic['ccsd_energy_real_absdiff'],
        'ccsd_energy_absdiff': periodic['ccsd_energy_absdiff'],
        'dimensions': periodic['dimensions'],
        'recorded_cases': periodic['recorded_cases'],
        'recorded_n_contractions': periodic['recorded_n_contractions'],
        'recorded_n_calls_per_case': periodic['recorded_n_calls_per_case'],
        'recorded_binary_maxdiff': periodic['recorded_binary_maxdiff'],
        'integral_route': 'direct full-integral evaluation without an RI/DF approximation',
        'scope': 'spin-restricted non-RI periodic CCSD residual and correlation energy',
        'literature_source': 'HPTB2004 Eqs. (23), (32), and (35)-(45)',
        'passed': False,
    }
    error_keys = ('unit_weight_t1_update_maxdiff', 'unit_weight_t2_update_maxdiff',
                  'unit_weight_ccsd_energy_real_absdiff', 'kpoint_t1_update_maxdiff',
                  'kpoint_t2_update_maxdiff', 'kpoint_ccsd_energy_real_absdiff',
                  'recorded_binary_maxdiff')
    result['passed'] = bool(all(result[key] < 1e-8 for key in error_keys)
                            and result['recorded_cases'] == sorted(paper_kccsd_rhf.CASES))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
