#!/usr/bin/env python3
import io
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from pyscf.pbc.cc import kccsd_rhf

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
sys.path.insert(0, str(BASE))
from periodic_reference import maxdiff
from rccsd_paper import direct_t2_residual, direct_t1_native, ground_energy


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


def collect_updates(values1, values2, mo_energy, table):
    nkpts = values1.shape[0]
    nocc, nvir = values1.shape[1:]
    nmo = nocc + nvir
    out1 = np.zeros((nkpts * nocc, nkpts * nvir), dtype=complex)
    out2 = np.zeros((nkpts * nocc, nkpts * nocc, nkpts * nvir, nkpts * nvir), dtype=complex)
    d1 = mo_energy[:nocc, None] - mo_energy[None, nocc:]
    for ki in range(nkpts):
        out1[ki * nocc:(ki + 1) * nocc, ki * nvir:(ki + 1) * nvir] = values1[ki] * d1
        for kj in range(nkpts):
            for ka in range(nkpts):
                kb = table[ki, ka, kj]
                d2 = (mo_energy[:nocc, None, None, None]
                      + mo_energy[None, :nocc, None, None]
                      - mo_energy[None, None, nocc:, None]
                      - mo_energy[None, None, None, nocc:])
                out2[ki * nocc:(ki + 1) * nocc,
                     kj * nocc:(kj + 1) * nocc,
                     ka * nvir:(ka + 1) * nvir,
                     kb * nvir:(kb + 1) * nvir] = values2[ki, kj, ka] * d2
    return out1, out2


def check_fixture(nkpts):
    full, fock, t1, t2, mo_energy, table = make_fixture(nkpts)
    cc, eris, nt1, nt2 = native_inputs(full, fock, t1, t2, mo_energy, table)
    new1, new2 = kccsd_rhf.update_amps(cc, nt1.copy(), nt2.copy(), eris)
    _, ref2 = collect_updates(new1, new2, mo_energy, table)
    nocc = cc.nocc
    nvir = cc.nmo - nocc
    nmo = cc.nmo
    order = np.array([k * nmo + p for k in range(nkpts) for p in range(nocc)]
                     + [k * nmo + nocc + p for k in range(nkpts) for p in range(nvir)])
    direct_full = full[np.ix_(order, order, order, order)]
    direct_fock = fock[np.ix_(order, order)]
    r1 = direct_t1_native(nt1, nt2, eris, table, mo_energy)
    ref1 = new1 * (mo_energy[:nocc, None] - mo_energy[None, nocc:])
    r2 = direct_t2_residual(t1, t2, direct_full, direct_fock, table)
    energy = ground_energy(t1, t2, direct_full, direct_fock, nkpts)
    reference_energy = kccsd_rhf.energy(cc, nt1, nt2, eris)
    return {
        't1_update_maxdiff': maxdiff(r1, ref1),
        't2_update_maxdiff': maxdiff(r2, ref2),
        'ccsd_energy_real_absdiff': abs(energy.real - reference_energy.real),
        'ccsd_energy_absdiff': abs(complex(energy - reference_energy)),
        'dimensions': {'o': t1.shape[0], 'v': t1.shape[1],
                       'naux': 0, 'nk': nkpts},
    }


def main():
    unit = check_fixture(1)
    periodic = check_fixture(2)
    result = {
        'pyscf': '2.14.0',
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
        'integral_route': 'direct full-integral evaluation without an RI/DF approximation',
        'scope': 'spin-restricted non-RI periodic CCSD residual and correlation energy',
        'literature_source': 'HPTB2004 Eqs. (23), (32), and (35)-(45)',
        'passed': False,
    }
    result['passed'] = all(result[key] < 1e-8 for key in
                           ('unit_weight_t1_update_maxdiff', 'unit_weight_t2_update_maxdiff',
                            'unit_weight_ccsd_energy_real_absdiff',
                            'kpoint_t1_update_maxdiff', 'kpoint_t2_update_maxdiff',
                            'kpoint_ccsd_energy_real_absdiff'))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
