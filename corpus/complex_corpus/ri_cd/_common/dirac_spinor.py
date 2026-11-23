#!/usr/bin/env python3
from pathlib import Path

import numpy as np
from pyscf import gto, scf
from pyscf.cc import eom_gccsd, gccsd

BASE = Path(__file__).resolve().parent


class FullERIS(gccsd._PhysicistsERIs):
    def get_ovvv(self, *slices):
        return self.ovvv[slices] if slices else self.ovvv


def eris_from_full(full, mo_energy, nocc):
    o = nocc
    eris = FullERIS()
    eris.full = full
    eris.fock = np.diag(mo_energy).astype(complex)
    eris.mo_energy = np.asarray(mo_energy)
    eris.mo_coeff = np.eye(full.shape[0])
    eris.oooo = full[:o, :o, :o, :o]
    eris.ooov = full[:o, :o, :o, o:]
    eris.oovv = full[:o, :o, o:, o:]
    eris.ovvv = full[:o, o:, o:, o:]
    eris.vvvv = full[o:, o:, o:, o:]
    eris.ovov = full[:o, o:, :o, o:]
    eris.ovoo = full[:o, o:, :o, :o]
    return eris


def load_dirac(nmo=14, nocc=10, path=None):
    path = BASE / 'dirac_reference' / 'FCIDUMP' if path is None else Path(path)
    with path.open() as handle:
        total_nmo = int(handle.readline().split('NORB=')[1].split(',')[0])
    all_data = np.loadtxt(path, skiprows=6)
    all_values = all_data[:, 0] + 1j * all_data[:, 1]
    orbital_energies = all_values[-total_nmo - 1:-1].real.copy()
    data = all_data[:-total_nmo - 1]
    ecore = all_values[-1]
    values = data[:, 0] + 1j * data[:, 1]
    indices = data[:, 2:].astype(int) - 1
    eri = np.zeros((total_nmo, total_nmo, total_nmo, total_nmo), dtype=complex)
    hcore = np.zeros((total_nmo, total_nmo), dtype=complex)
    conflicts = 0
    for value, (p, q, r, s) in zip(values, indices):
        if min(p, q, r, s) >= 0:
            for inds, val in (((p, q, r, s), value), ((r, s, p, q), value),
                              ((q, p, s, r), value.conj()),
                              ((s, r, q, p), value.conj())):
                old = eri[inds]
                if old != 0 and abs(old - val) > 1e-9:
                    conflicts += 1
                eri[inds] = val
        elif p >= 0 and q >= 0:
            hcore[p, q] = value
            hcore[q, p] = value.conj()
        else:
            ecore = value
    half = total_nmo // 2
    occ_per_block = nocc // 2
    occupied = list(range(occ_per_block)) + list(range(half, half + occ_per_block))
    virtual = [index for pair in range(occ_per_block, half)
               for index in (pair, pair + half)]
    selected = occupied + virtual[:nmo - nocc]
    eri = eri[np.ix_(selected, selected, selected, selected)]
    hcore = hcore[np.ix_(selected, selected)]
    mo_energy = orbital_energies[selected]
    full = eri.transpose(0, 2, 1, 3) - eri.transpose(0, 2, 3, 1)
    fock = hcore.copy()
    fock += np.einsum('pqii->pq', eri[:, :, :nocc, :nocc])
    fock -= np.einsum('piiq->pq', eri[:, :nocc, :nocc, :])
    electronic = .5 * (np.trace(hcore[:nocc, :nocc])
                       + np.trace(fock[:nocc, :nocc]))
    return {'eri': eri, 'full': full, 'hcore': hcore, 'fock': fock,
            'mo_energy': mo_energy, 'ecore': ecore, 'electronic': electronic,
            'conflicts': conflicts, 'nocc': nocc, 'nmo': nmo,
            'source_indices_1based': [x + 1 for x in selected]}


def make_cc(reference):
    nmo, nocc = reference['nmo'], reference['nocc']
    mol = gto.M(atom='H 0 0 0; H 0 0 1', basis='sto-3g', verbose=0)
    mf = scf.GHF(mol)
    mf.mo_coeff = np.eye(nmo)
    mf.mo_occ = np.r_[np.ones(nocc), np.zeros(nmo - nocc)]
    mf.mo_energy = reference['mo_energy']
    mf.get_hcore = lambda *args, **kwargs: np.zeros((nmo, nmo))
    mf.get_veff = lambda *args, **kwargs: np.zeros((nmo, nmo))
    cc = gccsd.GCCSD(mf)
    eris = eris_from_full(reference['full'], reference['mo_energy'], nocc)
    cc.max_cycle = 100
    cc.conv_tol = 1e-11
    cc.conv_tol_normt = 1e-9
    cc.kernel(eris=eris)
    return cc, eris


def make_eom(cc, eris, nroots=5):
    eom = eom_gccsd.EOMEE(cc)
    imds = eom.make_imds(eris=eris)
    size = eom.vector_size()
    matrix = np.empty((size, size), dtype=complex)
    for column in range(size):
        vector = np.zeros(size)
        vector[column] = 1
        matrix[:, column] = eom.matvec(vector, imds=imds)
    roots = np.linalg.eigvals(matrix)
    roots = roots[np.argsort(roots.real)]
    eom.e = roots[:nroots]
    eom.converged = np.ones(nroots, dtype=bool)
    eom.diagonalization = 'dense matrix from EOM sigma calls'
    return eom
