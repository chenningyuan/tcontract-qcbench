#!/usr/bin/env python3
import numpy as np
from pyscf.pbc import gto, scf
from pyscf.pbc.lib.kpts_helper import get_kconserv_ria


def make_reference(nk=(2, 1, 1)):
    cell = gto.Cell()
    cell.atom = 'C 0 0 0; C 0.89175 0.89175 0.89175'
    cell.a = np.eye(3) * 3.567
    cell.basis = 'gth-dzvp'
    cell.pseudo = 'gth-pade'
    cell.verbose = 0
    cell.build()
    kpts = cell.make_kpts(nk, scaled_center=[.125, .2, .075])
    mf = scf.KRHF(cell, kpts).density_fit(auxbasis='weigend')
    mf.conv_tol = 1e-11
    mf.run()
    assert mf.converged
    nao = cell.nao_nr()
    nkpts = len(kpts)
    naux = mf.with_df.get_naoaux()
    factors = np.empty((nkpts, nkpts, naux, nao, nao), dtype=complex)
    for ki in range(nkpts):
        for kj in range(nkpts):
            chunks = [sign * (real + 1j * imag).reshape(-1, nao, nao)
                      for real, imag, sign in mf.with_df.sr_loop(
                          (kpts[ki], kpts[kj]), compact=False)]
            factors[ki, kj] = np.concatenate(chunks)
    return cell, mf, factors, get_kconserv_ria(cell, kpts)[0]


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def spinor_amplitudes(t1, t2):
    no, nv = 2 * t1.shape[0], 2 * t1.shape[1]
    s1 = np.zeros((no, nv), dtype=complex)
    s1[0::2, 0::2] = t1
    s1[1::2, 1::2] = t1
    s2 = np.zeros((no, no, nv, nv), dtype=complex)
    s2[0::2, 0::2, 0::2, 0::2] = t2
    s2[1::2, 1::2, 0::2, 0::2] = t2
    s2[0::2, 0::2, 1::2, 1::2] = t2
    s2[1::2, 1::2, 1::2, 1::2] = t2
    return s1, s2
