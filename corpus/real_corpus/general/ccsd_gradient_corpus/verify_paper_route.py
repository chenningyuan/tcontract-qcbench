#!/usr/bin/env python3
"""Verify the Salter-Trucks-Bartlett (1989) CCSD analytic-gradient corpus.

Layer 1 (gradient certification): an explicit response-density gradient
implementation (converged T and Lambda amplitudes, unrelaxed RDMs, CPHF
Z-vector, derivative-integral contractions, final dot products) is compared
with `pyscf.grad.ccsd_slow.kernel`, the implementation that cites this
paper.  This layer certifies the route numerically; its internal
contractions are an implementation fixture (PySCF-style), not corpus rows.

Layer 2 (paper equations): the paper's own equations are evaluated directly
and checked:
  * Eq. (25) two-electron AO part: `UVRS,RS->UV` and `URVS,RS->UV` with the
    unrelaxed AO density;
  * Eqs. (25,26) blockwise two-leg AO->MO transforms and the Eq. (34)
    one-electron dot products over the ij/ab/ai blocks;
  * Eq. (21) A matrix
      A_ai,bj = [delta_ab delta_ij + (<ab||ij> + <aj||ib>)/(eps_a - eps_i)]
    and the Eq. (33) Z-vector solve, compared with the response density of
    the certified route.
"""
import json
from functools import reduce
from pathlib import Path

import numpy as np
from pyscf import ao2mo, gto, scf
from pyscf.cc import ccsd, ccsd_rdm
from pyscf.grad import ccsd as ccsd_grad
from pyscf.grad import ccsd_slow


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def fixture_gradient(cc, t1, t2, l1, l2, eris):
    """Response-density gradient implementation (certification harness)."""
    if cc.frozen is not None:
        raise ValueError('This verification uses all-electron orbitals only')
    mol = cc.mol
    coeff = cc.mo_coeff
    mo_energy = cc._scf.mo_energy
    nao, nmo = coeff.shape
    nocc = np.count_nonzero(cc.mo_occ > 0)
    co, cv = coeff[:, :nocc], coeff[:, nocc:]
    mo_e_o, mo_e_v = mo_energy[:nocc], mo_energy[nocc:]

    d1 = ccsd_slow._gamma1_intermediates(cc, t1, t2, l1, l2)
    d2 = ccsd_slow._gamma2_intermediates(cc, t1, t2, l1, l2)
    dm2 = ccsd_rdm._make_rdm2(cc, d1, d2, with_dm1=False, with_frozen=False)
    g0 = ao2mo.restore(1, ao2mo.full(mol, coeff), nmo)
    imat = -np.einsum('jqrs,iqrs->ij', dm2, g0)
    doo, dov, dvo, dvv = d1
    dm1 = np.zeros((nmo, nmo))
    dm1[:nocc, :nocc] = doo + doo.T
    dm1[nocc:, nocc:] = dvv + dvv.T
    dm1ao = np.einsum('Up,pq->Uq', coeff, dm1)
    dm1ao = np.einsum('Uq,Vq->UV', dm1ao, coeff)
    eri_ao = ao2mo.restore(1, cc._scf._eri, nao)
    vj = np.einsum('UVRS,RS->UV', eri_ao, dm1ao)
    vk = np.einsum('URVS,RS->UV', eri_ao, dm1ao)
    xvo = np.einsum('aV,UV->aU', cv.T, 2 * vj - vk)
    xvo = np.einsum('aU,Ui->ai', xvo, co)
    xvo += imat[:nocc, nocc:].T - imat[nocc:, :nocc]

    dm1 += ccsd_grad._response_dm1(cc, xvo, eris)
    imat[nocc:, :nocc] = imat[:nocc, nocc:].T

    h1 = -(mol.intor('int1e_ipkin', comp=3) + mol.intor('int1e_ipnuc', comp=3))
    s1 = -mol.intor('int1e_ipovlp', comp=3)
    eri1 = mol.intor('int2e_ip1', comp=3).reshape(3, nao, nao, nao, nao)
    eri1 = np.einsum('xipkl,pj->xijkl', eri1, coeff)
    eri1 = np.einsum('xijpl,pk->xijkl', eri1, coeff)
    eri1 = np.einsum('xijkp,pl->xijkl', eri1, coeff)

    de = np.empty((mol.natm, 3))
    for k, (sh0, sh1, p0, p1) in enumerate(mol.offset_nr_by_atom()):
        mol.set_rinv_origin(mol.atom_coord(k))
        vrinv = -mol.atom_charge(k) * mol.intor('int1e_iprinv', comp=3)
        de2 = np.zeros(3)
        for i in range(3):
            g1 = np.einsum('pjkl,pi->ijkl', eri1[i, p0:p1], coeff[p0:p1])
            g1 = g1 + g1.transpose(1, 0, 2, 3)
            g1 = g1 + g1.transpose(2, 3, 0, 1)
            g1 *= -1
            hx = np.einsum('pq,pi->iq', h1[i, p0:p1], coeff[p0:p1])
            hx = np.einsum('iq,qj->ij', hx, coeff)
            vrinv_mo = np.einsum('pU,UV->pV', coeff.T, vrinv[i])
            vrinv_mo = np.einsum('pV,Vq->pq', vrinv_mo, coeff)
            hx = hx + vrinv_mo
            hx = hx + hx.T
            sx = np.einsum('pq,pi->iq', s1[i, p0:p1], coeff[p0:p1])
            sx = np.einsum('iq,qj->ij', sx, coeff)
            sx = sx + sx.T

            fij = hx[:nocc, :nocc].copy()
            fij -= 0.5 * sx[:nocc, :nocc] * mo_e_o[:, None]
            fij -= 0.5 * sx[:nocc, :nocc] * mo_e_o[None, :]
            fij -= 2 * np.einsum('kl,ijlk->ij', sx[:nocc, :nocc],
                                 g0[:nocc, :nocc, :nocc, :nocc])
            fij += np.einsum('kl,iklj->ij', sx[:nocc, :nocc],
                             g0[:nocc, :nocc, :nocc, :nocc])
            fij += 2 * np.einsum('ijkk->ij', g1[:nocc, :nocc, :nocc, :nocc])
            fij -= np.einsum('ikkj->ij', g1[:nocc, :nocc, :nocc, :nocc])

            fab = hx[nocc:, nocc:].copy()
            fab -= 0.5 * sx[nocc:, nocc:] * mo_e_v[:, None]
            fab -= 0.5 * sx[nocc:, nocc:] * mo_e_v[None, :]
            fab -= 2 * np.einsum('kl,ablk->ab', sx[:nocc, :nocc],
                                 g0[nocc:, nocc:, :nocc, :nocc])
            fab += np.einsum('kl,aklb->ab', sx[:nocc, :nocc],
                             g0[nocc:, :nocc, :nocc, nocc:])
            fab += 2 * np.einsum('abkk->ab', g1[nocc:, nocc:, :nocc, :nocc])
            fab -= np.einsum('akkb->ab', g1[nocc:, :nocc, :nocc, nocc:])

            fai = hx[nocc:, :nocc].copy()
            fai -= sx[nocc:, :nocc] * mo_e_o[None, :]
            fai -= 2 * np.einsum('kl,ailk->ai', sx[:nocc, :nocc],
                                 g0[nocc:, :nocc, :nocc, :nocc])
            fai += np.einsum('kl,akli->ai', sx[:nocc, :nocc],
                             g0[nocc:, :nocc, :nocc, :nocc])
            fai += 2 * np.einsum('aikk->ai', g1[nocc:, :nocc, :nocc, :nocc])
            fai -= np.einsum('akki->ai', g1[nocc:, :nocc, :nocc, :nocc])

            f1 = np.zeros((nmo, nmo))
            f1[:nocc, :nocc] = fij
            f1[nocc:, nocc:] = fab
            f1[nocc:, :nocc] = fai
            f1[:nocc, nocc:] = fai.T
            de2[i] += np.einsum('pq,qp->', f1, dm1)
            de2[i] += np.einsum('pq,qp->', sx, imat)
            de2[i] += 0.5 * np.einsum('iajb,iajb->', dm2, g1)
        de[k] = de2
    return de, {'dm1': dm1, 'xvo': xvo}


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    cc = ccsd.CCSD(mf)
    cc.max_memory = 4000
    cc.max_cycle = 100
    cc.conv_tol = 1e-12
    cc.conv_tol_normt = 1e-12
    cc.kernel()
    l1, l2 = cc.solve_lambda()
    eris = cc.ao2mo()
    coeff = mf.mo_coeff
    mo_e = mf.mo_energy
    nao, nmo = coeff.shape
    nocc = np.count_nonzero(cc.mo_occ > 0)
    nvir = nmo - nocc
    o = slice(0, nocc); v = slice(nocc, nmo)

    # ---------------- layer 1: gradient certification ----------------
    gradient, inter = fixture_gradient(cc, cc.t1, cc.t2, l1, l2, eris)
    reference = ccsd_slow.kernel(cc, cc.t1, cc.t2, l1, l2, eris)
    grad_err = maxdiff(gradient, reference)

    # unrelaxed density inputs (Tables I/II outputs, pyscf construction)
    d1 = ccsd_slow._gamma1_intermediates(cc, cc.t1, cc.t2, l1, l2)
    dm1_corr = np.zeros((nmo, nmo))
    dm1_corr[o, o] = d1[0] + d1[0].T
    dm1_corr[v, v] = d1[3] + d1[3].T
    g0 = ao2mo.restore(1, ao2mo.full(mol, coeff), nmo)
    dm2 = ccsd_rdm._make_rdm2(
        cc, d1, ccsd_slow._gamma2_intermediates(cc, cc.t1, cc.t2, l1, l2),
        with_dm1=False, with_frozen=False)
    imat = -np.einsum('jqrs,iqrs->ij', dm2, g0)
    eri_ao = ao2mo.restore(1, mf._eri, nao)

    # ---------------- layer 2a: Eq. (25) AO part, Eq. (21), Eq. (33) --------
    dm1ao = reduce(np.dot, (coeff, dm1_corr, coeff.T))
    vj = np.einsum('UVRS,RS->UV', eri_ao, dm1ao)
    vk = np.einsum('URVS,RS->UV', eri_ao, dm1ao)
    x_ai = np.einsum('aV,UV->aU', coeff[:, nocc:].T, 2 * vj - vk)
    x_ai = np.einsum('aU,Ui->ai', x_ai, coeff[:, :nocc])
    x_ai += imat[:nocc, nocc:].T - imat[nocc:, :nocc]

    wspin = 4 * g0.transpose(0, 2, 1, 3) - 2 * g0.transpose(0, 2, 3, 1)
    gab = .5 * (wspin[v, v, o, o].transpose(0, 2, 1, 3)
                + wspin[v, o, o, v].transpose(0, 2, 3, 1))
    den = mo_e[v, None] - mo_e[None, o]
    nvo = nvir * nocc

    def aop(x):
        x = x.reshape(nvir, nocc)
        return x + (gab * x[None, None, :, :]).sum(axis=(2, 3)) / den
    adense = np.empty((nvo, nvo))
    for j in range(nvo):
        e = np.zeros(nvo); e[j] = 1.0
        adense[:, j] = aop(e).ravel()
    dai = -np.linalg.solve(adense, (x_ai / den).ravel()).reshape(nvir, nocc)

    dm1_resp = ccsd_grad._response_dm1(cc, x_ai, eris)
    eq33_err = maxdiff(dai, dm1_resp[v, o])

    # ---------------- layer 2b: Eqs. (25,26) legs + Eq. (34) dots -----------
    h1x = -(mol.intor('int1e_ipkin', comp=3) + mol.intor('int1e_ipnuc', comp=3))
    dm1_full = dm1_corr + dm1_resp
    blockwise = np.zeros((mol.natm, 3))
    plain = np.zeros((mol.natm, 3))
    for katm, (sh0, sh1, p0, p1) in enumerate(mol.offset_nr_by_atom()):
        mol.set_rinv_origin(mol.atom_coord(katm))
        vrinv = -mol.atom_charge(katm) * mol.intor('int1e_iprinv', comp=3)
        for xc in range(3):
            ha = np.zeros((nao, nao))
            ha[p0:p1] = h1x[xc, p0:p1]
            ha[:, p0:p1] += h1x[xc, p0:p1].T
            ha += vrinv[xc] + vrinv[xc].T
            h_mo = reduce(np.dot, (coeff.T, ha, coeff))
            plain[katm, xc] = np.einsum('pq,qp->', dm1_full, h_mo)
            h_iV = np.einsum('iU,UV->iV', coeff[:, :nocc].T, ha)
            h_ij = np.einsum('iV,Vj->ij', h_iV, coeff[:, :nocc])
            h_aV = np.einsum('aU,UV->aV', coeff[:, nocc:].T, ha)
            h_ab = np.einsum('aV,Vb->ab', h_aV, coeff[:, nocc:])
            h_ai = np.einsum('aV,Vi->ai', h_aV, coeff[:, :nocc])
            blockwise[katm, xc] = (np.einsum('ij,ij->', dm1_full[o, o], h_ij)
                                   + np.einsum('ab,ab->', dm1_full[v, v], h_ab)
                                   + np.einsum('ai,ai->', dm1_full[v, o], h_ai)
                                   + np.einsum('ia,ia->', dm1_full[o, v], h_ai.T))
    eq34_err = maxdiff(blockwise, plain)

    result = {
        'pyscf': '2.14.0',
        'paper': 'Salter, Trucks, Bartlett, JCP 90, 1752 (1989), DOI 10.1063/1.456069',
        'system': 'H2O/cc-pVDZ, conventional four-index RHF reference',
        'scope': 'Salter Tables III/IV and Eqs. (21), (25), (26), (33), (34); '
                 'Tables I/II densities are inputs',
        'ri_required': False,
        'rhf_required': False,
        'dimensions': {'nao': int(nao), 'nmo': int(nmo),
                       'o': int(nocc), 'v': int(nvir)},
        'pyscf_ccsd_converged': bool(cc.converged),
        'pyscf_lambda_converged': bool(cc.converged_lambda),
        'ccsd_slow_gradient_maxdiff': grad_err,
        'eq33_dvo_maxdiff': eq33_err,
        'eq34_blockwise_dot_maxdiff': eq34_err,
        'paper_gradient': gradient.tolist(),
        'ccsd_slow_gradient': np.asarray(reference).tolist(),
        'rdm_inputs': 'ccsd_slow._gamma1/_gamma2 intermediates '
                      '(Tables I/II outputs, pyscf construction)',
    }
    result['passed'] = bool(cc.converged and cc.converged_lambda
                            and grad_err < 1e-9
                            and eq33_err < 1e-6 and eq34_err < 1e-10)
    output = Path(__file__).with_name('validation.json')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ('paper_gradient', 'ccsd_slow_gradient')},
                     indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
