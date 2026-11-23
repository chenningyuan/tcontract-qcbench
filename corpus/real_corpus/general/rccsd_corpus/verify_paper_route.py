#!/usr/bin/env python3
"""Verify the Scuseria-Janssen-Schaefer (1988) closed-shell CCSD route.

The transcription follows the paper literally:

  * Table I: t1 residual and the h intermediates.
  * Table II: t2 residual and the a, b, g, j, k intermediates.
  * Eqs. (23)-(26): energy, tau, T, permutation operator.
  * Eqs. (27)-(33): the optimized b*tau = S + A decomposition.

Two implementations are checked:

  ``sjs_literal``   - the literal Table I/II contractions (full tensors).
  ``sjs_optimized`` - the same route with b*tau evaluated by the S/A
                      decomposition of Eqs. (27)-(33), only on the root set
                      u>v, beta>gamma, a>b, and reconstructed by the
                      symmetries of Eqs. (31) and (33).

``sjs_root`` additionally assembles the whole t2 residual only on the
compound root u*beta > v*gamma, as described in the paper's computational
section, and reconstructs the rest by the pair symmetry of the residual.

The PySCF reference is ``pyscf.cc.rintermediates`` (Hirata et al. route);
PySCF only certifies the transcription, it does not select the contractions.
"""
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent
TMP = BASE / '.tmp'
TMP.mkdir(exist_ok=True)
os.environ['PYSCF_TMPDIR'] = str(TMP)
os.environ['TMPDIR'] = str(TMP)

import numpy as np
from pyscf import ao2mo, gto, lib, scf
from pyscf.cc import rccsd, rintermediates as imd
lib.param.TMPDIR = str(TMP)


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def roots(n):
    """Root pairs u>v, as used by Eqs. (30)-(33)."""
    return [(i, j) for i in range(n) for j in range(i)]


# ---------------------------------------------------------------------------
# Literal SJS transcription
# ---------------------------------------------------------------------------

def sjs_intermediates(t1, t2, g, fock):
    """Table I/II intermediates in the paper's v^rs_pq = (pr|qs) convention."""
    nocc, nvir = t1.shape
    o = slice(0, nocc)
    v = slice(nocc, nocc + nvir)
    f_oo, f_ov, f_vo, f_vv = fock[o, o], fock[o, v], fock[v, o], fock[v, v]
    g_oooo, g_oovv = g[o, o, o, o], g[o, o, v, v]
    g_ovoo, g_ovov, g_ovvo = g[o, v, o, o], g[o, v, o, v], g[o, v, v, o]
    g_voov = g[v, o, o, v]
    g_vvoo, g_vvov, g_vvvo = g[v, v, o, o], g[v, v, o, v], g[v, v, v, o]
    g_vvvv = g[v, v, v, v]

    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau = t2 + outer
    big_t = 0.5 * t2 + outer

    # Table I: h_u^i, h_a^beta, h_a^i
    h_oo = f_oo + 2.0 * np.einsum('abij,ujab->ui', g_vvoo, tau)
    h_oo -= np.einsum('abij,ujab->ui', g_vvoo.transpose(1, 0, 2, 3), tau)

    h_vv = f_vv - 2.0 * np.einsum('abij,ijxb->ax', g_vvoo, tau)
    h_vv += np.einsum('abij,ijxb->ax', g_vvoo.transpose(0, 1, 3, 2), tau)

    h_vo = f_vo + 2.0 * np.einsum('abij,jb->ai', g_vvoo, t1)
    h_vo -= np.einsum('abij,jb->ai', g_vvoo.transpose(1, 0, 2, 3), t1)

    # Table II: a_uv^ij
    a = g_oooo.copy()
    a += np.einsum('uaij,va->uvij', g_ovoo, t1)
    a += np.einsum('avij,ua->uvij', g[v, o, o, o], t1)
    a += np.einsum('abij,uvab->uvij', g_vvoo, tau)

    # Table II: b_ab^beta gamma
    b = g_vvvv.copy()
    b -= np.einsum('abxi,iy->abxy', g_vvvo, t1)
    b -= np.einsum('abiy,ix->abxy', g_vvov, t1)

    # Table II: g_u^i
    g_oo = h_oo + np.einsum('ai,ua->ui', f_vo, t1)
    g_oo += 2.0 * np.einsum('uaij,ja->ui', g_ovoo, t1)
    g_oo -= np.einsum('uaji,ja->ui', g_ovoo, t1)

    # Table II: g_a^beta
    g_vv = h_vv - np.einsum('ai,ix->ax', f_vo, t1)
    g_vv += 2.0 * np.einsum('abxi,ib->ax', g_vvvo, t1)
    g_vv -= np.einsum('baxi,ib->ax', g_vvvo, t1)

    # Table II: j_ua^beta i
    j = g_ovvo.copy()
    j -= np.einsum('uaji,jx->uaxi', g_ovoo, t1)
    j += np.einsum('baxi,ub->uaxi', g_vvvo, t1)
    j -= np.einsum('abij,ujbx->uaxi', g_vvoo, big_t)
    j += np.einsum('abij,ujxb->uaxi', g_vvoo, t2)
    j -= 0.5 * np.einsum('abij,ujxb->uaxi', g_vvoo.transpose(1, 0, 2, 3), t2)

    # Table II: k_ua^i beta
    k = g_ovov.copy()
    k -= np.einsum('uaij,jx->uaix', g_ovoo, t1)
    k += np.einsum('baix,ub->uaix', g_vvov, t1)
    k -= np.einsum('baij,ujbx->uaix', g_vvoo, big_t)

    return dict(h_oo=h_oo, h_vv=h_vv, h_vo=h_vo, a=a, b=b,
                g_oo=g_oo, g_vv=g_vv, j=j, k=k, outer=outer, tau=tau,
                big_t=big_t)


def sjs_literal(t1, t2, g, fock):
    """Literal Table I/II residual and Eq. (23) energy."""
    nocc, nvir = t1.shape
    o = slice(0, nocc)
    v = slice(nocc, nocc + nvir)
    s = sjs_intermediates(t1, t2, g, fock)
    h_oo, h_vv, h_vo = s['h_oo'], s['h_vv'], s['h_vo']
    a, b, tau = s['a'], s['b'], s['tau']
    g_oo, g_vv = s['g_oo'], s['g_vv']
    j, k = s['j'], s['k']
    outer = s['outer']
    fov = fock[o, v]

    # Table I, t1 equation
    r1 = fov.copy()
    fov_t1 = np.einsum('ia,ua->iu', fov, t1)
    r1 -= 2.0 * np.einsum('iu,ib->ub', fov_t1, t1)
    r1 += np.einsum('ax,ua->ux', h_vv, t1)
    r1 -= np.einsum('ui,ix->ux', h_oo, t1)
    u2_1 = 2.0 * t2 - t2.transpose(1, 0, 2, 3) + outer
    r1 += np.einsum('ai,iuax->ux', h_vo, u2_1)
    r1 += 2.0 * np.einsum('auix,ia->ux', g[v, o, o, v], t1)
    r1 -= np.einsum('uaix,ia->ux', g[o, v, o, v], t1)
    r1 += 2.0 * np.einsum('abix,iuab->ux', g[v, v, o, v], tau)
    r1 -= np.einsum('baix,iuab->ux', g[v, v, o, v], tau)
    r1 -= 2.0 * np.einsum('auij,ijax->ux', g[v, o, o, o], tau)
    r1 += np.einsum('uaij,ijax->ux', g[o, v, o, o], tau)

    # Table II, t2 equation
    r2 = g[o, o, v, v].copy()
    r2 += np.einsum('uvij,ijxy->uvxy', a, tau)
    r2 += np.einsum('abxy,uvab->uvxy', b, tau)

    x = np.einsum('ax,uvay->uvxy', g_vv, t2)
    x -= np.einsum('ui,ivxy->uvxy', g_oo, t2)
    x += np.einsum('uaxy,va->uvxy', g[o, v, v, v], t1)
    vovv_t1 = np.einsum('uaiy,ix->uaxy', g[o, v, o, v], t1)
    x -= np.einsum('uaxy,va->uvxy', vovv_t1, t1)
    x -= np.einsum('uvxi,iy->uvxy', g[o, o, v, o], t1)
    ovvo_t1 = np.einsum('uaxi,va->uvxi', g[o, v, v, o], t1)
    x -= np.einsum('uvxi,iy->uvxy', ovvo_t1, t1)
    x += 0.5 * np.einsum('uaxi,ivay->uvxy',
                         2.0 * j - k.transpose(0, 1, 3, 2),
                         2.0 * t2 - t2.transpose(0, 1, 3, 2))
    x -= 0.5 * np.einsum('uaix,ivya->uvxy', k, t2)
    x -= np.einsum('uaiy,ivxa->uvxy', k, t2)
    r2 += x + x.transpose(1, 0, 3, 2)

    energy = 2.0 * np.einsum('ia,ia->', fov, t1)
    energy += np.einsum('abij,ijab->',
                        2.0 * g[v, v, o, o] - g[v, v, o, o].transpose(1, 0, 2, 3), tau)
    return r1, r2, energy


# ---------------------------------------------------------------------------
# Optimized b*tau: Eqs. (27)-(33)
# ---------------------------------------------------------------------------

def s_plus_minus(b, tau):
    """Eqs. (27)-(28)."""
    b_plus = 0.5 * (b + b.transpose(1, 0, 2, 3))
    b_minus = 0.5 * (b - b.transpose(1, 0, 2, 3))
    tau_plus = 0.5 * (tau + tau.transpose(1, 0, 2, 3))
    tau_minus = 0.5 * (tau - tau.transpose(1, 0, 2, 3))
    return b_plus, b_minus, tau_plus, tau_minus


def b_tau_direct(b, tau):
    return np.einsum('abxy,uvab->uvxy', b, tau)


def b_tau_sa_blocks(b, tau, nocc, nvir):
    """Return the full S and A tensors of Eqs. (30) and (32)."""
    b_plus, b_minus, tau_plus, tau_minus = s_plus_minus(b, tau)
    S = np.zeros((nocc, nocc, nvir, nvir))
    A = np.zeros((nocc, nocc, nvir, nvir))

    def root_value(u, v, x, y):
        s = 0.0
        a_ = 0.0
        for aa in range(nvir):
            s += b_plus[aa, aa, x, y] * tau_plus[u, v, aa, aa]
            for bb in range(aa):
                s += 2.0 * b_plus[aa, bb, x, y] * tau_plus[u, v, aa, bb]
                a_ += 2.0 * b_minus[aa, bb, x, y] * tau_minus[u, v, aa, bb]
        return s, a_

    # Eq. (30) and Eq. (32): only u>v, beta>gamma, a>b.
    for u, v in roots(nocc):
        for x, y in roots(nvir):
            S[u, v, x, y], A[u, v, x, y] = root_value(u, v, x, y)

    # Eq. (31): S symmetric under either pair swap; Eq. (33): A skew.
    for u, v in roots(nocc):
        for x, y in roots(nvir):
            s = S[u, v, x, y]
            S[v, u, x, y] = s
            S[u, v, y, x] = s
            S[v, u, y, x] = s
            a_ = A[u, v, x, y]
            A[v, u, x, y] = -a_
            A[u, v, y, x] = -a_
            A[v, u, y, x] = a_

    # Diagonal external pairs are O(n^5) edge cases, outside the leading-order
    # root step.  They are evaluated directly with the same formulas.
    for u in range(nocc):
        for v in range(nocc):
            for x in range(nvir):
                for y in range(nvir):
                    if u == v or x == y:
                        S[u, v, x, y], A[u, v, x, y] = root_value(u, v, x, y)
    return S, A


def b_tau_sa(b, tau, nocc, nvir):
    """Eq. (29): b*tau = S + A."""
    S, A = b_tau_sa_blocks(b, tau, nocc, nvir)
    return S + A


def pack_sym(n):
    """Packed pairs i>=j, with the index that Eq. (30) uses."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1)]
    return pairs, {pair: k for k, pair in enumerate(pairs)}


def pack_root(n):
    """Packed pairs i>j (roots)."""
    pairs = [(i, j) for i in range(n) for j in range(i)]
    return pairs, {pair: k for k, pair in enumerate(pairs)}


def packed_sa_blocks(b, tau, nocc, nvir):
    """Build the packed S/A matrices and their root-block references.

    S: bS[P,Q] = sqrt(w_P) b+[a,b,x,y],
       tauS[R,P] = sqrt(w_P) tau+[u,v,a,b],
       S[R,Q] = sum_P tauS[R,P] bS[P,Q],
    with w_P = 2 for a>b and 1 for a=b.

    A: bA[P,Q] = sqrt(2) b-[a,b,x,y],
       tauA[R,P] = sqrt(2) tau-[u,v,a,b],
       A[R,Q] = sum_P tauA[R,P] bA[P,Q].
    """
    b_plus, b_minus, tau_plus, tau_minus = s_plus_minus(b, tau)
    sym_v, _ = pack_sym(nvir)
    root_v, _ = pack_root(nvir)
    root_o, _ = pack_root(nocc)
    nsv, nrv, nro = len(sym_v), len(root_v), len(root_o)

    bS = np.zeros((nsv, nrv))
    tauS = np.zeros((nro, nsv))
    for p, (a, bb) in enumerate(sym_v):
        w = 2.0 if a > bb else 1.0
        sw = np.sqrt(w)
        for q, (x, y) in enumerate(root_v):
            bS[p, q] = sw * b_plus[a, bb, x, y]
        for r, (u, v) in enumerate(root_o):
            tauS[r, p] = sw * tau_plus[u, v, a, bb]

    bA = np.zeros((nrv, nrv))
    tauA = np.zeros((nro, nrv))
    for p, (a, bb) in enumerate(root_v):
        for q, (x, y) in enumerate(root_v):
            bA[p, q] = np.sqrt(2.0) * b_minus[a, bb, x, y]
        for r, (u, v) in enumerate(root_o):
            tauA[r, p] = np.sqrt(2.0) * tau_minus[u, v, a, bb]

    S_pack = tauS @ bS
    A_pack = tauA @ bA
    return dict(S_pack=S_pack, A_pack=A_pack, bS=bS, tauS=tauS,
                bA=bA, tauA=tauA, sym_v=sym_v, root_v=root_v,
                root_o=root_o)


def grouped_jk_formation(t2, g, outer):
    """The parenthesized o^3 v^3 part of (2j - k).

    V = 2 v_ab^ij - v_ba^ij and T = 1/2 t2 - t1t1 are summed first, then one
    contraction gives the combined (2j-k) intermediate.
    """
    nocc, nvir = t2.shape[0], t2.shape[2]
    o = slice(0, nocc)
    v = slice(nocc, nocc + nvir)
    v_sum = 2.0 * g[v, v, o, o] - g[v, v, o, o].transpose(1, 0, 2, 3)
    # 2j-k uses T_uj^{b beta} but t_uj^{beta b}; the summed intermediate is
    # M_uj^{beta b} = t2^{beta b} - 1/2 t2^{b beta} - t1_u^b t1_j^beta.
    t_sum = t2 - 0.5 * t2.transpose(0, 1, 3, 2)
    t_sum -= outer.transpose(0, 1, 3, 2)
    return np.einsum('abij,ujxb->uaxi', v_sum, t_sum)


def sjs_optimized(t1, t2, g, fock):
    """SJS route with the optimized S/A b*tau contraction."""
    nocc, nvir = t1.shape
    o = slice(0, nocc)
    v = slice(nocc, nocc + nvir)
    s = sjs_intermediates(t1, t2, g, fock)
    tau, a, b = s['tau'], s['a'], s['b']
    g_oo, g_vv, j, k = s['g_oo'], s['g_vv'], s['j'], s['k']

    btau = b_tau_sa(b, tau, nocc, nvir)
    nonP = g[o, o, v, v] + np.einsum('uvij,ijxy->uvxy', a, tau) + btau

    x = np.einsum('ax,uvay->uvxy', g_vv, t2)
    x -= np.einsum('ui,ivxy->uvxy', g_oo, t2)
    x += np.einsum('uaxy,va->uvxy', g[o, v, v, v], t1)
    vovv_t1 = np.einsum('uaiy,ix->uaxy', g[o, v, o, v], t1)
    x -= np.einsum('uaxy,va->uvxy', vovv_t1, t1)
    x -= np.einsum('uvxi,iy->uvxy', g[o, o, v, o], t1)
    ovvo_t1 = np.einsum('uaxi,va->uvxi', g[o, v, v, o], t1)
    x -= np.einsum('uvxi,iy->uvxy', ovvo_t1, t1)
    x += 0.5 * np.einsum('uaxi,ivay->uvxy',
                         2.0 * j - k.transpose(0, 1, 3, 2),
                         2.0 * t2 - t2.transpose(0, 1, 3, 2))
    x -= 0.5 * np.einsum('uaix,ivya->uvxy', k, t2)
    x -= np.einsum('uaiy,ivxa->uvxy', k, t2)
    r2 = nonP + x + x.transpose(1, 0, 3, 2)

    r1, _, energy = sjs_literal(t1, t2, g, fock)
    return r1, r2, energy


def sjs_root(t1, t2, g, fock):
    """Assemble R2 only on the compound root u*beta > v*gamma, then expand."""
    nocc, nvir = t1.shape
    o = slice(0, nocc)
    v = slice(nocc, nocc + nvir)
    s = sjs_intermediates(t1, t2, g, fock)
    tau, a, b = s['tau'], s['a'], s['b']
    g_oo, g_vv, j, k = s['g_oo'], s['g_vv'], s['j'], s['k']

    btau = b_tau_sa(b, tau, nocc, nvir)
    nonP = g[o, o, v, v] + np.einsum('uvij,ijxy->uvxy', a, tau) + btau

    x = np.einsum('ax,uvay->uvxy', g_vv, t2)
    x -= np.einsum('ui,ivxy->uvxy', g_oo, t2)
    x += np.einsum('uaxy,va->uvxy', g[o, v, v, v], t1)
    vovv_t1 = np.einsum('uaiy,ix->uaxy', g[o, v, o, v], t1)
    x -= np.einsum('uaxy,va->uvxy', vovv_t1, t1)
    x -= np.einsum('uvxi,iy->uvxy', g[o, o, v, o], t1)
    ovvo_t1 = np.einsum('uaxi,va->uvxi', g[o, v, v, o], t1)
    x -= np.einsum('uvxi,iy->uvxy', ovvo_t1, t1)
    x += 0.5 * np.einsum('uaxi,ivay->uvxy',
                         2.0 * j - k.transpose(0, 1, 3, 2),
                         2.0 * t2 - t2.transpose(0, 1, 3, 2))
    x -= 0.5 * np.einsum('uaix,ivya->uvxy', k, t2)
    x -= np.einsum('uaiy,ivxa->uvxy', k, t2)
    P = x + x.transpose(1, 0, 3, 2)

    r2 = np.zeros_like(nonP)
    seen = np.zeros((nocc, nocc, nvir, nvir), dtype=bool)
    for u in range(nocc):
        for vv in range(nocc):
            for xx in range(nvir):
                for yy in range(nvir):
                    if seen[u, vv, xx, yy]:
                        continue
                    root = (u > vv) or (u == vv and xx > yy)
                    if root:
                        val = nonP[u, vv, xx, yy] + P[u, vv, xx, yy]
                        r2[u, vv, xx, yy] = val
                        r2[vv, u, yy, xx] = val
                    else:
                        val = nonP[vv, u, yy, xx] + P[vv, u, yy, xx]
                        r2[vv, u, yy, xx] = val
                        r2[u, vv, xx, yy] = val
                    seen[u, vv, xx, yy] = True
                    seen[vv, u, yy, xx] = True

    r1, _, energy = sjs_literal(t1, t2, g, fock)
    return r1, r2, energy


# ---------------------------------------------------------------------------
# PySCF reference
# ---------------------------------------------------------------------------

def reference_update(t1, t2, eris):
    nocc, nvir = t1.shape
    fov = eris.fock[:nocc, nocc:]
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau = t2 + outer
    foo = imd.cc_Foo(t1, t2, eris)
    fvv = imd.cc_Fvv(t1, t2, eris)
    fov_dressed = imd.cc_Fov(t1, t2, eris)

    r1 = -2 * np.einsum('kc,ka,ic->ia', fov, t1, t1)
    r1 += np.einsum('ac,ic->ia', fvv, t1)
    r1 -= np.einsum('ki,ka->ia', foo, t1)
    u = 2 * t2 - t2.transpose(1, 0, 2, 3) + outer
    r1 += np.einsum('kc,kica->ia', fov_dressed, u)
    r1 += fov.conj()
    r1 += 2 * np.einsum('kcai,kc->ia', eris.ovvo, t1)
    r1 -= np.einsum('kiac,kc->ia', eris.oovv, t1)
    ovvv = np.asarray(eris.get_ovvv())
    r1 += 2 * np.einsum('kdac,ikcd->ia', ovvv, t2)
    r1 -= np.einsum('kcad,ikcd->ia', ovvv, t2)
    r1 += 2 * np.einsum('kdac,kd,ic->ia', ovvv, t1, t1)
    r1 -= np.einsum('kcad,kd,ic->ia', ovvv, t1, t1)
    ovoo = np.asarray(eris.ovoo, order='C')
    r1 -= 2 * np.einsum('lcki,klac->ia', ovoo, t2)
    r1 += np.einsum('kcli,klac->ia', ovoo, t2)
    r1 -= 2 * np.einsum('lcki,lc,ka->ia', ovoo, t1, t1)
    r1 += np.einsum('kcli,lc,ka->ia', ovoo, t1, t1)

    loo = imd.Loo(t1, t2, eris)
    lvv = imd.Lvv(t1, t2, eris)
    w_oooo = imd.cc_Woooo(t1, t2, eris)
    w_voov = imd.cc_Wvoov(t1, t2, eris)
    w_vovo = imd.cc_Wvovo(t1, t2, eris)
    w_vvvv = imd.cc_Wvvvv(t1, t2, eris)

    r2 = np.asarray(eris.ovov).conj().transpose(0, 2, 1, 3).copy()
    r2 += np.einsum('klij,klab->ijab', w_oooo, tau)
    r2 += np.einsum('abcd,ijcd->ijab', w_vvvv, tau)
    tmp = np.einsum('ac,ijcb->ijab', lvv, t2)
    r2 += tmp + tmp.transpose(1, 0, 3, 2)
    tmp = np.einsum('ki,kjab->ijab', loo, t2)
    r2 -= tmp + tmp.transpose(1, 0, 3, 2)
    tmp = (2 * np.einsum('akic,kjcb->ijab', w_voov, t2)
           - np.einsum('akci,kjcb->ijab', w_vovo, t2))
    r2 += tmp + tmp.transpose(1, 0, 3, 2)
    tmp = np.einsum('akic,kjbc->ijab', w_voov, t2)
    r2 -= tmp + tmp.transpose(1, 0, 3, 2)
    tmp = np.einsum('bkci,kjac->ijab', w_vovo, t2)
    r2 -= tmp + tmp.transpose(1, 0, 3, 2)

    tmp2 = np.einsum('kibc,ka->abic', eris.oovv, -t1)
    tmp2 += ovvv.conj().transpose(1, 3, 0, 2)
    tmp = np.einsum('abic,jc->ijab', tmp2, t1)
    r2 += tmp + tmp.transpose(1, 0, 3, 2)
    tmp2 = np.einsum('kcai,jc->akij', eris.ovvo, t1)
    tmp2 += ovoo.transpose(1, 3, 0, 2).conj()
    tmp = np.einsum('akij,kb->ijab', tmp2, t1)
    r2 -= tmp + tmp.transpose(1, 0, 3, 2)
    return r1, r2


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    cc = rccsd.RCCSD(mf)
    cc.max_memory = 2000
    cc.conv_tol = 1e-11
    cc.run()
    eris = cc.ao2mo()
    chem = ao2mo.restore(1, ao2mo.full(mol, cc.mo_coeff), cc.nmo)
    g = chem.transpose(0, 2, 1, 3)
    fock = np.asarray(eris.fock)

    rng = np.random.default_rng(20261107)
    t1 = 0.02 * rng.standard_normal(cc.t1.shape)
    t2 = 0.02 * rng.standard_normal(cc.t2.shape)
    t2 = 0.5 * (t2 + t2.transpose(1, 0, 3, 2))

    r1_ref, r2_ref = reference_update(t1, t2, eris)
    ref_energy = cc.energy(t1, t2, eris)

    r1_lit, r2_lit, e_lit = sjs_literal(t1, t2, g, fock)
    r1_opt, r2_opt, e_opt = sjs_optimized(t1, t2, g, fock)
    r1_root, r2_root, e_root = sjs_root(t1, t2, g, fock)

    s = sjs_intermediates(t1, t2, g, fock)
    btau_err = maxdiff(b_tau_sa(s['b'], s['tau'], cc.nocc, cc.nmo - cc.nocc),
                       b_tau_direct(s['b'], s['tau']))

    # Grouped (2j-k) formation: one contraction of the summed V and T.
    jk_grouped = grouped_jk_formation(t2, g, s['outer'])
    o, v = slice(0, cc.nocc), slice(cc.nocc, cc.nmo)
    g_vvoo = g[v, v, o, o]
    j_o3 = -np.einsum('abij,ujbx->uaxi', g_vvoo, s['big_t'])
    j_o3 += np.einsum('abij,ujxb->uaxi', g_vvoo, t2)
    j_o3 -= 0.5 * np.einsum('abij,ujxb->uaxi',
                            g_vvoo.transpose(1, 0, 2, 3), t2)
    k_o3 = -np.einsum('baij,ujbx->uaix', g_vvoo, s['big_t'])
    literal_jk = 2.0 * j_o3 - k_o3.transpose(0, 1, 3, 2)
    grouped_jk_err = maxdiff(jk_grouped, literal_jk)

    # The second k product is the x<->y transpose of the first.
    ring_k1 = -0.5 * np.einsum('uaix,ivya->uvxy', s['k'], t2)
    ring_k2 = -np.einsum('uaiy,ivxa->uvxy', s['k'], t2)
    ring_k_transpose_err = maxdiff(ring_k2,
                                   2.0 * ring_k1.transpose(0, 1, 3, 2))

    # Packed pair-index check: the binary GEMMs on triangular indices must
    # reproduce the root blocks of the full S/A tensors.
    S_full, A_full = b_tau_sa_blocks(s['b'], s['tau'], cc.nocc, cc.nmo - cc.nocc)
    pk = packed_sa_blocks(s['b'], s['tau'], cc.nocc, cc.nmo - cc.nocc)
    root_o, root_v = pk['root_o'], pk['root_v']
    S_root = np.array([[S_full[u, v, x, y] for (x, y) in root_v]
                       for (u, v) in root_o])
    A_root = np.array([[A_full[u, v, x, y] for (x, y) in root_v]
                       for (u, v) in root_o])
    btau_direct = b_tau_direct(s['b'], s['tau'])
    btau_root = np.array([[btau_direct[u, v, x, y] for (x, y) in root_v]
                          for (u, v) in root_o])
    packed_S_err = maxdiff(pk['S_pack'], S_root)
    packed_A_err = maxdiff(pk['A_pack'], A_root)
    packed_btau_err = maxdiff(pk['S_pack'] + pk['A_pack'], btau_root)

    conv1, conv2, conv_energy = sjs_optimized(cc.t1, cc.t2, g, fock)

    result = {
        'pyscf': '2.14.0',
        'paper': 'Scuseria, Janssen, and Schaefer, JCP 89, 7382 (1988)',
        'doi': '10.1063/1.455269',
        'system': 'H2O/cc-pVDZ with conventional four-index MO ERIs',
        'dimensions': {'o': int(cc.nocc), 'v': int(cc.nmo - cc.nocc)},
        'literal_vs_pyscf_t1': maxdiff(r1_lit, r1_ref),
        'literal_vs_pyscf_t2': maxdiff(r2_lit, r2_ref),
        'literal_vs_pyscf_energy': abs(complex(e_lit - ref_energy)),
        'optimized_vs_literal_t1': maxdiff(r1_opt, r1_lit),
        'optimized_vs_literal_t2': maxdiff(r2_opt, r2_lit),
        'optimized_vs_literal_energy': abs(complex(e_opt - e_lit)),
        'root_vs_literal_t2': maxdiff(r2_root, r2_lit),
        'b_tau_sa_vs_direct': btau_err,
        'grouped_jk_vs_literal': grouped_jk_err,
        'ring_k_transpose': ring_k_transpose_err,
        'packed_S_vs_full_root': packed_S_err,
        'packed_A_vs_full_root': packed_A_err,
        'packed_btau_vs_direct_root': packed_btau_err,
        'converged_energy_absdiff': abs(complex(conv_energy - cc.e_corr)),
        'converged_residual_t1_maxdiff': maxdiff(conv1, 0),
        'converged_residual_t2_maxdiff': maxdiff(conv2, 0),
        'ri_required': False,
        'scope': ('SJS 1988 Table I (t1 + h), Table II (t2 + a,b,g,j,k), '
                  'Eqs. (23)-(26), packed S/A b*tau of Eqs. (27)-(33), '
                  'and the root-determined assembly'),
    }
    keys = ('literal_vs_pyscf_t1', 'literal_vs_pyscf_t2',
            'literal_vs_pyscf_energy', 'optimized_vs_literal_t1',
            'optimized_vs_literal_t2', 'optimized_vs_literal_energy',
            'root_vs_literal_t2', 'b_tau_sa_vs_direct',
            'grouped_jk_vs_literal', 'ring_k_transpose',
            'packed_S_vs_full_root', 'packed_A_vs_full_root',
            'packed_btau_vs_direct_root', 'converged_energy_absdiff')
    result['passed'] = all(result[key] < 1e-9 for key in keys)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
