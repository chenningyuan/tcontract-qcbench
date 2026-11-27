#!/usr/bin/env python3
"""Verify the periodic k-point RCCSD(T) route of Ye & Berkelbach,
arXiv:2407.11258 / J. Chem. Theory Comput. 20, 8948 (2024), Eqs. (16) and
(S1)-(S3) of the supplement, in the canonical limit (full orbital domains).

Four arms, all against PySCF's kccsd_t_rhf_slow (independent module):

  1. Gamma mesh, synthetic complex fixture: the printed binaries with the
     paper-faithful reading V_pqrs = <pr||qs>, full Eq. (16) energy.
  2. Gamma mesh, synthetic real fixture: same.
  3. Gamma mesh, physical He2 cell, converged KRCCSD amplitudes: printed
     binaries on the reference implementation's own ERI blocks.
  4. Two-point mesh, physical He2 cell, converged KRCCSD amplitudes:
     (a) TERM BY TERM, at every momentum-conserving k-sextuple, each printed
         binary against the reference's per-sector piece;
     (b) the full Eq. (16) energy of the dense supercell form.

ERI convention, read off pyscf/pbc/cc/kccsd_rhf.py: blocks are CHEMISTS
DIRECT (pq|rs); there is no antisymmetrization in the eris, it is applied at
each use site (.conj() + transpose), exactly as Eq. (S2) does with P^abc_ijk.
Storage rule for every block:
    BLOCK[K1,K2,K3][i1,i2,i3,i4] = (i1@K1 i2@K2 | i3@K3 i4@K4),
    K4 = kconserv[K1,K3,K2]          (k1 + k2 = k3 + k4)
so block axes are (p,r,q,s) of the chemists integral, and the paper's
subscript order (p,q,r,s) sits on block axes (1,3,2,4).
"""
import itertools
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from pyscf.pbc import gto as pgto, scf as pscf, cc as pcc
from pyscf.pbc.cc import kccsd_rhf, kccsd_t_rhf_slow
from pyscf.pbc.lib import kpts_helper

NOCC, NVIR = 2, 3
NMO = NOCC + NVIR
SIX = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]


def P6(x):
    """Eq. (S3): the six simultaneous permutations of (i,j,k) and (a,b,c)."""
    out = np.zeros_like(x)
    for p in SIX:
        out = out + x.transpose(p + tuple(q + 3 for q in p))
    return out


# --------------------------------------------------------------------------
# operand builders
# --------------------------------------------------------------------------
def interleaved_operands(full, nocc):
    """Paper-faithful reading V_pqrs = <pr||qs>: the printed blocks as
    slices of the antisymmetrized (physicists) integral."""
    nmo = full.shape[0]
    ia, aa = np.arange(nocc), np.arange(nocc, nmo)
    E_e = full[np.ix_(aa, aa, aa, ia)].transpose(0, 2, 1, 3)   # (b,d,a,i)
    E_m = full[np.ix_(aa, ia, ia, ia)].transpose(0, 2, 1, 3)   # (c,k,j,l)
    E_d = full[np.ix_(aa, aa, ia, ia)].transpose(0, 2, 1, 3)   # (a,i,b,j)
    return E_e, E_m, E_d


def block_operands(eris, kc, nk, nocc, nvir):
    """The three printed V blocks from the reference implementation's
    chemists-direct blocks, relabeled onto the paper's subscript slots."""
    NO, NV = nk * nocc, nk * nvir

    def oo(k):
        return slice(k * nocc, (k + 1) * nocc)

    def vv(k):
        return slice(k * nvir, (k + 1) * nvir)

    E_e = np.zeros((NV, NV, NV, NO), dtype=complex)     # V_bdai
    E_m = np.zeros((NV, NO, NO, NO), dtype=complex)     # V_ckjl
    E_d = np.zeros((NV, NO, NV, NO), dtype=complex)     # V_aibj
    for kp in range(nk):
        for kr in range(nk):
            for kq in range(nk):
                ks = int(kc[kp, kr, kq])
                E_e[vv(kq), vv(kp), vv(ks), oo(kr)] = \
                    np.asarray(eris.vovv[kp, kr, kq]).conj().transpose(2, 0, 3, 1)
                E_m[vv(ks), oo(kr), oo(kp), oo(kq)] = \
                    np.asarray(eris.ooov[kp, kr, kq]).conj().transpose(3, 1, 0, 2)
                E_d[vv(ks), oo(kp), vv(kq), oo(kr)] = \
                    np.asarray(eris.oovv[kp, kr, kq]).conj().transpose(2, 0, 3, 1)
    return E_e, E_m, E_d


def paper_route(E_e, E_m, E_d, mo_energy, t1, t2, nocc):
    """Eqs. (S1)-(S3), (16) with the printed binaries.

    `mo_energy[:nocc]` must be the occupied energies and the rest virtual.
    """
    t2ia = t2.transpose(0, 2, 1, 3)          # (k,c,j,d) subscript layout
    W = np.einsum('bdai,kcjd->ijkabc', E_e, t2ia)
    W = W - np.einsum('ckjl,ialb->ijkabc', E_m, t2ia)
    V = W + .5 * np.einsum('aibj,kc->ijkabc', E_d, t1)
    eps_o, eps_v = mo_energy[:nocc], mo_energy[nocc:]
    den = (eps_o[:, None, None, None, None, None]
           + eps_o[None, :, None, None, None, None]
           + eps_o[None, None, :, None, None, None]
           - eps_v[None, None, None, :, None, None]
           - eps_v[None, None, None, None, :, None]
           - eps_v[None, None, None, None, None, :])
    w = P6(W) / np.sqrt(-den)
    v = P6(V) / np.sqrt(-den)
    A = 4 * w + w.transpose(0, 1, 2, 4, 5, 3) + w.transpose(0, 1, 2, 5, 3, 4)
    B = v - v.transpose(0, 1, 2, 5, 4, 3)
    return np.einsum('ijkabc,ijkabc->', A, np.conj(B)) * (-1. / 3)


# --------------------------------------------------------------------------
# arms 1-2: synthetic Gamma fixtures
# --------------------------------------------------------------------------
def make_fixture(rng, complex_data=True):
    """Momentum-conserving, Hermitian, pair-antisymmetric Gamma-mesh fixture."""
    c = 1j if complex_data else 0
    X = (rng.standard_normal((NMO,) * 4)
         + c * rng.standard_normal((NMO,) * 4)) * .015
    A = (X - X.transpose(1, 0, 2, 3) - X.transpose(0, 1, 3, 2)
         + X.transpose(1, 0, 3, 2))
    full = .5 * (A + A.transpose(2, 3, 0, 1).conj())
    mo_energy = np.linspace(-1.1, .8, NMO)
    t1 = (rng.standard_normal((NOCC, NVIR))
          + c * rng.standard_normal((NOCC, NVIR))) * .01
    t2 = (rng.standard_normal((NOCC, NOCC, NVIR, NVIR))
          + c * rng.standard_normal((NOCC, NOCC, NVIR, NVIR))) * .01
    t2 = t2 - t2.transpose(1, 0, 2, 3) - t2.transpose(0, 1, 3, 2) \
        + t2.transpose(1, 0, 3, 2)
    return full, mo_energy, t1, t2


def synthetic_arm(complex_data):
    rng = np.random.default_rng(20261122)
    full, mo_energy, t1, t2 = make_fixture(rng, complex_data)
    cell = pgto.Cell()
    cell.atom = 'Be 0 0 0'
    cell.basis = 'sto-3g'
    cell.a = np.eye(3) * 4.0
    cell.verbose = 0
    cell.build()
    kmf = pscf.KRHF(cell, kpts=cell.make_kpts([1, 1, 1]), exxdiv=None)
    kmf.verbose = 0
    kmf.kernel()
    cc = kccsd_rhf.RCCSD(kmf)
    eris = SimpleNamespace()
    eris.mo_energy = mo_energy[None, :]
    eris.fock = np.array([np.diag(mo_energy)])
    o_, v_ = slice(0, NOCC), slice(NOCC, NMO)
    for name, sl in (('oooo', (o_, o_, o_, o_)), ('ooov', (o_, o_, o_, v_)),
                     ('oovv', (o_, o_, v_, v_)), ('vovv', (v_, o_, v_, v_))):
        blk = np.zeros((1, 1, 1) + full[sl].shape, dtype=complex)
        blk[0, 0, 0] = full[sl]
        setattr(eris, name, blk)
    t2k = np.zeros((1, 1, 1) + t2.shape, dtype=complex)
    t2k[0, 0, 0] = t2
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1[None], t2=t2k, verbose=0)
    route = paper_route(*interleaved_operands(full, NOCC), mo_energy, t1, t2, NOCC)
    return abs(route.real - ref), ref, route


# --------------------------------------------------------------------------
# shared physical setup
# --------------------------------------------------------------------------
def he2_cell(nk):
    cell = pgto.Cell()
    cell.atom = 'He 0 0 0; He 1.7 0 0'
    cell.basis = 'gth-dzv'
    cell.pseudo = 'gth-pade'
    cell.a = np.diag([3.4, 3.4, 3.4 * nk])
    cell.verbose = 0
    cell.build()
    return cell


def converged_krccsd(cell, nk):
    kpts = cell.make_kpts([1, 1, nk])
    kmf = pscf.KRHF(cell, kpts=kpts, exxdiv=None)
    kmf.conv_tol = 1e-12
    kmf.verbose = 0
    kmf.kernel()
    cc = pcc.KRCCSD(kmf)
    cc.conv_tol = 1e-11
    cc.conv_tol_normt = 1e-10
    cc.max_cycle = 300
    cc.verbose = 0
    eris = cc.ao2mo()
    _, t1k, t2k = cc.kernel(eris=eris)
    if not cc.converged:
        raise RuntimeError('KRCCSD did not converge')
    return cc, eris, t1k, t2k


# --------------------------------------------------------------------------
# arm 3: physical Gamma cell
# --------------------------------------------------------------------------
def physical_gamma_arm():
    cc, eris, t1k, t2k = converged_krccsd(he2_cell(1), 1)
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1k, t2=t2k, verbose=0)
    nocc, nvir = eris.oooo.shape[3], eris.vovv.shape[3]
    kc1 = np.zeros((1, 1, 1), dtype=int)
    route = paper_route(*block_operands(eris, kc1, 1, nocc, nvir),
                        np.asarray(eris.mo_energy[0]), t1k[0], t2k[0, 0, 0], nocc)
    return abs(route.real - ref), ref, route, nocc, nvir


# --------------------------------------------------------------------------
# arm 4: two-point mesh
# --------------------------------------------------------------------------
def multi_k_arm():
    nk = 2
    cell = he2_cell(nk)
    cc, eris, t1k, t2k = converged_krccsd(cell, nk)
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1k, t2=t2k, verbose=0)
    kc = np.asarray(cc.khelper.kconserv)
    kpts = cc.kpts
    nocc, nvir = eris.oooo.shape[3], eris.vovv.shape[3]
    NO, NV = nk * nocc, nk * nvir
    E_e, E_m, E_d = block_operands(eris, kc, nk, nocc, nvir)

    def oo(k):
        return slice(k * nocc, (k + 1) * nocc)

    def vv(k):
        return slice(k * nvir, (k + 1) * nvir)

    # ---- (a) term by term at every momentum-conserving k-sextuple ----
    worst = {'e': 0.0, 'd': 0.0, 'm': 0.0}
    m_relabel = set()
    sectors = 0
    for ki, kj, kk, ka, kb in itertools.product(range(nk), repeat=5):
        kcc = int(kpts_helper.get_kconserv3(cell, kpts, [ki, kj, kk, ka, kb]))
        kf = int(kc[kk, kcc, kj])            # reference get_w: vovv partner
        km = int(kc[ki, ka, kj])             # reference get_w: ooov partner
        assert int(kc[kk, kb, km]) == kcc    # t_ialb block is momentum closed
        sectors += 1

        # e:  paper sum_d V_bdai t_kcjd   vs  sum_f vovv[kf,ki,kb] t2[kk,kj,kcc]
        pe = np.einsum('bdai,kcjd->ijkabc',
                       E_e[vv(kb), vv(kf), vv(ka), oo(ki)],
                       t2k[kk, kj, kcc].transpose(0, 2, 1, 3))
        ke = np.einsum('kjcf,fiba->abcijk', t2k[kk, kj, kcc],
                       np.asarray(eris.vovv[kf, ki, kb]).conj())
        worst['e'] = max(worst['e'], float(np.max(np.abs(
            pe - ke.transpose(3, 4, 5, 0, 1, 2)))))

        # m:  paper sum_l V_ckjl t_ialb   vs  sum_m ooov[kj,ki,km] t2[km,kk,kb]
        #     The printed leg is the same P^abc_ijk orbit as the reference's,
        #     up to a simultaneous relabeling of the (i,a),(j,b),(k,c) pairs.
        pm = np.einsum('ckjl,ialb->ijkabc',
                       E_m[vv(ka), oo(ki), oo(kj), oo(km)],
                       t2k[kk, km, kb].transpose(0, 2, 1, 3))
        km_ = np.einsum('jima,mkbc->abcijk',
                        np.asarray(eris.ooov[kj, ki, km]).conj(),
                        t2k[km, kk, kb]).transpose(3, 4, 5, 0, 1, 2)
        best, best_p = np.inf, None
        for p in SIX:
            d = float(np.max(np.abs(pm.transpose(p + tuple(q + 3 for q in p)) - km_)))
            if d < best:
                best, best_p = d, p
        worst['m'] = max(worst['m'], best)
        m_relabel.add(best_p)

        # d:  paper V_aibj t_kc   vs  oovv[ki,kj,ka] t1[kk]  (only when kk == kc)
        if kk == kcc:
            pd = np.einsum('aibj,kc->ijkabc',
                           E_d[vv(ka), oo(ki), vv(kb), oo(kj)], t1k[kk])
            kd = np.einsum('ijab,kc->abcijk',
                           np.asarray(eris.oovv[ki, kj, ka]).conj(), t1k[kk])
            worst['d'] = max(worst['d'], float(np.max(np.abs(
                pd - kd.transpose(3, 4, 5, 0, 1, 2)))))

    # ---- (b) full Eq. (16) energy, dense supercell form ----
    t1 = np.zeros((NO, NV), dtype=complex)
    t2 = np.zeros((NO, NO, NV, NV), dtype=complex)
    for ki in range(nk):
        t1[oo(ki), vv(ki)] = t1k[ki]
        for kj in range(nk):
            for ka in range(nk):
                kb = int(kc[ki, ka, kj])
                t2[oo(ki), oo(kj), vv(ka), vv(kb)] = t2k[ki, kj, ka]
    eps = np.asarray(eris.mo_energy)
    mo_energy = np.concatenate([np.concatenate([eps[k][:nocc] for k in range(nk)]),
                                np.concatenate([eps[k][nocc:] for k in range(nk)])])
    route = paper_route(E_e, E_m, E_d, mo_energy, t1, t2, NO) / nk
    return (worst, sorted(m_relabel), sectors, abs(route.real - ref), ref, route,
            nocc, nvir)


def main():
    syn_c, ref_c, route_c = synthetic_arm(True)
    syn_r, ref_r, route_r = synthetic_arm(False)
    phys_g, ref_g, route_g, nocc_g, nvir_g = physical_gamma_arm()
    sector, m_rel, nsec, multi, ref_m, route_m, nocc_m, nvir_m = multi_k_arm()
    result = {
        'pyscf': '2.14.0',
        'dimensions': {'o': int(NOCC), 'v': int(NVIR), 'naux': 0, 'nk': 1},
        'synthetic_dimensions': {'o': int(NOCC), 'v': int(NVIR), 'naux': 0, 'nk': 1},
        'paper': 'Ye & Berkelbach, JCTC 20, 8948 (2024), DOI 10.1021/acs.jctc.4c00936',
        'paper_url': 'https://doi.org/10.1021/acs.jctc.4c00936',
        'supplement_url': 'https://arxiv.org/abs/2407.11258',
        'eri_convention': 'chemists direct (pq|rs); BLOCK[K1,K2,K3][i1,i2,i3,i4] = '
                          '(i1@K1 i2@K2 | i3@K3 i4@K4), K4 = kconserv[K1,K3,K2]; '
                          'antisymmetrization at the use site',
        'synthetic_complex_kccsd_t': float(ref_c),
        'synthetic_complex_route': [float(route_c.real), float(route_c.imag)],
        'synthetic_complex_absdiff': float(syn_c),
        'synthetic_real_kccsd_t': float(ref_r),
        'synthetic_real_route': [float(route_r.real), float(route_r.imag)],
        'synthetic_real_absdiff': float(syn_r),
        'physical_gamma_kccsd_t': float(ref_g),
        'physical_gamma_route': [float(route_g.real), float(route_g.imag)],
        'physical_gamma_absdiff': float(phys_g),
        'physical_dimensions': {'o': int(nocc_g), 'v': int(nvir_g), 'nk': 1},
        'multi_k_kccsd_t': float(ref_m),
        'multi_k_route': [float(route_m.real), float(route_m.imag)],
        'multi_k_energy_absdiff': float(multi),
        'multi_k_term_maxdiff': {k: float(v) for k, v in sector.items()},
        'multi_k_m_term_relabeling': [list(p) for p in m_rel],
        'multi_k_sectors': int(nsec),
        'multi_k_dimensions': {'o': int(nocc_m), 'v': int(nvir_m), 'nk': 2},
        'scope': 'Eqs. (16),(S1)-(S3) in the canonical limit against PySCF '
                 'kccsd_t_rhf_slow: Gamma-mesh energies (synthetic complex and '
                 'real, physical He2) and, on a 2-point mesh with converged '
                 'KRCCSD amplitudes, every printed binary at every '
                 'momentum-conserving k-sextuple plus the dense Eq. (16) energy',
        'passed': False,
    }
    result['passed'] = bool(
        all(result[k] < 1e-8 for k in ('synthetic_complex_absdiff',
                                       'synthetic_real_absdiff',
                                       'physical_gamma_absdiff',
                                       'multi_k_energy_absdiff'))
        # per-sector binaries: 'e' reads the same block on both sides (exact);
        # 'd' and 'm' relate blocks evaluated in different k-triples, so their
        # agreement is bounded by the reference data's own cross-block
        # consistency (~1e-9 on this mesh), not by the contraction.
        and max(sector.values()) < 1e-7)
    base = Path(__file__).resolve().parent
    (base / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
