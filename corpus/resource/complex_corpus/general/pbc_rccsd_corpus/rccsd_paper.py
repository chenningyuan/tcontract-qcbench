#!/usr/bin/env python3
import numpy as np
from pyscf.pbc.cc import kintermediates_rhf as kimd


def permute_iabj(values):
    return values + values.transpose(1, 0, 3, 2)


def direct_intermediates(t1, t2, v, fock, kconserv=None):
    o = t1.shape[0]
    v_oooo = v[:o, :o, :o, :o]
    v_ooov = v[:o, :o, :o, o:]
    v_oovv = v[:o, :o, o:, o:]
    v_ovov = v[:o, o:, :o, o:]
    v_voov = v[o:, :o, :o, o:]
    v_vovv = v[o:, :o, o:, o:]
    v_vvvv = v[o:, o:, o:, o:]
    w_oovv = 2 * v_oovv - v_oovv.transpose(0, 1, 3, 2)
    outer = np.einsum('ia,jb->ijab', t1, t1)

    fki = fock[:o, :o].copy()
    fki += np.einsum('klcd,ilcd->ki', w_oovv, t2)
    fki += np.einsum('klcd,ilcd->ki', w_oovv, outer)
    fac = fock[o:, o:].copy()
    fac -= np.einsum('klcd,klad->ac', w_oovv, t2)
    fac -= np.einsum('klcd,klad->ac', w_oovv, outer)
    fkc = fock[:o, o:].copy()
    fkc += np.einsum('klcd,ld->kc', w_oovv, t1)

    lki = fki.copy()
    lki += np.einsum('kc,ic->ki', fock[:o, o:], t1)
    lki += 2 * np.einsum('klic,lc->ki', v_ooov, t1)
    lki -= np.einsum('lkic,lc->ki', v_ooov, t1)
    lac = fac.copy()
    lac -= np.einsum('kc,ka->ac', fock[:o, o:], t1)
    svovv = 2 * v_vovv - v_vovv.transpose(0, 1, 3, 2)
    lac += np.einsum('akcd,kd->ac', svovv, t1)

    wklij = v_oooo.copy()
    wklij += np.einsum('klic,jc->klij', v_ooov, t1)
    wklij += np.einsum('lkjc,ic->klij', v_ooov, t1)
    wklij += np.einsum('klcd,ijcd->klij', v_oovv, t2)
    wklij += np.einsum('klcd,ijcd->klij', v_oovv, outer)

    wabcd = v_vvvv.copy()
    wabcd -= np.einsum('akcd,kb->abcd', v_vovv, t1)
    wabcd -= np.einsum('bkdc,ka->abcd', v_vovv, t1)
    if kconserv is None:
        wklij = wklij.transpose(1, 0, 3, 2)
        wabcd = wabcd.transpose(1, 0, 3, 2)
    else:
        nkpts = kconserv.shape[0]
        nocc = o // nkpts
        nvir = t1.shape[1] // nkpts

        def occ(k):
            return slice(k * nocc, (k + 1) * nocc)

        def vir(k):
            return slice(k * nvir, (k + 1) * nvir)

        wklij_final = wklij.copy()
        wabcd_final = wabcd.copy()
        for kk in range(nkpts):
            for kl in range(kk + 1):
                for ki in range(nkpts):
                    kj = kconserv[kk, ki, kl]
                    k4 = kconserv[kl, kj, kk]
                    wklij_final[occ(kl), occ(kk), occ(kj), occ(k4)] = \
                        wklij[occ(kk), occ(kl), occ(ki), occ(kj)].transpose(1, 0, 3, 2)
            for kb in range(kk + 1):
                for kc in range(nkpts):
                    kd = kconserv[kk, kc, kb]
                    k4 = kconserv[kb, kd, kk]
                    wabcd_final[vir(kb), vir(kk), vir(kd), vir(k4)] = \
                        wabcd[vir(kk), vir(kb), vir(kc), vir(kd)].transpose(1, 0, 3, 2)
        wklij = wklij_final
        wabcd = wabcd_final

    tau = t2 + 2 * outer
    wakic = v_voov.copy()
    wakic += np.einsum('akdc,id->akic', v_vovv, t1)
    wakic -= np.einsum('lkic,la->akic', v_ooov, t1)
    wakic -= .5 * np.einsum('klcd,liad->akic', v_oovv, tau)
    soovv = 2 * v_oovv - v_oovv.transpose(1, 0, 2, 3)
    wakic += .5 * np.einsum('klcd,ilad->akic', soovv, t2)

    wakci = v_ovov.transpose(1, 0, 3, 2).copy()
    wakci += np.einsum('akcd,id->akci', v_vovv, t1)
    wakci -= np.einsum('klic,la->akci', v_ooov, t1)
    wakci -= .5 * np.einsum('lkcd,liad->akci', v_oovv, tau)
    return {'fki': fki, 'fac': fac, 'fkc': fkc, 'lki': lki, 'lac': lac,
            'wklij': wklij, 'wabcd': wabcd, 'wakic': wakic, 'wakci': wakci}


def direct_t2_residual(t1, t2, v, fock, kconserv=None):
    o = t1.shape[0]
    v_ooov = v[:o, :o, :o, o:]
    v_oovv = v[:o, :o, o:, o:]
    v_ovov = v[:o, o:, :o, o:]
    v_voov = v[o:, :o, :o, o:]
    v_vovv = v[o:, :o, o:, o:]
    m = direct_intermediates(t1, t2, v, fock, kconserv)
    lac = m['lac'].copy()
    lki = m['lki'].copy()
    lac[np.diag_indices_from(lac)] -= fock.diagonal()[o:]
    lki[np.diag_indices_from(lki)] -= fock.diagonal()[:o]
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau = t2 + outer
    r2 = v_oovv.conj().copy()
    r2 += .5 * permute_iabj(np.einsum('klij,klab->ijab', m['wklij'], tau))
    r2 += np.einsum('abcd,ijcd->ijab', m['wabcd'], tau)
    r2 += permute_iabj(np.einsum('ac,ijcb->ijab', lac, t2))
    r2 -= permute_iabj(np.einsum('ki,kjab->ijab', lki, t2))

    virtual = v_vovv.conj().transpose(3, 2, 1, 0).copy()
    virtual -= np.einsum('kbic,ka->abic', v_ovov, t1)
    r2 += permute_iabj(np.einsum('abic,jc->ijab', virtual, t1))
    occupied = v_ooov.conj().transpose(3, 2, 1, 0).copy()
    occupied += np.einsum('akic,jc->akij', v_voov, t1)
    r2 -= permute_iabj(np.einsum('akij,kb->ijab', occupied, t1))

    r2 += 2 * permute_iabj(np.einsum('akic,kjcb->ijab', m['wakic'], t2))
    r2 -= permute_iabj(np.einsum('akci,kjcb->ijab', m['wakci'], t2))
    r2 -= permute_iabj(np.einsum('akic,kjbc->ijab', m['wakic'], t2))
    r2 -= permute_iabj(np.einsum('bkci,kjac->ijab', m['wakci'], t2))
    return r2


def ground_energy(t1, t2, v, fock, nkpts):
    o = t1.shape[0]
    v_oovv = v[:o, :o, o:, o:]
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau = t2 + outer
    energy = 2 * np.einsum('ia,ia->', fock[:o, o:], t1)
    energy += 2 * np.einsum('ijab,ijab->', tau, v_oovv)
    energy -= np.einsum('ijab,ijba->', tau, v_oovv)
    return energy / nkpts


def direct_t1_native(t1, t2, eris, kconserv, mo_energy):
    nkpts, nocc, nvir = t1.shape
    fov = eris.fock[:, :nocc, nocc:]
    mo_e_o = [e[:nocc] for e in eris.mo_energy]
    mo_e_v = [e[nocc:] for e in eris.mo_energy]
    foo = kimd.cc_Foo(t1, t2, eris, kconserv)
    fvv = kimd.cc_Fvv(t1, t2, eris, kconserv)
    fov_dressed = kimd.cc_Fov(t1, t2, eris, kconserv)
    for k in range(nkpts):
        foo[k][np.diag_indices(nocc)] -= mo_e_o[k]
        fvv[k][np.diag_indices(nvir)] -= mo_e_v[k]
    r1 = np.zeros_like(t1)
    for ka in range(nkpts):
        ki = ka
        r1[ka] = fov[ki].conj().copy()
        r1[ka] -= 2 * np.einsum('kc,ka,ic->ia', fov[ki], t1[ka], t1[ki])
        r1[ka] += np.einsum('ac,ic->ia', fvv[ka], t1[ki])
        r1[ka] -= np.einsum('ki,ka->ia', foo[ki], t1[ka])
        tau_term = np.empty((nkpts, nocc, nocc, nvir, nvir), dtype=t1.dtype)
        for kk in range(nkpts):
            tau_term[kk] = 2 * t2[kk, ki, kk] - t2[ki, kk, kk].transpose(1, 0, 2, 3)
        tau_term[ka] += np.einsum('ic,ka->kica', t1[ki], t1[ka])
        for kk in range(nkpts):
            kc = kk
            r1[ka] += np.einsum('kc,kica->ia', fov_dressed[kc], tau_term[kk])
            r1[ka] += 2 * np.einsum('akic,kc->ia', eris.voov[ka, kk, ki], t1[kc])
            r1[ka] -= np.einsum('kaic,kc->ia', eris.ovov[kk, ka, ki], t1[kc])
            for kc2 in range(nkpts):
                kd = kconserv[ka, kc2, kk]
                svovv = 2 * eris.vovv[ka, kk, kc2] - eris.vovv[ka, kk, kd].transpose(0, 1, 3, 2)
                tau1 = t2[ki, kk, kc2].copy()
                if ki == kc2 and kk == kd:
                    tau1 += np.einsum('ic,kd->ikcd', t1[ki], t1[kk])
                r1[ka] += np.einsum('akcd,ikcd->ia', svovv, tau1)
                kl = kconserv[ki, kk, kc2]
                sooov = 2 * eris.ooov[kk, kl, ki] - eris.ooov[kl, kk, ki].transpose(1, 0, 2, 3)
                tau2 = t2[kk, kl, ka].copy()
                if kk == ka and kl == kc2:
                    tau2 += np.einsum('ka,lc->klac', t1[ka], t1[kc2])
                r1[ka] -= np.einsum('klic,klac->ia', sooov, tau2)
    return r1


def direct_t1_binary(t1, t2, eris, kconserv, mo_energy):
    nkpts, nocc, nvir = t1.shape
    fov = eris.fock[:, :nocc, nocc:]
    mo_e_o = [e[:nocc] for e in eris.mo_energy]
    mo_e_v = [e[nocc:] for e in eris.mo_energy]
    foo = kimd.cc_Foo(t1, t2, eris, kconserv)
    fvv = kimd.cc_Fvv(t1, t2, eris, kconserv)
    fov_dressed = kimd.cc_Fov(t1, t2, eris, kconserv)
    for k in range(nkpts):
        foo[k][np.diag_indices(nocc)] -= mo_e_o[k]
        fvv[k][np.diag_indices(nvir)] -= mo_e_v[k]
    outer = np.einsum('ia,jb->ijab', t1[0], t1[0]) if nkpts == 1 else None
    r1 = np.zeros_like(t1)
    for ka in range(nkpts):
        ki = ka
        if outer is None or ka > 0:
            outer = np.einsum('ia,jb->ijab', t1[ki], t1[ka])
        r1[ka] = fov[ki].conj().copy()
        r1[ka] -= 2 * np.einsum('kc,ikac->ia', fov[ki], outer)
        r1[ka] += np.einsum('ac,ic->ia', fvv[ka], t1[ki])
        r1[ka] -= np.einsum('ki,ka->ia', foo[ki], t1[ka])
        tau_term = np.empty((nkpts, nocc, nocc, nvir, nvir), dtype=t1.dtype)
        for kk in range(nkpts):
            tau_term[kk] = 2 * t2[kk, ki, kk] - t2[ki, kk, kk].transpose(1, 0, 2, 3)
        tau_term[ka] += outer
        for kk in range(nkpts):
            kc = kk
            r1[ka] += np.einsum('kc,kica->ia', fov_dressed[kc], tau_term[kk])
            r1[ka] += 2 * np.einsum('akic,kc->ia', eris.voov[ka, kk, ki], t1[kc])
            r1[ka] -= np.einsum('kaic,kc->ia', eris.ovov[kk, ka, ki], t1[kc])
            for kc2 in range(nkpts):
                kd = kconserv[ka, kc2, kk]
                svovv = 2 * eris.vovv[ka, kk, kc2] - eris.vovv[ka, kk, kd].transpose(0, 1, 3, 2)
                tau1 = t2[ki, kk, kc2].copy()
                if ki == kc2 and kk == kd:
                    tau1 += np.einsum('ic,kd->ikcd', t1[ki], t1[kk])
                r1[ka] += np.einsum('akcd,ikcd->ia', svovv, tau1)
                kl = kconserv[ki, kk, kc2]
                sooov = 2 * eris.ooov[kk, kl, ki] - eris.ooov[kl, kk, ki].transpose(1, 0, 2, 3)
                tau2 = t2[kk, kl, ka].copy()
                if kk == ka and kl == kc2:
                    tau2 += np.einsum('ka,lc->klac', t1[ka], t1[kc2])
                r1[ka] -= np.einsum('klic,klac->ia', sooov, tau2)
    return r1
