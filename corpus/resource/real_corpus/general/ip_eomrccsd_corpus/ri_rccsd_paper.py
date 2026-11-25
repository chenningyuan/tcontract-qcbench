#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
from pyscf import gto, lib, scf
from pyscf.ao2mo import _ao2mo
from pyscf.cc import dfccsd


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def df_factors(cc, eris):
    nmo = eris.mo_coeff.shape[1]
    naux = cc.with_df.get_naoaux()
    factors = np.empty((naux, nmo, nmo))
    buf = None
    p0 = 0
    for raw in cc.with_df.loop():
        buf = _ao2mo.nr_e2(raw, eris.mo_coeff, (0, nmo, 0, nmo),
                           aosym='s2', mosym='s1', out=buf)
        p1 = p0 + buf.shape[0]
        factors[p0:p1] = buf.reshape(p1 - p0, nmo, nmo)
        p0 = p1
    assert p0 == naux
    nocc = eris.nocc
    return tuple(np.ascontiguousarray(x)
                 for x in (factors[:, :nocc, :nocc].transpose(1, 2, 0),
                           factors[:, :nocc, nocc:].transpose(1, 2, 0),
                           factors[:, nocc:, nocc:].transpose(1, 2, 0)))


def paper_update(t1, t2, boo, bov, bvv):
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau_tilde = t2 + 0.5 * outer
    tau = t2 + outer
    u = 2 * t2 - t2.transpose(1, 0, 2, 3)

    big_t = np.einsum('ijab,jbQ->iaQ', u, bov)
    small_t = 2 * np.einsum('mf,mfQ->Q', t1, bov)
    t_ia = np.einsum('if,afQ->iaQ', t1, bvv)
    t_ij = np.einsum('ie,jeQ->ijQ', t1, bov)
    t_ai = np.einsum('ma,miQ->aiQ', t1, boo)
    t_ab = np.einsum('ma,mbQ->abQ', t1, bov)
    tau_tilde_q = np.einsum(
        'imaf,mfQ->iaQ',
        2 * tau_tilde - tau_tilde.transpose(1, 0, 2, 3), bov)
    t_tilde = np.einsum('imQ,ma->iaQ', t_ij, t1)
    t_prime = t_ia - t_ai.transpose(1, 0, 2) - t_tilde
    tau_prime = tau_tilde_q + t_ia
    tau_double_prime = tau_tilde_q - t_ai.transpose(1, 0, 2)

    f_ae = (np.einsum('Q,aeQ->ae', small_t, bvv)
            - np.einsum('maQ,meQ->ae', tau_prime, bov))
    f_mi = (np.einsum('Q,miQ->mi', small_t, boo)
            + np.einsum('ieQ,meQ->mi', tau_double_prime, bov))
    f_me = (np.einsum('Q,meQ->me', small_t, bov)
            - np.einsum('nmQ,neQ->me', t_ij, bov))
    cal_f_ae = f_ae - 0.5 * np.einsum('ma,me->ae', t1, f_me)
    cal_f_mi = f_mi + 0.5 * np.einsum('ie,me->mi', t1, f_me)

    g_ijab = np.einsum('iaQ,jbQ->ijab', bov, bov)
    g_mnij = np.einsum('miQ,njQ->mnij', boo, boo)
    g_mnef = np.einsum('meQ,nfQ->mnef', bov, bov)
    g_amef = np.einsum('aeQ,mfQ->amef', bvv, bov)
    g_mbej = np.einsum('meQ,bjQ->mbej', bov, bov.transpose(1, 0, 2))
    g_mejb = np.einsum('mjQ,ebQ->mejb', boo, bvv)
    g_mefn = np.einsum('mfQ,enQ->mefn', bov, bov.transpose(1, 0, 2))

    w_mnij = g_mnij.copy()
    x = np.einsum('imQ,jnQ->mnij', t_ij, boo)
    w_mnij += x + x.transpose(1, 0, 3, 2)
    w_mnij += np.einsum('ijef,mnef->mnij', tau, g_mnef)

    w_abef = np.einsum('aeQ,bfQ->abef', bvv - t_ab, bvv)
    w_abef -= np.einsum('mb,amef->abef', t1, g_amef)

    w_mbej = g_mbej.copy()
    w_mbej += np.einsum('jbQ,meQ->mbej', t_prime + 0.5 * big_t, bov)
    w_mbej -= 0.5 * np.einsum('jnbf,mefn->mbej', t2, g_mefn)

    w_mbje = g_mejb.copy()
    w_mbje -= np.einsum('beQ,jmQ->mbje', t_ab, t_ij + boo)
    w_mbje += np.einsum('jmQ,beQ->mbje', t_ij, bvv)
    w_mbje -= 0.5 * np.einsum('njbf,mefn->mbje', t2, g_mefn)

    r1 = np.einsum('ie,ae->ia', t1, f_ae)
    r1 -= np.einsum('ma,mi->ia', t1, f_mi)
    r1 += np.einsum('imae,me->ia', u, f_me)
    r1 += np.einsum('Q,aiQ->ia', small_t, bov.transpose(1, 0, 2))
    r1 -= np.einsum('maQ,miQ->ia', big_t + t_ia, boo)
    r1 += np.einsum('ieQ,aeQ->ia', big_t, bvv)

    bracket = np.einsum('ijae,be->ijab', t2, cal_f_ae)
    bracket -= np.einsum('mjab,mi->ijab', t2, cal_f_mi)
    bracket += 0.5 * np.einsum(
        'imae,mbej->ijab', u, 2 * w_mbej - w_mbje.transpose(0, 1, 3, 2))
    bracket -= 0.5 * np.einsum('miae,mbje->ijab', t2, w_mbje)
    bracket -= np.einsum('mjae,mbie->ijab', t2, w_mbje)
    bracket += np.einsum('iaQ,jbQ->ijab', t_prime, bov)
    bracket -= np.einsum('aiQ,jbQ->ijab', t_ai, t_ia)

    r2 = g_ijab + bracket + bracket.transpose(1, 0, 3, 2)
    r2 += np.einsum('mnab,mnij->ijab', tau, w_mnij)
    r2 += np.einsum('ijef,abef->ijab', tau, w_abef)

    energy = np.einsum('ijab,ijab->', 2 * tau - tau.transpose(1, 0, 2, 3),
                       g_ijab)
    integrals = (g_ijab, g_mnij, g_mnef, g_amef, g_mbej, g_mejb, g_mefn)
    ws = (w_mnij, w_abef, w_mbej, w_mbje)
    return r1, r2, energy, integrals, ws


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-RI').run(conv_tol=1e-12)
    cc = dfccsd.RCCSD(mf)
    cc.max_memory = 4000
    eris = cc.ao2mo()
    eris.fock = np.diag(np.diag(eris.fock))
    boo, bov, bvv = df_factors(cc, eris)
    nocc = eris.nocc
    nvir = eris.mo_energy.size - nocc

    _, init_t1, init_t2 = cc.init_amps(eris)
    eia = eris.mo_energy[:nocc, None] - eris.mo_energy[None, nocc:]
    eijab = lib.direct_sum('ia,jb->ijab', eia, eia)
    g_ijab = np.einsum('iaQ,jbQ->ijab', bov, bov)
    fov = np.asarray(eris.fock)[:nocc, nocc:]

    rng = np.random.default_rng(20261026)
    t1 = 0.05 * rng.standard_normal((nocc, nvir))
    t2 = 0.05 * rng.standard_normal((nocc, nocc, nvir, nvir))
    t2 = 0.5 * (t2 + t2.transpose(1, 0, 3, 2))

    r1, r2, energy, integrals, ws = paper_update(t1, t2, boo, bov, bvv)
    ref_t1, ref_t2 = cc.update_amps(t1, t2, eris)
    ref_energy = cc.energy(t1, t2, eris)

    full_ovvv = lib.unpack_tril(
        np.asarray(eris.ovvv).reshape(nocc * nvir, -1)).reshape(nocc, nvir, nvir, nvir)
    reference_integrals = (
        np.asarray(eris.ovov).transpose(0, 2, 1, 3),
        np.asarray(eris.oooo).transpose(0, 2, 1, 3),
        np.asarray(eris.ovov).transpose(0, 2, 1, 3),
        full_ovvv.transpose(2, 0, 3, 1),
        np.asarray(eris.ovvo).transpose(0, 2, 1, 3),
        np.asarray(eris.oovv).transpose(0, 2, 1, 3),
        np.asarray(eris.ovvo).transpose(0, 2, 1, 3),
    )
    names = ('ijab', 'mnij', 'mnef', 'amef', 'mbej', 'mejb', 'mefn')
    integral_errors = {name: maxdiff(g, ref)
                       for name, g, ref in zip(names, integrals, reference_integrals)}

    from types import SimpleNamespace
    from pyscf.cc import rintermediates as imd
    ref_eris = SimpleNamespace(
        oooo=np.asarray(eris.oooo), ovoo=np.asarray(eris.ovoo),
        ovov=np.asarray(eris.ovov), oovv=np.asarray(eris.oovv),
        ovvo=np.asarray(eris.ovvo),
        vvvv=np.einsum('abQ,cdQ->abcd', bvv, bvv),
        get_ovvv=lambda *args: full_ovvv)
    reference_ws = (
        imd.cc_Woooo(t1, t2, ref_eris),
        imd.cc_Wvvvv(t1, t2, ref_eris),
        imd.cc_Wvoov(t1, t2, ref_eris).transpose(1, 0, 3, 2),
        imd.cc_Wvovo(t1, t2, ref_eris).transpose(1, 0, 3, 2),
    )
    w_errors = {name: maxdiff(w, ref) for name, w, ref in
                zip(('mnij', 'abef', 'mbej', 'mbje'), ws, reference_ws)}

    paper_t1 = init_t1.copy()
    paper_t2 = init_t2.copy()
    for paper_iterations in range(1, 81):
        new1, new2 = paper_update(paper_t1, paper_t2, boo, bov, bvv)[:2]
        new1 /= eia
        new2 /= eijab
        amplitude_delta = max(float(np.max(np.abs(new1 - paper_t1))),
                              float(np.max(np.abs(new2 - paper_t2))))
        paper_t1, paper_t2 = new1, new2
        if amplitude_delta < 1e-12:
            break
    converged_paper_energy = paper_update(paper_t1, paper_t2, boo, bov, bvv)[2]
    cc.max_cycle = 100
    cc.conv_tol = 1e-12
    cc.conv_tol_normt = 1e-10
    cc.kernel(t1=init_t1, t2=init_t2, eris=eris)
    converged_energy_absdiff = abs(float(converged_paper_energy - cc.e_corr))

    result = {
        'pyscf': '2.14.0',
        'system': 'H2O/cc-pVDZ with cc-pVDZ-RI',
        'canonical_rhf_fock': True,
        'dimensions': {'o': int(nocc), 'v': int(nvir), 'naux': int(bov.shape[2])},
        'initial_t1_maxdiff': maxdiff(init_t1, fov / eia),
        'initial_t2_maxdiff': maxdiff(init_t2, g_ijab / eijab),
        'integral_maxdiff': integral_errors,
        'w_maxdiff': w_errors,
        't1_update_maxdiff': maxdiff(r1, ref_t1 * eia),
        't2_update_maxdiff': maxdiff(r2, ref_t2 * eijab),
        'energy_absdiff': abs(float(energy - ref_energy)),
        'paper_energy': float(energy),
        'pyscf_energy': float(ref_energy),
        'converged': {
            'paper_iterations': paper_iterations,
            'paper_max_amplitude_delta': amplitude_delta,
            'pyscf_iterations': cc.cycles,
            'pyscf_converged': bool(cc.converged),
            'paper_energy': float(converged_paper_energy),
            'pyscf_energy': float(cc.e_corr),
            'energy_absdiff': converged_energy_absdiff,
        },
    }
    result['passed'] = (max(integral_errors.values()) < 1e-10
                        and max(w_errors.values()) < 1e-10
                        and result['initial_t1_maxdiff'] < 1e-10
                        and result['initial_t2_maxdiff'] < 1e-10
                        and result['t1_update_maxdiff'] < 1e-9
                        and result['t2_update_maxdiff'] < 1e-9
                        and result['energy_absdiff'] < 1e-11
                        and paper_iterations < 80
                        and cc.converged
                        and converged_energy_absdiff < 1e-10)
    output = Path(__file__).with_name('validation.json')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
