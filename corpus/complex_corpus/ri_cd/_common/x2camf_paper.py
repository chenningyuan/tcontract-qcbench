#!/usr/bin/env python3
from types import MethodType, SimpleNamespace

import numpy as np
from pyscf import gto, lib, scf
from pyscf.cc import gccsd, gintermediates
from pyscf.df import incore


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def p_ij(x):
    return x - x.transpose(1, 0, 2, 3)


def p_ab(x):
    return x - x.transpose(0, 1, 3, 2)


def make_chol_mo(cd_ao, coefficients):
    """Z2023 Eqs. (5)-(6) AO-to-MO transform; case table shared in cd_ri_ao2mo_corpus."""
    tmp = np.einsum('Puv,up->Pvp', cd_ao, coefficients.conj())
    return np.einsum('Pvp,vq->Ppq', tmp, coefficients)


def make_synthetic(nocc=4):
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='sto-3g', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    raw_cd = incore.cholesky_eri(mol)
    cd_ao = lib.unpack_tril(raw_cd)
    nao = mol.nao_nr()
    nmo = 2 * nao
    nvir = nmo - nocc
    rng = np.random.default_rng(20261101)
    square, _ = np.linalg.qr(rng.standard_normal((nmo, nmo))
                             + 1j * rng.standard_normal((nmo, nmo)))
    coefficients = square[:, :nao].T
    chol = make_chol_mo(cd_ao, coefficients)
    mo_energy = np.r_[np.linspace(-1.2, -.5, nocc), np.linspace(.15, 1.2, nvir)]
    t1 = .025 * (rng.standard_normal((nocc, nvir))
                 + 1j * rng.standard_normal((nocc, nvir)))
    t2 = .01 * (rng.standard_normal((nocc, nocc, nvir, nvir))
                + 1j * rng.standard_normal((nocc, nocc, nvir, nvir)))
    t2 = (t2 - t2.transpose(1, 0, 2, 3) - t2.transpose(0, 1, 3, 2)
          + t2.transpose(1, 0, 3, 2)) / 4
    eris = make_eris(chol, mo_energy, nocc)
    ghf = scf.addons.convert_to_ghf(mf)
    ghf.mo_coeff = np.eye(nmo)
    ghf.mo_energy = mo_energy
    cc = gccsd.GCCSD(ghf)
    cc.ao2mo = MethodType(lambda self, mo_coeff=None: eris, cc)
    return {'mol': mol, 'mf': mf, 'cc': cc, 'eris': eris, 'chol': chol,
            'coefficients': coefficients, 'mo_energy': mo_energy,
            'nocc': nocc, 'nvir': nvir, 't1': t1, 't2': t2,
            'cd_ao': cd_ao}


def make_eris(chol, mo_energy, nocc):
    nmo = chol.shape[1]
    nvir = nmo - nocc
    g = np.einsum('Ppr,Pqs->prqs', chol, chol)
    g -= np.einsum('Pps,Pqr->prqs', chol, chol)
    g = g.transpose(0, 2, 1, 3)
    o = nocc
    eris = gccsd._PhysicistsERIs()
    eris.fock = np.diag(mo_energy)
    eris.mo_energy = mo_energy
    eris.mo_coeff = np.eye(nmo)
    eris.oooo = g[:o, :o, :o, :o]
    eris.ooov = g[:o, :o, :o, o:]
    eris.oovv = g[:o, :o, o:, o:]
    eris.ovvv = g[:o, o:, o:, o:]
    eris.vvvv = g[o:, o:, o:, o:]
    eris.ovov = g[:o, o:, :o, o:]
    eris.ovoo = g[:o, o:, :o, :o]
    eris.full = g
    return eris


def intermediates(t1, t2, eris, chol):
    o, nv = t1.shape
    g = eris.full
    fock = eris.fock
    fmi, fme, fae = fock[:o, :o], fock[:o, o:], fock[o:, o:]
    gooov = g[:o, :o, :o, o:]
    goovv = g[:o, :o, o:, o:]
    govvo = g[:o, o:, o:, :o]
    goovo = g[:o, :o, o:, :o]
    loo, lov, lvo, lvv = chol[:, :o, :o], chol[:, :o, o:], chol[:, o:, :o], chol[:, o:, o:]
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau_tilde = t2 + .5 * (outer - outer.transpose(0, 1, 3, 2))
    tau = t2 + outer - outer.transpose(0, 1, 3, 2)
    fmi = (fmi - .5 * np.einsum('me,ie->mi', fme, t1)
           + np.einsum('ne,mnie->mi', t1, gooov)
           + .5 * np.einsum('inef,mnef->mi', tau_tilde, goovv))
    inner_v = np.einsum('mf,Pmf->fP', t1, lov)
    inner_o = np.einsum('mf,Paf->amP', t1, lvv)
    fae = (fae - .5 * np.einsum('me,ma->ae', fme, t1)
           - .5 * np.einsum('mnaf,mnef->ae', tau_tilde, goovv)
           + np.einsum('fP,Pae->ae', inner_v, lvv)
           - np.einsum('amP,Pme->ae', inner_o, lov))
    fme = fme + np.einsum('nf,mnef->me', t1, goovv)
    wtmp = np.einsum('je,mnie->mnij', t1, gooov)
    wmnij = (g[:o, :o, :o, :o] + wtmp - wtmp.transpose(0, 1, 3, 2)
             + .5 * np.einsum('ijef,mnef->mnij', tau, goovv))
    wmbej = (govvo - np.einsum('nb,mnej->mbej', t1, goovo)
             - .5 * np.einsum('jnfb,mnef->mbej', t2, goovv)
             - np.einsum('jnfb,mnef->mbej', outer, goovv))
    inner_b = np.einsum('jf,Pbf->jbP', t1, lvv)
    inner_m = np.einsum('jf,Pmf->jmP', t1, lov)
    wmbej += np.einsum('jbP,Pme->mbej', inner_b, lov)
    wmbej -= np.einsum('jmP,Pbe->mbej', inner_m, lvv)
    return {'fmi': fmi, 'fme': fme, 'fae': fae, 'wmnij': wmnij,
            'wmbej': wmbej, 'tau_tilde': tau_tilde, 'tau': tau}


def ao_ladder(amplitude, coefficients, chol_ao):
    no = amplitude.shape[0]
    cv = coefficients[:, no:]
    tmp = np.einsum('ijef,se->ijsf', amplitude, cv)
    ao_amp = np.einsum('ijsf,rf->ijsr', tmp, cv)
    direct = np.einsum('Pus,Pvr->uvsr', chol_ao, chol_ao)
    exchange = np.einsum('Pur,Pvs->uvsr', chol_ao, chol_ao)
    ao_g = direct - exchange
    return np.einsum('uvsr,ijsr->ijuv', ao_g, ao_amp)


def paper_residual(t1, t2, eris, chol, coefficients, chol_ao):
    o, nv = t1.shape
    m = intermediates(t1, t2, eris, chol)
    fock = eris.fock
    g = eris.full
    gooov = g[:o, :o, :o, o:]
    goovv = g[:o, :o, o:, o:]
    govvo = g[:o, o:, o:, :o]
    govov = g[:o, o:, :o, o:]
    govoo = g[:o, o:, :o, :o]
    goovo = g[:o, :o, o:, :o]
    lov, lvo, lvv = chol[:, :o, o:], chol[:, o:, :o], chol[:, o:, o:]
    fia = fock[:o, o:]
    r1 = fia.astype(complex).copy()
    r1 += np.einsum('ie,ae->ia', t1, m['fae'])
    r1 -= np.einsum('ma,mi->ia', t1, m['fmi'])
    r1 += np.einsum('imae,me->ia', t2, m['fme'])
    r1 -= np.einsum('nf,naif->ia', t1, govov)
    inner = np.einsum('imef,Pme->ifP', t2, lov)
    r1 -= np.einsum('ifP,Paf->ia', inner, lvv)
    r1 -= .5 * np.einsum('mnae,nmei->ia', t2, goovo)

    fvv_dressed = m['fae'] - .5 * np.einsum('mb,me->be', t1, m['fme'])
    foo_dressed = m['fmi'] + .5 * np.einsum('je,me->mj', t1, m['fme'])
    r2 = goovv.conj().copy()
    r2 += p_ab(np.einsum('be,ijae->ijab', fvv_dressed, t2))
    r2 -= p_ij(np.einsum('mj,imab->ijab', foo_dressed, t2))
    r2 += .5 * np.einsum('mnab,mnij->ijab', m['tau'], m['wmnij'])
    ladder_ao = ao_ladder(m['tau'], coefficients, chol_ao)
    cv = coefficients[:, o:].conj()
    co = coefficients[:, :o].conj()
    projected = .5 * np.einsum('ijuv,ua->ijva', ladder_ao, cv)
    projected = np.einsum('ijva,vb->ijab', projected, cv)
    r2 += projected
    r2 += p_ij(p_ab(np.einsum('imae,mbej->ijab', t2, m['wmbej'])))
    r2 += p_ij(p_ab(np.einsum('imae,mbje->iajb',
                              np.einsum('ie,ma->imae', t1, t1), govov)
                     .transpose(0, 2, 1, 3)))
    inner = np.einsum('ie,Pae->iaP', t1, lvv)
    r2 += p_ij(p_ab(np.einsum('iaP,Pbj->iajb', inner, lvo)
                     .transpose(0, 2, 1, 3)))
    r2 -= p_ab(np.einsum('ma,ijmb->ijab', t1, gooov.conj()))
    ao_occ = .5 * np.einsum('ijuv,um->ijvm', ladder_ao, co)
    ao_mb = np.einsum('ijvm,vb->ijmb', ao_occ, cv)
    r2 -= p_ab(np.einsum('ma,ijmb->ijba', t1, ao_mb)
                .transpose(0, 1, 3, 2))
    return r1, r2


def paper_energy(t1, t2, eris):
    o = t1.shape[0]
    outer = np.einsum('ia,jb->ijab', t1, t1)
    tau = t2 + outer - outer.transpose(0, 1, 3, 2)
    return (np.einsum('ia,ia->', t1, eris.fock[:o, o:])
            + .25 * np.einsum('ijab,ijab->', tau, eris.oovv))


def denominator(mo_energy, nocc):
    eo, ev = mo_energy[:nocc], mo_energy[nocc:]
    d1 = ev[None, :] - eo[:, None]
    d2 = (ev[None, None, :, None] + ev[None, None, None, :]
          - eo[:, None, None, None] - eo[None, :, None, None])
    return d1, d2


def permute_ijk_abc(x):
    result = x.copy()
    permutations = ((0, 2, 1), (1, 0, 2))
    for occupied in permutations:
        for virtual in permutations:
            axes = occupied + tuple(index + 3 for index in virtual)
            result += x.transpose(axes)
    return result


def triples_finish(connected, disconnected, mo_energy, nocc):
    o = nocc
    d = (mo_energy[:o, None, None, None, None, None]
         + mo_energy[None, :o, None, None, None, None]
         + mo_energy[None, None, :o, None, None, None]
         - mo_energy[None, None, None, o:, None, None]
         - mo_energy[None, None, None, None, o:, None]
         - mo_energy[None, None, None, None, None, o:])
    w = permute_ijk_abc(connected) / d
    v = w + permute_ijk_abc(disconnected) / d
    energy = np.einsum('ijkabc,ijkabc->', w, v * d) / 36
    return energy, (w, v)


def paper_triples_energy(t1, t2, mo_energy, chol):
    o = t1.shape[0]
    loo = chol[:, :o, :o]
    lov = chol[:, :o, o:]
    lvo = chol[:, o:, :o]
    lvv = chol[:, o:, o:]
    direct_inner = np.einsum('jkae,Pbe->jkabP', t2, lvv)
    connected = np.einsum('jkabP,Pci->ijkabc', direct_inner, lvo)
    exchange_inner = np.einsum('jkae,Pce->jkacP', t2, lvv)
    connected -= np.einsum('jkacP,Pbi->ijkabc', exchange_inner, lvo)
    e_jkma = (np.einsum('Pjm,Pka->jkma', loo, lov)
              - np.einsum('Pja,Pkm->jkma', lov, loo))
    e_bcjk = (np.einsum('Pbj,Pck->bcjk', lvo, lvo)
              - np.einsum('Pbk,Pcj->bcjk', lvo, lvo))
    connected -= np.einsum('mibc,jkma->ijkabc', t2, e_jkma)
    disconnected = np.einsum('ia,bcjk->ijkabc', t1, e_bcjk)
    return triples_finish(connected, disconnected, mo_energy, o)


def paper_triples_energy_full(t1, t2, mo_energy, eris):
    o = t1.shape[0]
    connected = np.einsum('jkae,bcei->ijkabc', t2, eris.full[o:, o:, o:, :o])
    connected -= np.einsum('mibc,jkma->ijkabc', t2, eris.full[:o, :o, :o, o:])
    disconnected = np.einsum('ia,bcjk->ijkabc', t1, eris.full[o:, o:, :o, :o])
    return triples_finish(connected, disconnected, mo_energy, o)


def solve_paper(eris, chol, coefficients, chol_ao, t1, t2,
                max_cycle=100, damping=.7, tol=1e-10):
    d1, d2 = denominator(np.diag(eris.fock), t1.shape[0])
    for cycle in range(max_cycle):
        r1, r2 = paper_residual(t1, t2, eris, chol, coefficients, chol_ao)
        norm = max(float(np.linalg.norm(r1)), float(np.linalg.norm(r2)))
        t1 = t1 - damping * r1 / d1
        t2 = t2 - damping * r2 / d2
        if norm < tol:
            break
    return t1, t2, cycle + 1, norm
