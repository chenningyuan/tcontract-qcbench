#!/usr/bin/env python3
import numpy as np
from pyscf.cc import gintermediates as gi

from x2camf_paper import ao_ladder


def pm_ij(x):
    return x - x.transpose(1, 0, 2, 3)


def pm_ab(x):
    return x - x.transpose(0, 1, 3, 2)


def pm_ijab(x):
    return (x - x.transpose(1, 0, 2, 3) - x.transpose(0, 1, 3, 2)
            + x.transpose(1, 0, 3, 2))


def reference_inputs(t1, t2, eris):
    no = t1.shape[0]
    return {'t1': t1, 't2': t2, 'tau': gi.make_tau(t2, t1, t1),
            'bare_fov': eris.fock[:no, no:],
            'fov': gi.Fov(t1, t2, eris), 'fvv': gi.Fvv(t1, t2, eris),
            'foo': gi.Foo(t1, t2, eris), 'w_mnij': gi.Woooo(t1, t2, eris),
            'w_abef': gi.Wvvvv(t1, t2, eris), 'w_mbej': gi.Wovvo(t1, t2, eris),
            'w_mbij': gi.Wovoo(t1, t2, eris),
            'i3': -gi.Wvvvo(t1, t2, eris).transpose(3, 2, 0, 1)}


def eom_intermediates(r1, r2, g, eris):
    t1 = g['t1']
    i6 = eris.ooov - np.einsum('id,klcd->klic', t1, eris.oovv)
    i7 = eris.ovvv - np.einsum('la,klcd->kacd', t1, eris.oovv)
    response1 = np.einsum('kc,jkic->ij', r1, i6)
    response2 = np.einsum('kc,kabc->ab', r1, i7)
    response3 = .5 * np.einsum('jkab,ikab->ij', eris.oovv, r2)
    response4 = .5 * np.einsum('ijbc,ijac->ab', eris.oovv, r2)
    return {'i6': i6, 'i7': i7, 'response1': response1, 'response2': response2,
            'response3': response3, 'response4': response4}


def sigma_without_ladder(r1, r2, g, eris):
    e = eom_intermediates(r1, r2, g, eris)
    t2, fov, fvv, foo = g['t2'], g['fov'], g['fvv'], g['foo']
    s0 = np.einsum('ia,ia->', r1, g['bare_fov'])
    s0 += .25 * np.einsum('ijab,ijab->', r2, eris.oovv)
    s1 = np.einsum('ie,ae->ia', r1, fvv)
    s1 -= np.einsum('ma,mi->ia', r1, foo)
    s1 += np.einsum('maei,me->ia', g['w_mbej'], r1)
    s1 += np.einsum('imae,me->ia', r2, fov)
    s1 -= .5 * np.einsum('jkib,jkab->ia', e['i6'], r2)
    s1 -= .5 * np.einsum('jabc,ijbc->ia', e['i7'], r2)
    s2 = -pm_ab(np.einsum('mbij,ma->ijab', g['w_mbij'], r1))
    s2 -= pm_ij(np.einsum('jcab,ic->ijab', g['i3'], r1))
    s2 += pm_ij(np.einsum('il,jlab->ijab', e['response1'], t2))
    s2 += pm_ab(np.einsum('ad,ijbd->ijab', e['response2'], t2))
    s2 -= pm_ij(np.einsum('mjab,mi->ijab', r2, foo))
    s2 += pm_ab(np.einsum('ijac,bc->ijab', r2, fvv))
    s2 += pm_ijab(np.einsum('mbej,imae->ijab', g['w_mbej'], r2))
    s2 += .5 * np.einsum('mnab,mnij->ijab', r2, g['w_mnij'])
    s2 += pm_ij(np.einsum('il,jlab->ijab', e['response3'], t2))
    s2 += pm_ab(np.einsum('ad,ijbd->ijab', e['response4'], t2))
    return s0, s1, s2


def paper_sigma_full(r1, r2, g, eris):
    s0, s1, s2 = sigma_without_ladder(r1, r2, g, eris)
    s2 += .5 * np.einsum('ijcd,abcd->ijab', r2, g['w_abef'])
    return s0, s1, s2


def paper_sigma_cd(r1, r2, g, eris, coefficients, chol_ao):
    s0, s1, s2 = sigma_without_ladder(r1, r2, g, eris)
    o = r1.shape[0]
    response_ao = ao_ladder(r2, coefficients, chol_ao)
    cv = coefficients[:, o:].conj()
    co = coefficients[:, :o].conj()
    projected = .5 * np.einsum('ijuv,ua->ijva', response_ao, cv)
    projected = np.einsum('ijva,vb->ijab', projected, cv)
    s2 += projected
    ao_virtual = np.einsum('ijuv,ua->ijva', response_ao, cv)
    ao_am = np.einsum('ijva,vm->ijam', ao_virtual, co)
    s2 -= .5 * pm_ab(np.einsum('mb,ijam->ijab', g['t1'], ao_am))
    response_oovv = np.einsum('ijef,mnef->ijmn', r2, eris.oovv)
    s2 += .25 * np.einsum('mnab,ijmn->ijab', g['tau'], response_oovv)
    return s0, s1, s2
