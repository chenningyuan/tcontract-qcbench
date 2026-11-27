#!/usr/bin/env python3
import json
import os
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
TMP = BASE / '.tmp'
TMP.mkdir(exist_ok=True)
os.environ['PYSCF_TMPDIR'] = str(TMP)
os.environ['TMPDIR'] = str(TMP)

import numpy as np
from pyscf import gto, lib, scf
from pyscf.cc import addons, dfccsd, eom_gccsd, gccsd
lib.param.TMPDIR = str(TMP)

sys.path.insert(0, str(BASE))
from reference_setup import make_reference_eris, reference_inputs


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def pm_ij(x):
    return x - x.transpose(1, 0, 2)


def eom_intermediates(r1, r2, g, eris):
    t1 = g['t1']
    # I6_klic = <kl||ic> - sum_d t_i^d <kl||cd>   (Table C.2)
    i6 = eris.ooov - np.einsum('id,klcd->klic', t1, eris.oovv)
    # T4_a = +1/2 sum_klb r_kl^b <kl||ab>.  Table C.3 prints a leading
    # minus; that printed sign is inconsistent with the standard
    # EOM-IP-CCSD sigma and with PySCF's ipccsd_matvec.  The corpus keeps
    # the validated +1/2 and records the discrepancy in CORPUS.md.
    t4 = 0.5 * np.einsum('klab,klb->a', eris.oovv, r2)
    return {'i6': i6, 't4': t4}


def paper_sigma(r1, r2, g, eris):
    """Table C.1 right sigma, R3 = 0, with the Table C.2 intermediates."""
    e = eom_intermediates(r1, r2, g, eris)
    t2 = g['t2']
    # sigma_i = -sum_j F_ij r_j + sum_jb r_ij^b F_jb
    #           + (1/2) sum_jkb r_jk^b I6_kjib
    s1 = -np.einsum('ij,j->i', g['fij'], r1)
    s1 += np.einsum('jb,ijb->i', g['fia'], r2)
    s1 += 0.5 * np.einsum('kjib,jkb->i', e['i6'], r2)

    # sigma_ij^a = +sum_k r_k I2_ijka + P(ij) sum_k r_jk^a F_ik
    #              + sum_b r_ij^b F_ab - P(ij) sum_kb r_ik^b I1_jbka
    #              + sum_kl r_kl^a I4_ijkl + sum_b T4_b t_ij^ab
    s2 = np.einsum('ijka,k->ija', g['i2'], r1)
    s2 += pm_ij(np.einsum('jka,ik->ija', r2, g['fij']))
    s2 += np.einsum('ijb,ab->ija', r2, g['fab'])
    s2 -= pm_ij(np.einsum('jbka,ikb->ija', g['i1'], r2))
    s2 += np.einsum('ijkl,kla->ija', g['i4'], r2)
    s2 += np.einsum('ijab,b->ija', t2, e['t4'])
    return s1, s2


def evaluate(eom, imds, r1, r2, g, eris):
    paper_r2 = r2.transpose(1,0,2)
    s1, s2 = paper_sigma(r1, paper_r2, g, eris)
    ref_vector = eom.matvec(eom.amplitudes_to_vector(r1, r2), imds=imds)
    ref1, ref2 = eom.vector_to_amplitudes(ref_vector, eom.nmo, eom.nocc)
    return maxdiff(s1, ref1), maxdiff(s2.transpose(1,0,2), ref2)


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', unit='Angstrom', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-RI').run(conv_tol=1e-12)
    cc = dfccsd.RCCSD(mf).run(conv_tol=1e-11)
    eris = cc.ao2mo()
    nocc, nvir = cc.nocc, cc.nmo - cc.nocc
    no, nv = 2 * nocc, 2 * nvir
    orbspin = np.tile([0, 1], cc.nmo)
    t1 = addons.spatial2spin(cc.t1, orbspin)
    t2 = addons.spatial2spin(cc.t2, orbspin)
    phys = make_reference_eris(cc, eris)
    g = reference_inputs(t1, t2, phys)
    gcc = gccsd.GCCSD(scf.addons.convert_to_ghf(mf))
    gcc.t1, gcc.t2 = t1, t2
    eom = eom_gccsd.EOMIP(gcc)
    imds = eom.make_imds(eris=phys)
    rng = np.random.default_rng(20261031)
    r1 = 0.05 * rng.standard_normal(no)
    r2 = 0.05 * rng.standard_normal((no, no, nv))
    r2 = 0.5 * (r2 - r2.transpose(1,0,2))
    result = {
        'pyscf': '2.14.0',
        'paper': 'P. A. Pieniazek, Electronic Structure and Spectroscopy of Radicals in the Gas and Condensed Phases, PhD dissertation, University of Southern California (2008), Tables C.1-C.3',
        'paper_url': 'https://iopenshell.usc.edu/people/',
        'related_article': 'Pieniazek, Bradforth, and Krylov, JCP 129, 074104 (2008), DOI 10.1063/1.2969107 (context only; does not print Tables C.1-C.3)',
        'related_doi': '10.1063/1.2969107',
        'system': 'H2O/cc-pVDZ with the existing DF tensor fixture; conventional EOM-IP equations; Table C.2 intermediates built explicitly',
        'dimensions': {'o_spatial': int(nocc), 'v_spatial': int(nvir),
                       'o_spin_orbital': int(no), 'v_spin_orbital': int(nv),
                       'naux': int(cc.with_df.get_naoaux())},
        'corpus_cases': 11,
        'retained_binary_ri_required': False,
        'verification_fixture_uses_df': True,
    }
    result['sigma1_maxdiff'], result['sigma2_maxdiff'] = evaluate(
        eom, imds, r1, r2, g, phys)
    for label, trial1, trial2 in (('singles_only', r1, np.zeros_like(r2)),
                                  ('doubles_only', np.zeros_like(r1), r2)):
        s1_error, s2_error = evaluate(eom, imds, trial1, trial2, g, phys)
        result[f'{label}_sigma1_maxdiff'] = s1_error
        result[f'{label}_sigma2_maxdiff'] = s2_error
    result['paper_route'] = (
        'Pieniazek thesis Tables C.1-C.3: right sigma with R3=0.  '
        'The R-independent Table C.2 '
        'intermediates F_ij, F_ia, F_ab, I1, I2, I4 are built explicitly from '
        't1, t2 and the ERIs; I6 and T4 are built from Table C.2/C.3.')
    result['paper_intermediate_mapping'] = {
        'F_ij': 'F_ij = Foo_ji',
        'F_ia': 'F_ia = Fov',
        'F_ab': 'F_ab = Fvv',
        'I1': 'I1_iajb (Table C.2) = -W_mbej[j,b,a,i]; the corpus case uses I1_jbka = -W_kabj',
        'I2': 'I2_ijka (Table C.2) = -W_kaij',
        'I4': 'I4_ijkl (Table C.2) = (1/2) W_klij',
    }
    result['r2_convention'] = ('Paper R2 occupied-pair order is reversed relative to PySCF; '
                               'input and sigma2 output are permuted outside the binaries.')
    result['source_conventions'] = {
        'I1': 'Table C.1 prints -P_ij sum r I1.  The Table C.2 I1 is the negative of PySCF W_mbej (I1_jbka = -W_kabj), so the -P_ij sign is used unchanged.',
        'I2': 'Table C.1 prints +sum_k r_k I2_ijka.  The Table C.2 I2 is the negative of PySCF W_kaij, so the + sign is used unchanged.',
        'I4': 'Table C.1 prints +sum_kl I4_ijkl r_kl^a with no external 1/2.  The 1/2 belongs inside the Table C.2 I4 definition.',
        'T4': 'Table C.3 prints -1/2 sum_klb r_kl^b <kl||ab>; the validated standard/PySCF sign with this index order is +1/2.',
        'sigma2_wovvo': 'The printed -P_ij is used as printed with the Table C.2 I1; no sign correction is applied.',
    }
    result['source_sign_discrepancies'] = {
        'T4': ('Table C.3 prints a leading minus in T4.  That sign is the negative '
               'of the standard EOM-IP-CCSD T4 and of PySCF ipccsd_matvec.  The '
               'corpus uses +1/2 so that the T4 intermediate and the sigma2.t4 '
               'case stay mutually consistent.  The analogous E2013 Table III '
               'T(4) intermediate is printed with a plus.  The source '
               'discrepancy is recorded here and in CORPUS.md.'),
    }
    result['ecc_scalar_shift_omitted'] = (
        'The -E_CC r_i and -E_CC r_ij^a terms in Table C.1 are scalar shifts, '
        'not two-input contractions.  The verifier compares Hbar R (the same '
        'quantity as PySCF matvec) and the case list contains only the binary '
        'contractions.')
    result['non_ip_terms_excluded'] = (
        'R3 (3h2p) blocks H_ST/H_DT/H_TS/H_TD/H_TT and sigma3, the '
        'left-vector/density/xi equations of Tables C.4-C.7, and all EA/EE '
        'equations.  Only the R3=0 right-sigma EOM-IP-CCSD terms are retained.')
    result['scope'] = ('Eleven canonical conventional-ERI EOM-IP-CCSD binaries: I6, T4, '
                       'sigma1 and sigma2.  No R3/CC(2,3) term and no RI contraction '
                       'is retained; the existing DF tensor fixture is only a numerical '
                       'convenience.')
    result['passed'] = all(value < 1e-10 for key, value in result.items()
                           if key.endswith('_maxdiff'))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
