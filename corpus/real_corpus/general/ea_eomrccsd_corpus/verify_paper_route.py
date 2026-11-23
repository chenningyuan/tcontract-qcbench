#!/usr/bin/env python3
"""Non-DF EOM-EA-CCSD sigma route from Nooijen-Bartlett Eqs. (37)-(38).

The 13 binary contractions are the closed-shell spatial-orbital sigma1/sigma2
terms.  U and W are the similarity-transformed Hamiltonian matrix elements
(Eqs. 26 and 35 of the paper); they are inputs, not rebuilt here.  The
reference is PySCF's conventional-ERI RHF EOM-EA matvec on the same ``imds``.
"""
import json
import os
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
TMP = BASE / '.tmp'
TMP.mkdir(exist_ok=True)
os.environ['PYSCF_TMPDIR'] = str(TMP)
os.environ['TMPDIR'] = str(TMP)

import pyscf
from pyscf import gto, lib, scf
from pyscf.cc import ccsd, eom_rccsd
lib.param.TMPDIR = str(TMP)


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def paper_sigma(r1, r2, imds):
    """Nooijen-Bartlett (1995) Eqs. (37)-(38), closed-shell spatial."""
    # Eq. (37)
    s1 = np.einsum('ac,c->a', imds.Lvv, r1)
    s1 += np.einsum('ld,lad->a', imds.Fov,
                    2.0 * r2 - r2.transpose(0, 2, 1))
    s1 += np.einsum('alcd,lcd->a',
                    2.0 * imds.Wvovv - imds.Wvovv.transpose(0, 1, 3, 2),
                    r2)

    # Eq. (38)
    s2 = np.einsum('abcj,c->jab', imds.Wvvvo, r1)
    s2 += np.einsum('ac,jcb->jab', imds.Lvv, r2)
    s2 += np.einsum('bd,jad->jab', imds.Lvv, r2)
    s2 -= np.einsum('lj,lab->jab', imds.Loo, r2)
    s2 += np.einsum('lbdj,lad->jab',
                    2.0 * imds.Wovvo - imds.Wovov.transpose(0, 1, 3, 2),
                    r2)
    s2 -= np.einsum('lajc,lcb->jab', imds.Wovov, r2)
    s2 -= np.einsum('lbcj,lca->jab', imds.Wovvo, r2)
    s2 += np.einsum('abcd,jcd->jab', imds.Wvvvv, r2)
    t3 = np.einsum('klcd,lcd->k',
                   2.0 * imds.Woovv - imds.Woovv.transpose(0, 1, 3, 2),
                   r2)
    s2 -= np.einsum('k,kjab->jab', t3, imds.t2)
    return s1, s2


def evaluate(eom, imds, r1, r2):
    paper1, paper2 = paper_sigma(r1, r2, imds)
    vec = eom.amplitudes_to_vector(r1, r2)
    ref = eom.matvec(vec, imds=imds)
    ref1, ref2 = eom.vector_to_amplitudes(ref, eom.nmo, eom.nocc)
    return maxdiff(paper1, ref1), maxdiff(paper2, ref2)


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', unit='Angstrom', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    cc = ccsd.RCCSD(mf).run(conv_tol=1e-11)
    eris = cc.ao2mo()
    eom = eom_rccsd.EOMEA(cc)
    imds = eom.make_imds(eris)

    nocc, nvir = cc.nocc, cc.nmo - cc.nocc
    rng = np.random.default_rng(20261109)
    r1 = 0.05 * rng.standard_normal(nvir)
    r2 = 0.05 * rng.standard_normal((nocc, nvir, nvir))
    r2 = 0.5 * (r2 + r2.transpose(0, 2, 1))

    result = {
        'pyscf': pyscf.__version__,
        'papers': [
            'Nooijen and Bartlett, JCP 102, 3629 (1995), '
            'Eqs. (37)-(38), DOI 10.1063/1.468592',
        ],
        'system': ('H2O/cc-pVDZ conventional four-index ERIs; '
                   'closed-shell spatial EOM-EA route from Nooijen-Bartlett'),
        'dimensions': {
            'o_spatial': int(nocc),
            'v_spatial': int(nvir),
        },
        'corpus_cases': 13,
        'retained_binary_ri_required': False,
        'verification_fixture_uses_df': False,
        'source_conventions': {
            'U': ('U_ac, U_l^d, U_lj are the effective one-body matrix '
                  'elements (PySCF Lvv/Fov/Loo); U_l^d is the occupied-virtual '
                  'block printed as U_ld in Eq. (37).'),
            'W': ('W_alcd, W_abcj, W_lbdj, W_alcj, W_bljc, W_abcd, '
                  'W_klcd are effective two-body matrix elements; the '
                  'parenthesized direct/exchange combinations are summed '
                  'before the contraction.'),
            'T3': ('T3_k = sum_lcd (2 W_klcd - W_kldc) s_l^cd; '
                   'sigma2 subtracts sum_k T3_k t_kj^ab.'),
        },
        'scope': ('Thirteen canonical non-DF EOM-EA binaries from '
                  'Nooijen-Bartlett Eqs. (37)-(38): closed-shell spatial '
                  'sigma1/sigma2 and the T3 response intermediate. No RI/DF '
                  'factor, auxiliary index, or DF tensor is used.'),
    }
    result['sigma1_maxdiff'], result['sigma2_maxdiff'] = evaluate(
        eom, imds, r1, r2)
    for label, trial1, trial2 in (
            ('singles_only', r1, np.zeros_like(r2)),
            ('doubles_only', np.zeros_like(r1), r2)):
        s1_err, s2_err = evaluate(eom, imds, trial1, trial2)
        result[f'{label}_sigma1_maxdiff'] = s1_err
        result[f'{label}_sigma2_maxdiff'] = s2_err
    result['passed'] = all(value < 1e-10 for key, value in result.items()
                           if key.endswith('_maxdiff'))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
