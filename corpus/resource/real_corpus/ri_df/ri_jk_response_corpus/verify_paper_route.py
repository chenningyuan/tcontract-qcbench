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
import scipy.linalg
from pyscf import ao2mo, gto, lib, scf
from pyscf.df.grad import rhf as df_rhf_grad

sys.path.insert(0, str(BASE))
from response_common import ri_j_fit, ri_j_matrix, ri_k_aux, ri_k_matrix
lib.param.TMPDIR = str(TMP)


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def make_mo_ri():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', unit='Angstrom', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-JKFIT').run(conv_tol=1e-12)
    auxmol = mf.with_df.auxmol
    nao, naux = mol.nao, auxmol.nao
    nocc = int(np.count_nonzero(mf.mo_occ > 0))
    nvir = nao - nocc

    get_int3c = df_rhf_grad._int3c_wrapper(mol, auxmol, 'int3c2e', 's2ij')
    raw_puv = lib.unpack_tril(
        get_int3c((0, mol.nbas, 0, mol.nbas, 0, auxmol.nbas)).T)
    raw = raw_puv.transpose(1, 2, 0)                 # (mu,nu,P)
    metric = auxmol.intor('int2c2e', aosym='s1')     # V_PQ

    coeff = mf.mo_coeff
    co, cv = coeff[:, :nocc], coeff[:, nocc:]
    raw_oo = np.einsum('uvP,ui,vj->Pij', raw, co, co)
    raw_vv = np.einsum('uvP,ua,vb->Pab', raw, cv, cv)
    raw_ia = np.einsum('uvP,ui,va->Pia', raw, co, cv)

    vinv12 = scipy.linalg.fractional_matrix_power(metric, -0.5)
    raw_tilde_oo = np.einsum('Qij,QP->Pij', raw_oo, vinv12)
    raw_tilde_vv = np.einsum('Qab,QP->Pab', raw_vv, vinv12)
    return (mol, mf, metric, coeff, nocc, nvir,
            raw_ia, raw_tilde_oo, raw_tilde_vv)


def main():
    (mol, mf, metric, coeff, nocc, nvir,
     raw_ia, raw_tilde_oo, raw_tilde_vv) = make_mo_ri()
    rng = np.random.default_rng(20261109)
    q = rng.standard_normal((nocc, nvir))

    g = ri_j_fit(raw_ia, q)
    d = scipy.linalg.solve(metric, g, assume_a='pos')
    jq = ri_j_matrix(raw_ia, d)
    vinv = scipy.linalg.inv(metric)
    jref = np.einsum('Pia,PQ,Qjb,jb->ia', raw_ia, vinv, raw_ia, q)

    x = ri_k_aux(raw_tilde_vv, q)
    kq = ri_k_matrix(raw_tilde_oo, x)
    kref = -np.einsum('Pij,Pab,jb->ia', raw_tilde_oo, raw_tilde_vv, q)

    eri = ao2mo.restore(1, ao2mo.full(mol, coeff), mol.nao)
    o, v = slice(0, nocc), slice(nocc, mol.nao)
    jexact = np.einsum('iajb,jb->ia', eri[o, v, o, v], q)
    kexact = -np.einsum('ijab,jb->ia', eri[o, o, v, v], q)

    result = {
        'pyscf': '2.14.0',
        'paper': 'F. Neese and G. Olbrich, Chem. Phys. Lett. 362, 170 (2002)',
        'doi': '10.1016/S0009-2614(02)01053-9',
        'paper_url': 'https://doi.org/10.1016/S0009-2614(02)01053-9',
        'system': 'H2O/cc-pVDZ with cc-pVDZ-JKFIT',
        'dimensions': {'nao': int(mol.nao), 'o': int(nocc), 'v': int(nvir),
                       'naux': int(metric.shape[0])},
        'mo_basis': True,
        'occupied_virtual_block_only': True,
        'jq_kq_only': True,
        'j_matrix_vs_direct': maxdiff(jq, jref),
        'k_matrix_vs_direct': maxdiff(kq, kref),
        'j_df_vs_exact_mo': maxdiff(jq, jexact),
        'k_df_vs_exact_mo': maxdiff(kq, kexact),
        'scope': 'MO RI-J/K response kernels J[Q], K[Q] (Neese Eqs. 23-24, '
                 '30-31) for the occupied-virtual block Q_jb -> ia. The metric '
                 'solve, V^{-1/2} transform, XC kernel, Fock terms, and '
                 'response solver are outside this binary corpus.',
        'passed': bool(maxdiff(jq, jref) < 1e-10
                       and maxdiff(kq, kref) < 1e-10),
    }
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
