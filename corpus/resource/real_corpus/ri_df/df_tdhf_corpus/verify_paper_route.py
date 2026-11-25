#!/usr/bin/env python3
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg
from pyscf import dft, gto, scf
from pyscf.tdscf import rhf as td_rhf

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
from response_common import (ao_df_factors, half_transform, mk_response,
                             response_density, rpa_b_response)


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def tda_solve_based(vector, orbo, orbv, eo, ev, raw, metric):
    """Singlet TDA response with V^{-1} applied by linear solve instead of an
    explicit inverse. Identical printed binaries to mk_response."""
    half = half_transform(vector, orbv)
    density = response_density(half, orbo)
    xq = np.einsum('uvQ,uv->Q', raw, density)
    yp = scipy.linalg.solve(metric, xq, assume_a='pos')
    z = np.einsum('P,rsP->rs', yp, raw)
    s = np.einsum('ui,uvP->ivP', orbo, raw)
    t = np.einsum('vj,ivP->ijP', orbo, s)
    x = scipy.linalg.solve(metric, t.reshape(-1, t.shape[-1]).T, assume_a='pos').T.reshape(t.shape)
    y = np.einsum('rsQ,sj->rjQ', raw, half)
    w = np.einsum('ijQ,rjQ->ri', x, y)
    zt = np.einsum('si,rs->ri', orbo, z)
    sigma = np.einsum('ra,ri->ia', orbv, 2 * zt - w)
    return (sigma + np.einsum('ab,ib->ia', np.diag(ev), vector)
            - np.einsum('ij,ja->ia', np.diag(eo), vector))


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', unit='Angstrom', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-JKFIT').run(conv_tol=1e-12)
    nocc = int(np.count_nonzero(mf.mo_occ > 0))
    nvir = mol.nao - nocc
    orbo, orbv = mf.mo_coeff[:, :nocc], mf.mo_coeff[:, nocc:]
    eo, ev = mf.mo_energy[:nocc], mf.mo_energy[nocc:]
    raw, metric = ao_df_factors(mf)
    chol = scipy.linalg.cholesky(metric, lower=True)
    al = scipy.linalg.inv(chol).T
    vinv = al @ al.T
    rng = np.random.default_rng(20261027)
    r = rng.standard_normal((nocc, nvir))
    result = {'pyscf': '2.14.0',
              'system': 'H2O/cc-pVDZ with cc-pVDZ-JKFIT',
              'route': 'Mester-Kallay 2019 Table 1 (plus TDHF B-block modification)',
              'dimensions': {'nao': mol.nao, 'nocc': nocc, 'nvir': nvir,
                             'naux': int(mf.with_df.get_naoaux())}}

    references = {}
    for singlet, coulomb_factor in ((True, 1), (False, 0)):
        reference_op, _ = td_rhf.gen_tda_operation(mf, singlet=singlet)
        reference = reference_op(r.ravel()).reshape(nocc, nvir)
        references[singlet] = reference
        computed = mk_response(r, orbo, orbv, eo, ev, raw, vinv,
                               coulomb_factor=coulomb_factor)
        result[f'tda_{"singlet" if singlet else "triplet"}_maxdiff'] = maxdiff(computed, reference)
    computed_solve = tda_solve_based(r, orbo, orbv, eo, ev, raw, metric)
    result['tda_singlet_solve_maxdiff'] = maxdiff(computed_solve, references[True])

    x = 0.1 * rng.standard_normal((nocc, nvir))
    y = 0.1 * rng.standard_normal((nocc, nvir))
    full_op, _ = td_rhf.gen_tdhf_operation(mf, singlet=True)
    reference = full_op(np.concatenate((x.ravel(), y.ravel()))).ravel()
    ref_top = reference[:nocc*nvir].reshape(nocc, nvir)
    ref_bottom = -reference[nocc*nvir:].reshape(nocc, nvir)
    top = (mk_response(x, orbo, orbv, eo, ev, raw, vinv)
           + rpa_b_response(y, orbo, orbv, raw, vinv))
    bottom = (mk_response(y, orbo, orbv, eo, ev, raw, vinv)
              + rpa_b_response(x, orbo, orbv, raw, vinv))
    result['rpa_maxdiff'] = max(maxdiff(top, ref_top), maxdiff(bottom, ref_bottom))
    reference_b = full_op(np.concatenate((np.zeros(x.size), y.ravel()))).ravel()[:x.size]
    computed_b = rpa_b_response(y, orbo, orbv, raw, vinv)
    result['casida_B_maxdiff'] = maxdiff(computed_b, reference_b.reshape(nocc, nvir))

    ks = dft.RKS(mol)
    ks.xc = 'b3lyp'
    ks.grids.level = 0
    ks = ks.density_fit(auxbasis='cc-pVDZ-JKFIT').run(conv_tol=1e-11)
    orbo_ks, orbv_ks = ks.mo_coeff[:, :nocc], ks.mo_coeff[:, nocc:]
    eo_ks, ev_ks = ks.mo_energy[:nocc], ks.mo_energy[nocc:]
    raw_ks, metric_ks = ao_df_factors(ks)
    chol_ks = scipy.linalg.cholesky(metric_ks, lower=True)
    al_ks = scipy.linalg.inv(chol_ks).T
    vinv_ks = al_ks @ al_ks.T
    density = 2 * response_density(half_transform(r, orbv_ks), orbo_ks).T
    ref_j, ref_k = ks.get_jk(mol, density, hermi=0)
    hybrid = ks._numint.rsh_and_hybrid_coeff(ks.xc, mol.spin)[2]
    computed = mk_response(r, orbo_ks, orbv_ks, eo_ks, ev_ks, raw_ks, vinv_ks,
                           exchange_factor=hybrid, with_fock=False)
    reference = orbo_ks.T @ (ref_j - 0.5 * hybrid * ref_k).T @ orbv_ks
    result['hybrid_tddft_hf_part_maxdiff'] = maxdiff(computed, reference)
    result['tdhf_full_rpa_verified'] = result['rpa_maxdiff'] < 1e-10
    result['cis_tda_verified'] = result['tda_singlet_maxdiff'] < 1e-10
    result['tddft_scope'] = 'DF Hartree and exact-exchange response only; XC-kernel quadrature is excluded.'
    result['full_tddft_verified'] = False
    numeric = [value for key, value in result.items() if key.endswith('_maxdiff')]
    result['passed'] = all(value < 1e-10 for value in numeric)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
