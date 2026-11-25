#!/usr/bin/env python3
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent
TMP = BASE / '.tmp'
TMP.mkdir(exist_ok=True)
os.environ['PYSCF_TMPDIR'] = str(TMP)
os.environ['TMPDIR'] = str(TMP)

import numpy as np
import scipy.linalg
from pyscf import df, gto, lib, scf
lib.param.TMPDIR = str(TMP)
from pyscf.df.grad import rhf as df_rhf_grad
from pyscf.grad import rhf as rhf_grad


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def ao_df_factors(mf):
    mol = mf.mol
    auxmol = mf.with_df.auxmol
    if auxmol is None:
        auxmol = df.addons.make_auxmol(mf.with_df.mol, mf.with_df.auxbasis)
    nao, naux = mol.nao, auxmol.nao
    get_int3c = df_rhf_grad._int3c_wrapper(mol, auxmol, 'int3c2e', 's2ij')
    raw = lib.unpack_tril(get_int3c((0, mol.nbas, 0, mol.nbas, 0, auxmol.nbas)).T)
    assert raw.shape == (naux, nao, nao)
    metric = auxmol.intor('int2c2e', aosym='s1')
    chol = scipy.linalg.cholesky(metric, lower=True)
    al = scipy.linalg.inv(chol).T
    b = np.einsum('uvQ,QP->uvP', raw.transpose(1, 2, 0), al)
    return raw, al, b


def gradient_tensors(mf):
    """Build the 13 gradient-stage tensors.

    The energy-stage contractions `df.factor` (`uvQ,QP->uvP`),
    `density.occupied` (`ui,vi->uv`), `coulomb.aux_density` (`uvP,uv->P`),
    and `exchange.occupied_transform` (`uvP,vi->iuP`) are prerequisites whose
    corpus rows live in `../ri_rhf_corpus`.
    """
    mol = mf.mol
    nocc = np.count_nonzero(mf.mo_occ > 0)
    coeff = np.asarray(mf.mo_coeff)[:, :nocc]
    raw, al, b = ao_df_factors(mf)
    density = 2 * np.einsum('ui,vi->uv', coeff, coeff)
    aux_density = np.einsum('uvP,uv->P', b, density)
    occupied_b = np.einsum('uvP,vi->iuP', b, coeff)
    weighted_density = 2 * np.einsum(
        'ui,vi->uv', coeff * np.asarray(mf.mo_energy)[:nocc], coeff)
    aux_l = np.einsum('Q,PQ->P', aux_density, al)
    pair_b = np.einsum('iuP,uj->ijP', occupied_b, coeff)
    aux_x = np.einsum('PQ,ijQ->ijP', al, pair_b)
    aux_y = (np.einsum('uv,P->uvP', density, aux_l)
             - 2 * np.einsum('ui,ivP->uvP', coeff,
                             np.einsum('ijP,vj->ivP', aux_x, coeff)))
    aux_z = (np.einsum('P,Q->PQ', aux_l, aux_l)
             - 2 * np.einsum('ijP,ijQ->PQ', aux_x, aux_x))
    return {
        'density': density, 'weighted_density': weighted_density,
        'aux_y': aux_y, 'aux_z': aux_z,
    }


def paper_gradient(mf, tensors):
    mol = mf.mol
    auxmol = mf.with_df.auxmol
    if auxmol is None:
        auxmol = df.addons.make_auxmol(mf.with_df.mol, mf.with_df.auxbasis)
    grad = mf.nuc_grad_method()
    hcore_deriv = grad.hcore_generator(mol)
    overlap_deriv = grad.get_ovlp(mol)
    get_int3c_ip1 = df_rhf_grad._int3c_wrapper(mol, auxmol, 'int3c2e_ip1', 's1')
    get_int3c_ip2 = df_rhf_grad._int3c_wrapper(mol, auxmol, 'int3c2e_ip2', 's1')
    shells = (0, mol.nbas, 0, mol.nbas, 0, auxmol.nbas)
    int3c_ao = get_int3c_ip1(shells).transpose(0, 3, 2, 1)
    int3c_aux = get_int3c_ip2(shells).transpose(0, 3, 1, 2)
    assert int3c_aux.shape == (3, auxmol.nao, mol.nao, mol.nao)
    int2c_e1 = auxmol.intor('int2c2e_ip1', aosym='s1')
    ao_slices = mol.aoslice_by_atom()[:, 2:]
    aux_slices = auxmol.aoslice_by_atom()[:, 2:]
    gradient = np.zeros((mol.natm, 3))
    for atom, ((p0, p1), (q0, q1)) in enumerate(zip(ao_slices, aux_slices)):
        h1 = hcore_deriv(atom)
        gradient[atom] += np.einsum('xuv,uv->x', h1, tensors['density'])
        gradient[atom] -= 2 * np.einsum(
            'xuv,uv->x', overlap_deriv[:, p0:p1], tensors['weighted_density'][p0:p1])
        gradient[atom] -= 2 * np.einsum(
            'xpij,ijp->x', int3c_ao[:, :, :, p0:p1], tensors['aux_y'][:, p0:p1])
        gradient[atom] -= np.einsum(
            'xpij,ijp->x', int3c_aux[:, q0:q1], tensors['aux_y'][:, :, q0:q1])
        gradient[atom] += np.einsum(
            'xpq,pq->x', int2c_e1[:, q0:q1], tensors['aux_z'][q0:q1])
    return gradient


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-JKFIT').run(conv_tol=1e-12)
    tensors = gradient_tensors(mf)
    paper_de = paper_gradient(mf, tensors)
    ref_de = rhf_grad.grad_elec(mf.nuc_grad_method())
    result = {
        'pyscf': '2.14.0',
        'system': 'H2O/cc-pVDZ with cc-pVDZ-JKFIT',
        'scope': 'analytic-gradient contractions; the factorized Y/Z contractions are Eqs. (34)/(35), not Eq. (19); energy contractions in ../ri_rhf_corpus',
        'dimensions': {
            'nao': int(mol.nao),
            'nocc': int(np.count_nonzero(mf.mo_occ > 0)),
            'naux': int(mf.with_df.get_naoaux()),
        },
        'gradient_maxdiff': maxdiff(paper_de, ref_de),
        'paper_gradient': paper_de.tolist(),
        'pyscf_gradient': ref_de.tolist(),
        'gradient_status': 'verified_with_documented_source_normalization_correction',
        'source_normalization': 'Contractions from Eqs. (34)/(35); exchange normalization derived from Eqs. (19)/(29) with D=2CC; see CORPUS.md for the inconsistency in printed Eqs. (30), (34), and (35).',
        'source_note': 'Eq. (19) is the general gradient expression and does not print the C*X*C or X*X contractions; those are Eqs. (34) and (35).',
        'packing': 'No packed indices; all rows are full-index contractions. The triangular A_L is implementation sparsity only.',
    }
    result['gradient_checks_passed'] = result['gradient_maxdiff'] < 1e-9
    result['passed'] = result['gradient_checks_passed']
    output = Path(__file__).with_name('validation.json')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
