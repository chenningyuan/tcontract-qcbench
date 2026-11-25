#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import scipy.linalg
from pyscf import df, gto, lib, scf
from pyscf.df.grad import rhf as df_rhf_grad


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


def paper_route(mf):
    mol = mf.mol
    nocc = np.count_nonzero(mf.mo_occ > 0)
    coeff = np.asarray(mf.mo_coeff)[:, :nocc]
    raw, al, b = ao_df_factors(mf)
    density = 2 * np.einsum('ui,vi->uv', coeff, coeff)
    aux_density = np.einsum('uvP,uv->P', b, density)
    coulomb = np.einsum('P,uvP->uv', aux_density, b)
    occupied_b = np.einsum('uvP,vi->iuP', b, coeff)
    exchange = -np.einsum('iuP,ivP->uv', occupied_b, occupied_b)
    return {
        'raw': raw, 'al': al, 'b': b, 'density': density,
        'aux_density': aux_density, 'coulomb': coulomb,
        'occupied_b': occupied_b, 'exchange': exchange,
    }


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pVDZ-JKFIT').run(conv_tol=1e-12)
    tensors = paper_route(mf)
    ref_j, ref_k = mf.get_jk()
    # The corrected exchange energy E_X = -sum_ijP (B_ij^P)^2 (main Eqs. (19)
    # and (29) differentiated with D=2CC) equals 0.5*sum_uv D_uv K_uv; the
    # occupied-pair transform `iuP,uj->ijP` is a gradient-stage contraction
    # catalogued in ../ri_rhf_gradient_corpus.
    two_electron = (0.5 * np.sum(tensors['aux_density'] ** 2)
                    + 0.5 * np.sum(tensors['density'] * tensors['exchange']))
    electronic = np.sum(tensors['density'] * mf.get_hcore()) + two_electron
    ref_electronic = mf.energy_elec()
    result = {
        'pyscf': '2.14.0',
        'system': 'H2O/cc-pVDZ with cc-pVDZ-JKFIT',
        'scope': 'energy contractions; analytic-gradient contractions in ../ri_rhf_gradient_corpus',
        'dimensions': {
            'nao': int(mol.nao),
            'nocc': int(np.count_nonzero(mf.mo_occ > 0)),
            'naux': int(mf.with_df.get_naoaux()),
        },
        'coulomb_maxdiff': maxdiff(tensors['coulomb'], ref_j),
        'exchange_maxdiff': maxdiff(tensors['exchange'], -0.5 * ref_k),
        'electronic_energy_maxdiff': maxdiff(electronic, ref_electronic[0]),
        'two_electron_maxdiff': maxdiff(two_electron, ref_electronic[1]),
        'energy_status': 'verified_with_documented_source_normalization_correction',
        'source_normalization': 'Derivative of main Eqs. (19) and (29) with D=2CC; see CORPUS.md for the inconsistency in printed Eq. (30).',
    }
    result['energy_checks_passed'] = all(
        result[key] < 1e-10 for key in ('coulomb_maxdiff', 'exchange_maxdiff',
                                       'electronic_energy_maxdiff', 'two_electron_maxdiff'))
    result['passed'] = result['energy_checks_passed']
    output = Path(__file__).with_name('validation.json')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
