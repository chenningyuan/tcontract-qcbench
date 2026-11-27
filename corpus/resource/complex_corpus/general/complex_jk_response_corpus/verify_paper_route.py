#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pyscf
from pyscf import dft, gto, scf
from pyscf.scf import paper_jk_response

BASE = Path(__file__).resolve().parent


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def jk_response(method, density):
    assert method.jk_route == 'paper'
    vj, exchange = method.get_jk(method.mol, density, hermi=1)
    nao = method.mol.nao
    return vj[:nao, :nao], exchange


def evaluate(method, density, coulomb, exchange):
    nao = coulomb.shape[0]
    ref_j, ref_k = method.get_jk(method.mol, density, hermi=1)
    j_error = max(maxdiff(coulomb, ref_j[:nao, :nao]),
                  maxdiff(coulomb, ref_j[nao:, nao:]))
    j_offdiag = max(maxdiff(ref_j[:nao, nao:], 0),
                    maxdiff(ref_j[nao:, :nao], 0))
    return {
        'coulomb_maxdiff': j_error,
        'coulomb_offdiagonal_maxabs': j_offdiag,
        'exchange_maxdiff': maxdiff(exchange, ref_k),
    }


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    nao = mol.nao
    rng = np.random.default_rng(20261105)
    z = rng.standard_normal((2 * nao, 2 * nao))
    z = z + 1j * rng.standard_normal((2 * nao, 2 * nao))
    density = z + z.conj().T

    ghf = scf.GHF(mol)
    route_ghf = scf.GHF(mol)
    route_ghf.jk_route = 'paper'
    coulomb, exchange = jk_response(route_ghf, density)
    ghf_errors = evaluate(ghf, density, coulomb, exchange)
    ghf_response = np.block([[coulomb - exchange[:nao, :nao], -exchange[:nao, nao:]],
                             [-exchange[nao:, :nao], coulomb - exchange[nao:, nao:]]])
    _, ref_k = ghf.get_jk(mol, density, hermi=1)
    ref_j, _ = ghf.get_jk(mol, density, hermi=1)
    ref_ghf_response = np.block([[ref_j[:nao, :nao] - ref_k[:nao, :nao], -ref_k[:nao, nao:]],
                                 [-ref_k[nao:, :nao], ref_j[nao:, nao:] - ref_k[nao:, nao:]]])

    gks = dft.GKS(mol, xc='b3lyp')
    route_gks = dft.GKS(mol, xc='b3lyp')
    route_gks.jk_route = 'paper'
    coulomb_gks, exchange_gks = jk_response(route_gks, density)
    gks_errors = evaluate(gks, density, coulomb_gks, exchange_gks)
    hybrid = gks._numint.rsh_and_hybrid_coeff(gks.xc, mol.spin)[2]
    ref_j_gks, ref_k_gks = gks.get_jk(mol, density, hermi=1)
    gks_response = np.block([[coulomb_gks - hybrid * exchange_gks[:nao, :nao],
                              -hybrid * exchange_gks[:nao, nao:]],
                             [-hybrid * exchange_gks[nao:, :nao],
                              coulomb_gks - hybrid * exchange_gks[nao:, nao:]]])
    ref_gks_response = np.block([[ref_j_gks[:nao, :nao] - hybrid * ref_k_gks[:nao, :nao],
                                  -hybrid * ref_k_gks[:nao, nao:]],
                                 [-hybrid * ref_k_gks[nao:, :nao],
                                  ref_j_gks[nao:, nao:] - hybrid * ref_k_gks[nao:, nao:]]])

    result = {
        'pyscf': pyscf.__version__,
        'route': paper_jk_response.ROUTE,
        'system': 'H2O/cc-pVDZ with a general complex Hermitian spinor response matrix',
        'dimensions': {'nao': nao, 'nso': 2 * nao},
        'ghf_coulomb_maxdiff': ghf_errors['coulomb_maxdiff'],
        'ghf_coulomb_offdiagonal_maxabs': ghf_errors['coulomb_offdiagonal_maxabs'],
        'ghf_exchange_maxdiff': ghf_errors['exchange_maxdiff'],
        'ghf_response_maxdiff': maxdiff(ghf_response, ref_ghf_response),
        'gks_coulomb_maxdiff': gks_errors['coulomb_maxdiff'],
        'gks_exchange_maxdiff': gks_errors['exchange_maxdiff'],
        'gks_hybrid_hf_part_maxdiff': maxdiff(gks_response, ref_gks_response),
        'density_convention': 'Coulomb uses Re(P_aa+P_bb); exchange evaluates full complex aa, bb, ab, and ba blocks independently.',
        'scope': 'DEFK2021 Eqs. (15a)-(15b) at general perturbation order N; direct AO J/K response only, with no DF factorization, orbital transforms, response solver, derivative integrals, or XC kernel.',
        'full_gks_verified': False,
    }
    result['passed'] = all(value < 1e-10 for key, value in result.items()
                           if key.startswith(('ghf_', 'gks_')) and key.endswith('maxdiff'))
    result['passed'] = result['passed'] and result['ghf_coulomb_offdiagonal_maxabs'] < 1e-10
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
