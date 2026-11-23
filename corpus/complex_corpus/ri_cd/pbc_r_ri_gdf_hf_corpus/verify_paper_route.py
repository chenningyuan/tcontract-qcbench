#!/usr/bin/env python3
import json
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff


def occupied_transform(factors, coeff):
    """Eq. (86a) occupied AO-to-MO transform; case table shared."""
    return np.einsum('Pvu,vi->Piu', factors, coeff.conj())


def paper_route(cell, mf, factors, kconserv):
    nkpts = len(mf.kpts)
    nocc = cell.nelectron // 2
    dm = np.empty_like(mf.mo_coeff)
    for k in range(nkpts):
        dm[k] = 2 * np.einsum('ui,vi->uv', mf.mo_coeff[k, :, :nocc],
                              mf.mo_coeff[k, :, :nocc].conj())
    rho = np.zeros(factors.shape[2], dtype=complex)
    for k in range(nkpts):
        rho += np.einsum('Puv,vu->P', factors[kconserv[k], k], dm[k]) / nkpts
    coulomb = np.stack([np.einsum('P,Puv->uv', rho, factors[k, k])
                        for k in range(nkpts)])
    exchange = np.zeros_like(dm)
    for k1 in range(nkpts):
        for k2 in range(nkpts):
            occ = occupied_transform(factors[k1, k2],
                                     mf.mo_coeff[k1, :, :nocc])
            exchange[k2] += 2 * np.einsum('Piu,Piv->uv', occ.conj(), occ) / nkpts
    hcore = mf.get_hcore()
    eh = sum(np.einsum('uv,vu->', dm[k], hcore[k]) for k in range(nkpts)) / nkpts
    ej = sum(np.einsum('uv,vu->', dm[k], coulomb[k])
             for k in range(nkpts)) / (2 * nkpts)
    ek = -sum(np.einsum('uv,vu->', dm[k], exchange[k])
              for k in range(nkpts)) / (2 * nkpts)
    return dm, coulomb, exchange, eh, ej, ek


def main():
    cell, mf, factors, kconserv = make_reference()
    dm, coulomb, exchange, eh, ej, ek = paper_route(cell, mf, factors, kconserv)
    reference_dm = mf.make_rdm1()
    reference_j, reference_k = mf.with_df.get_jk(reference_dm, hermi=1)
    reference_e = mf.energy_elec(dm_kpts=reference_dm,
                                 vhf_kpts=reference_j - reference_k)
    reference_total = cell.energy_nuc() + reference_e[0]
    result = {
        'pyscf': '2.14.0',
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'ao': cell.nao_nr(), 'o': cell.nelectron // 2,
                       'naux': factors.shape[2], 'nk': len(mf.kpts)},
        'max_abs_imag_mo_coeff': float(np.max(np.abs(mf.mo_coeff.imag))),
        'max_abs_imag_df_factor': float(np.max(np.abs(factors.imag))),
        'density_maxdiff': maxdiff(dm, reference_dm),
        'coulomb_maxdiff': maxdiff(coulomb, reference_j),
        'exchange_maxdiff': maxdiff(exchange, reference_k),
        'electronic_energy_absdiff': abs(complex(eh + ej + ek - reference_e[0])),
        'total_energy_absdiff': abs(complex(cell.energy_nuc() + eh + ej + ek
                                            - reference_total)),
        'two_electron_energy_absdiff': abs(complex(ej + ek - reference_e[1])),
        'scf_total_energy_difference_with_finite_size_correction': abs(complex(
            cell.energy_nuc() + eh + ej + ek - mf.e_tot)),
        'source_scope': 'Direct-k-space GDF-HF; no local-RI schedule, no XC quadrature',
    }
    result['passed'] = all(result[key] < 1e-9 for key in
                           ('density_maxdiff', 'coulomb_maxdiff', 'exchange_maxdiff',
                            'electronic_energy_absdiff', 'total_energy_absdiff',
                            'two_electron_energy_absdiff'))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
