#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path

import numpy as np
import pyscf
from pyscf import gto, scf
from pyscf.scf import paper_somf_cpscf

try:
    from pyscf.prop.gtensor import uhf as gtensor_uhf
except ImportError:
    gtensor_uhf = None

BASE = Path(__file__).resolve().parent
ALPHA = paper_somf_cpscf.ALPHA
GPRIME = paper_somf_cpscf.GPRIME
EXCHANGE_FRACTION = .2
ELECTRON_SPIN = .5
LAPLACE_POINTS = ((.13, .6), (.31, .4))


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def paper_record(filename, doi, title, pages, sha256, provenance):
    path = BASE / 'papers' / filename
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != sha256:
        raise ValueError(f'unexpected paper PDF: {filename}')
    return {
        'file': f'papers/{filename}', 'doi': doi, 'title': title,
        'pages_opened_with_pymupdf': pages, 'sha256': digest,
        'provenance': provenance,
    }


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='sto-3g', unit='Angstrom', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    nao = mol.nao_nr()
    nocc = int(np.count_nonzero(mf.mo_occ > 0))
    nvir = nao - nocc
    gsoc = mol.intor('int2e_p1vxp1', comp=3, aosym='s1').reshape(
        3, nao, nao, nao, nao).astype(np.complex128)
    density = mf.make_rdm1().astype(np.complex128)

    rng = np.random.default_rng(20261103)
    spin_response = .02 * (rng.standard_normal((nao, nao))
                           + 1j * rng.standard_normal((nao, nao)))
    response_density = .02 * (rng.standard_normal((nao, nao))
                              + 1j * rng.standard_normal((nao, nao)))
    response_density -= response_density.T
    h_bp = .02 * (rng.standard_normal((nao, nao))
                  + 1j * rng.standard_normal((nao, nao)))
    coefficients = mf.mo_coeff.astype(np.complex128).copy()
    q_occ, _ = np.linalg.qr(rng.standard_normal((nocc, nocc))
                            + 1j * rng.standard_normal((nocc, nocc)))
    q_vir, _ = np.linalg.qr(rng.standard_normal((nvir, nvir))
                            + 1j * rng.standard_normal((nvir, nvir)))
    coefficients[:, :nocc] = coefficients[:, :nocc] @ q_occ
    coefficients[:, nocc:] = coefficients[:, nocc:] @ q_vir

    route = paper_somf_cpscf.SOMFCPSCF(
        mf, mo_coeff=coefficients, exchange_fraction=EXCHANGE_FRACTION,
        electron_spin=ELECTRON_SPIN)
    evaluated = paper_somf_cpscf.paper_route(
        route, LAPLACE_POINTS, h_bp, response_density, spin_response)

    factor_j = -ALPHA**2 * GPRIME / 4
    factor_k = 3 * ALPHA**2 * GPRIME / 8
    raw_j = np.tensordot(gsoc, density, axes=([3, 4], [0, 1]))
    raw_k_first = np.tensordot(gsoc, density, axes=([2, 4], [0, 1]))
    raw_k_second = np.tensordot(gsoc, density, axes=([4, 1], [0, 1])).transpose(0, 2, 1)
    expected_j = factor_j * raw_j
    expected_k_first = factor_k * raw_k_first
    expected_k_second = factor_k * raw_k_second
    expected_response_k = EXCHANGE_FRACTION * mf.get_k(mol, response_density.T, hermi=0)
    expected_property = (-ALPHA * GPRIME / (4 * ELECTRON_SPIN)
                         * np.sum(spin_response * expected_j, axis=(1, 2)))

    expected_steps = []
    expected_laplace = np.zeros((nao, nao), dtype=np.complex128)
    eps_f = (mf.mo_energy[nocc - 1] + mf.mo_energy[nocc]) / 2
    for tau, weight in LAPLACE_POINTS:
        occupied_weights = np.exp((mf.mo_energy[:nocc] - eps_f) * tau)
        virtual_weights = np.exp(-(mf.mo_energy[nocc:] - eps_f) * tau)
        p = (coefficients[:, :nocc].conj() @ np.diag(occupied_weights)
             @ coefficients[:, :nocc].T)
        q = (coefficients[:, nocc:].conj() @ np.diag(virtual_weights)
             @ coefficients[:, nocc:].T)
        response_matrix = -h_bp + expected_response_k
        intermediate = q @ response_matrix
        response = intermediate @ p
        expected_steps.append((p, q, response_matrix, intermediate, response))
        expected_laplace += weight * response

    pseudo_occ_error = maxdiff(evaluated.steps[0].occupied_pseudo_density,
                               expected_steps[0][0])
    pseudo_vir_error = maxdiff(evaluated.steps[0].virtual_pseudo_density,
                               expected_steps[0][1])
    laplace_error = max(
        maxdiff(step.laplace_response, expected[4])
        for step, expected in zip(evaluated.steps, expected_steps))

    properties_error = None
    if gtensor_uhf is not None:
        vj, vk = gtensor_uhf.get_jk(mol, (density.real / 2, density.real / 2))
        properties_error = max(
            maxdiff(evaluated.somf.coulomb, factor_j * vj.sum(axis=0)),
            maxdiff(evaluated.somf.exchange, factor_k * vk.sum(axis=0)))

    papers = [
        paper_record(
            'glasbrenner_2019_somf_cpscf.pdf', '10.1063/1.5066266',
            'Linear and sublinear scaling computation of the electronic g-tensor at the density functional theory level',
            16, '7c9ee9939e85f13cb650e80cecedf2ef4a8694e215d3abbccc3b17ce1508b5b0',
            'Complete article reprint from the author institutional thesis deposit, pages 024104-1 through 024104-16.'),
    ]
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_somf_cpscf.ROUTE,
        'system': 'water/STO-3G with direct PySCF ERI and two-electron SOC integrals',
        'case_count': 9,
        'dimensions': {'ao': nao, 'o': nocc, 'v': nvir},
        'laplace_points': [{'tau': tau, 'weight': weight}
                           for tau, weight in LAPLACE_POINTS],
        'papers': papers,
        'equation_provenance': {
            'GVO2019': 'SOMF Eqs. (9)-(10), DL-CPSCF Eqs. (18)-(20) and (23), SOMF-J property Eq. (26).',
        },
        'two_electron_tensors': 'Ordinary ERI and two-electron SOC integral are taken directly from PySCF int2e and int2e_p1vxp1; no auxiliary index, factorization, or integral reconstruction enters the route.',
        'somf_coulomb_maxdiff': maxdiff(evaluated.somf.coulomb, expected_j),
        'somf_exchange_first_maxdiff': maxdiff(evaluated.somf.exchange_first,
                                               expected_k_first),
        'somf_exchange_second_maxdiff': maxdiff(evaluated.somf.exchange_second,
                                                expected_k_second),
        'somf_exchange_maxdiff': maxdiff(
            evaluated.somf.exchange, expected_k_first + expected_k_second),
        'somf_property_absdiff': float(np.max(np.abs(evaluated.property - expected_property))),
        'cpscf_exchange_maxdiff': maxdiff(evaluated.steps[0].exchange_response,
                                          expected_response_k),
        'cpscf_skew_transpose_maxdiff': maxdiff(response_density, -response_density.T),
        'cpscf_coulomb_maxabs': float(np.max(np.abs(mf.get_j(mol, response_density, hermi=0)))),
        'cpscf_exchange_norm': float(np.linalg.norm(evaluated.steps[0].exchange_response)),
        'pseudo_density_occupied_maxdiff': pseudo_occ_error,
        'pseudo_density_virtual_maxdiff': pseudo_vir_error,
        'laplace_response_maxdiff': max(maxdiff(evaluated.laplace_response, expected_laplace),
                                        laplace_error),
        'soc_integral_norm': float(np.linalg.norm(gsoc)),
        'properties_available': gtensor_uhf is not None,
        'properties_somf_jk_maxdiff': properties_error,
        'direct_reference': 'Independent tensordot and matrix-product contractions, PySCF get_k, and properties.gtensor.uhf.get_jk when available.',
        'formal_unscreened_scaling': 'Four SOMF/CPSCF density contractions cost ao^4 MACs; CPSCF Eq. 23 is iterative.',
        'scope': 'Direct four-index SOMF/CPSCF density contractions only; no screening, density-first schedule, XC-kernel quadrature, GIAO derivative terms, iterative response solver, or complete g-tensor assembly.',
    }
    error_keys = [key for key in result
                  if key.endswith(('maxdiff', 'absdiff', 'maxabs'))]
    result['passed'] = (all(result[key] < 1e-9 for key in error_keys)
                        and (properties_error is None or properties_error < 1e-9)
                        and result['cpscf_exchange_norm'] > 1e-8
                        and result['soc_integral_norm'] > 1e-8)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
