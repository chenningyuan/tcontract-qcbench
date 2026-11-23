#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path

import numpy as np
import pyscf
from pyscf import gto, scf
from scipy.constants import alpha

BASE = Path(__file__).resolve().parent
GPRIME = 2.00231930436256 - 2


def maxdiff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def somf_route(gsoc, density):
    coulomb = -alpha**2 * GPRIME / 4 * np.einsum('uvrs,rs->uv', gsoc, density)
    exchange_first = 3 * alpha**2 * GPRIME / 8 * np.einsum(
        'urvs,rs->uv', gsoc, density)
    exchange_second = 3 * alpha**2 * GPRIME / 8 * np.einsum(
        'svur,rs->uv', gsoc, density)
    return coulomb, exchange_first, exchange_second


def cpscf_exchange(eri, response, exchange_fraction):
    return exchange_fraction * np.einsum('urvs,sr->uv', eri, response)


def laplace_route(q, response_matrix, p):
    intermediate = np.einsum('ul,lk->uk', q, response_matrix)
    return np.einsum('uk,kv->uv', intermediate, p)


def pseudo_densities(coefficients, nocc, occupied_weights, virtual_weights):
    occupied = np.einsum('ui,vi->uv', coefficients[:, :nocc].conj(),
                         coefficients[:, :nocc] * occupied_weights)
    virtual = np.einsum('ua,va->uv', coefficients[:, nocc:].conj(),
                        coefficients[:, nocc:] * virtual_weights)
    return occupied, virtual


def property_trace(spin_response, coulomb):
    return -alpha * GPRIME / (4 * .5) * np.einsum('uv,uv->', spin_response, coulomb)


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
    eri = mol.intor('int2e').astype(np.complex128)
    gsoc = mol.intor('int2e_p1vxp1', comp=3, aosym='s1').reshape(
        3, nao, nao, nao, nao).astype(np.complex128)
    density = mf.make_rdm1().astype(np.complex128)

    rng = np.random.default_rng(20261103)
    spin_response = .02 * (rng.standard_normal((nao, nao))
                           + 1j * rng.standard_normal((nao, nao)))
    coulomb = []
    exchange = []
    exchange_first = []
    exchange_second = []
    trace = []
    expected_j = np.zeros((3, nao, nao), dtype=complex)
    expected_k_first = np.zeros((3, nao, nao), dtype=complex)
    expected_k_second = np.zeros((3, nao, nao), dtype=complex)
    expected_property = np.zeros(3, dtype=complex)
    property_factor = -alpha * GPRIME / (4 * .5)
    for component in range(3):
        j_comp, k1_comp, k2_comp = somf_route(gsoc[component], density)
        coulomb.append(j_comp)
        exchange.append(k1_comp + k2_comp)
        exchange_first.append(k1_comp)
        exchange_second.append(k2_comp)
        trace.append(property_trace(spin_response, j_comp))
        for u in range(nao):
            for v in range(nao):
                for r in range(nao):
                    for s in range(nao):
                        expected_j[component, u, v] -= (
                            alpha**2 * GPRIME / 4
                            * gsoc[component, u, v, r, s] * density[r, s])
                        expected_k_first[component, u, v] += (
                            3 * alpha**2 * GPRIME / 8
                            * gsoc[component, u, r, v, s] * density[r, s])
                        expected_k_second[component, u, v] += (
                            3 * alpha**2 * GPRIME / 8
                            * gsoc[component, s, v, u, r] * density[r, s])
                        expected_property[component] += (
                            property_factor * spin_response[u, v]
                            * (-alpha**2 * GPRIME / 4)
                            * gsoc[component, u, v, r, s] * density[r, s])
    expected_k = expected_k_first + expected_k_second
    coulomb = np.asarray(coulomb)
    exchange = np.asarray(exchange)
    exchange_first = np.asarray(exchange_first)
    exchange_second = np.asarray(exchange_second)
    trace = np.asarray(trace)

    skew_response = .02 * (rng.standard_normal((nao, nao))
                           + 1j * rng.standard_normal((nao, nao)))
    skew_response -= skew_response.T
    exchange_fraction = .2
    response_k = cpscf_exchange(eri, skew_response, exchange_fraction)
    response_k_reference = exchange_fraction * mf.get_k(mol, skew_response.T, hermi=0)
    response_j = mf.get_j(mol, skew_response, hermi=0)

    q_occ, _ = np.linalg.qr(rng.standard_normal((nocc, nocc))
                            + 1j * rng.standard_normal((nocc, nocc)))
    q_vir, _ = np.linalg.qr(rng.standard_normal((nvir, nvir))
                            + 1j * rng.standard_normal((nvir, nvir)))
    coefficients = mf.mo_coeff.astype(np.complex128).copy()
    coefficients[:, :nocc] = coefficients[:, :nocc] @ q_occ
    coefficients[:, nocc:] = coefficients[:, nocc:] @ q_vir
    occupied_weights = np.exp(.13 * np.arange(nocc) + .07)
    virtual_weights = np.exp(-.07 * np.arange(nvir) - .11)
    p, q = pseudo_densities(coefficients, nocc, occupied_weights, virtual_weights)
    p_reference = (coefficients[:, :nocc].conj() @ np.diag(occupied_weights)
                   @ coefficients[:, :nocc].T)
    q_reference = (coefficients[:, nocc:].conj() @ np.diag(virtual_weights)
                   @ coefficients[:, nocc:].T)
    response_matrix = .02 * (rng.standard_normal((nao, nao))
                             + 1j * rng.standard_normal((nao, nao)))
    laplace_response = laplace_route(q, response_matrix, p)
    laplace_reference = q @ response_matrix @ p

    papers = [
        paper_record(
            'glasbrenner_2019_somf_cpscf.pdf', '10.1063/1.5066266',
            'Linear and sublinear scaling computation of the electronic g-tensor at the density functional theory level',
            16, '7c9ee9939e85f13cb650e80cecedf2ef4a8694e215d3abbccc3b17ce1508b5b0',
            'Complete article reprint from the author institutional thesis deposit, pages 024104-1 through 024104-16.'),
    ]
    result = {
        'pyscf': pyscf.__version__,
        'system': 'water/STO-3G with direct PySCF ERI and two-electron SOC integrals',
        'case_count': 9,
        'dimensions': {'ao': nao, 'o': nocc, 'v': nvir},
        'papers': papers,
        'equation_provenance': {
            'GVO2019': 'SOMF Eqs. (9)-(10), DL-CPSCF Eqs. (18)-(20) and (23), SOMF-J property Eq. (26).',
        },
        'two_electron_tensors': 'Ordinary ERI and two-electron SOC integral are taken directly from PySCF int2e and int2e_p1vxp1; no auxiliary index, factorization, or integral reconstruction enters the route.',
        'somf_coulomb_maxdiff': maxdiff(coulomb, expected_j),
        'somf_exchange_first_maxdiff': maxdiff(exchange_first, expected_k_first),
        'somf_exchange_second_maxdiff': maxdiff(exchange_second, expected_k_second),
        'somf_exchange_maxdiff': maxdiff(exchange, expected_k),
        'somf_property_absdiff': float(np.max(np.abs(trace - expected_property))),
        'cpscf_exchange_maxdiff': maxdiff(response_k, response_k_reference),
        'cpscf_skew_transpose_maxdiff': maxdiff(skew_response, -skew_response.T),
        'cpscf_coulomb_maxabs': float(np.max(np.abs(response_j))),
        'cpscf_exchange_norm': float(np.linalg.norm(response_k)),
        'pseudo_density_occupied_maxdiff': maxdiff(p, p_reference),
        'pseudo_density_virtual_maxdiff': maxdiff(q, q_reference),
        'laplace_response_maxdiff': maxdiff(laplace_response, laplace_reference),
        'soc_integral_norm': float(np.linalg.norm(gsoc)),
        'formal_unscreened_scaling': 'Four SOMF/CPSCF density contractions cost ao^4 MACs; CPSCF Eq. 23 is iterative.',
        'scope': 'Direct four-index SOMF/CPSCF density contractions only; no screening, density-first schedule, XC-kernel quadrature, GIAO derivative terms, iterative response solver, or complete g-tensor assembly.',
    }
    error_keys = [key for key in result
                  if key.endswith(('maxdiff', 'absdiff', 'maxabs'))]
    result['passed'] = (all(result[key] < 1e-9 for key in error_keys)
                        and result['cpscf_exchange_norm'] > 1e-8
                        and result['soc_integral_norm'] > 1e-8)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
