#!/usr/bin/env python3
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyscf
from scipy.linalg import eigh
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.pbc.gw import paper_krbse
from pyscf.pbc.gw.krgw_ac import _conc_mos

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff

BSE_CASES = ('response.static', 'screened.left', 'screened.right', 'bse.coulomb',
             'bse.screened_left', 'bse.screened', 'bse.sigma')
AO2MO_CASES = ('ao2mo.occ_left', 'ao2mo.vir_left', 'ao2mo.oo_right',
               'ao2mo.ov_right', 'ao2mo.vo_right', 'ao2mo.vv_right')


def reference_factors(cell, mf, naux):
    nkpts = len(mf.kpts)
    nao = cell.nao_nr()
    result = np.empty((nkpts, nkpts), dtype=object)
    for km in range(nkpts):
        for kn in range(nkpts):
            raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
            if raw.shape[-1] == nao * (nao + 1) // 2:
                raw = lib.unpack_tril(raw)
            raw = raw.reshape(-1, nao**2).astype(complex)
            moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
            block = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
            result[km, kn] = block.reshape(naux, nao, nao)
    return result


def reference_response(mf, lov, nocc, naux):
    nkpts = len(mf.kpts)
    chi = np.zeros((nkpts, naux, naux), dtype=complex)
    for q in range(nkpts):
        for k in range(nkpts):
            kq = (k + q) % nkpts
            delta = mf.mo_energy[kq, :nocc, None] - mf.mo_energy[k, None, nocc:]
            chi[q] += np.einsum(
                'Pia,Qai->PQ', lov[kq, k][:, :nocc, nocc:],
                lov[k, kq].transpose(0, 2, 1)[:, nocc:, :nocc]
                * (1 / delta).T[None]) / nkpts
    return chi


def recorded_binary_error(outdir, calls):
    error = 0.0
    for call in calls:
        arrays = [np.load(os.path.join(outdir, call[role]['file']))
                  for role in ('A', 'B', 'C')]
        evaluated = np.einsum(call['equation'], arrays[0], arrays[1])
        error = max(error, maxdiff(evaluated, arrays[2]))
    return error


def main():
    cell, mf, factors, _ = make_reference()
    nocc = cell.nelectron // 2
    nvir = mf.mo_coeff[0].shape[1] - nocc
    naux = factors.shape[2]
    route = paper_krbse.KRBSE(mf)
    rng = np.random.default_rng(20261101)
    with tempfile.TemporaryDirectory() as tmp:
        with route.record_binary(tmp, print_calls=False,
                                 system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as rec:
            evaluated = paper_krbse.paper_route(route)
            flat = evaluated.a_matrix.reshape(route.nkpts * nocc * nvir, -1)
            x = rng.standard_normal(flat.shape[1]) + 1j * rng.standard_normal(flat.shape[1])
            xv = x.reshape(route.nkpts, nocc, nvir)
            sigma = paper_krbse.sigma_response(route, evaluated.a_matrix, xv)
        recorded_error = recorded_binary_error(tmp, rec.calls)
        recorded_cases = sorted(call['case'] for call in rec.calls
                                if call['corpus'] == paper_krbse.CORPUS)
        recorded_ao2mo_cases = sorted(call['case'] for call in rec.calls
                                      if call['corpus'] == paper_krbse.AO2MO_CORPUS)
        recorded_counts = dict(rec.n_calls_per_case)

    lov = reference_factors(cell, mf, naux)
    factor_error = 0.0
    for q in range(route.nkpts):
        factors_q, kidx, _ = route.load_q_factors(q)
        for k in range(route.nkpts):
            factor_error = max(factor_error, maxdiff(factors_q[k], lov[k, kidx[k]]))
    response_ref = reference_response(mf, lov, nocc, naux)
    v_ref = np.einsum('Pia,Pjb->iajb', lov[0, 0][:, :nocc, nocc:].conj(),
                      lov[0, 0][:, :nocc, nocc:])
    w_ref = -np.einsum(
        'Pij,PQ,Qab->ijab', lov[0, 0][:, :nocc, :nocc].conj(),
        evaluated.screened[0], lov[0, 0][:, nocc:, nocc:]).transpose(0, 2, 1, 3)
    eigenvalues = eigh(flat, eigvals_only=True)
    route_exci, _, _ = route.kernel()
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_krbse.ROUTE,
        'case_count': len(BSE_CASES),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'o': nocc, 'v': nvir, 'ao': mf.mo_coeff[0].shape[1], 'naux': naux},
        'nk': route.nkpts,
        'spin_channel_alpha': route.alpha,
        'df_factor_maxdiff': factor_error,
        'response_maxdiff': maxdiff(evaluated.response, response_ref),
        'coulomb_kernel_maxdiff': maxdiff(evaluated.coulomb_kernel[0, :, :, 0], v_ref),
        'screened_kernel_maxdiff': maxdiff(evaluated.screened_kernel[0, :, :, 0], w_ref),
        'sigma_maxdiff': maxdiff(sigma.reshape(-1), flat @ x),
        'eigenvalue_maxdiff': maxdiff(route_exci[:3], eigenvalues[:3]),
        'tda_eigenvalues_first3': route_exci[:3].tolist(),
        'recorded_cases': recorded_cases,
        'recorded_shared_ao2mo_cases': recorded_ao2mo_cases,
        'recorded_n_contractions': rec.n_calls,
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'independent_package': None,
        'scope': 'static RI-BSE response, screened kernels, and TDA spectrum',
    }
    error_keys = ('df_factor_maxdiff', 'response_maxdiff', 'coulomb_kernel_maxdiff',
                  'screened_kernel_maxdiff', 'sigma_maxdiff', 'eigenvalue_maxdiff',
                  'recorded_binary_maxdiff')
    result['passed'] = bool(all(result[key] < 1e-9 for key in error_keys)
                            and recorded_cases == sorted(BSE_CASES)
                            and recorded_ao2mo_cases == sorted(AO2MO_CASES))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
