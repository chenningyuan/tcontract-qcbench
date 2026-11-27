#!/usr/bin/env python3
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyscf
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.pbc.gw import krgw_ac, paper_krgw_ac
from pyscf.pbc.gw.krgw_ac import _conc_mos

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff

GW_CASES = ('response.polarizability', 'screened.left', 'sigma.contract',
            'sigma.green', 'sigma.exchange')
AO2MO_CASES = ('ao2mo.occ_left', 'ao2mo.vir_left', 'ao2mo.oo_right',
               'ao2mo.ov_right', 'ao2mo.vo_right', 'ao2mo.vv_right')


def make_gw(mf, route):
    gw = krgw_ac.KRGWAC(mf)
    gw.gw_route = route
    gw.fc = False
    gw.nw = 12
    gw.ac_pade_npts = 8
    gw.qpe_linearized = True
    gw.fullsigma = True
    gw.rdm = True
    return gw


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
    native_gw = make_gw(mf, 'pyscf')
    native_gw.kernel()
    paper_gw = make_gw(mf, 'paper')
    with tempfile.TemporaryDirectory() as tmp:
        with paper_gw.record_binary(tmp, print_calls=False,
                                    system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as rec:
            paper_gw.kernel()
        recorded_error = recorded_binary_error(tmp, rec.calls)
        recorded_cases = sorted(call['case'] for call in rec.calls
                                if call['corpus'] == paper_krgw_ac.CORPUS)
        recorded_ao2mo_cases = sorted(call['case'] for call in rec.calls
                                      if call['corpus'] == paper_krgw_ac.AO2MO_CORPUS)
        recorded_counts = dict(rec.n_calls_per_case)

    mo_energy = np.array(mf.mo_energy, copy=True)
    freqs = paper_gw.freqs
    ef = paper_gw.ef
    nkpts = len(mf.kpts)
    nocc = cell.nelectron // 2
    lov = np.empty((nkpts, nkpts), dtype=object)
    response_error = 0.0
    for q in range(nkpts):
        factors_q, kidx, _ = paper_krgw_ac.load_q_factors(paper_gw, q)
        for k in range(nkpts):
            lov[k, kidx[k]] = factors_q[k]
        lia = np.ascontiguousarray(factors_q[:, :, :nocc, nocc:])
        for freq in freqs:
            paper = paper_krgw_ac.get_rho_response(
                paper_gw, freq, mo_energy, lia, kidx, q)
            reference = krgw_ac.get_rho_response(freq, mo_energy, lia, kidx)
            response_error = max(response_error, maxdiff(2 * paper, reference))

    factor_error = 0.0
    for km in range(nkpts):
        for kn in range(nkpts):
            raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
            if raw.shape[-1] == cell.nao_nr() * (cell.nao_nr() + 1) // 2:
                raw = lib.unpack_tril(raw)
            raw = raw.reshape(-1, cell.nao_nr()**2).astype(complex)
            moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
            reference = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
            reference = reference.reshape(factors.shape[2], mf.mo_coeff[0].shape[1],
                                          mf.mo_coeff[0].shape[1])
            factor_error = max(factor_error, maxdiff(lov[km, kn], reference))

    sigma_c = paper_gw.sigmaI
    reference_sigma_c = native_gw.sigmaI
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_krgw_ac.ROUTE,
        'case_count': len(GW_CASES),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'o': nocc, 'v': mf.mo_coeff[0].shape[1] - nocc,
                       'ao': mf.mo_coeff[0].shape[1], 'naux': factors.shape[2]},
        'nk': nkpts,
        'nw': len(freqs),
        'df_factor_maxdiff': factor_error,
        'response_maxdiff': response_error,
        'response_normalization': 'paper 2/Nk; PySCF get_rho_response 4/Nk; compare 2*Pi_paper',
        'sigma_exchange_maxdiff': maxdiff(paper_gw.vk, native_gw.vk),
        'sigma_correlation_maxdiff': maxdiff(sigma_c, reference_sigma_c),
        'sigma_correlation_norm': float(np.linalg.norm(sigma_c)),
        'reference_sigma_correlation_norm': float(np.linalg.norm(reference_sigma_c)),
        'sigma_static_norm': float(np.linalg.norm(sigma_c[:, :, :, 0])),
        'reference_static_norm': float(np.linalg.norm(reference_sigma_c[:, :, :, 0])),
        'sigma_correlation_maxdiff_by_k': [maxdiff(sigma_c[k], reference_sigma_c[k])
                                           for k in range(nkpts)],
        'sigma_correlation_maxdiff_by_frequency': [maxdiff(sigma_c[:, :, :, w],
                                                            reference_sigma_c[:, :, :, w])
                                                   for w in range(len(freqs) + 1)],
        'quasiparticle_energy_maxdiff': maxdiff(paper_gw.mo_energy, native_gw.mo_energy),
        'recorded_cases': recorded_cases,
        'recorded_shared_ao2mo_cases': recorded_ao2mo_cases,
        'recorded_n_contractions': rec.n_calls,
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'finite_size_corrections': False,
        'full_sigma': True,
    }
    error_keys = ('df_factor_maxdiff', 'response_maxdiff', 'sigma_exchange_maxdiff',
                  'sigma_correlation_maxdiff', 'quasiparticle_energy_maxdiff',
                  'recorded_binary_maxdiff')
    result['passed'] = bool(all(result[key] < 1e-9 for key in error_keys)
                            and recorded_cases == sorted(GW_CASES)
                            and recorded_ao2mo_cases == sorted(AO2MO_CASES))
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
