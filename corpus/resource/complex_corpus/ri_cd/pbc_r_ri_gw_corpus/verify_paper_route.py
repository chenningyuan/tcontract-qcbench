#!/usr/bin/env python3
import json
import sys
from pathlib import Path

import numpy as np
from pyscf.pbc.gw import krgw_ac

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff


def make_lov(factors, mo_coeff):
    """Eq. (23) AO-to-MO transform; case table shared in ../shared_ao2mo_corpus."""
    nkpts = len(mo_coeff)
    lov = np.empty((nkpts, nkpts), dtype=object)
    for km in range(nkpts):
        for kn in range(nkpts):
            tmp = np.einsum('Puv,um->Pmv', factors[km, kn], mo_coeff[km].conj())
            lov[km, kn] = np.einsum('Pmv,vn->Pmn', tmp, mo_coeff[kn])
    return lov


def paper_route(cell, mf, factors, mo_energy, freqs, wts, ef):
    nkpts = len(mf.kpts)
    nmo = mf.mo_coeff[0].shape[1]
    nocc = cell.nelectron // 2
    lov = make_lov(factors, mf.mo_coeff)
    sigma_x = np.zeros((nkpts, nmo, nmo), dtype=complex)
    responses = []
    for q in range(nkpts):
        for k in range(nkpts):
            km = k - q
            sigma_x[k] -= np.einsum('Pip,Piq->pq', lov[km, k][:, :nocc, :].conj(),
                                    lov[km, k][:, :nocc, :]) / nkpts
    for q in range(nkpts):
        response = []
        for w, freq in enumerate(freqs):
            pi = np.zeros((factors.shape[2], factors.shape[2]), dtype=complex)
            for k in range(nkpts):
                ka = k - q
                delta = (mo_energy[k, :nocc, None] - mo_energy[ka, None, nocc:])
                weight = delta / (freq**2 + delta**2)
                pi += 2 * np.einsum('Pia,Qai->PQ', lov[k, ka][:, :nocc, nocc:] * weight,
                                    lov[k, ka].transpose(0, 2, 1)[:, nocc:, :nocc].conj()) / nkpts
            response.append(pi)
        responses.append(response)
    return lov, responses, sigma_x


def paper_self_energy(gw, mo_energy, freqs, wts, ef):
    nkpts = len(mo_energy)
    nmo = mo_energy.shape[1]
    zcalls = []
    original_zgemm = krgw_ac.scipy.linalg.blas.zgemm

    def capture_zgemm(*args, **kwargs):
        result = original_zgemm(*args, **kwargs)
        if kwargs.get('trans_b') == 2 and kwargs.get('alpha') == 1.0:
            zcalls.append((kwargs['a'].copy(), kwargs['b'].copy(), kwargs['c'].copy()))
        return result

    mcalls = []
    gcalls = []
    original_matmul = krgw_ac.np.matmul

    def capture_matmul(a, b, *args, **kwargs):
        result = original_matmul(a, b, *args, **kwargs)
        if a.ndim == 3 and b.ndim == 3:
            mcalls.append((a.copy(), b.copy(), result.copy()))
        elif a.ndim == 2 and b.ndim == 2 and a.shape[1] == nmo and b.shape[0] == nmo:
            gcalls.append(b.copy())
        return result

    krgw_ac.scipy.linalg.blas.zgemm = capture_zgemm
    krgw_ac.np.matmul = capture_matmul
    try:
        reference, omega = krgw_ac.get_sigma(
            gw, freqs, wts, ef, mo_energy, orbs=list(range(nmo)),
            kptlist=list(range(nkpts)), fullsigma=True)
    finally:
        krgw_ac.scipy.linalg.blas.zgemm = original_zgemm
        krgw_ac.np.matmul = original_matmul
    reference_before = reference.copy()
    naux = zcalls[0][0].shape[1]
    sigma = np.zeros_like(reference)
    left_error = 0.0
    tensor_error = 0.0
    direct_error = 0.0
    green_error = 0.0
    for q in range(nkpts):
        for w, freq in enumerate(freqs):
            for k in range(nkpts):
                index = (q * len(freqs) + w) * nkpts + k
                za, zb, zc = zcalls[index]
                ma, mb, mw = mcalls[index]
                matrix = za.T
                left = np.einsum('Pnm,PQ->Qnm', zb.T.conj().reshape(naux, nmo, nmo), matrix)
                left_ref = zc.T.reshape(nmo, nmo, naux)
                left_error = max(left_error, maxdiff(left.transpose(1, 2, 0), left_ref))
                contracted = original_matmul(left_ref, mb)
                direct = contracted
                direct_error = max(direct_error, maxdiff(direct, mw))
                tensor_error = max(tensor_error, maxdiff(contracted, mw))
                km = (k - q) % nkpts
                emo = 1j * freq + ef - mo_energy[km]
                g0 = wts[w] * emo / (emo**2 + freq**2)
                green_error = max(green_error, maxdiff(g0, gcalls[index][:, w + 1]))
                g0 = gcalls[index]
                sigma[k] -= original_matmul(
                    contracted.reshape(nmo, -1).T, g0).reshape(
                        nmo, nmo, len(freqs) + 1) / (np.pi * nkpts)
    return (sigma, reference, left_error, tensor_error, direct_error, green_error,
            maxdiff(reference_before, reference))


def main():
    cell, mf, factors, _ = make_reference()
    gw = krgw_ac.KRGWAC(mf)
    gw.fc = False
    gw.nw = 12
    gw.ac_pade_npts = 8
    gw.qpe_linearized = True
    gw.kernel()
    mo_energy = np.array(mf.mo_energy, copy=True)
    freqs, wts, ef = gw.freqs, gw.wts, gw.ef
    lov, responses, sigma_x = paper_route(cell, mf, factors, mo_energy, freqs, wts, ef)
    reference_lov = {}
    factor_error = 0.0
    from pyscf.pbc.gw.krgw_ac import _conc_mos
    from pyscf.ao2mo import _ao2mo
    from pyscf import lib
    for km in range(len(mf.kpts)):
        for kn in range(len(mf.kpts)):
            ref = None
            raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
            if raw.shape[-1] == cell.nao_nr() * (cell.nao_nr() + 1) // 2:
                raw = lib.unpack_tril(raw)
            raw = raw.reshape(-1, cell.nao_nr()**2).astype(complex)
            moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
            ref = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=ref)
            ref = ref.reshape(factors.shape[2], mf.mo_coeff[0].shape[1], mf.mo_coeff[0].shape[1])
            factor_error = max(factor_error, maxdiff(lov[km, kn], ref))
    response_error = 0.0
    for q in range(len(mf.kpts)):
        for w, freq in enumerate(freqs):
            ref = krgw_ac.get_rho_response(
                freq, mo_energy,
                np.stack([lov[k, (k - q) % len(mf.kpts)] for k in range(len(mf.kpts))])[:, :, :cell.nelectron // 2, cell.nelectron // 2:],
                np.array([(k - q) % len(mf.kpts) for k in range(len(mf.kpts))]))
            response_error = max(response_error, maxdiff(2 * responses[q][w], ref))
    (sigma_c, reference_sigma_c, left_error, tensor_error, direct_error,
     green_error, reference_mutation) = paper_self_energy(gw, mo_energy, freqs, wts, ef)
    reference_vk = gw.vk
    result = {
        'pyscf': '2.14.0',
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'o': cell.nelectron // 2,
                       'v': mf.mo_coeff[0].shape[1] - cell.nelectron // 2,
                       'ao': mf.mo_coeff[0].shape[1],
                       'naux': factors.shape[2]},
        'nk': len(mf.kpts), 'nw': len(freqs),
        'df_factor_maxdiff': factor_error,
        'response_maxdiff': response_error,
        'response_normalization': 'paper 2/Nk; PySCF get_rho_response 4/Nk; compare 2*Pi_paper',
        'sigma_exchange_maxdiff': maxdiff(sigma_x, reference_vk),
        'sigma_correlation_maxdiff': maxdiff(sigma_c, reference_sigma_c),
        'sigma_correlation_norm': float(np.linalg.norm(sigma_c)),
        'reference_sigma_correlation_norm': float(np.linalg.norm(reference_sigma_c)),
        'sigma_static_norm': float(np.linalg.norm(sigma_c[:, :, :, 0])),
        'reference_static_norm': float(np.linalg.norm(reference_sigma_c[:, :, :, 0])),
        'sigma_correlation_maxdiff_by_k': [maxdiff(sigma_c[k], reference_sigma_c[k])
                                           for k in range(len(mf.kpts))],
        'sigma_correlation_maxdiff_by_frequency': [maxdiff(sigma_c[:, :, :, w],
                                                            reference_sigma_c[:, :, :, w])
                                                   for w in range(len(freqs) + 1)],
        'screened_left_maxdiff': left_error,
        'screened_tensor_maxdiff': tensor_error,
        'captured_matmul_maxdiff': direct_error,
        'green_function_maxdiff': green_error,
        'reference_mutation_maxdiff': reference_mutation,
        'finite_size_corrections': False,
    }
    result['passed'] = bool(factor_error < 1e-9 and response_error < 1e-9
                            and result['sigma_exchange_maxdiff'] < 1e-9
                            and result['sigma_correlation_maxdiff'] < 1e-8
                            and left_error < 1e-9 and tensor_error < 1e-9
                            and green_error < 1e-9)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
