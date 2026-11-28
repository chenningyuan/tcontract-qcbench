#!/usr/bin/env python3
"""Verify the fork's canonical periodic RCCSD(T) paper route.

The four-case route implements Ye & Berkelbach, arXiv:2407.11258 / JCTC 20,
8948 (2024), Eqs. (16) and (S1)-(S3), against kccsd_t_rhf_slow. Synthetic
complex/real and physical Gamma energies are checked. On a physical two-k-point
mesh every native W/V sector is compared directly, the full energy is evaluated,
and every recorded binary is reloaded. The route is restricted to canonical
HF references; native PySCF's non-HF fov*t2 term is outside the four-row corpus.

ERI convention: blocks are chemists direct (pq|rs),
    BLOCK[K1,K2,K3][i1,i2,i3,i4] = (i1@K1 i2@K2 | i3@K3 i4@K4),
    K4 = kconserv[K1,K3,K2].
Antisymmetrization and simultaneous momentum/orbital permutations are explicit
in the route. The energy uses the equivalent signed-D pw/rw lowering.
"""
import csv
import itertools
import json
import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pyscf
from pyscf.pbc import gto as pgto, scf as pscf, cc as pcc
from pyscf.pbc.cc import kccsd_rhf, kccsd_t_rhf_slow, paper_kccsd_t_rhf
from pyscf.pbc.lib import kpts_helper

BASE = Path(__file__).resolve().parent
NOCC, NVIR = 2, 3
NMO = NOCC + NVIR
SIX = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
EXPECTED_CALL_COUNTS = {
    'T.connected.virtual': 240,
    'T.connected.occupied': 240,
    'T.disconnected': 48,
    'T.energy.pw_rw': 16,
}


def P6(x):
    """Eq. (S3): the six simultaneous permutations of (i,j,k) and (a,b,c)."""
    out = np.zeros_like(x)
    for p in SIX:
        out = out + x.transpose(p + tuple(q + 3 for q in p))
    return out


# --------------------------------------------------------------------------
# operand builders
# --------------------------------------------------------------------------
def interleaved_operands(full, nocc):
    """Paper-faithful reading V_pqrs = <pr||qs>: the printed blocks as
    slices of the antisymmetrized (physicists) integral."""
    nmo = full.shape[0]
    ia, aa = np.arange(nocc), np.arange(nocc, nmo)
    E_e = full[np.ix_(aa, aa, aa, ia)].transpose(0, 2, 1, 3)   # (b,d,a,i)
    E_m = full[np.ix_(aa, ia, ia, ia)].transpose(0, 2, 1, 3)   # (c,k,j,l)
    E_d = full[np.ix_(aa, aa, ia, ia)].transpose(0, 2, 1, 3)   # (a,i,b,j)
    return E_e, E_m, E_d


def block_operands(eris, kc, nk, nocc, nvir):
    """The three printed V blocks from the reference implementation's
    chemists-direct blocks, relabeled onto the paper's subscript slots."""
    NO, NV = nk * nocc, nk * nvir

    def oo(k):
        return slice(k * nocc, (k + 1) * nocc)

    def vv(k):
        return slice(k * nvir, (k + 1) * nvir)

    E_e = np.zeros((NV, NV, NV, NO), dtype=complex)     # V_bdai
    E_m = np.zeros((NV, NO, NO, NO), dtype=complex)     # V_ckjl
    E_d = np.zeros((NV, NO, NV, NO), dtype=complex)     # V_aibj
    for kp in range(nk):
        for kr in range(nk):
            for kq in range(nk):
                ks = int(kc[kp, kr, kq])
                E_e[vv(kq), vv(kp), vv(ks), oo(kr)] = \
                    np.asarray(eris.vovv[kp, kr, kq]).conj().transpose(2, 0, 3, 1)
                E_m[vv(ks), oo(kr), oo(kp), oo(kq)] = \
                    np.asarray(eris.ooov[kp, kr, kq]).conj().transpose(3, 1, 0, 2)
                E_d[vv(ks), oo(kp), vv(kq), oo(kr)] = \
                    np.asarray(eris.oovv[kp, kr, kq]).conj().transpose(2, 0, 3, 1)
    return E_e, E_m, E_d


def paper_route(E_e, E_m, E_d, mo_energy, t1, t2, nocc):
    """Eqs. (S1)-(S3), (16) with the printed binaries.

    `mo_energy[:nocc]` must be the occupied energies and the rest virtual.
    """
    t2ia = t2.transpose(0, 2, 1, 3)          # (k,c,j,d) subscript layout
    W = np.einsum('bdai,kcjd->ijkabc', E_e, t2ia)
    W = W - np.einsum('ckjl,ialb->ijkabc', E_m, t2ia)
    V = W + .5 * np.einsum('aibj,kc->ijkabc', E_d, t1)
    eps_o, eps_v = mo_energy[:nocc], mo_energy[nocc:]
    den = (eps_o[:, None, None, None, None, None]
           + eps_o[None, :, None, None, None, None]
           + eps_o[None, None, :, None, None, None]
           - eps_v[None, None, None, :, None, None]
           - eps_v[None, None, None, None, :, None]
           - eps_v[None, None, None, None, None, :])
    w = P6(W) / np.sqrt(-den)
    v = P6(V) / np.sqrt(-den)
    A = 4 * w + w.transpose(0, 1, 2, 4, 5, 3) + w.transpose(0, 1, 2, 5, 3, 4)
    B = v - v.transpose(0, 1, 2, 5, 4, 3)
    return np.einsum('ijkabc,ijkabc->', A, np.conj(B)) * (-1. / 3)


# --------------------------------------------------------------------------
# arms 1-2: synthetic Gamma fixtures
# --------------------------------------------------------------------------
def make_fixture(rng, complex_data=True):
    """Momentum-conserving, Hermitian, pair-antisymmetric Gamma-mesh fixture."""
    c = 1j if complex_data else 0
    X = (rng.standard_normal((NMO,) * 4)
         + c * rng.standard_normal((NMO,) * 4)) * .015
    A = (X - X.transpose(1, 0, 2, 3) - X.transpose(0, 1, 3, 2)
         + X.transpose(1, 0, 3, 2))
    full = .5 * (A + A.transpose(2, 3, 0, 1).conj())
    mo_energy = np.linspace(-1.1, .8, NMO)
    t1 = (rng.standard_normal((NOCC, NVIR))
          + c * rng.standard_normal((NOCC, NVIR))) * .01
    t2 = (rng.standard_normal((NOCC, NOCC, NVIR, NVIR))
          + c * rng.standard_normal((NOCC, NOCC, NVIR, NVIR))) * .01
    t2 = t2 - t2.transpose(1, 0, 2, 3) - t2.transpose(0, 1, 3, 2) \
        + t2.transpose(1, 0, 3, 2)
    return full, mo_energy, t1, t2


def synthetic_arm(complex_data):
    rng = np.random.default_rng(20261122)
    full, mo_energy, t1, t2 = make_fixture(rng, complex_data)
    cell = pgto.Cell()
    cell.atom = 'He 0 0 0'
    cell.basis = 'gth-szv'
    cell.pseudo = 'gth-pade'
    cell.a = np.eye(3) * 4.0
    cell.mesh = [5] * 3
    cell.verbose = 0
    cell.build()
    kmf = pscf.KRHF(cell, kpts=cell.make_kpts([1, 1, 1]), exxdiv=None)
    cc = kccsd_rhf.RCCSD(kmf)
    cc.mo_occ = np.array([[2] * NOCC + [0] * NVIR])
    cc.mo_energy = mo_energy[None]
    cc.mo_coeff = np.eye(NMO)[None]
    eris = SimpleNamespace()
    eris.mo_energy = mo_energy[None, :]
    eris.fock = np.array([np.diag(mo_energy)])
    o_, v_ = slice(0, NOCC), slice(NOCC, NMO)
    for name, sl in (('oooo', (o_, o_, o_, o_)), ('ooov', (o_, o_, o_, v_)),
                     ('oovv', (o_, o_, v_, v_)), ('vovv', (v_, o_, v_, v_))):
        blk = np.zeros((1, 1, 1) + full[sl].shape, dtype=complex)
        blk[0, 0, 0] = full[sl]
        setattr(eris, name, blk)
    t2k = np.zeros((1, 1, 1) + t2.shape, dtype=complex)
    t2k[0, 0, 0] = t2
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1[None], t2=t2k, verbose=0)
    cc.ccsd_t_route = 'paper'
    route = complex(cc.ccsd_t(eris=eris, t1=t1[None], t2=t2k))
    return abs(route.real - ref), ref, route


# --------------------------------------------------------------------------
# shared physical setup
# --------------------------------------------------------------------------
def he2_cell(nk):
    cell = pgto.Cell()
    cell.atom = 'He 0 0 0; He 1.7 0 0'
    cell.basis = 'gth-dzv'
    cell.pseudo = 'gth-pade'
    cell.a = np.diag([3.4, 3.4, 3.4 * nk])
    cell.verbose = 0
    cell.build()
    return cell


def converged_krccsd(cell, nk):
    kpts = cell.make_kpts([1, 1, nk])
    kmf = pscf.KRHF(cell, kpts=kpts, exxdiv=None)
    kmf.conv_tol = 1e-12
    kmf.verbose = 0
    kmf.kernel()
    cc = pcc.KRCCSD(kmf)
    cc.conv_tol = 1e-11
    cc.conv_tol_normt = 1e-10
    cc.max_cycle = 300
    cc.verbose = 0
    eris = cc.ao2mo()
    _, t1k, t2k = cc.kernel(eris=eris)
    if not cc.converged:
        raise RuntimeError('KRCCSD did not converge')
    return cc, eris, t1k, t2k


# --------------------------------------------------------------------------
# arm 3: physical Gamma cell
# --------------------------------------------------------------------------
def physical_gamma_arm():
    cc, eris, t1k, t2k = converged_krccsd(he2_cell(1), 1)
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1k, t2=t2k, verbose=0)
    nocc, nvir = eris.oooo.shape[3], eris.vovv.shape[3]
    cc.ccsd_t_route = 'paper'
    route = complex(cc.ccsd_t(eris=eris, t1=t1k, t2=t2k))
    return abs(route.real - ref), ref, route, nocc, nvir


# --------------------------------------------------------------------------
# arm 4: two-point mesh
# --------------------------------------------------------------------------
def verify_recording(outdir, rec, nocc, nvir):
    outdir = Path(outdir)
    manifest_path = outdir / 'manifest.json'
    assert manifest_path.is_file(), 'The opt-in route did not create a fresh manifest'
    manifest = json.loads(manifest_path.read_text())
    with (BASE / 'cases.csv').open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    cases = {row['case_id']: row for row in rows}
    assert len(cases) == len(rows)
    assert set(cases) == set(paper_kccsd_t_rhf.CASES)
    assert set(cases) == set(EXPECTED_CALL_COUNTS)
    assert manifest['route'] == paper_kccsd_t_rhf.ROUTE
    assert not manifest['truncated']

    calls = manifest['calls']
    assert calls == rec.calls
    assert [call['n_call'] for call in calls] == list(range(1, len(calls) + 1))
    counts = Counter(call['case'] for call in calls)
    assert dict(counts) == EXPECTED_CALL_COUNTS
    assert counts == Counter(call['corpus_case'] for call in calls)
    assert rec.n_calls_per_case == dict(counts)
    assert manifest['n_calls_per_case'] == dict(counts)
    assert rec.n_calls == manifest['n_contractions'] == len(calls)
    assert len(calls) == sum(EXPECTED_CALL_COUNTS.values())

    dimensions = {'o': nocc, 'v': nvir}
    binary_error = 0.0
    for call in calls:
        case_id = call['case']
        row = cases[case_id]
        assert call['equation'] == row['equation'], case_id
        assert call['coefficient'] == row['coefficient'], case_id
        assert call['dtype'] == 'complex128', case_id
        arrays = []
        for role in ('A', 'B', 'C'):
            metadata = call[role]
            shape_field = row[f'{role}_shape']
            shape = (() if shape_field == 'scalar' else
                     tuple(dimensions[domain] for domain in shape_field.split(',')))
            assert metadata['indices'] == row[f'{role}_indices'], (case_id, role)
            assert tuple(metadata['shape']) == shape, (case_id, role)
            assert metadata['dtype'] == 'complex128', (case_id, role)
            array = np.load(outdir / metadata['file'], allow_pickle=False)
            assert array.shape == shape, (case_id, role)
            assert array.dtype == np.complex128, (case_id, role)
            arrays.append(array)
        evaluated = np.einsum(row['equation'], arrays[0], arrays[1])
        error = float(np.max(np.abs(evaluated - arrays[2])))
        assert error < 1e-8, (case_id, call['n_call'], error)
        binary_error = max(binary_error, error)
    return {
        'recorded_cases': sorted(counts),
        'recorded_n_contractions': len(calls),
        'recorded_n_calls_per_case': dict(sorted(counts.items())),
        'recorded_binary_maxdiff': binary_error,
    }


def multi_k_arm():
    nk = 2
    cell = he2_cell(nk)
    cc, eris, t1k, t2k = converged_krccsd(cell, nk)
    ref = kccsd_t_rhf_slow.kernel(cc, eris=eris, t1=t1k, t2=t2k, verbose=0)
    nocc, nvir = eris.oooo.shape[3], eris.vovv.shape[3]
    cc.ccsd_t_route = 'paper'
    with tempfile.TemporaryDirectory() as tmp:
        outdir = Path(tmp) / 'fresh-recording'
        assert not outdir.exists(), 'Recording directory must not pre-exist'
        with cc.record_binary(outdir, route='ccsd_t', kptij='all',
                              print_calls=False) as rec:
            route = complex(cc.ccsd_t(eris=eris, t1=t1k, t2=t2k))
        recording = verify_recording(outdir, rec, nocc, nvir)

    kc = np.asarray(cc.khelper.kconserv)
    kpts = cc.kpts
    worst = {'w': 0.0, 'v': 0.0}
    sectors = 0
    for ki, kj, kk, ka, kb in itertools.product(range(nk), repeat=5):
        kcc = int(kpts_helper.get_kconserv3(cell, kpts, [ki, kj, kk, ka, kb]))
        sector = (ki, kj, kk, ka, kb, kcc)
        sectors += 1
        paper_w = paper_kccsd_t_rhf._get_w(cc, eris, t2k, kc, sector)
        km = int(kc[ki, ka, kj])
        kf = int(kc[kk, kcc, kj])
        native_w = np.einsum(
            'kjcf,fiba->abcijk', t2k[kk, kj, kcc],
            np.asarray(eris.vovv[kf, ki, kb]).conj())
        native_w -= np.einsum(
            'mkbc,jima->abcijk', t2k[km, kk, kb],
            np.asarray(eris.ooov[kj, ki, km]).conj())
        worst['w'] = max(worst['w'], float(np.max(np.abs(paper_w - native_w))))
        paper_v = paper_kccsd_t_rhf._get_v(cc, eris, t1k, sector, t1k.dtype)
        native_v = np.zeros_like(paper_v)
        if kk == kcc:
            native_v += np.einsum(
                'kc,ijab->abcijk', t1k[kk],
                np.asarray(eris.oovv[ki, kj, ka]).conj())
        worst['v'] = max(worst['v'], float(np.max(np.abs(paper_v - native_v))))
    return (worst, sectors, abs(route.real - ref), ref, route, nocc, nvir,
            recording)


def main():
    syn_c, ref_c, route_c = synthetic_arm(True)
    syn_r, ref_r, route_r = synthetic_arm(False)
    phys_g, ref_g, route_g, nocc_g, nvir_g = physical_gamma_arm()
    sector, nsec, multi, ref_m, route_m, nocc_m, nvir_m, recording = multi_k_arm()
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_kccsd_t_rhf.ROUTE,
        'case_count': len(paper_kccsd_t_rhf.CASES),
        'dimensions': {'o': int(NOCC), 'v': int(NVIR), 'naux': 0, 'nk': 1},
        'synthetic_dimensions': {'o': int(NOCC), 'v': int(NVIR), 'naux': 0, 'nk': 1},
        'paper': 'Ye & Berkelbach, JCTC 20, 8948 (2024), DOI 10.1021/acs.jctc.4c00936',
        'paper_url': 'https://doi.org/10.1021/acs.jctc.4c00936',
        'supplement_url': 'https://arxiv.org/abs/2407.11258',
        'canonical_hf_scope': 'Four rows are complete when fov=0; non-HF fov*t2 is excluded and guarded by the fork route',
        'fov_tolerance': paper_kccsd_t_rhf.FOV_TOL,
        'eri_convention': 'chemists direct (pq|rs); BLOCK[K1,K2,K3][i1,i2,i3,i4] = '
                          '(i1@K1 i2@K2 | i3@K3 i4@K4), K4 = kconserv[K1,K3,K2]; '
                          'antisymmetrization at the use site',
        'synthetic_complex_kccsd_t': float(ref_c),
        'synthetic_complex_route': [float(route_c.real), float(route_c.imag)],
        'synthetic_complex_absdiff': float(syn_c),
        'synthetic_real_kccsd_t': float(ref_r),
        'synthetic_real_route': [float(route_r.real), float(route_r.imag)],
        'synthetic_real_absdiff': float(syn_r),
        'physical_gamma_kccsd_t': float(ref_g),
        'physical_gamma_route': [float(route_g.real), float(route_g.imag)],
        'physical_gamma_absdiff': float(phys_g),
        'physical_dimensions': {'o': int(nocc_g), 'v': int(nvir_g), 'nk': 1},
        'multi_k_kccsd_t': float(ref_m),
        'multi_k_route': [float(route_m.real), float(route_m.imag)],
        'multi_k_energy_absdiff': float(multi),
        'multi_k_term_maxdiff': {k: float(v) for k, v in sector.items()},
        'multi_k_sectors': int(nsec),
        'multi_k_dimensions': {'o': int(nocc_m), 'v': int(nvir_m), 'nk': 2},
        **recording,
        'scope': 'Canonical Eqs. (16),(S1)-(S3) against PySCF kccsd_t_rhf_slow: '
                 'synthetic and physical Gamma energies, and on a two-k-point mesh '
                 'direct native W/V comparisons at every momentum sextuple plus energy and recording',
        'passed': False,
    }
    result['reference_passed'] = bool(
        all(result[k] < 1e-8 for k in ('synthetic_complex_absdiff',
                                       'synthetic_real_absdiff',
                                       'physical_gamma_absdiff',
                                       'multi_k_energy_absdiff'))
        and max(sector.values()) < 1e-8)
    result['software_route_passed'] = bool(
        result['recorded_binary_maxdiff'] < 1e-8
        and result['recorded_cases'] == sorted(EXPECTED_CALL_COUNTS)
        and result['recorded_n_calls_per_case'] == EXPECTED_CALL_COUNTS
        and result['recorded_n_contractions'] == sum(EXPECTED_CALL_COUNTS.values()))
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))
    if not validation['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
