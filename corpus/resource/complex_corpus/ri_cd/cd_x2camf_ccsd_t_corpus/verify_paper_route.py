#!/usr/bin/env python3
"""Verify the CD-based X2CAMF-CCSD(T) route of Zhang et al., JCTC 2023,
DOI 10.1021/acs.jctc.3c01236, Eqs. (13)-(14).

Four verification layers (runbook step 1):
  1. synthetic complex fixture: the CD route (Cholesky chains) against the
     full-integral twin route, element by element on the triples arrays;
  2. synthetic: the same energies against PySCF's Watts-Gauss-Bartlett
     `gccsd_t` kernel (a third-party implementation of the same physics);
  3. DIRAC 26.1 X2C+AMFI fixture: the full-integral route on converged
     general-spinor CCSD amplitudes against the (T) correction printed by
     DIRAC's RELCCSD (4th + 5th order (T) contributions);
  4. fresh opt-in DIRAC recording: every corpus binary, the assembled route,
     and the native (T) energy from the same amplitudes.
"""
import json
import sys
from pathlib import Path

import numpy as np
from pyscf.cc import gccsd_t

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common')
              if p.is_dir())
sys.path.insert(0, str(COMMON))
import dirac_spinor as ds
from dirac_route_runner import dirac_recording
from verify_dirac_route import verify as verify_dirac_manifest
from x2camf_paper import make_synthetic

DIRAC_TRIPLES_TARGET = -73.712339893974502 + 73.712323652016991
DIRAC_MP2_CORRELATION = -0.001611927909790
DIRAC_CCSD_CORRELATION = -0.001732261260391


def root_mask(nocc, nvir):
    mask = np.zeros((nvir, nvir, nvir), dtype=bool)
    for a in range(nvir):
        for b in range(nvir):
            for c in range(nvir):
                mask[a, b, c] = a > b > c
    return np.broadcast_to(mask, (nocc, nocc, nocc, nvir, nvir, nvir))


def triples_energy(connected, disconnected, mo_energy, nocc):
    """Eq. (13) energy with the Watts-Gauss-Bartlett antisymmetrization.

    A (connected) is cyclically summed over ijk, combined over the a>b>c
    virtual roots as (abc)+(cab)-(bac), and divided by the orbital-energy
    denominator; B carries the same root combination of (connected +
    disconnected) and is conjugated (bra side); overall 1/2.
    """
    o = nocc
    nvir = mo_energy.size - o
    den = (mo_energy[:o, None, None, None, None, None]
           + mo_energy[None, :o, None, None, None, None]
           + mo_energy[None, None, :o, None, None, None]
           - mo_energy[None, None, None, o:, None, None]
           - mo_energy[None, None, None, None, o:, None]
           - mo_energy[None, None, None, None, None, o:])
    cyc = (connected + connected.transpose(1, 2, 0, 3, 4, 5)
           + connected.transpose(2, 0, 1, 3, 4, 5))

    def roots(x):
        return (x + x.transpose(0, 1, 2, 4, 5, 3)
                - x.transpose(0, 1, 2, 4, 3, 5))

    w = roots(cyc)
    v = roots(disconnected + connected)
    return .5 * np.einsum('ijkabc,ijkabc->',
                          np.where(root_mask(o, nvir), w, 0) / den, np.conj(v))


def paper_route(t1, t2, chol, mo_energy, nocc):
    """Eq. (14) CD route: the corpus binaries, verbatim."""
    o = nocc
    loo, lov = chol[:, :o, :o], chol[:, :o, o:]
    lvo, lvv = chol[:, o:, :o], chol[:, o:, o:]
    direct_inner = np.einsum('jkae,Pbe->jkabP', t2, lvv)
    connected = np.einsum('jkabP,Pci->ijkabc', direct_inner, lvo)
    exchange_inner = np.einsum('jkae,Pce->jkacP', t2, lvv)
    connected -= np.einsum('jkacP,Pbi->ijkabc', exchange_inner, lvo)
    e_jkma = (np.einsum('Pjm,Pka->jkma', loo, lov)
              - np.einsum('Pja,Pkm->jkma', lov, loo))
    e_bcjk = (np.einsum('Pbj,Pck->bcjk', lvo, lvo)
              - np.einsum('Pbk,Pcj->bcjk', lvo, lvo))
    connected -= np.einsum('imbc,jkma->ijkabc', t2, e_jkma.conj())
    disconnected = np.einsum('ia,bcjk->ijkabc', t1, e_bcjk)
    energy = triples_energy(connected, disconnected, mo_energy, o)
    return {'connected': connected, 'disconnected': disconnected,
            'energy': energy, 'e_jkma': e_jkma, 'e_bcjk': e_bcjk}


def paper_route_full(t1, t2, eris, mo_energy, nocc):
    """Full-integral twin of the same route (dense aliases of the rows)."""
    o = nocc
    g = eris.full
    xe = np.einsum('jkae,bcei->ijkabc', t2, g[o:, o:, o:, :o])
    xm = np.einsum('imbc,majk->ijkabc', t2, g[:o, o:, :o, :o])
    xd = np.einsum('ia,bcjk->ijkabc', t1, g[o:, o:, :o, :o])
    connected = xe - xm
    return {'connected': connected, 'disconnected': xd,
            'energy': triples_energy(connected, xd, mo_energy, o)}


def main():
    s = make_synthetic()
    t1, t2, eris, chol = s['t1'], s['t2'], s['eris'], s['chol']
    mo_energy, nocc = s['mo_energy'], s['nocc']
    cd = paper_route(t1, t2, chol, mo_energy, nocc)
    full = paper_route_full(t1, t2, eris, mo_energy, nocc)
    pyscf_et = gccsd_t.kernel(s['cc'], eris, t1, t2)
    synthetic = {
        'synthetic_connected_maxdiff':
            float(np.max(np.abs(cd['connected'] - full['connected']))),
        'synthetic_disconnected_maxdiff':
            float(np.max(np.abs(cd['disconnected'] - full['disconnected']))),
        'synthetic_cd_full_absdiff': abs(complex(cd['energy'] - full['energy'])),
        'synthetic_cd_pyscf_absdiff': abs(complex(cd['energy'] - pyscf_et)),
        'synthetic_full_pyscf_absdiff': abs(complex(full['energy'] - pyscf_et)),
    }
    d = ds.load_dirac(nmo=14, nocc=10)
    cc, dirac_eris = ds.make_cc(d)
    route = paper_route_full(cc.t1, cc.t2, dirac_eris, d['mo_energy'], 10)
    pyscf_dirac = gccsd_t.kernel(cc, dirac_eris, cc.t1, cc.t2)
    dims = {'o': nocc, 'v': s['nvir'], 'ao': s['cd_ao'].shape[1],
            'naux': chol.shape[0]}
    result = {
        'pyscf': '2.14.0',
        'dirac': '26.1',
        'dimensions': dims,
        'synthetic_dimensions': dims,
        'dirac_dimensions': {'o': 10, 'v': 4},
        **synthetic,
        'dirac_source_indices_1based': d['source_indices_1based'],
        'dirac_integral_symmetry_conflicts': d['conflicts'],
        'dirac_mp2_absdiff': abs(float(cc.emp2.real - DIRAC_MP2_CORRELATION)),
        'dirac_ccsd_absdiff': abs(float(cc.e_corr.real - DIRAC_CCSD_CORRELATION)),
        'dirac_ccsd_converged': bool(cc.converged),
        'dirac_triples_route': [float(route['energy'].real),
                                float(route['energy'].imag)],
        'dirac_triples_pyscf': [float(pyscf_dirac.real),
                                float(pyscf_dirac.imag)],
        'dirac_triples_target': DIRAC_TRIPLES_TARGET,
        'dirac_triples_absdiff': abs(float(route['energy'].real - DIRAC_TRIPLES_TARGET)),
        'dirac_reference': 'ri_cd/_common/dirac_reference_v4/x2camf_h2o.x2camf_h2o',
        'scope': 'Eq. (14) CD chains and integral reconstructions, Eq. (13) '
                 'energy with the Watts-Gauss-Bartlett antisymmetrization; '
                 'DIRAC target is the printed 4th+5th order (T) sum',
    }
    keys = ('synthetic_connected_maxdiff', 'synthetic_disconnected_maxdiff',
            'synthetic_cd_full_absdiff', 'synthetic_cd_pyscf_absdiff',
            'synthetic_full_pyscf_absdiff', 'dirac_mp2_absdiff',
            'dirac_ccsd_absdiff', 'dirac_triples_absdiff')
    result['reference_passed'] = bool(
        cc.converged and d['conflicts'] == 0
        and all(result[key] < 1e-8 for key in keys))
    with dirac_recording(method='ccsd_t') as manifest_path:
        recorded = verify_dirac_manifest(manifest_path)
    result.update(recorded)
    result['software_route_passed'] = bool(recorded['dirac_route_triples_passed'])
    result['recorded_n_contractions'] = recorded['dirac_route_triples_n_contractions']
    result['recorded_binary_maxdiff'] = recorded['dirac_route_triples_binary_maxdiff']
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
