#!/usr/bin/env python3
import json
import sys
from pathlib import Path

import numpy as np
from pyscf.cc import gccsd

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
import dirac_spinor as ds
from dirac_route_runner import dirac_recording
from verify_dirac_route import verify as verify_dirac_manifest
from x2camf_paper import (denominator, make_synthetic, maxdiff, paper_energy,
                          paper_residual)


def main():
    s = make_synthetic()
    t1, t2, eris = s['t1'], s['t2'], s['eris']
    r1, r2 = paper_residual(t1, t2, eris, s['chol'], s['coefficients'], s['cd_ao'])
    nt1, nt2 = gccsd.update_amps(s['cc'], t1.copy(), t2.copy(), eris)
    d1, d2 = denominator(s['mo_energy'], s['nocc'])
    synthetic_energy = paper_energy(t1, t2, eris)
    reference_energy = gccsd.energy(s['cc'], t1, t2, eris)
    d = ds.load_dirac(nmo=14, nocc=10)
    cc, dirac_eris = ds.make_cc(d)
    dirac_scf = d['electronic'] + d['ecore']
    dims = {'o': s['nocc'], 'v': s['nvir'],
            'ao': s['cd_ao'].shape[1], 'naux': s['chol'].shape[0]}
    result = {
        'pyscf': '2.14.0',
        'dirac': '26.1',
        'dimensions': dims,
        'synthetic_dimensions': dims,
        'dirac_dimensions': {'o': 10, 'v': 4},
        'synthetic_t1_residual_maxdiff': maxdiff(r1, -(nt1 - t1) * d1),
        'synthetic_t2_residual_maxdiff': maxdiff(r2, -(nt2 - t2) * d2),
        'synthetic_energy_real_absdiff': abs(float(synthetic_energy.real - reference_energy)),
        'synthetic_energy_imaginary_part': float(synthetic_energy.imag),
        'dirac_source_indices_1based': d['source_indices_1based'],
        'dirac_integral_symmetry_conflicts': d['conflicts'],
        'dirac_fock_diagonal_maxdiff': maxdiff(np.diag(d['fock']), d['mo_energy']),
        'dirac_scf_electronic': complex(d['electronic']).real,
        'dirac_scf_total': complex(dirac_scf).real,
        'dirac_scf_electronic_absdiff': abs(complex(d['electronic'] + 91.076293415147376)),
        'dirac_ccsd_correlation': float(cc.e_corr.real),
        'dirac_ccsd_correlation_absdiff': abs(float(cc.e_corr.real + .001732261260391)),
        'dirac_ccsd_converged': bool(cc.converged),
        'dirac_ccsd_iterations': cc.cycles,
        'scope': 'CD/AO paper residual on complex tensors and full X2C+AMFI DIRAC Hamiltonian',
    }
    keys = ('synthetic_t1_residual_maxdiff', 'synthetic_t2_residual_maxdiff',
            'synthetic_energy_real_absdiff', 'dirac_scf_electronic_absdiff',
            'dirac_ccsd_correlation_absdiff')
    result['reference_passed'] = bool(
        cc.converged and d['conflicts'] == 0
        and result['dirac_fock_diagonal_maxdiff'] < 1e-7
        and all(result[key] < 1e-8 for key in keys))
    with dirac_recording(method='ccsd') as manifest_path:
        route_result = verify_dirac_manifest(manifest_path)
    result.update(route_result)
    result['software_route_passed'] = bool(route_result['dirac_route_passed'])
    result['recorded_n_contractions'] = route_result['dirac_route_n_contractions']
    result['recorded_binary_maxdiff'] = route_result['dirac_route_binary_maxdiff']
    result['passed'] = bool(result['reference_passed'] and result['software_route_passed'])
    validation_path = BASE / 'validation.json'
    validation = json.loads(validation_path.read_text()) if validation_path.exists() else {}
    validation.update(result)
    validation_path.write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
