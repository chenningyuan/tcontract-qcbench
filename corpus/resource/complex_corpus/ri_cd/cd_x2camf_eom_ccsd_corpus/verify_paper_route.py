#!/usr/bin/env python3
import json
import sys
from pathlib import Path

import numpy as np
from pyscf.cc import eom_gccsd

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
import dirac_spinor as ds
from dirac_route_runner import dirac_recording
from verify_dirac_route import verify as verify_dirac_manifest
from x2camf_paper import make_synthetic, maxdiff
from x2camf_eom_paper import (paper_sigma_cd, paper_sigma_full, reference_inputs)


def main():
    s = make_synthetic()
    t1, t2, eris = s['t1'], s['t2'], s['eris']
    cc = s['cc']
    cc._nocc, cc._nmo = s['nocc'], eris.mo_energy.size
    cc.mo_occ = np.r_[np.ones(s['nocc']), np.zeros(s['nvir'])]
    cc.t1, cc.t2 = t1, t2
    g = reference_inputs(t1, t2, eris)
    rng = np.random.default_rng(19)
    r1 = .02 * (rng.standard_normal(t1.shape) + 1j * rng.standard_normal(t1.shape))
    r2 = .02 * (rng.standard_normal(t2.shape) + 1j * rng.standard_normal(t2.shape))
    r2 = (r2 - r2.transpose(1, 0, 2, 3) - r2.transpose(0, 1, 3, 2)
          + r2.transpose(1, 0, 3, 2)) / 4
    cd = paper_sigma_cd(r1, r2, g, eris, s['coefficients'], s['cd_ao'])
    full = paper_sigma_full(r1, r2, g, eris)
    eom = eom_gccsd.EOMEE(cc)
    imds = eom.make_imds(eris=eris)
    ref_vector = eom.matvec(eom.amplitudes_to_vector(r1, r2), imds=imds)
    ref1, ref2 = eom.vector_to_amplitudes(ref_vector, eris.mo_energy.size, s['nocc'])
    d = ds.load_dirac(nmo=14, nocc=10)
    dirac_cc, dirac_eris = ds.make_cc(d)
    dirac_eom = ds.make_eom(dirac_cc, dirac_eris, nroots=3)
    target = np.array([.449019218186, .449019237376, .449019379427])
    dims = {'o': s['nocc'], 'v': s['nvir'],
            'ao': s['cd_ao'].shape[1], 'naux': s['chol'].shape[0]}
    result = {
        'pyscf': '2.14.0',
        'dirac': '26.1',
        'dimensions': dims,
        'synthetic_dimensions': dims,
        'dirac_dimensions': {'o': 10, 'v': 4},
        'synthetic_cd_full_sigma0_maxdiff': maxdiff(cd[0], full[0]),
        'synthetic_cd_full_sigma1_maxdiff': maxdiff(cd[1], full[1]),
        'synthetic_cd_full_sigma2_maxdiff': maxdiff(cd[2], full[2]),
        'synthetic_pyscf_sigma1_maxdiff': maxdiff(cd[1], ref1),
        'synthetic_pyscf_sigma2_maxdiff': maxdiff(cd[2], ref2),
        'dirac_ccsd_absdiff': abs(float(dirac_cc.e_corr.real + .001732261260391)),
        'dirac_eom_first3': dirac_eom.e.real.tolist(),
        'dirac_eom_target_first3': target.tolist(),
        'dirac_eom_maxdiff': maxdiff(dirac_eom.e.real, target),
        'dirac_diagonalization': dirac_eom.diagonalization,
        'scope': 'complete EOM-EE right sigma with AO virtual ladder and DIRAC excitation energies',
    }
    result['reference_passed'] = bool(
        dirac_cc.converged and all(result[key] < 1e-8 for key in
        ('synthetic_cd_full_sigma0_maxdiff', 'synthetic_cd_full_sigma1_maxdiff',
         'synthetic_cd_full_sigma2_maxdiff', 'synthetic_pyscf_sigma1_maxdiff',
         'synthetic_pyscf_sigma2_maxdiff', 'dirac_ccsd_absdiff',
         'dirac_eom_maxdiff')))
    with dirac_recording(method='eom') as manifest_path:
        result.update(verify_dirac_manifest(manifest_path))
    result['software_route_passed'] = result['dirac_route_eom_passed']
    result['recorded_n_contractions'] = result['dirac_route_eom_n_contractions']
    result['recorded_binary_maxdiff'] = result['dirac_route_eom_binary_maxdiff']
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
