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
from pyscf.ao2mo.incore import _conc_mos
from pyscf.pbc.df import paper_ao2mo

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from periodic_reference import make_reference, maxdiff


def reference_pair(cell, mf, km, kn):
    nao = cell.nao_nr()
    raw = mf.with_df.cderi_array().load(mf.kpts[km], mf.kpts[kn])
    if raw.shape[-1] == nao * (nao + 1) // 2:
        raw = lib.unpack_tril(raw)
    raw = raw.reshape(-1, nao**2).astype(complex)
    moij, ijslice = _conc_mos(mf.mo_coeff[km], mf.mo_coeff[kn])[2:]
    block = _ao2mo.r_e2(raw, moij, ijslice, tao=[], ao_loc=None, out=None)
    return block.reshape(mf.with_df.get_naoaux(), nao, nao)


def main():
    cell, mf, factors, _ = make_reference()
    route = paper_ao2mo.GDFAO2MO(mf)
    with tempfile.TemporaryDirectory() as tmp:
        with route.record_binary(tmp, print_calls=False,
                                 system={'basis': 'gth-dzvp', 'auxbasis': 'weigend'}) as rec:
            paper_ao2mo.paper_route(route, (0, 1))
        recorded_error = 0.0
        for call in rec.calls:
            arrays = [np.load(os.path.join(tmp, call[role]['file']))
                      for role in ('A', 'B', 'C')]
            evaluated = np.einsum(call['equation'], arrays[0], arrays[1])
            recorded_error = max(recorded_error, maxdiff(evaluated, arrays[2]))
        recorded_cases = sorted(call['corpus_case'] for call in rec.calls)
        recorded_counts = dict(rec.n_calls_per_case)

    factor_error = 0.0
    for km in range(route.nkpts):
        for kn in range(route.nkpts):
            evaluated = paper_ao2mo.paper_route(route, (km, kn))
            reference = reference_pair(cell, mf, km, kn)
            factor_error = max(factor_error, maxdiff(evaluated, reference))
    result = {
        'pyscf': pyscf.__version__,
        'route': paper_ao2mo.ROUTE,
        'case_count': len(paper_ao2mo.CASES),
        'system': 'diamond/GTH-DZVP/GTH-PADE, two off-Gamma k points, Weigend auxiliary basis',
        'dimensions': {'o': route.nocc, 'v': route.nvir, 'ao': route.nmo, 'naux': route.naux},
        'nk': route.nkpts,
        'dimensions_source': 'standalone canonical PBC GDFAO2MO reference; ao=nmo=o+v per k point',
        'df_factor_maxdiff': factor_error,
        'recorded_cases': recorded_cases,
        'recorded_n_contractions': rec.n_calls,
        'recorded_n_calls_per_case': recorded_counts,
        'recorded_binary_maxdiff': recorded_error,
        'canonical_periodic_owner': True,
        'scope': 'shared Eq. (43)/Z2023(5,6) binary AO-to-MO setup; method-specific integral construction remains outside scope',
        'passed': bool(factor_error < 1e-9 and recorded_error < 1e-9
                       and len(recorded_cases) == len(paper_ao2mo.CASES)),
    }
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
