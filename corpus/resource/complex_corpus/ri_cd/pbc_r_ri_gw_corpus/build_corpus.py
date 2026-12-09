#!/usr/bin/env python3
import ast
import json
import math
import sys
from pathlib import Path

from pyscf.pbc.gw import paper_krgw_ac

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims
from verify_paper_route import AO2MO_CASES, expected_call_counts


def route_equations():
    tree = ast.parse(Path(paper_krgw_ac.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            case = paper_krgw_ac.CASES[node.args[1].value]
            if case.corpus == paper_krgw_ac.CORPUS:
                equations.append(case.equation)
    return equations


def accepted_validation():
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['reference_passed'] is True
    assert v['software_route_passed'] is True
    assert v['passed'] is True
    assert v.get('recorded_truncated', False) is False
    recorded_n = v['recorded_n_contractions']
    assert type(recorded_n) is int and recorded_n > 0
    recorded_error = v['recorded_binary_maxdiff']
    assert type(recorded_error) in (int, float) and math.isfinite(recorded_error)
    assert 0 <= recorded_error < 1e-9
    counts = v['recorded_n_calls_per_case']
    assert isinstance(counts, dict)
    assert all(type(count) is int and count > 0 for count in counts.values())
    expected_gw_cases = {case_id for case_id, case in paper_krgw_ac.CASES.items()
                         if case.corpus == paper_krgw_ac.CORPUS}
    expected_shared_cases = set(AO2MO_CASES)
    assert len(expected_gw_cases) == 5 and len(expected_shared_cases) == 6
    assert set(counts) == expected_gw_cases | expected_shared_cases
    expected_counts = expected_call_counts(v['nk'], v['nw'])
    assert counts == expected_counts
    assert recorded_n == sum(counts.values()) == sum(expected_counts.values())
    recorded_cases = v['recorded_cases']
    assert (isinstance(recorded_cases, list)
            and len(recorded_cases) == len(set(recorded_cases))
            and set(recorded_cases) == expected_gw_cases)
    recorded_shared = v['recorded_shared_ao2mo_cases']
    assert (isinstance(recorded_shared, list)
            and len(recorded_shared) == len(set(recorded_shared))
            and set(recorded_shared) == expected_shared_cases)
    return v


def build():
    v = accepted_validation()
    reference = reference_dims(v)
    # nmo = nao per k point in this route, so general MOs ride the ao extent
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                **{x: 'ao' for x in 'uvmnpq'},
                'P': 'naux', 'Q': 'naux', 'r': 'nk'},
               extents=('ao', 'o', 'v', 'naux', 'nk'), reference=reference)
    c.add('response.polarizability', 'response', 'ZC2021(24)',
          'Pi_PQ(q,iw) = 2/Nk sum_k,ia v_P^ia(k,k-q) v_Q^ai(k-q,k) D_ia(iw)',
          'rPia,rQai->PQ', coefficient='+2/Nk',
          transform='A=v_ia(k,k-q)*D_ia stacked over k (label r, extent nk); B=v_ai(k,k-q).conj(); D_ia=(ei-ea)/(iw^2+(ei-ea)^2)')
    c.add('screened.left', 'self_energy', 'ZC2021(22,25,27)',
          'X_P^{mn_prime} = sum_Q (I-Pi)_PQ^{-1} v_Q^{mn_prime}; same binary for Wc=(I-Pi)^-1-I',
          'rPnm,PQ->rQnm', transform='A=v_nm(k,k-q).conj() stacked over k (label r, extent nk); B=Wc(q,iw)')
    c.add('sigma.contract', 'self_energy', 'ZC2021(22,25,27)',
          'W_mnl = sum_Q X_Q^{mn} v_Q^{nl}; C is transposed to the native W buffer before G0 contracts m',
          'mnQ,nQl->mnl', overrides={'l': 'ao'},
          transform='A=left.transpose(2,1,0); B=v_nQl; C.transpose(1,0,2) is W_mnl for sigma.green')
    c.add('sigma.green', 'self_energy', 'ZC2021(27)',
          'Sigma_c_nl = -sum_m W_mnl G0_m/(pi*Nk)',
          'mnl,m->nl', coefficient='-1/(pi*Nk)', overrides={'l': 'ao'})
    c.add('sigma.exchange', 'self_energy', 'ZC2021(26)',
          'Sigma_x_nn_prime(k) = -Nk^-1 sum_q,iP v_P(q)^ni v_P(-q)^in_prime',
          'rPip,rPiq->pq', coefficient='-1/Nk',
          transform='A=v_ip(k-q,k).conj() stacked over q (label r, extent nk); B=v_iq(k-q,k)')
    assert_exact_coverage(c.cases, route_equations())
    assert v['case_count'] == len(c.cases)
    assert sorted(v['recorded_cases']) == sorted(case['case_id'] for case in c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = accepted_validation()
    text = f'''# Periodic Gaussian-based G0W0 binary contraction corpus

## Scope and provenance

Five complex binary cases cover the Gaussian density-fitting,
analytic-continuation G0W0 route of Zhu and Chan, DOI
`10.1021/acs.jctc.0c00704`: Eq. (24) polarizability,
Eqs. (22)/(25)/(27) screened correlation self-energy, and Eq. (26) exchange
self-energy.  The Eq. (23) AO-to-MO setup is covered by the shared six-row
`o/v` corpus `../cd_ri_ao2mo_corpus/cases.csv`; the opt-in fork route realizes
all six setup binaries but does not re-count them here.  The full text is
https://doi.org/10.1021/acs.jctc.0c00704.  Finite-size corrections, frequency-grid generation,
Pade continuation, the QP nonlinear solve, and matrix inversion are not binary
contraction cases.

Every logical multi-tensor product is lowered to named two-input intermediates.
There is no N-ary row, q-aware fused kernel, local fitting prescription, or
machine-specific blocking. The screened inverse is supplied to `screened.left`
as Wc; inversion itself is outside the contraction layer. The `sigma.contract`
output is transposed into the native W buffer before `sigma.green`, preserving
both the CSV equation and the native orbital ordering.

## Indices and conventions

- `i,j`: occupied crystalline MOs, extent `o`.
- `a,b`: virtual crystalline MOs, extent `v`.
- `m,n,p,q`: general crystalline MOs; `nmo = o+v = nao` per k point in
  this route, so they ride the `ao` extent as in `../cd_ri_ao2mo_corpus`.
- `u,v`: crystalline AOs, extent `ao`.
- `P,Q`: auxiliary indices, extent `naux`.
- `r`: crystal-momentum index entering contracted (`K`) or operand-reusing (`M`/`N`) contractions under spec §3 Rule 2A, extent `nk`.

Extent relation (spatial family, spec §3): `ao = o + v = nmo` per k point —
both the crystalline AOs (`u,v`) and the general MOs (`m,n,p,q`) ride `ao`
at the same full-MO extent (verified at o=4, v=22, naux=98, nk=2).

Under spec §3 Rule 2A, contracted (`response.polarizability`, `sigma.exchange`)
and operand-reusing (`screened.left`) momentum axes enter the binary with label
`r` and domain `nk`, while momentum transfer `q`, pure-batch pairs `(k,k-q)` in
`sigma.contract` / `sigma.green`, and frequency points are call metadata and
outer-loop multiplicities. All operands are `c64`.

The paper Eq. (24) prefactor is `2/Nk`. PySCF 2.14's `get_rho_response` uses
`4/Nk`; validation therefore compares `2*Pi_paper` with that routine. The paper
route applies the same explicit factor of two before its dielectric inversion,
so the screened self-energy also matches native KRGWAC.

## Scaling and ordering

MACs are products of distinct index extents in one binary (including `nk` where
Rule 2A folds a momentum axis into the contraction). Remaining outer momentum
and frequency counts are call multiplicities rather than tensor extents. Cases
are sorted by degree, then occupied exponent, then auxiliary exponent. The exact
`macs` column is used for concrete extents; no benchmark timings were run.

{c.markdown_table()}

## Numerical verification

Run the single verification command from this directory:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

Diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points is evaluated through the
opt-in `pyscf.pbc.gw.paper_krgw_ac` route on the `qcbench-pyscf-routes` fork and
compared with native PySCF 2.14.0 KRGWAC. Both use full complex self-energies,
the same GDF tensors, and no finite-size correction. A fresh temporary recording
of the whole paper kernel saves and replays all {v['recorded_n_contractions']}
contractions, covering all five GW plus six shared AO-to-MO case types.

- MO-factor error (shared Eq. 23 setup): {v['df_factor_maxdiff']:.6e}.
- Polarizability error after the documented `4/Nk` code normalization: {v['response_maxdiff']:.6e}.
- Exchange self-energy error: {v['sigma_exchange_maxdiff']:.6e}.
- Maximum imaginary-grid correlation self-energy error: {v['sigma_correlation_maxdiff']:.6e}.
- Quasiparticle-energy error: {v['quasiparticle_energy_maxdiff']:.6e}.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Grid count and frequency count: {v['nk']}, {v['nw']}.
- Reference passed: `{v['reference_passed']}`; software route passed: `{v['software_route_passed']}`.
- Final passed: `{v['passed']}`.

Every recorded call is checked against `cases.csv` (or the shared route case
table for AO-to-MO), including its equation, coefficient, indices, shapes,
`complex128` dtype, exact call multiplicity, and reloaded numerical output.
`build_corpus.py` requires both acceptance stages and this recording contract,
and checks exact binary-call coverage in the fork's
`pyscf/pbc/gw/paper_krgw_ac.py`. The comparison exercises actual KRGWAC kernels
and complex off-Gamma tensors, not local equation transcriptions, monkeypatches,
or synthetic imports.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic GW cases')


if __name__ == '__main__':
    main()
