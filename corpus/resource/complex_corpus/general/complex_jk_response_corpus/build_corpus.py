#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.scf import paper_jk_response

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_jk_response.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            equations.append(paper_jk_response.CASES[node.args[1].value].equation)
    return equations


def require_validation(v, cases=None):
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') is True
    assert v['passed'] == (v['reference_passed'] and v['software_route_passed'])
    n_contractions = v.get('recorded_n_contractions')
    assert isinstance(n_contractions, int) and not isinstance(n_contractions, bool)
    assert n_contractions > 0
    binary_maxdiff = v.get('recorded_binary_maxdiff')
    assert isinstance(binary_maxdiff, (int, float)) and not isinstance(binary_maxdiff, bool)
    assert 0 <= binary_maxdiff < 1e-10
    counts = v.get('recorded_n_calls_per_case')
    assert isinstance(counts, dict) and counts
    assert all(isinstance(count, int) and not isinstance(count, bool) and count > 0
               for count in counts.values())
    assert sum(counts.values()) == n_contractions
    if cases is not None:
        case_ids = {case['case_id'] for case in cases}
        assert v.get('case_count') == len(case_ids)
        assert set(counts) == case_ids
        recorded_cases = v.get('recorded_cases')
        assert isinstance(recorded_cases, list) and len(recorded_cases) == len(case_ids)
        assert set(recorded_cases) == case_ids


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v)
    reference = reference_dims(v)
    c = Corpus({**{x: 'ao' for x in 'uvrs'}}, reference=reference)
    c.add('response.coulomb.matrix', 'response', 'DEFK2021(15a)',
          'C_mu_nu^sigma_sigma(N) = sum_tau_omega Re[P_omega_tau^aa(N)+P_omega_tau^bb(N)] (mu_nu|tau_omega)',
          'uvrs,sr->uv')
    c.add('response.exchange.matrix', 'response', 'DEFK2021(15b)',
          "K_mu_nu^sigma_sigma'(N) = sum_tau_omega P_tau_omega^sigma_sigma'(N) (mu_tau|omega_nu)",
          'urvs,rs->uv')
    assert_exact_coverage(c.cases, route_equations())
    require_validation(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v, c.cases)
    text = rf'''# Complex GHF/GKS J/K response binary contraction corpus

## Scope and provenance

{len(c.cases)} two-input cases implement the direct Coulomb and exchange response
matrices from Desmarais, Erba, Flament, and Kirtman, *Perturbation Theory
Treatment of Spin-Orbit Coupling II: A Coupled Perturbed Kohn-Sham Method*,
DOI `10.1021/acs.jctc.1c00460`, Eqs. (15a) and (15b). The published paper is
linked at https://doi.org/10.1021/acs.jctc.1c00460 and is the only source.

The equations define \(C(N)\) and \(K(N)\) at arbitrary perturbation order \(N\),
so the first-order CPHF/CPKS terms are obtained directly without reinterpreting
a ground-state equation. Eq. (14b) combines them as \(H(1)=C(1)-aK(1)+V(1)+u_{{SO}}\).
The exchange weight and XC potential are outside the bare binaries. No density
fitting, Kumar transposed-exchange convention, fitted four-index ERI, MO
projection, response solver, derivative integral, or XC kernel is included.

## Indices and scaling

- `u,v,r,s`: real AO indices \(\mu,\nu,\tau,\omega\), extent `ao`.
- `sigma,sigma'` in the paper terms denote spin blocks, not einsum labels.
- `P(N)`: complex generalized-spinor response density at order \(N\).

Extent relation (spatial family, spec §3): rows carry only `ao`, the real
spatial AO basis (nao=24 at verification); the spinor structure — nso=48 —
lives in the tensor values and spin blocks, not in any extent, and `o`/`v`
are unused (`ao = o + v` for the underlying molecule).

Coulomb uses \(\mathrm{{Re}}(P^{{\alpha\alpha}}+P^{{\beta\beta}})\) and is diagonal
in spin. Exchange uses the full complex `aa`, `bb`, `ab`, and `ba` blocks
independently; the off-diagonal blocks are not independently Hermitian. Spin
assembly, conjugation, and transpose are not additional contractions. Both
binaries cost `ao^4`. The response density and exchange blocks are complex; the
bare Coulomb output is real, and spinor assembly preserves the density dtype.

{c.markdown_table()}

## Numerical verification

Water/cc-pVDZ with a general complex Hermitian spinor response matrix is evaluated
by the opt-in `pyscf.scf.paper_jk_response` route on the `qcbench-pyscf-routes`
fork. Independent default `GHF.get_jk` and `GKS.get_jk` calls provide references.
All four complex exchange blocks are evaluated independently. Fresh GHF and GKS
recordings capture {v['recorded_n_contractions']} contractions across all
{v['case_count']} cases. Every saved call is checked against `cases.csv` for case,
equation, coefficient, shapes, dtypes, and call count, and its output is recomputed
from the saved operands. Temporary recordings are never reused.

Run the complete verification from this directory with:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

- GHF Coulomb error: {v['ghf_coulomb_maxdiff']:.6e}.
- GHF exchange error: {v['ghf_exchange_maxdiff']:.6e}.
- GHF `C-K` response error: {v['ghf_response_maxdiff']:.6e}.
- GKS Coulomb error: {v['gks_coulomb_maxdiff']:.6e}.
- GKS exchange error: {v['gks_exchange_maxdiff']:.6e}.
- Hybrid GKS `C-c_x K` Hartree/exact-exchange error: {v['gks_hybrid_hf_part_maxdiff']:.6e}.
- Coulomb spin-off-diagonal magnitude: {v['ghf_coulomb_offdiagonal_maxabs']:.6e}.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Reference passed: `{v['reference_passed']}`; software route passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}` (requires both stages).

`full_gks_verified` is false because the noncollinear XC kernel is excluded.
`build_corpus.py` checks exact binary-call coverage against `paper_route` in the
fork's `pyscf/scf/paper_jk_response.py` and requires both verification stages and
complete recording summary fields before generating this document.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} complex GHF/GKS J/K response cases')


if __name__ == '__main__':
    main()
