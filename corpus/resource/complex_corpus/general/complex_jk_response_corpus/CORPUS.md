# Complex GHF/GKS J/K response binary contraction corpus

## Scope and provenance

2 two-input cases implement the direct Coulomb and exchange response
matrices from Desmarais, Erba, Flament, and Kirtman, *Perturbation Theory
Treatment of Spin-Orbit Coupling II: A Coupled Perturbed Kohn-Sham Method*,
DOI `10.1021/acs.jctc.1c00460`, Eqs. (15a) and (15b). The published paper is
linked at https://doi.org/10.1021/acs.jctc.1c00460 and is the only source.

The equations define \(C(N)\) and \(K(N)\) at arbitrary perturbation order \(N\),
so the first-order CPHF/CPKS terms are obtained directly without reinterpreting
a ground-state equation. Eq. (14b) combines them as \(H(1)=C(1)-aK(1)+V(1)+u_{SO}\).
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

Coulomb uses \(\mathrm{Re}(P^{\alpha\alpha}+P^{\beta\beta})\) and is diagonal
in spin. Exchange uses the full complex `aa`, `bb`, `ab`, and `ba` blocks
independently; the off-diagonal blocks are not independently Hermitian. Spin
assembly, conjugation, and transpose are not additional contractions. Both
binaries cost `ao^4`. The response density and exchange blocks are complex; the
bare Coulomb output is real, and spinor assembly preserves the density dtype.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `response.coulomb.matrix` | response | DEFK2021(15a) | `uvrs,sr->uv` | — | `ao^4` | `331776` | +1 |
| 2 | `response.exchange.matrix` | response | DEFK2021(15b) | `urvs,rs->uv` | — | `ao^4` | `331776` | +1 |

## Numerical verification

Water/cc-pVDZ with a general complex Hermitian spinor response matrix is evaluated
by the opt-in `pyscf.scf.paper_jk_response` route on the `qcbench-pyscf-routes`
fork. Independent default `GHF.get_jk` and `GKS.get_jk` calls provide references.
All four complex exchange blocks are evaluated independently. Fresh GHF and GKS
recordings capture 10 contractions across all
2 cases. Every saved call is checked against `cases.csv` for case,
equation, coefficient, shapes, dtypes, and call count, and its output is recomputed
from the saved operands. Temporary recordings are never reused.

Run the complete verification from this directory with:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

- GHF Coulomb error: 5.329071e-15.
- GHF exchange error: 4.213000e-15.
- GHF `C-K` response error: 6.241889e-15.
- GKS Coulomb error: 4.773959e-15.
- GKS exchange error: 4.645572e-15.
- Hybrid GKS `C-c_x K` Hartree/exact-exchange error: 7.105800e-15.
- Coulomb spin-off-diagonal magnitude: 0.000000e+00.
- Reloaded recorded-binary error: 0.000000e+00.
- Reference passed: `True`; software route passed: `True`.
- Passed: `True` (requires both stages).

`full_gks_verified` is false because the noncollinear XC kernel is excluded.
`build_corpus.py` checks exact binary-call coverage against `paper_route` in the
fork's `pyscf/scf/paper_jk_response.py` and requires both verification stages and
complete recording summary fields before generating this document.
