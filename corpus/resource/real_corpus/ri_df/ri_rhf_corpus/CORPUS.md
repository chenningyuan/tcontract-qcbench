# RI-HF energy binary contraction corpus

## Scope and provenance

This corpus contains the direct RI-HF energy contractions (setup and SCF-iteration stages) from Barca et al., *Multi-GPU RI-HF Energies and Analytic Gradients—Towards High Throughput Ab Initio Molecular Dynamics* (arXiv:2407.19614), Eqs. (4)–(18). The published article is linked at https://doi.org/10.1021/acs.jctc.4c00877. There are 6 unique two-input cases and no N-ary corpus rows. The 13 analytic-gradient contractions from the same paper are catalogued in the sibling `../ri_rhf_gradient_corpus`.

DFT is covered in the following sense: exact exchange uses the same K-build. The exchange-correlation potential and kernel require numerical quadrature and are deliberately excluded. DIIS, Roothaan solves, BFGS, and AO-integral generation are not contraction cases.

## Index domains

- `i,j,k,l,m,n`: occupied MO indices, extent `o`.
- `a,b,c,d,e,f`: virtual MO indices, extent `v`.
- `u,v`: AO indices, extent `ao` (also called `nao`).
- `P,Q`: auxiliary/fitting indices, extent `naux`.

The MO coefficients use `C[mu,i] = C_i_mu`, so their einsum labels are `ui` and `vi` (AO row, occupied-MO column). `A^L` satisfies `A^L (A^L)^T = A^{-1}` and is not an extra inverse metric to apply again.

## Source normalization correction

The verified route differentiates main Eqs. (19) and (29) with the paper's closed-shell convention `D=2CC`. This gives the exchange energy `E_X = -sum_ijP (B_ij^P)^2 = 0.5 * sum_uv D_uv K_uv`. The printed Eq. (30) instead carries `-1/2` with `+1/4`; it is not consistent with Eqs. (19), (29), and the stated density convention. We therefore do **not** claim that the literal Eq. (30) reproduces PySCF. The K case keeps the corrected `-1` coefficient; `verify_paper_route.py` evaluates `E_X` through the algebraically identical `0.5 * sum_uv D_uv K_uv` form because the occupied-pair transform `iuP,uj->ijP` is a gradient-stage contraction owned by `../ri_rhf_gradient_corpus`.

No packed or machine-specific blocking is included in the corpus.

## Scaling and ordering

MACs are the product of all distinct non-component index extents in each binary. Coefficients and output permutations do not change this count. The sequence is ordered by total degree, then occupied exponent, then auxiliary exponent. Use the exact `macs` column to rank at concrete extents rather than treating the formal sequence as a timing prediction.

## Full corpus

| Seq | Case | Source | Bare binary | MACs | Coeff. |
|---:|---|---|---|---|---:|
| 1 | `df.factor` | main(7-10) | `uvQ,QP->uvP` | `ao^2*naux^2` | +1 |
| 2 | `exchange.matrix` | main(17) | `iuP,ivP->uv` | `ao^2*o*naux` | -1 |
| 3 | `exchange.occupied_transform` | main(17-18) | `uvP,vi->iuP` | `ao^2*o*naux` | +1 |
| 4 | `coulomb.aux_density` | main(14) | `uvP,uv->P` | `ao^2*naux` | +1 |
| 5 | `coulomb.matrix` | main(14) | `P,uvP->uv` | `ao^2*naux` | +1 |
| 6 | `density.occupied` | main(6) | `ui,vi->uv` | `ao^2*o` | +2 |

The `paper_term` column in `cases.csv` gives the equation-level meaning of every case. Per-operand domains and symbolic shapes are included.

## Verification status

- Coulomb J error vs PySCF: 1.421e-14.
- Exchange K error vs PySCF: 7.994e-15.
- J/K agreement is therefore at machine precision.
- Electronic-energy error vs PySCF: 8.527e-14 hartree.
- Two-electron-energy error vs PySCF: 2.132e-14 hartree.
- Energy checks pass. The exchange energy uses the explicitly documented normalization derived from main Eqs. (19) and (29), not the inconsistent printed prefactors in Eq. (30). This distinction is also recorded in `validation.json`. Gradient checks live in `../ri_rhf_gradient_corpus/validation.json`.

`build_corpus.py` checks that the 6 rows match the 6 literal einsums in `verify_paper_route.py`. No performance benchmark was run.
