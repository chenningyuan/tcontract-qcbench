# RI-HF-gradient binary contraction corpus

## Scope and provenance

This corpus contains the direct RI-HF analytic-gradient contractions from Barca et al., *Multi-GPU RI-HF Energies and Analytic Gradients—Towards High Throughput Ab Initio Molecular Dynamics* (arXiv:2407.19614), Eqs. (20), (26)–(27), and (31)–(35). The published article is linked at https://doi.org/10.1021/acs.jctc.4c00877. There are 13 full-index two-input cases and no N-ary corpus rows. The energy contractions (setup and SCF-iteration stages) from the same paper are catalogued in the sibling `../ri_rhf_corpus`.

DIIS, Roothaan solves, BFGS, and AO-integral generation are not contraction cases.

## Prerequisites

The gradient route consumes four energy-stage contractions whose corpus rows live in `../ri_rhf_corpus`: `df.factor` (`uvQ,QP->uvP`), `density.occupied` (bare binary `ui,vi->uv`, the same equation string as `gradient.weighted_density` but unweighted; the gradient case uses `epsilon_i C_i_mu`, so they are distinct quantities, not duplicates), `coulomb.aux_density` (`uvP,uv->P`), and `exchange.occupied_transform` (`uvP,vi->iuP`). They appear in `verify_paper_route.py` only as prerequisites; `build_corpus.py` asserts they are the only einsums beyond the 13 corpus rows.

## Index domains

- `i,j,k,l,m,n`: occupied MO indices, extent `o`.
- `a,b,c,d,e,f`: virtual MO indices, extent `v`.
- `u,v`: AO indices, extent `ao` (also called `nao`).
- `P,Q`: auxiliary/fitting indices, extent `naux`.
- `x`: Cartesian derivative component; it does not contribute to the per-component MAC scaling. Full gradients carry multiplicity `3*natm`.

The MO coefficients use `C[mu,i] = C_i_mu`, so their einsum labels are `ui` and `vi` (AO row, occupied-MO column). The occupied-pair transform uses the remaining AO index: `iuP,uj->ijP`. `A^L` satisfies `A^L (A^L)^T = A^{-1}` and is not an extra inverse metric to apply again.

## Source normalization correction

The factorized contractions are printed in Eqs. (34) and (35). Eqs. (19) and (29) are the general gradient and exchange expressions used to derive the normalization; Eq. (19) does not itself print the `C*X*C` or `X*X` contractions. The verified route differentiates main Eqs. (19) and (29) with the paper's closed-shell convention `D=2CC`. This gives `Y = D*L - 2*C*X*C` and `Z = L*L - 2*X*X`. The printed exchange contributions in Eqs. (34) and (35) instead carry `-1/2` and `-1/2`; they are not consistent with Eqs. (19), (29), and the stated density convention. Algorithm 2 also writes `L=sum_i X_ii`, which requires a different normalization from Eq. (26). We therefore do **not** claim that the literal later equations reproduce PySCF. The CSV marks the two corrected exchange contractions explicitly; all other equations retain their printed forms. The corresponding exchange-energy normalization of Eq. (30) is documented in `../ri_rhf_corpus`.

For the numerical route, `int3c2e_ip1` and `int2c2e_ip1` are one-sided negative derivatives. AO-center slicing, auxiliary-center slicing, and symmetric-partner factors are assembly details, not extra logical contractions. The numerical verifier is full-index.

## Scaling and ordering

MACs are full-index products of the distinct non-component index extents. The lower-triangular `A^L` is an implementation sparsity, not a packed corpus index: `gradient.X` and `gradient.L` are counted as dense `naux^2` contractions. Packing the auxiliary index costs more than it saves here. Coefficients and output permutations do not change the count. The sequence is ordered by total degree, then occupied exponent, then auxiliary exponent.

## Full corpus

| Seq | Case | Source | Bare binary | MACs | Coeff. |
|---:|---|---|---|---|---:|
| 1 | `gradient.Y_transform2` | main(34);normalization corrected | `ui,ivP->uvP` | `ao^2*o*naux` | -2 |
| 2 | `gradient.X` | main(31-32) | `PQ,ijQ->ijP` | `o^2*naux^2` | +1 |
| 3 | `gradient.Z_pair` | main(35);normalization corrected | `ijP,ijQ->PQ` | `o^2*naux^2` | -2 |
| 4 | `gradient.Y_transform1` | main(34) | `ijP,vj->ivP` | `ao*o^2*naux` | +1 |
| 5 | `gradient.pair_factor` | main(31-32) | `iuP,uj->ijP` | `ao*o^2*naux` | +1 |
| 6 | `gradient.Y_derivative` | main(33) | `xpij,ijp->x` | `ao^2*naux` | +1 |
| 7 | `gradient.Y_outer` | main(34) | `uv,P->uvP` | `ao^2*naux` | +1 |
| 8 | `gradient.weighted_density` | main(20) | `ui,vi->uv` | `ao^2*o` | +2 |
| 9 | `gradient.L` | main(26-27) | `Q,PQ->P` | `naux^2` | +1 |
| 10 | `gradient.Z_derivative` | main(33) | `xpq,pq->x` | `naux^2` | -1/2 |
| 11 | `gradient.Z_outer` | main(35) | `P,Q->PQ` | `naux^2` | +1 |
| 12 | `gradient.hcore` | main(33) | `xuv,uv->x` | `ao^2` | +1 |
| 13 | `gradient.overlap` | main(33) | `xuv,uv->x` | `ao^2` | -1 |

The `paper_term` column in `cases.csv` gives the equation-level meaning of every case. Per-operand domains and symbolic shapes are included.

## Verification status

- Electronic-gradient error vs PySCF: 4.885e-15.
- Gradient checks pass. The contractions themselves are Eqs. (34) and (35); the gradient uses the explicitly documented normalization derived from main Eqs. (19) and (29), not the inconsistent printed exchange prefactors in Eqs. (34) and (35). This distinction is also recorded in `validation.json`. Energy checks for the prerequisite route live in `../ri_rhf_corpus/validation.json`.

`build_corpus.py` checks that the 13 full equations plus the four prerequisites are exactly the einsums in the paper-route functions. No performance benchmark was run.
