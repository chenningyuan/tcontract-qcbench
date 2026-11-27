# TDHF/CIS binary response-contraction corpus

## Scope and provenance

Fifteen two-input cases cover a density-fitted response application for
Tamm–Dancoff TDDFT/CIS (A block), full TDHF/RPA (B block), and the
Hartree/exact-exchange part of hybrid TDDFT. There are no N-ary products. The
corpus unit is one response application (sigma vector), not a Davidson
eigensolver or an excitation-energy workflow.

*Naming.* Every contraction is a TDHF/CIS object (Coulomb, exact exchange,
Fock terms, AO/MO transforms). The hybrid-TDDFT coverage is its
Hartree/exact-exchange part only; no TDDFT-specific XC-kernel term exists as
a binary contraction. The corpus is named `df_tdhf_corpus`: for a mean-field
response method the choice of fitting basis is part of the method, and this
corpus is validated with the JK-fitting auxiliary (`cc-pVDZ-JKFIT`), so the
`df` prefix is informative. The post-HF corpora keep the `ri` prefix because
their auxiliary is always the correlation-fitting `cc-pVNZ-RI` basis and the
prefix would carry no information there.

Ground-state steps are deliberately excluded: the metric-factorized
three-center integrals and DF J/K formation belong to the RI-HF corpus
(`../ri_rhf_corpus`, Barca et al. Eqs. (4)–(35)). This corpus starts from the
raw three-center integrals `I^P_mu_nu` and the Coulomb metric `V`.

Every case is transcribed from a single source, so index conventions are
consistent throughout:

D. Mester and M. Kállay, *Reduced-Scaling Approach for Configuration
Interaction Singles and Time-Dependent Density Functional Theory Calculations
Using Hybrid Functionals*, *J. Chem. Theory Comput.* 15, 1690 (2019), DOI
[10.1021/acs.jctc.8b01199](https://doi.org/10.1021/acs.jctc.8b01199).
The DOI link is the canonical source; no local PDF is required.

- **Table 1** — the complete AO-driven sigma-vector working equations:
  steps 1(a)–1(c) Coulomb, 2(a)–2(d) exchange and back-projection,
  3(a)–3(b) Fock terms.
- **Eq. (12)** — the AO→MO three-center integral transforms.
- **The TDHF/TDDFT note following Table 1** — the B-block exchange
  `sum_bj (ib|ja) c^b_j`. MK's instruction is that step 2(a)'s `C_nu_j` is
  interchanged by the half-transformed trial vector `c~_nu_j` from step 2(b).
  Read consistently, this means the two legs of step 2 **swap** which one
  carries the trial vector: the A block has `X` with `C_nu_j` and `Y` with
  `c~`, while the B block has `X` with `c~`
  (`response.exchange.b_trial_pair`) and `Y` with the plain occupied
  coefficient. The `W` contraction and the final projection are therefore the
  same binaries in both blocks. (Applying `c~` on *both* legs would be
  quadratic in the trial vector and is not a linear-response term.) The
  B-block Coulomb shares the A-block cases because `(ia|jb) = (ia|bj)` by ERI
  pair symmetry.

## Indices and conventions

- `u,v,r,s`: AO indices, extent `ao` (MK's `mu,nu,lambda,sigma`).
- `i,j`: occupied MO indices, extent `o`.
- `a,b`: virtual MO indices, extent `v`.
- `P,Q`: auxiliary indices, extent `naux`.
- `c~`: half-transformed trial vector (`response.half_transform`).
- `D`: AO transition density (`response.density.ao`).
- `X,Y,Z,W,U`: MK's Table 1 intermediates.

The printed factors `2` (singlet Coulomb) and `alpha_X` (HF-exchange fraction)
in step 2(d) are applied when assembling `M = 2 Z~ - alpha_X W` outside the
bare binaries. Triplet TDA drops the Coulomb term. The metric inverse `V^{-1}` is formed by linear algebra outside
the binaries; it is *applied* by the printed products in the corpus. The Fock
terms 3(a)–3(b) use the full Fock matrix in the MO basis, which is diagonal
for canonical orbitals. The RPA metric signs and the Davidson diagonalization
are outside the corpus. The XC-kernel quadrature is excluded.

MACs are products of all distinct index extents with unit coefficient. The
sequence is a formal degree order, not a timing ranking; exact `macs` and
per-extent exponents are in `cases.csv`.

## Full corpus

| Seq | Case | Source | Bare binary | MACs | Coeff. |
|---:|---|---|---|---|---:|
| 1 | `response.exchange.occupied_half` | MK(T1.2a) | `ui,uvP->ivP` | `ao^2*o*naux` | +1 |
| 2 | `response.exchange.transform` | MK(T1.2b) | `rsQ,sj->rjQ` | `ao^2*o*naux` | +1 |
| 3 | `response.exchange.metric` | MK(T1.2a) | `PQ,ijQ->ijP` | `o^2*naux^2` | +1 |
| 4 | `response.exchange.b_trial_pair` | MK(TDHF note;T1.2a with c~) | `ivP,vj->ijP` | `ao*o^2*naux` | +1 |
| 5 | `response.exchange.matrix` | MK(T1.2c);TDHF note | `ijQ,rjQ->ri` | `ao*o^2*naux` | +1 |
| 6 | `response.exchange.occupied_pair` | MK(T1.2a) | `vj,ivP->ijP` | `ao*o^2*naux` | +1 |
| 7 | `response.coulomb.aux` | MK(T1.1a) | `uvQ,uv->Q` | `ao^2*naux` | +1 |
| 8 | `response.coulomb.matrix` | MK(T1.1c) | `P,rsP->rs` | `ao^2*naux` | +1 |
| 9 | `response.density.ao` | MK(T1.1a) | `uj,vj->uv` | `ao^2*o` | +1 |
| 10 | `response.output.occupied` | MK(T1.2d) | `si,rs->ri` | `ao^2*o` | +1 |
| 11 | `response.half_transform` | MK(T1.1a,2b) | `vb,jb->vj` | `ao*o*v` | +1 |
| 12 | `response.output.virtual` | MK(T1.2d) | `ra,ri->ia` | `ao*o*v` | +1 |
| 13 | `response.fock.virtual` | MK(T1.3a) | `ab,ib->ia` | `o*v^2` | +1 |
| 14 | `response.fock.occupied` | MK(T1.3b) | `ij,ja->ia` | `o^2*v` | -1 |
| 15 | `response.coulomb.metric` | MK(T1.1b) | `PQ,Q->P` | `naux^2` | +1 |

## Verification

On H2O/cc-pVDZ with cc-pVDZ-JKFIT (`nao=24`, `o=5`, `v=19`, `naux=116`),
against PySCF 2.14.0:

- Singlet TDA error: 1.570e-11. Triplet TDA error: 1.570e-11.
- Full TDHF RPA error: 2.157e-12. Casida B-block error: 1.142e-13.
- Hybrid TDDFT Hartree/exact-exchange part error: 2.985e-12.
- Singlet TDA with V^{-1} applied by linear solve: **4.441e-15**.

The TDA errors with an explicit metric inverse are ~1e-11 because `cond(V)`
is 2.4e6 on this system; applying the same printed products by linear solve
(`scipy.linalg.solve`) reproduces PySCF to machine precision, confirming the
binaries are exact and the residual is inverse-conditioning only.

`tdhf_full_rpa_verified` and `cis_tda_verified` are true.
`full_tddft_verified` is **false** because the XC-kernel quadrature is outside
this contraction corpus. `validation.json` records the scoped `passed: true`.
`build_corpus.py` checks exact binary coverage against `response_common.py`.
No performance benchmark was run.
