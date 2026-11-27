# MO RI-J/K response-contraction corpus from Neese–Olbrich (2002)

## Scope and provenance

This corpus contains four two-input contractions for the **MO-basis
resolution-of-the-identity Coulomb and exchange response kernels** \(J[Q]\)
and \(K[Q]\), derived from

F. Neese and G. Olbrich, *Efficient use of the resolution of the identity
approximation in time-dependent density functional calculations with hybrid
density functionals*, Chem. Phys. Lett. **362**, 170–178 (2002), DOI
[10.1016/S0009-2614(02)01053-9](https://doi.org/10.1016/S0009-2614(02)01053-9).
The DOI link is the canonical source; no local PDF is required.

The paper’s response is the **occupied-virtual block**: trial vector
\(t_I^{jb}\) with output \(i,a\). The corpus writes the same block for a
general occupied-virtual matrix \(Q_{jb}\); it does **not** use a full
\(nmo\times nmo\) response matrix. The TDDFT eigenvalue problem, the XC
kernel, the Fock terms, and the trial-vector machinery are outside the
corpus.

## Terms retained

The MO RI-J kernel is Eqs. (23)–(24):

```text
g_P       = Σ_{jb} (P|jb) Q_{jb}          RI-J fit vector
V d       = g                              metric solve, outside the binaries
J_{ia}[Q] = C_J Σ_P (P|ia) d_P             RI-J response matrix
```

The MO RI-K kernel is Eqs. (25)–(31). The \(V^{-1/2}\)-transformed
three-index integrals are inputs:

```text
(~P|ab)   = Σ_{P'} (P'|ab) V^{-1/2}_{P'P}   Eq. (26), outside the binaries
X_P^{ja}  = Σ_b Q_{jb} (~P|ab)             Eq. (30)
K_{ia}[Q] = -C_X Σ_{jP} X_P^{ja} (ij|~P)   Eq. (31)
```

This is the paper’s O(N⁴) RI-K algorithm, not the O(N⁵) direct form of
Eq. (29). Only the two contractions that form \(X_P^{ja}\) and \(K_{ia}[Q]\)
are retained.

The weights \(C_J\) and \(C_X\) are the TDDFT/CIS coefficients of the
paper’s Table 1; they are applied outside the bare binaries. The Coulomb
metric solve is also outside: `J.fit` produces \(g_P\), and `J.matrix`
consumes the solved \(d_P\).

One printed-index detail: Eq. (24) reuses \(g_P\), but the fitted vector is
the solution \(d_P\) of Eq. (20) (compare Eq. (18), which uses \(d_I^p\)).
The corpus uses \(d_P\); using \(g_P\) directly in Eq. (24) would omit the
metric inverse.

## Excluded terms

- No XC-kernel quadrature, Fock/overlap terms, or TDDFT eigenvalue solver.
- No `V^{-1/2}` transform or metric-solve case; those are input preparation
  and linear algebra, not two-input response contractions.
- No AO-basis terms and no ground-state SCF.
- No full-MO \(nmo\times nmo\) response matrix; only the paper’s
  occupied-virtual \(j,b\to i,a\) block.
- No O(N⁵) direct exchange term; the O(N⁴) factorization of Eqs. (30)–(31)
  is used.

## Indices and conventions

- `i,j,k,l`: occupied MOs, extent `o`.
- `a,b,c,d`: virtual MOs, extent `v`.
- `P`: auxiliary function, extent `naux`; `P'` is a dummy auxiliary index
  in the metric factor.
- `Q_{jb}`: occupied-virtual response matrix. Spin labels are suppressed;
  the verification uses a closed-shell RHF reference.
- `(~P|ab)`: the \(V^{-1/2}\)-transformed RI-K three-index integral,
  Eq. (26), treated as an input.
- Vocabulary: the `J.*`/`K.*` case ids keep the papers' `J`/`K` symbols. In
  the project vocabulary (`out/cases_csv_format.md` §2.1) `J` ≡ `coulomb`
  and `K` ≡ `exchange`; the four ids are frozen (transcribed into the merged
  qcbench harness — renaming strands pins) and are the Coulomb/exchange
  response kernels for which df_tdhf's `response.coulomb.*` and
  ri_rhf/df_tdhf's `exchange.*` ids are the conforming tokens.

## Full corpus

| Seq | Case | Source | Bare binary | MACs | Coeff. |
|---:|---|---|---|---|---:|
| 1 | `K.aux` | Neese Eq. (30) | `Pab,jb->Pja` | `o*v^2*naux` | +1 |
| 2 | `K.matrix` | Neese Eq. (31) | `Pja,Pij->ia` | `o^2*v*naux` | -1 |
| 3 | `J.fit` | Neese Eq. (23) | `Pjb,jb->P` | `o*v*naux` | +1 |
| 4 | `J.matrix` | Neese Eq. (24) | `Pia,P->ia` | `o*v*naux` | +1 |

At `o=5, v=19, naux=116` the exact MAC counts are 209,380 (`K.aux`),
55,100 (`K.matrix`), and 11,020 for each Coulomb case. The leading formal
degree is 4.

Per-operand domains, shapes, summed-index domains, coefficients, and exact
monomial exponents are in `cases.csv`.

## Verification

On H2O/cc-pVDZ with cc-pVDZ-JKFIT (`nao=24`, `o=5`, `v=19`, `naux=116`),
using PySCF 2.14.0:

- `J.matrix` vs the direct MO RI contraction: `1.380e-12`.
- `K.matrix` vs the direct MO RI contraction: `1.554e-15`.
- DF error against the exact MO ERIs: `J` `7.127e-4`, `K` `3.135e-4`
  (the expected RI fitting error; not a contraction error).
- `passed: true`.

The direct reference is built from the *same* RI metric and three-index
integrals, so the agreement checks the contraction indices and the
`V^{-1/2}` RI-K factorization, not the DF approximation itself.

## Revision note (2026-11-09)

The corpus was renamed from `df_jk_response_corpus` to
`ri_jk_response_corpus`. The previous four AO-basis Kumar Eq. (31) cases
were removed together with `kumar2018_qua25639.pdf`. The new cases are the
MO-basis RI-J/K response kernels of Neese–Olbrich for the paper’s
occupied-virtual block: `J.fit`, `J.matrix`, `K.aux`, `K.matrix`. No AO
case and no full-MO response matrix are used.
