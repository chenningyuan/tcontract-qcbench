# Conventional EOM-IP-CCSD binary contraction corpus from Pieniazek’s thesis (2008)

## Scope and provenance

This corpus contains 11 binary cases for one canonical right EOM-IP-CCSD
sigma1/sigma2 application, including the EOM-specific I6 and T4 intermediates.
The equations are the R3 = 0 subset of the right-sigma expressions in
P. A. Pieniazek, *Electronic Structure and Spectroscopy of Radicals in the Gas
and Condensed Phases*, PhD dissertation, University of Southern California,
August 2008, **Tables C.1–C.3** (pp. 258–260). The thesis is available through
the [iOpenShell people page](https://iopenshell.usc.edu/people/).

The related journal article Pieniazek, Bradforth, and Krylov, *Charge
localization and Jahn–Teller distortions in the benzene dimer cation*,
J. Chem. Phys. 129, 074104 (2008), DOI
[10.1063/1.2969107](https://doi.org/10.1063/1.2969107), is context only: it
points to EPAPS document `E-JCPSA6-129-625833` and does **not** print Tables
C.1–C.3. The corpus equations and source labels are taken from the thesis, not
from the article.

The corpus is **EOM-IP-CCSD only**. The source tables also contain the 3h2p
(EOM-IP-CC(2,3)) blocks H_ST, H_DT, H_TS, H_TD, H_TT, the sigma3 equation, and
the left-vector/density/xi expressions of Tables C.4–C.7. None of those is
retained. The retained terms are exactly the R3 = 0 terms of the right sigma1
and sigma2 equations; no EA or EE equation is included.

The retained binaries use ordinary four-index antisymmetrized ERIs and contain no
auxiliary index. They are not an RI/CD on-the-fly reassembly schedule. The
existing DF tensor fixture is used only as a numerical convenience for validation;
it is not part of the retained contraction definitions and no RI term is included.

## Source corrections (audit 2026-11-08)

The first version of this corpus carried coefficient/sign adjustments that were
not literal transcriptions of the source. The corrected corpus uses the source
coefficients for the ten non-T4 terms:

| Term | Thesis (Table C.1) | Previous corpus | Corrected corpus | Why |
|---|---|---|---|---|
| `sigma2.woooo` | `+sum_kl I4_ijkl r_kl^a` | `+1/2` with `I4 = W_klij` | `+1` with `I4 = (1/2) W_klij` | There is no external 1/2 in the source. The 1/2 is already inside the Table C.2 I4 definition; `W_klij` is twice that I4. |
| `sigma2.wovvo` | `-P_ij sum_kb r_ik^b I1_jbka` | `+1` with `I1 = W_kabj` | `-1` with `I1 = -W_kabj` | The Table C.2 I1 is the negative of PySCF's `W_mbej`; the printed `-P_ij` is correct and needs no sign flip. |
| `sigma2.i2` | `+sum_k r_k I2_ijka` | `-1` with `I2 = W_kaij` | `+1` with `I2 = -W_kaij` | The Table C.2 I2 is the negative of PySCF's `W_kaij` (leading term `-<ij||ka>`). |

The I4 correction is the reported `sigma2.woooo` bug: the literal source term is
`+sum_kl I4_ijkl r_kl^a`, not `+(1/2) sum_kl I4_ijkl r_kl^a`.

### T4 sign discrepancy

Thesis Table C.3 prints

```text
T4_a = -(1/2) sum_klb r_kl^b <kl||ab>.
```

Together with the printed `+sum_b T4_b t_ij^ab` of Table C.1, that gives the
negative of the standard EOM-IP-CCSD term and of
`pyscf.cc.eom_gccsd.ipccsd_matvec`. The analogous E2013 Table III
`T(4)` intermediate is printed with a plus. The corpus therefore keeps the validated
`+1/2` for T4 and the printed `+1` for `sigma2.t4`, so that the T4 intermediate
and the sigma2.t4 case are mutually consistent and numerically validated. The
discrepancy is recorded in `validation.json`
(`source_sign_discrepancies.T4`). No other source sign was changed.

## Indices and tensor conventions

- `i,j,k,l,m,n`: occupied spin orbitals, extent `o=2*o_spatial`.
- `a,b,c,d,e,f`: virtual spin orbitals, extent `v=2*v_spatial`.
- `r_i` and antisymmetric `r_ij^a` are 1-hole and 2-hole–1-particle right amplitudes.
- `r_paper[i,j,a] = r_pyscf[j,i,a]`; the sigma2 output is permuted the same way.
- `F_ij`, `F_ia`, `F_ab` are the Table C.2 intermediates. In the PySCF fixture
  `F_ij = Foo_ji`, `F_ia = Fov`, `F_ab = Fvv`.
- `I1_iajb` is the Table C.2 intermediate. In the PySCF fixture the corpus case tensor
  `I1_jbka` equals `-W_kabj`; the sigma term uses the printed `-P_ij`.
- `I2_ijka` is the Table C.2 intermediate; `I2_ijka = -W_kaij` in the PySCF
  fixture. The printed Table C.2 I2 formula has index typos in its trailing
  terms; its leading term is `-<ij||ka>` and the identity above is checked by
  the `sigma2.i2` route.
- `I4_ijkl` is the Table C.2 intermediate; `I4_ijkl = (1/2) W_klij` in the
  PySCF fixture. The sigma coefficient is `+1`.
- `I6_klic = <kl||ic> - sum_d t_i^d <kl||cd>` is built once per EOM problem.
- `T4_a = +(1/2) sum_klb <kl||ab> r_kl^b` is rebuilt for each response vector;
  the source prints a leading minus (see above).
- The OOVV and OOOV integral blocks and `t1`, `t2`, Fock, and W tensors are inputs.
- `P_ij(x)=x_ij-x_ji`. Permutations and tensor combinations are metadata, not extra binaries.
- The `-E_CC r_i` and `-E_CC r_ij^a` shifts in Table C.1 are scalar terms, not
  two-input contractions; they are outside the case list.

## Scaling and ordering

MACs are products of distinct index extents in each bare binary. The formal
sequence uses descending total degree, then ascending occupied exponent; use
exact `macs` values for concrete extents. No auxiliary index occurs in the
retained cases. EOM-IP is O(N^5), not O(N^6).

Stage census: 2 response cases, 3 sigma1 cases, and 6 sigma2 cases.

## Full corpus, largest formal scaling to smallest

| Seq | Case | Source | Bare binary | MACs | Coeff. |
|---:|---|---|---|---|---:|
| 1 | `I6.t1_oovv` | PieniazekThesis2008(TableC2-I6) | `id,klcd->klic` | `o^3*v^2` | -1 |
| 2 | `sigma2.wovvo` | PieniazekThesis2008(TableC1) | `jbka,ikb->ija` | `o^3*v^2` | -1 |
| 3 | `sigma2.woooo` | PieniazekThesis2008(TableC1) | `ijkl,kla->ija` | `o^4*v` | +1 |
| 4 | `T4.response` | PieniazekThesis2008(TableC3-T4);sign-corrected | `klab,klb->a` | `o^2*v^2` | +1/2 |
| 5 | `sigma2.fvv` | PieniazekThesis2008(TableC1) | `ijb,ab->ija` | `o^2*v^2` | +1 |
| 6 | `sigma2.t4` | PieniazekThesis2008(TableC1) | `ijab,b->ija` | `o^2*v^2` | +1 |
| 7 | `sigma1.i6` | PieniazekThesis2008(TableC1) | `kjib,jkb->i` | `o^3*v` | +1/2 |
| 8 | `sigma2.foo` | PieniazekThesis2008(TableC1) | `jka,ik->ija` | `o^3*v` | +1 |
| 9 | `sigma2.i2` | PieniazekThesis2008(TableC1) | `ijka,k->ija` | `o^3*v` | +1 |
| 10 | `sigma1.fov` | PieniazekThesis2008(TableC1) | `jb,ijb->i` | `o^2*v` | +1 |
| 11 | `sigma1.foo` | PieniazekThesis2008(TableC1) | `ij,j->i` | `o^2` | -1 |

Per-operand domains, shapes, summed-index domains, coefficients, and exact
monomial exponents are in `cases.csv`.

The 11 cases are distinct: 9 right-sigma terms from Table C.1 plus the 2
intermediate constructions I6 (Table C.2) and T4 (Table C.3). No two cases
share the same equation. The `P(ij)` permutations on `sigma2.foo` and
`sigma2.wovvo` are metadata, not extra rows; I6/T4 are inputs to
`sigma1.i6`/`sigma2.t4`, not duplicates of them.

## Verification

The verifier builds the Table C.2 intermediates `F_ij`, `F_ia`, `F_ab`, `I1`,
`I2`, `I4` explicitly from `t1`, `t2`, and the ERIs (`I2` through the verified
`-W_kaij` identity), builds `I6` and `T4`, evaluates the Table C.1 right sigma
with R3 = 0, and compares it with PySCF's general-spin EOM-IP application on
identical tensors. Because the paper side no longer reuses PySCF's W tensors
inside the sigma coefficients, this tests the transcription rather than only
PySCF against itself.

- Full sigma1/sigma2 errors: `4.441e-16` / `8.882e-16`.
- 1-hole-only sigma1/sigma2 errors: `4.441e-16` / `0.000e+00`.
- 2-hole–1-particle-only sigma1/sigma2 errors: `0.000e+00` / `8.882e-16`.
- Passed: `True`.

`validation.json` records `retained_binary_ri_required: false`,
`verification_fixture_uses_df: true`, `paper_route`, the intermediate mapping,
the omitted scalar `-E_CC` shift, the excluded non-IP equation groups, and the
T4 source discrepancy. `build_corpus.py` checks exact two-input coverage against
`eom_intermediates` and `paper_sigma`. No performance benchmark was run.
