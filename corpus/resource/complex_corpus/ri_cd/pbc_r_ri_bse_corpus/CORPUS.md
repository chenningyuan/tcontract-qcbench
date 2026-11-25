# Periodic GW-BSE binary contraction corpus

## Scope and provenance

7 complex binary cases implement the static RI-BSE route of Zhou et al.,
*All-Electron BSE@GW Method with Numeric Atom-Centered Orbitals for Extended
Periodic Systems*, DOI `10.1021/acs.jctc.4c01245`: static response (Eq. 44),
screened interaction (Eqs. 39–40), bare Coulomb and screened kernels
(Eqs. 45–46), and the TDA response (Eqs. 19/23).  The Eq. (43) AO-to-MO setup
is shared from `../cd_ri_ao2mo_corpus/cases.csv` and is not re-counted here.
Full text: `../../out/complex_paper_survey/2406.11122.pdf`.

## Spin-adaptation evidence

The `r` marker comes from the paper's method equations, not from its closed-shell
examples. Immediately after Eq. (17) on PDF page 8, Zhou et al. state that "the
spin degree of freedom has been integrated out" and define `alpha_s = 2` for
singlet excitations and `alpha_t = 0` for triplet excitations. The same
`alpha_S/T` factor multiplies the bare-Coulomb kernel in Eqs. (19)–(20) and in
the periodic Eq. (23). That factor is recorded in the `bse.coulomb` row's
`transform` (spec §7 normalization: a channel selector is not a fixed scalar,
so the `coefficient` is `+1`); the screened-kernel coefficient remains `-1`,
as in Eq. (23).

The numerical verifier uses `alpha = 1` as a spatial-kernel unit test. It does
not validate singlet/triplet spin-channel energies or spin splitting, so no such
validation is claimed here.

This is a separate repository from periodic GW. Static screened W is an input to
the BSE kernel after the response/screening stage. The QP energies and optical
velocity matrix elements are outside this contraction corpus.

## Indices and conventions

- `i,j`: occupied crystalline MOs, extent `o`.
- `a,b`: virtual crystalline MOs, extent `v`.
- `P,Q,R`: auxiliary indices, extent `naux`.

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at o=4, v=22, naux=98; no row carries `ao` letters); `naux` is
the GDF auxiliary dimension.

The Eq. (43) AO-to-MO setup is the shared six-row `o/v` corpus
`../cd_ri_ao2mo_corpus`; its binaries are not repeated here.

Auxiliary-basis tensors are PySCF GDF (`cderi`) factors, so the route is in the
Coulomb-whitened basis: `V(0) = I` and `V^{1/2} = I`. Eq. (45) is therefore
the two-factor `Pia,Pjb->iajb` contraction, and Eq. (39) reduces to
`W = (I - chi0)^{-1}`; the two `screened.*` rows are the corresponding
identity-metric stages, retained as explicit `naux^3` shape cases.

Momentum transfer is call metadata, not a tensor index. `k1,k2` are selected
before each contraction. All tensors are `c64`. Conjugation is explicit in the
`transform` field where applicable; no time-reversal or real-arithmetic
compression is used. Matrix inverses and the TDA eigensolver are outside the
binary layer.

## Scaling and ordering

MACs are products of distinct per-cell extents. `Nk` is a normalization, not a
tensor extent. Cases are ordered by degree, occupied exponent, and auxiliary
exponent. Use `macs` for concrete extent sorting. No benchmark timings were run.

Eq. (46), `C_ij^P* W_PQ C_ab^Q`, is a three-tensor product, so its binary
lowering has an associativity choice. The corpus contracts the occupied side
first, `Y_Q^{ij} = sum_P C_ij^{P*} W_PQ`, then
`K^{ijab} = sum_Q Y_Q^{ij} C_ab^Q`. The intermediate stage costs
`o^2*naux^2`. Contracting `W_PQ C_ab^Q` first would cost `v^2*naux^2` for the
same intermediate role, i.e. `(v/o)^2` times more, with the same final
`o^2*v^2*naux` step. At the validation extents this occupied-first route is
5.9x cheaper end to end (153664 vs 4648336 MACs, excluding the
common final step).

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `bse.coulomb` | kernel | Z2025(45) | `Pia,Pjb->iajb` | — | `o^2*v^2*naux` | `758912` | +1 |
| 2 | `bse.screened` | kernel | Z2025(46) | `Qij,Qab->ijab` | — | `o^2*v^2*naux` | `758912` | -1 |
| 3 | `response.static` | response | Z2025(44) | `Pia,Qai->PQ` | — | `o*v*naux^2` | `845152` | +1/Nk |
| 4 | `bse.screened_left` | kernel | Z2025(46) | `Pij,PQ->Qij` | — | `o^2*naux^2` | `153664` | +1 |
| 5 | `bse.sigma` | response | Z2025(19,23) | `iajb,jb->ia` | — | `o^2*v^2` | `7744` | +1 |
| 6 | `screened.left` | screening | Z2025(39-40) | `PQ,QR->PR` | — | `naux^3` | `941192` | +1 |
| 7 | `screened.right` | screening | Z2025(39-40) | `PQ,QR->PR` | — | `naux^3` | `941192` | +1 |

## Numerical verification

The diamond/GTH-DZVP/GTH-PADE reference has two off-Gamma k points and a
2×2×2 static response/screening/k-sigma implementation. Checks include MO
factors, static response, Coulomb/screened kernels, and TDA eigenvalues.

- MO-factor error (shared Eq. 43 setup): 2.002024e-14.
- Static response error: 0.000000e+00.
- Coulomb kernel error: 0.000000e+00.
- Screened kernel error: 8.187913e-16.
- TDA sigma error: 4.440892e-15.
- TDA lowest-three-eigenvalue error: 0.000000e+00 hartree.
- Passed: `True`.

`build_corpus.py` requires exact literal-einsum coverage. No FHI-aims executable
was available; verification uses independent RI constructions and a second TDA
response/eigensolve rather than claiming package-level FHI-aims agreement.
