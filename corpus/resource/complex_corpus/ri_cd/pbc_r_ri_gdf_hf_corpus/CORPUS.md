# Periodic Gaussian-density-fitting Hartree–Fock binary corpus

## Scope and provenance

Seven complex binary cases cover the closed-shell direct-k-space GDF-HF density,
Coulomb, exchange, and electronic-energy route. Source and route provenance are
Hong-Zhou Ye and Timothy C. Berkelbach, *Wavefunction-based periodic quantum
chemistry* (2026), arXiv `2607.28554`. Density follows Eq. (82), electronic
energy Eq. (84), Coulomb J Eqs. (85a)–(85b), and exchange K Eq. (86b). The
Eq. (86a) occupied transform is shared from `../cd_ri_ao2mo_corpus/cases.csv`
and is not re-counted here. The DF factorization and integral setup are
Eqs. (69)–(74). The validated 22-page tutorial is linked at
https://arxiv.org/abs/2607.28554.

Equation (84) supplies energy-route provenance, not a new normalization. The
`energy.exchange` coefficient `-1/(2Nk)` is a retained corpus convention and is
not printed as that term's coefficient in the tutorial. All seven binary
equations and their coefficients, including `exchange.matrix` `+2/Nk`, are
unchanged.

No real-space blocking, local-RI prescription, lattice truncation, quaternion
arithmetic, time-reversal reduction, or explicit GEMM mapping is part of the
corpus. Coulomb-metric factorization, AO integral generation, the SCF
eigensolver, and XC quadrature are outside scope. The exchange-correlation
potential of DFT is not a binary contraction; hybrid DFT reuses K with its
functional coefficient.

## Indices, k points, and complex conventions

- `i,j`: occupied crystalline MOs per unit cell, extent `o`.
- `u,v`: crystalline Gaussian AOs per unit cell, extent `ao`.
- `P,Q`: periodic auxiliary indices, extent `naux`.

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at ao=26, o=4, v=22); `naux` is a fitted auxiliary basis over the
crystalline AO products.
- Every case is evaluated at one allowed momentum tuple. `Nk` in a coefficient
  is an average over k points, not an extra tensor extent. Pair indices
  `(k1,k2)` and transfer `q=k1-k2` are call metadata.

`GDF[ki,kj,P,u,v]` is the complex three-center factor loaded from
`sr_loop((k_i,k_j), compact=False)`. Its pair-momentum convention must be
preserved. In particular, exchange uses the shared occupied transform
`GDF(k1,k2) @ C_occ(k1).conj()`, then `2*occ.conj()*occ`. Coulomb contracts the same stored tensor with the
untransposed density. These conventions are not interchangeable with naïve
molecular real-orbital products. All tensors are promoted to `c64`.

The energy comparison uses the same explicitly constructed GDF J/K. The default
converged SCF total also includes an exchange-divergence/finite-size treatment;
that separate correction is not hidden in any corpus contraction.

## Scaling and ordering

MACs are the product of all distinct AO/MO/auxiliary extents in one binary.
Momentum, spin occupation, and frequency counts are call multiplicities rather
than tensor dimensions. The sequence is total degree descending, then occupied
exponent ascending, then auxiliary exponent descending. Use the exact `macs`
column for ordering at concrete extents. No timing measurement was made.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `exchange.matrix` | iteration | YB2026(69-74,86b) | `Piu,Piv->uv` | — | `ao^2*o*naux` | `264992` | +2/Nk |
| 2 | `coulomb.aux_density` | iteration | YB2026(69-74,85a) | `Puv,vu->P` | — | `ao^2*naux` | `66248` | +1/Nk |
| 3 | `coulomb.matrix` | iteration | YB2026(69-74,85b) | `P,Puv->uv` | — | `ao^2*naux` | `66248` | +1 |
| 4 | `density.occupied` | iteration | YB2026(82) | `ui,vi->uv` | — | `ao^2*o` | `2704` | +2 |
| 5 | `energy.coulomb` | energy | YB2026(84) | `uv,vu->` | — | `ao^2` | `676` | +1/(2Nk) |
| 6 | `energy.exchange` | energy | YB2026(84); retained corpus convention | `uv,vu->` | — | `ao^2` | `676` | -1/(2Nk) |
| 7 | `energy.hcore` | energy | YB2026(84) | `uv,vu->` | — | `ao^2` | `676` | +1/Nk |

## Numerical verification

The reference is diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points with the
Weigend auxiliary basis. It has nonzero imaginary MO and DF entries. PySCF
2.14.0 supplies the independently converged KRHF density and `GDF.get_jk`
matrices.

- Maximum complex MO-imaginary magnitude: 2.426143e+00.
- Coulomb J error: 2.696864e-13.
- Exchange K error: 3.715958e-12.
- Electronic-energy error: 1.998401e-12 hartree.
- Total-energy error: 2.000178e-12 hartree.
- Passed: `True`.

`build_corpus.py` requires exact literal-einsum coverage between the CSV and
`paper_route` in `verify_paper_route.py`. The metric-whitened DF factors are
inputs, so their construction is deliberately not an unverified extra case.
