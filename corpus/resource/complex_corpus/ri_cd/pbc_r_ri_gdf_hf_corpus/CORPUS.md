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
not printed as that term's coefficient in the tutorial. The software route uses
the printed `-1/(4Nk)` and stores the corpus value as an explicit override. All
seven binary equations and their CSV coefficients, including `exchange.matrix`
`+2/Nk`, are unchanged.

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
- `r`: crystal-momentum index entering contracted (`K`) or operand-reusing (`M`/`N`) contractions under spec §3 Rule 2A, extent `nk`.

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at ao=26, o=4, v=22, nk=2); `naux` is a fitted auxiliary basis over the
crystalline AO products.
- Under spec §3 Rule 2A, momentum indices that are contracted (`coulomb.aux_density`,
  `exchange.matrix`, `energy.*`) or provide `Nk`-fold operand reuse (`coulomb.matrix`)
  enter the binary with label `r` and domain `nk`, while pure-batch momentum loops
  (`density.occupied` and shared `ao2mo.occupied`) and outer `k2` in `exchange.matrix`
  remain call metadata. `Nk` in a coefficient is the Brillouin-zone average prefactor.

`GDF[ki,kj,P,u,v]` is the complex three-center factor loaded from
`sr_loop((k_i,k_j), compact=False)`. Its pair-momentum convention must be
preserved. In particular, exchange uses the shared occupied transform
`GDF(k1,k2) @ C_occ(k1).conj()`, then `2*occ.conj()*occ`. Coulomb contracts the same stored tensor with the
untransposed density. These conventions are not interchangeable with naïve
molecular real-orbital products. All tensors are promoted to `c64`.

The energy comparison uses software-route and native GDF J/K built from the same
converged density. The native electronic energy uses the closed-shell Fock
combination `J-K/2`. The default converged SCF total also includes an
exchange-divergence/finite-size treatment; that separate correction is not
hidden in any corpus contraction.

## Scaling and ordering

MACs are the product of all distinct AO/MO/auxiliary/momentum extents in one binary
(including `nk` where Rule 2A folds a momentum index into the contraction).
Remaining outer momentum loops and spin occupations are call multiplicities rather
than tensor dimensions. The sequence is total degree descending, then occupied
exponent ascending, then auxiliary exponent descending. Use the exact `macs`
column for ordering at concrete extents. No timing measurement was made.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `exchange.matrix` | iteration | YB2026(69-74,86b) | `rPiu,rPiv->uv` | — | `ao^2*o*naux*nk` | `529984` | +2/Nk |
| 2 | `coulomb.aux_density` | iteration | YB2026(69-74,85a) | `rPuv,rvu->P` | — | `ao^2*naux*nk` | `132496` | +1/Nk |
| 3 | `coulomb.matrix` | iteration | YB2026(69-74,85b) | `P,rPuv->ruv` | — | `ao^2*naux*nk` | `132496` | +1 |
| 4 | `energy.coulomb` | energy | YB2026(84) | `ruv,rvu->` | — | `ao^2*nk` | `1352` | +1/(2Nk) |
| 5 | `energy.exchange` | energy | YB2026(84); retained corpus convention | `ruv,rvu->` | — | `ao^2*nk` | `1352` | -1/(2Nk) |
| 6 | `energy.hcore` | energy | YB2026(84) | `ruv,rvu->` | — | `ao^2*nk` | `1352` | +1/Nk |
| 7 | `density.occupied` | iteration | YB2026(82) | `ui,vi->uv` | — | `ao^2*o` | `2704` | +2 |

## Numerical verification

The reference is diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points with the
Weigend auxiliary basis. It has nonzero imaginary MO and DF entries. PySCF
2.14.0 supplies the independently converged KRHF density and native
`GDF.get_jk` matrices. The verifier opts into `pyscf.pbc.df.paper_jk` with
`jk_route = 'paper'` and creates a fresh recording in a new empty temporary
directory on every run.

- Maximum complex MO-imaginary magnitude: 2.426143e+00.
- Density error: 2.220446e-16.
- Coulomb J error: 2.697395e-13.
- Exchange K error: 3.716229e-12.
- Electronic-energy error: 1.004974e-12 hartree.
- Total-energy error: 1.003642e-12 hartree.
- Two-electron-energy error: 1.004752e-12 hartree.
- Executed contractions: 13; saved calls: 10.
- Reloaded recorded-binary error: 6.661338e-15.
- Reference passed: `True`; software route passed: `True`.
- Passed: `True`.

From the repository root, run the complete native-reference and fresh-recording
verification with a checkout of the `qcbench-pyscf-routes` fork:

```bash
PYTHONPATH=/path/to/qcbench-pyscf-routes python3   corpus/resource/complex_corpus/ri_cd/pbc_r_ri_gdf_hf_corpus/verify_paper_route.py
```

Every saved call is checked against `cases.csv` and the actual
`pyscf.pbc.df.paper_jk.CASES` table for case coverage, equation, operand shapes,
complex dtype, route and corpus coefficients, momentum tuple, and call count.
Saved operands are replayed through `numpy.tensordot`, independently of the
route's `numpy.einsum` execution. The shared `ao2mo.occupied` calls are checked
as part of the route but are not added to this corpus's seven CSV rows.

`build_corpus.py` requires both acceptance stages, exact recording counts,
complete case coverage, and a numerical recording check before writing the CSV
or this document. Case equations and coefficients come from the fork's actual
route case table. The metric-whitened DF factors are inputs, so their
construction is deliberately not an unverified extra case.
