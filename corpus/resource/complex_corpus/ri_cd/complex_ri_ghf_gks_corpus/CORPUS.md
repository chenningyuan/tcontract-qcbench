# Armbruster two-component RI-JK binary contraction corpus

## Scope and provenance

Eight complex binary cases implement the two-component RI-JK route of
Armbruster–Weigend–van Wüllen–Klopper, *Self-consistent treatment of spin–orbit
interactions with efficient Hartree–Fock and density functional methods*, PCCP
10, 1748–1756 (2008), DOI `10.1039/b717719d`. The validated nine-page paper is
linked at https://doi.org/10.1039/b717719d and is the corpus's only source. Eqs. (3)–(6)
define the spinor and particle density, Eqs. (11)–(15) define J/K, Eq. (19)
gives the total-energy decomposition, Eq. (22) and Sec. II B 1 give RI-J, and
Eqs. (29)–(32) with Fig. 1 give RI-K.

The route is pure HF: `F=h+J-K`, with positive K formed by `exchange.matrix` and
subtracted during Fock assembly. DFT XC quadrature, spin–orbit operator
construction, generalized diagonalization, and SCF convergence are outside scope.
Computation of `V^-1` and `V^-1/2` is setup, not a binary case. Their printed
applications are respectively `coulomb.metric` and `exchange.metric`.

## Indices, spin blocks, and complex conventions

- `i,j`: occupied generalized spinors, extent `o`.
- `u,v` in the Coulomb rows (`coulomb.aux_density`, `coulomb.matrix`): real
  spatial AO indices, extent `ao` — the three-center integrals and Coulomb
  metric are real and spatial.
- `u,v` in the density, exchange, and energy rows (`density.occupied`,
  `exchange.*`, `energy.trace`): spinor-AO indices, extent `nso`. The same
  letters carry different bases in different rows; each row's
  `index_domains` is the only authority.
- `P,Q`: real fitting functions, extent `naux` (fitted auxiliary basis,
  spatial product space).

Extent relation (spinor family, spec §3): `nso = 2*ao` and the spinor MO
space obeys `o + v = nso`; this corpus's rows carry only the occupied
spinors `o`, so `v = nso - o` is declared but unused. The affine domain
`nso` counts as `ao` to the first power in `degree` and the exponent
columns, and `macs` keeps the `nso` name; the factor of two in basis size
is carried by the declared domain, never by silently doubling `ao`.

The three-center integrals and Coulomb metric are real. Coefficients and the
full generalized-spinor density are complex. J contracts only
`Re(D_aa+D_bb)` on the spatial rows and is replicated on the alpha/alpha and
beta/beta spin diagonals. K retains all four complex spin blocks. Fig. 1's
real/imaginary operation counts are not additional contraction cases.

Fig. 1 assembles `Re(K)=Re(B1)Re(B2)+Im(B1)Im(B2)` and
`Im(K)=Im(B1)Re(B2)-Re(B1)Im(B2)`. These are exactly the complex binary
`iuP,ivP->uv` with the second occupied factor conjugated; no separate real and
imaginary contraction cases are introduced.

`energy.trace` is the pure-HF `1/2 Re Tr[(h+F)D]` factorization derived from
Eqs. (11), (13), and (19), not a verbatim printed equation. With the required
bare index form `uv,uv->`, its second operand is `D.conj()`, which implements
the matrix trace for Hermitian D; a transposed conjugate would be a different
contraction for general complex spin blocks.

## Scaling and ordering

MACs are products of all distinct indices in each bare binary, with `nso`
kept by name (e.g. `nso^2*o*naux` for `exchange.matrix`; formally
`ao^2*o*naux` in `degree`/exponents). Fixed spin multiplicities, metric
setup, AO integral generation, and Fock assembly are not
cases. The ordering is descending degree, then occupied exponent and case id as
provided by the shared corpus builder.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `exchange.metric` | fock | AWVK2008(31-32);Fig.1 | `iuP,PQ->iuQ` | — | `o*naux^2*(2*ao)` | `1883840` | +1 |
| 2 | `exchange.matrix` | fock | AWVK2008(13-15,29-32);Fig.1 | `iuP,ivP->uv` | — | `o*naux*(2*ao)^2` | `227360` | +1 |
| 3 | `exchange.occupied_transform` | fock | AWVK2008(15,29-32);Fig.1 | `uvP,vi->iuP` | — | `o*naux*(2*ao)^2` | `227360` | +1 |
| 4 | `coulomb.aux_density` | fock | AWVK2008(11-12,22);Sec.IIB1 | `uvQ,uv->Q` | — | `ao^2*naux` | `5684` | +1 |
| 5 | `coulomb.matrix` | fock | AWVK2008(11-12,22);Sec.IIB1 | `uvP,P->uv` | — | `ao^2*naux` | `5684` | +1 |
| 6 | `density.occupied` | iteration | AWVK2008(3-6,21,29-30) | `ui,vi->uv` | — | `o*(2*ao)^2` | `1960` | +1 |
| 7 | `coulomb.metric` | fock | AWVK2008(22);Sec.IIB1 | `PQ,Q->P` | — | `naux^2` | `13456` | +1 |
| 8 | `energy.trace` | energy | AWVK2008(11,13,19);derived | `uv,uv->` | — | `(2*ao)^2` | `196` | +1/2 |

## Numerical verification

Run the complete verification from this directory with the single command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The fixture is water/STO-3G with a 14-by-10 complex generalized-spinor
coefficient matrix, real AO `int3c2e` integrals, and cc-pVDZ-JKFIT.
Reference dimensions: `ao=7`,
`nso=14`, `o=10`,
`naux=116`. The opt-in `pyscf.df.paper_jk` route on the
`qcbench-pyscf-routes` fork produces all route intermediates. Default PySCF
2.14.0 supplies independent density-fitted GHF J/K and energy references.
Metric weights and whitened occupied factors are additionally checked against
linear solves, while the remaining new intermediates have independent direct
reference contractions. The spin-off-diagonal density and exchange blocks are
checked to be nonzero.

The same command records the opt-in route in a fresh temporary directory and
reloads every saved operand and output. `cases.csv` determines the expected
case coverage, equations, coefficients, and shapes; the recording also checks
dtypes and per-case call counts. Recomputed outputs must match every recorded
output. No pre-existing recording is accepted.

- Density error: 2.222196e-16.
- Coulomb auxiliary-density error: 1.421085e-14.
- Coulomb metric-weight error: 4.954099e-10.
- Coulomb matrix error: 2.089156e-10.
- Exchange occupied-transform error: 4.965068e-16.
- Exchange metric-factor error: 9.566042e-14.
- Exchange matrix error: 5.062617e-14.
- Exchange aa/ab/ba/bb errors: 5.062617e-14,
  8.233459e-15, 8.233459e-15,
  1.243450e-14.
- Fock Hermiticity error: 4.440892e-16.
- Spinor overlap error: 8.882990e-16.
- Energy error: 5.131113e-10 hartree.
- Imaginary energy component before taking Re: 3.330669e-16 hartree.
- Maximum exchange ab magnitude: 3.824698e-01.
- Recorded contractions: 8 across 8 cases.
- Reloaded recorded-binary error: 0.000000e+00.
- Independent reference checks passed: `True`.
- Software route and recording checks passed: `True`.
- Passed: `True` (requires both reference and software acceptance).

All error checks use a `1e-9` threshold. `build_corpus.py` requires both
verification stages, the fresh-recording contract, and exact binary-call
coverage between the eight CSV cases and `paper_route` plus `energy_elec` in the
fork's `pyscf/df/paper_jk.py`. The independent energy call receives the
reference PySCF DF J/K matrices, and no direct-four-center terms remain in the
corpus.
