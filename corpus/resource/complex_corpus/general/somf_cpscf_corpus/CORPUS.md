# SOMF/CPSCF complex binary contraction corpus

## Scope and provenance

9 cases implement the density contractions of the SOMF/CPSCF
g-tensor route: the four two-electron SOMF and CPSCF density contractions, the
two Laplace products, the two pseudo-densities, and the SOMF-J property trace.
The two four-index tensors those contractions consume -- the ordinary ERI and
the two-electron SOC integral -- are taken directly from PySCF (`int2e`,
`int2e_p1vxp1`), the same quantities GVO's equations assume. No auxiliary-index
route, factorization, or integral reconstruction is part of this corpus, and no
optimized or density-first schedule is invented.

The method equations and physical coefficients are from Glasbrenner, Vogler, and
Ochsenfeld, *Linear and sublinear scaling computation of the electronic g-tensor
at the density functional theory level*, J. Chem. Phys. 150, 024104 (2019), DOI
`10.1063/1.5066266`, Eqs. (9), (10), (18)--(20), (23), and (26). The validated
16-page published article is linked at https://doi.org/10.1063/1.5066266;
it is the only paper this corpus cites.

## Two-electron tensors

GVO define the two-electron SOC integral in Eqs. (11)--(12) and obtain it by
partial integration as second derivatives of standard electron repulsion
integrals (their Ref. 52, King--Furlani). This corpus does not factorize or
reconstruct either tensor: `int2e_p1vxp1` supplies `G^q_uvrs` and `int2e`
supplies `(uv|rs)` for Eq. (22), so the density contractions are the benchmark
binaries and the integral representation is exactly the paper's.

## GVO contractions and coefficients

The original GVO Eqs. (9), (10), and (23) density contractions consume the
SOC and ordinary ERI tensors. Both SOMF exchange terms and all physical
prefactors are unchanged: `alpha` is the fine-structure constant,
`gprime=g_e-2`, `S` is electron spin, and `a_x` is the exact-exchange fraction.
Eq. (23) defines positive exchange entering `-h^Bp+K^[Bp]` in Eq. (18). The
ordinary Coulomb response vanishes for the imaginary magnetic-field skew-density
response. The two Laplace products, two pseudo-densities, and SOMF-J property
trace are retained verbatim. Eq. (26) remains factorized through the named
SOMF-J matrix, and Eq. (18) through `T=Q(-h+K)` at each Laplace point.

The corpus excludes one-electron SOC setup, GIAO-derivative Eqs. (27) and (34),
XC-kernel quadrature, the iterative response solver, screening, sparse-matrix
schedules, and complete g-tensor assembly. Conjugation, transpose, and Laplace
weights are operand/assembly transforms, not extra binary contractions.

## Indices and scaling

- `i,j`: occupied molecular orbitals, extent `o` — spatial MOs as verified
  (the fixture is a spin-free RHF reference; the SOMF/CPSCF route is written
  in spinor formalism, but the MO extents this corpus counts are the spatial
  orbital counts).
- `a,b`: virtual molecular orbitals, extent `v`.
- `u,v,r,s,k,l`: real AOs/GIAOs, extent `ao`.
- The SOC Cartesian output `q` and Laplace point `tau` label separate
  evaluations, not einsum indices.

Extent relation (spatial family, spec §3): `ao = o + v`, verified at
ao=7, o=5, v=2 (water/STO-3G).

All numerical operands are promoted to `c64`, retaining the complex response.
The four density contractions cost `ao^4`; both Laplace steps cost `ao^3`;
pseudo-densities cost `ao^2*o` and `ao^2*v`; the property trace costs `ao^2`.
The ordering is descending formal degree with deterministic ties and prescribes
no packed-pair, blocking, or GEMM schedule.

Per spec §7, the paper's physics-constant prefactors are normalized: the
`coefficient` column keeps the signed-rational skeleton (`-1/4`, `+3/8`), the
paper's printed prefactor stays in `paper_term`, and the folded constants
(`alpha^2*gprime`, `alpha*gprime/S`, the exchange weight `a_x`) are recorded
in each row's `transform`. The verifier applies the paper constants
numerically, so the normalization changes no arithmetic.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `cpscf.exchange_response` | cpscf | GVO2019(23) | `urvs,sr->uv` | — | `ao^4` | `2401` | +1 |
| 2 | `somf.coulomb` | somf | GVO2019(9) | `uvrs,rs->uv` | — | `ao^4` | `2401` | -1/4 |
| 3 | `somf.exchange.first` | somf | GVO2019(10) | `urvs,rs->uv` | — | `ao^4` | `2401` | +3/8 |
| 4 | `somf.exchange.second` | somf | GVO2019(10) | `svur,rs->uv` | — | `ao^4` | `2401` | +3/8 |
| 5 | `cpscf.laplace_left` | cpscf | GVO2019(18) | `ul,lk->uk` | — | `ao^3` | `343` | +1 |
| 6 | `cpscf.laplace_right` | cpscf | GVO2019(18) | `uk,kv->uv` | — | `ao^3` | `343` | +1 |
| 7 | `cpscf.pseudo_density_virtual` | cpscf | GVO2019(20) | `ua,va->uv` | — | `ao^2*v` | `98` | +1 |
| 8 | `cpscf.pseudo_density_occupied` | cpscf | GVO2019(19) | `ui,vi->uv` | — | `ao^2*o` | `245` | +1 |
| 9 | `somf.coulomb_property_trace` | somf | GVO2019(26) | `uv,uv->` | — | `ao^2` | `49` | -1/4 |

## Numerical verification

Water/STO-3G is used with one numerical thread. The opt-in
`pyscf.scf.paper_somf_cpscf` route on the `qcbench-pyscf-routes` fork evaluates
three SOC components and two Laplace points (22 contractions). Independent
tensordot expressions check every SOMF density contraction and the property
trace. PySCF `get_k` checks the CPSCF exchange and its prefactor with a complex
skew-transpose response; the complex Coulomb response remains zero. Matrix
products independently check both complex pseudo-densities and the Laplace
route. `properties.gtensor.uhf.get_jk` provides a second SOMF reference when
available.

Run both independent-reference and software-route recording verification with:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The command creates a new temporary all-call recording on every run; no existing
recording is accepted. Each saved call is checked against `cases.csv` for case
coverage, equation, operand and output shapes, `complex128` dtypes, coefficient,
MAC count, and numerical output. The component/Laplace schedule, per-case call
counts, and total contraction count are also checked. The temporary recording is
removed after validation.

- SOMF Coulomb error: 1.058791e-22.
- SOMF exchange first/second errors: 1.985233e-23 / 1.323489e-23.
- SOMF exchange-sum error: 2.646978e-23.
- SOMF property-trace error: 6.567362e-14.
- CPSCF exchange-response error: 9.813078e-18.
- Maximum skew-response Coulomb element: 0.000000e+00.
- Skew-response exchange norm: 3.462570e-02.
- Two-electron SOC integral norm: 9.466617e+00.
- Occupied/virtual pseudo-density errors: 1.128347e-16 / 2.237726e-16.
- Laplace-response error: 1.684112e-17.
- PySCF-properties SOMF J/K error: 1.058791e-22.
- Reloaded recorded-binary error: 0.000000e+00.
- Independent reference passed: `True`.
- Fresh software-route recording passed: `True`.
- Recorded contractions: 22 across 9 cases.
- Passed: `True` (requires both reference and software-route acceptance).

`build_corpus.py` checks exact binary-call coverage of the GVO density
contractions in the fork's `pyscf/scf/paper_somf_cpscf.py` and requires both
verification stages plus the complete recording contract. This is a verified
transcription of the direct SOMF/CPSCF density-contraction route, not a claim
of a complete g-tensor calculation.
