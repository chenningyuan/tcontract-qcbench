# Shared complex-orbital AO-to-MO setup corpus

## Scope

Six complex binaries are the canonical realization of the AO-to-MO transform
for the complex-orbital RI/CD benchmark.  They appear here once and are **not**
repeated in the method corpora:

- `pbc_r_ri_bse_corpus`
- `pbc_r_ri_gw_corpus`
- `pbc_r_ri_gdf_hf_corpus`
- `cd_x2camf_ccsd_corpus`

`redundant/pbc_r_ri_mp2_corpus` was also a consumer until its retirement
from benchmark scope (2026-11-15); its Eq. (16) citation below stands as
provenance. `cd_x2camf_eom_ccsd_corpus` also uses this transform internally (its
`make_synthetic` builds the same `chol`), but its `ao.*` rows are a different
four-index AO virtual-ladder contraction and are not this setup. Method-specific
physical verification remains separate; the canonical case table and benchmark
data generation are centralized in the standalone PBC
`pyscf.pbc.df.paper_ao2mo` route. `real_corpus` is intentionally out of scope:
it is the real-orbital benchmark and a given tensor contraction has a different
benchmark role there.

## Provenance

Zhou et al., *All-Electron BSE@GW Method with Numeric Atom-Centered Orbitals
for Extended Periodic Systems*, DOI `10.1021/acs.jctc.4c01245`, Eq. (43).
`m,n` are AO; `i,j` occupied; `a,b` virtual; `P` auxiliary.  The off-diagonal
ov/vo blocks are the Eq. (42)/(44) blocks needed by the BSE response; the
oo/vv blocks are the printed Eq. (43) cases.

Extent relation (spatial family, spec §3): `ao = o + v = nmo` per k point —
the full-MO route (the spec §3 "general MOs ride `ao`" precedent, with
`../pbc_r_ri_gw_corpus` the general-MO consumer); `naux` is the GDF
auxiliary dimension over AO products.

The same AO-to-MO transform appears as BBY2022 Eq. (16) (RI-MP2), ZC2021
Eq. (23) (G0W0, general-MO form), YB2026 Eq. (86a) (GDF-HF, occupied half only),
and Z2023 Eqs. (5)-(6) (CD/x2camf CCSD, general-MO form).  The six-row `o/v` staging
above is the canonical complex-orbital realization; the method corpora cite
their own equation and do not re-list the binaries.

## Staging

The two bra stages (`df.mo_occ_left`, `df.mo_vir_left`) are shared by the
oo/ov and vo/vv ket blocks.  The six binaries together cost
`ao^2*g*naux + ao*g^2*naux` with `g = o + v`, the same as one generic MO
transform, but every row keeps the paper's occupied/virtual character.

## Scaling and ordering

MACs are products of distinct per-cell extents.  Cases are ordered by degree,
occupied exponent, and auxiliary exponent.  Use `macs` for concrete extent
sorting.  No benchmark timings were run.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `df.mo_vir_left` | setup | Z2025(43) | `Pmn,ma->Pan` | — | `ao^2*v*naux` | `1457456` | +1 |
| 2 | `df.mo_vv_right` | setup | Z2025(43) | `Pan,nb->Pab` | — | `ao*v^2*naux` | `1233232` | +1 |
| 3 | `df.mo_occ_left` | setup | Z2025(43) | `Pmn,mi->Pin` | — | `ao^2*o*naux` | `264992` | +1 |
| 4 | `df.mo_ov_right` | setup | Z2025(42,44) | `Pin,nb->Pib` | — | `ao*o*v*naux` | `224224` | +1 |
| 5 | `df.mo_vo_right` | setup | Z2025(42,44) | `Pan,ni->Pai` | — | `ao*o*v*naux` | `224224` | +1 |
| 6 | `df.mo_oo_right` | setup | Z2025(43) | `Pin,nj->Pij` | — | `ao*o^2*naux` | `40768` | +1 |

## Verification

Run the combined native-reference and fresh-recording verification from this
directory with the single command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The command checks every ordered k-point pair against independent native PySCF
`_ao2mo` (`df_factor_maxdiff` = 1.805861e-14) and executes the
opt-in `pyscf.pbc.df.paper_ao2mo` route in a new temporary recording directory.
Using `cases.csv` as the expected case table, it validates every fresh call's
case, equation, operand and output shapes, complex dtype, coefficient, and call
count, then reloads all arrays and recomputes every binary. No pre-existing
recording is read.

- Reference stage passed: `True`.
- Software-route stage passed: `True`.
- Fresh contractions recorded: 6 across all 6 cases.
- Reloaded recorded-binary error: 0.000000e+00.
- Overall passed: `True` (requires both stages).

GW and BSE delegate their shared setup to the same implementation. X2C/spinor
and method-specific integral construction remain outside this shared binary
generator's scope.
