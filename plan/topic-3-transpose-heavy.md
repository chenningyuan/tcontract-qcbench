# Topic 3 · Transpose-heavy binary-contraction benchmarks

> **Orthogonal to Topic 1. It is built on `tcbench`, the TCCG bench in tcontract-rs, and takes nothing from the qcbench harness.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing from Topic 1 · Owner: ______*

**Status.** The harness knob is built and piloted on branch `benchmarks/tcbench-layout-knob` in tcontract-rs: `070b4bd8` on `22d802d3` (the knob, rebased 2026-12-12, same patch as the pilot's `d70676c4`, pushed) and `b5d2581a` on top of it (the harness changes of 2026-12-13, committed 2026-12-14, not pushed), the branch not merged; the 18-case 16 MiB grouped pilot, its A/A, the 2-case `--permute all` run and its A/A, and a 200 MiB / 1 GiB feasibility probe are recorded on `ps` (EPYC 9575F, TBLIS v2.0-beta2 `skx`, OpenBLAS 0.3.26 ZEN). This page is the proposal to review. The 16 MiB pilot and the 200 MiB Stage 1/2 runs are **author-level evidence**, not timing-v2 and not a published campaign page: the 200 MiB runs are a pre-check (turbo on, no rotation; see the [Stage 3 decision memo](topic-3-200m-decision.md)), the timing-v2 confirm has not been recorded, and the 1 GiB arm has only the one-rep probe. Every number on this page was measured with the `d70676c4` binary and is re-recorded at the rebased pin before publication. The 200 MiB / 1 GiB publish, when it is recorded, is a **fresh timing-v2 measurement**, and the `tcbench-layout` suite and page are the remaining output.

## Why this topic

The TCCG corpus is the "contraction without transposition" benchmark: every case's operands already carry arbitrary axis orders, and the engines are expected to absorb them in packing. But the layout is a property of the case string, not a knob. A library's layout handling is therefore confounded with the case's shape, rank, arithmetic intensity and kernel choice: TBLIS being fast on `ijkl-*` says something about those cases, not necessarily about alignment.

This topic makes the axis order a controlled variable. For one case, one shape, one dtype and one thread budget, it measures how each engine's time changes when the operands' axes are permuted, and whether tcontract keeps the rate that the TBLIS-style packing is designed for. The reference lines are TBLIS (the independent engine) and TTGT (naive transpose-then-GEMM); the *canonical* grouped order is one named layout among the declared ones, not a neutral reference (see Design principles).

## The question

For a fixed case, shape, dtype and thread budget:

1. How large is each engine's **layout penalty** — its time on a permuted layout relative to its own base layout, and its range over the declared layouts?
2. Does **tcontract** keep a GEMM-like rate on the layouts where TBLIS is fast, and vice versa?
3. Which layout families separate the engines — grouped orders, full reverse, or the interleaved orders that no grouped combination contains?
4. Does the picture hold at **1T and 4T**, in **f64 and c64**, on the 18-case subset that spans the corpus's families?
5. What remains after the layout effect is accounted for — in particular, the c64 complex penalty is a separate question and is not attributed to transposes here.

A layout verdict is **within-case, across-layout**. Cross-case comparisons of absolute rates are not used to infer alignment: TBLIS's rate on a case is a property of the case (shape, arithmetic intensity, kernel family), not of the axis order alone.

## Design principles

- **Frozen shapes.** TCCG's sizing rule rounds a label that is stride-1 in any operand up to 24 and every other label to 4. Permuting the axes changes which labels are stride-1, so solving the extents from the permuted order would change the shape and turn a layout comparison into a shape comparison. The extents are always solved from the base case; only each operand's axis order, label order and strides move.
- **The base layout is a no-op.** `--permute none` is the default and keeps the bare case id; a default run's census is the 49-family grid the existing suite declares. The knob therefore cannot invalidate the existing suite or pages by being present.
- **Three penalties, one absolute.** The base is the case's own layout: `P_e(L) = t_e(L) / t_e(base)` is the base-relative penalty (the table's worst/base). The canonical grouped order A = m,k; B = k,n; C = m,n is the named reference: `C_e(L) = t_e(L) / t_e(canonical)`. `R_e = max_L t_e(L) / min_L t_e(L)` is the engine's own layout range. The absolute `t_tcontract(L) / t_tblis(L)` is the primary "is tcontract efficient" number; the relative penalties are the layout-handling numbers. The canonical is not a neutral reference and not necessarily any engine's best: at 200 MiB it is TBLIS's worst layout on both `abcijk` cases in all four configs (1.65–2.41× its best) while it is tcontract's near-best, and the c64 `abcijk` pilot reads the same way. So `R_e` and the per-case best carry the layout verdict, `C_e` is read per engine beside the best, and `D = C_tcontract / C_tblis` is not used as a summary: on `abcijk` it favours tcontract by construction.
- **Identity is the tag.** The base variant keeps the bare case id (`ij-ik-kj`). A variant is `case@A=...;B=...;C=...`; semicolons, not commas, because `--family` is a comma-separated list. A campaign suite's family is the tagged id, and the recorder can pass it without a new flag.
- **Correctness is invariance, not agreement.** A layout/label mismatch is another *valid* contraction that every engine would agree on. `verify` therefore moves the same logical tensor between two layouts and compares the logical output, and TBLIS receives the variant's label order rather than the case string's.
- **Publish grouped, keep the rest author-level.** The grouped `2^3` family is the publication grid. Reverse and interleaved are declared families but author-level in the publication: the reverse is declared because a rank-2 operand has no other non-base order, and the interleaved family is the "which operand is transposed" dimension — the `ijkl` pilot's best f64 layout is one of its orders. Seeded random permutations are not declared.

## The knob

`--permute none|reverse|grouped|canonical|interleaved|all`. The knob enters `size_variant`; `size_case_stressed` calls it with the case's own order, so the base path is unchanged.

| mode | what it declares |
| --- | --- |
| `none` | the case's own column-major order; the default and the only mode whose census is the existing 49-family grid |
| `reverse` | every operand fully reversed; the classic transposed layout and the only non-base order a rank-2 operand has |
| `grouped` | role-grouped orders: each operand's axes are grouped by role (A: m\|k, B: k\|n, C: m\|n) and the group order is chosen per operand, up to `2^3` combinations with the case order inside each group |
| `canonical` | the one grouped combination a GEMM wants: A = m,k; B = k,n; C = m,n; one named layout, not a neutral reference |
| `interleaved` | one operand at a time rotated by one axis, then all three; for a rank-2 operand the rotation is its transpose, so this family is also "which operand is transposed" |
| `all` | every family above, de-duplicated |

The base variant keeps the bare case id; a non-base variant is tagged. A `--family` value that carries a tag selects that variant even without `--permute` (the campaign recorder never passes the flag); a bare case name selects all of its declared variants in the requested mode. The knob must default to a no-op: the default census, the `m/n/k` columns and the 49-family suite are unchanged.

The existing `--stress` modes remain orthogonal: `ragged` subtracts one from every extent (the same shape across all variants of a case); `padded` pads the leading dimension, which for a variant is the first axis of that variant's order. Neither is used as the layout variable.

## Implementation (branch `benchmarks/tcbench-layout-knob`)

The branch is `070b4bd8` on `22d802d3` (rebased 2026-12-12, pushed, not merged) and `b5d2581a` on top of it; the pilot runs used `d70676c4`, the same patch as `070b4bd8`. The items marked **(12-13)** are the changes of 2026-12-13, committed as `b5d2581a` on 2026-12-14; the HPC2 gate below ran on them as a working-tree patch of the same content (digest `325b750e…`).

- `benchmarks/benchmarks/tcbench/layout.rs` (new, shared with the QC benches): `CaseAxes`, `LayoutOrder`, `DeclaredCase<C>`, `Permute`, and `variants`. It is generic over the corpus's case type and contains no corpus data.
- `corpus.rs`: `size_variant` builds the permuted shape/idx/labels/layouts from the base extents; `Sized` gains `layout`, `labels_a/b/c`, `case_id` and `layout_name`; `Declared` and `declared_cases` provide the tagged grid; the base id stays the case name.
- `main.rs`: `--permute`, `Options::permute`, `effective_permute` (tagged family implies `all` without the flag), the two-argument `case_selected` (bare name = all variants, exact tag = one), and the usage text. **(12-13)** `unmatched_family_error`: a `--family` entry that names no case and no variant the mode declares stops `run` and `verify` with exit 2 before a thread pool is built, so a mistyped id beside a valid one cannot shorten a grid; a correctly named case that the `--case` substring removes stays the documented intersection.
- `report.rs`: `Row.layout/base_case`, a CSV that appends `layout,base_case`, and `Census::declared(&[Declared])`; the census `family` carries the tag, the base family stays the case id.
- `engines/run.rs`: the declared cases; the row identity; the base case; TBLIS receives `labels_a/b/c`; the zero-selection error.
- `engines/verify.rs`: the known-value check, the cross-engine checks, the **layout-invariance** pass, and TBLIS's label order. The pass moves the same logical data from the base layout into a variant's layout, runs a plan on both, and compares the logical output; a failure is a harness bug, not a library result. **(12-13)** Its grid is `ijkl-imjn-lnkm` at every order of `all`, whatever the selection, plus each other selected case at exactly the non-base variants it declared, at the 256-byte nominal size; every cell is checked under the planner's configuration and again with the packed driver forced (one configuration when a knob forces the packed driver), because the two can route the same layout differently. A cell that cannot be planned at that size prints `SKIPPED` with its reason and is still cross-checked at the run's size.
- `qcbench`/`zqcbench`: the shared engine/report modules compile against the same `Declared`; these two bins declare the base order only and their corpora do not contain the fixture, so the invariance pass prints nothing there. On HPC2 (job `14511590`, 1 thread, the whole corpus with the TBLIS row) `qcbench verify` checked 72 cases and `zqcbench verify` 105: every row `ok` with a TBLIS residual, and no invariance table in either log, which is the only thing (12-13) could have changed there.
- Tests: 14 corpus tests (base-only default, permutation validity, frozen extents/macs/mnk/storage, reverse, grouped 8, interleaved single-operand, padded first axis, tag validity), the QC corpus tests, and **(12-13)** 2 selection tests (bare name and exact tag; unmatched entry refused, `--case` intersection not refused). On 2026-12-13 the (12-13) gate ran on HPC2 through Slurm, after builds and runs were taken off the workstation: jobs `14511589` (gate), `14512917` (lint) and `14511590` (QC), node `cpu3-20` (EPYC 7763), rustc 1.100.0, TBLIS v2.0-beta2 `zen3`, the tree `070b4bd8` plus the working-tree patch (`325b750e…`). The records are in the cluster's `t4a_bench/scratch/tcbench-layout-gate/` and under local `tmp/tcbench-layout-gate/hpc2/results/`, each with `SHA256SUMS`.

  - `cargo fmt --check` is clean, and `clippy -p tcontract-bench --all-targets -D warnings` is clean on the default features and with `--features tblis`; `-v` shows the bench package going through clippy-driver in both.
  - `cargo test -p tcontract-bench --bins`: 48 passed on the default features, 52 with `tblis`, none failed. The release build with `tblis` built `tcbench`, `qcbench` and `zqcbench`.
  - `tcbench verify --permute all` at 1 MiB, 1T and 4T: 675 declared variants, 2504 invariance cells and 1352 cross-check cells, all `ok`, every cross-check carrying a TBLIS residual.
  - The 200 MiB six-case screen of the Stage 3 memo, `--permute all`, 1T and 4T: 73 variants, 268 invariance cells and 148 cross-check cells, all `ok`, no `SKIPPED`.
  - The `--family` checks: 12 of 12.

  Earlier that day, before the move, the default-feature gate and the `blas` build (OpenBLAS 0.3.34) had passed on the workstation, with `verify --permute all` at 1 MiB carrying the TTGT row over the same 2504 and 1352 cells. The two baseline features were not combined in one binary: HPC2 has no OpenBLAS and the workstation no TBLIS.

The branch is not merged. The publication build, if approved, is a one-time `cargo build -p tcontract-bench --bin tcbench --features blas,tblis` against the existing `target/`; TBLIS and OpenBLAS are reused, not rebuilt.

## References and metrics

- **TBLIS** (`--features tblis`) on the same layout is the independent reference. The epyc's TBLIS is v2.0-beta2, configuration `skx` (the host has AVX-512; `zen3` is the AVX2 configuration used on the other host and is not the epyc baseline).
- **TTGT** (`--features blas`) is the naive transpose-then-GEMM baseline; its transpose is the explicit materialization the topic is about.
- **tcontract `packed`** is the forced packed driver: the controlled arm that does not change route with the layout. **tcontract `plan`** is the default route and is reported separately; a `plan`/`packed` gap is a planner/fusion effect, not a layout effect.
- **canonical** is one named layout, not a neutral reference. `P_e` is against the base, `C_e` against the canonical, and `R_e` and the absolute ratio are layout-free; `D = C_tcontract / C_tblis` is not used as a summary, because on `abcijk` it favours tcontract by construction. The per-case best is the engine's best over the declared layouts; the family geomean summarizes across cases, never replaces the rows.
- **A/A** is the second complete run on the same grid; a difference below both runs' spread is inconclusive. The 18-case A/A has already been recorded.

## Correctness gate

`verify` runs on the same grid before timing, at 1T and 4T, in every requested dtype:

- the known-value GEMM (A = B = 1 ⇒ D = K) and the full-output residual;
- the planner, the forced packed driver, TTGT and TBLIS against each other;
- the **layout invariance** of every declared variant;
- TBLIS's label order matching the variant's strides;
- the feature build: `blas` and `tblis` must both be present for the cross-check to be meaningful;
- the default census (49 families, no tag) is unchanged by the knob; the QC bins' base-only census is unchanged.

## Measurement grid

**The pre-publish 200 MiB test plan is [topic-3-200m-test.md](topic-3-200m-test.md).** It tests the layout effect at 200 MiB and decides whether/what to publish (full 18-case, 4–6-case screen, all appendix, or no publish) before any suite or page exists. The [Stage 3 decision memo](topic-3-200m-decision.md) records the split: plan-ahead `abcijk`/`aqrs`, TBLIS-best-layout `ijkl`/`minl`, config-dependent `ij-ik-kj`.

**Timing policy.** The publish numbers are the campaign's **timing-v2**, not a direct `tcbench` run: the recorder's `--aa 2` (two complete process sets) with `--rotate-rows` (the engine order rotates by one per start; `--aa` must be a multiple of the engine count), `--reps 5`, `--prime-ms 1500`, `--statistic median`, boost disabled (`cpufreq_boost=0`), the `performance` governor, the observer on 8-63,72-127 (off the measured L3), a whole-node exclusive allocation, the full `verify` first, and the raw `samples_ms` retained. The `epyc-9575f` profile itself says the host is a shared build server that needs an exclusive allocation, the measured domain idle and boost off; the direct `pinned.sh` run is not that.

**Publish level** (the `tcbench-layout` suite candidate):

- 18 cases: the 11 `ijkl-*`, the 3 `ao2mo` (`aqrs-pa-pqrs`, `abrs-qb-aqrs`, `abcs-rc-abrs`), `ij-ik-kj`, and 3 CCSD(T) (`abcijk-ijma-mkbc`, `abcijk-eiab-jkec`, `abcijk-jkma-mibc`);
- `--permute grouped` (base + 8 grouped orders), **200 MiB** per-tensor nominal size (the `tcbench` default; the 1 MiB `n=1` and the 16 MiB are smaller controls, not the publish);
- 1T (CPU 0) and 4T (CPUs 0-3); f64 and c64;
- timing-v2: 5 repetitions, 1500 ms untimed priming, median wall time, two complete process sets with engine-order rotation, whole-node exclusive, boost off; A/A;
- engines `plan`, `ttgt`, `tblis`; `packed` is the author-level controlled arm;
- TBLIS v2.0-beta2 `skx`, OpenBLAS 0.3.26 ZEN; the exclusive host.

**Controls and author level**:

- **16 MiB cache control**: the same 18 cases, 1T/4T, f64/c64; author-level; 1.5 h; the size effect, not the publish.
- **1 GiB memory arm**: 2 cases (`ij-ik-kj`, `ijkl-imjn-lnkm`), 1T/4T, f64/c64; timing-v2; author-level; ~4–5 days.
- the 2-case `--permute all` (`ij-ik-kj`, `ijkl-imjn-lnkm`); the 8T one-CCX point (0-7); the 49-case full corpus; `ragged`; the seeded random sample.

**Not in the grid**: 12T (not a declared campaign budget on this host; it spans L3 domains); 16T; GPU.

**From scratch.** The 200 MiB and 1 GiB numbers are **fresh measurements**, not extrapolated from the 16 MiB pilot: the 200 MiB 18-case grid ~3–4 days; the 200 MiB 4-case ~1–2 days; the 1 GiB 2-case ~4–5 days; the 16 MiB 18-case 1.5 h (already measured; author-level). The 200/1 GiB publish is a timing-v2 run on an exclusive host; the shared `ps` host is not a publish host for them.

## Author-level evidence

**The 16 MiB table below is an author-level pilot**, not timing-v2: it used the direct `tcbench` (`--reps 5 --prime-ms 1500 --statistic median`), `pinned.sh`, the idle guard, the full `verify`, and the A/A, but not the recorder's `--aa 2`/`--rotate-rows`, the boost/observer gates, or the whole-node exclusive. It is useful for direction and for the pilot; the publish 200/1 GiB are fresh timing-v2. The size probe below is a feasibility probe (1 rep, 1T, 100 ms prime), not a measurement.

18-case grouped, 16 MiB, A/A (the per-case plan/TBLIS best, A and A2):

| config | A/A median of all cells | p5–p95 | >5% cells | per-case best median (A / A2) |
| --- | --- | --- | --- | --- |
| f64 1T | 1.001 | 0.974–1.035 | 34/640 | **0.983 / 0.986** |
| f64 4T | 1.001 | 0.929–1.058 | 84/640 | **0.979 / 0.979** |
| c64 1T | 1.001 | 0.984–1.022 | 12/640 | 1.006 / 1.002 |
| c64 4T | 1.000 | 0.971–1.043 | 40/640 | **0.993 / 0.990** |

Family geomean of the per-case plan/TBLIS best (each engine's fastest declared layout, median of 5 samples), per pass `A / A2`, recomputed from the retained CSVs on 2026-12-13:

| dtype/T | `ijkl` (11) | `ao2mo` (3) | `ij-ik-kj` | CCSD(T) (3) |
| --- | --- | --- | --- | --- |
| f64 1T | 0.993 / 0.992 | 0.332 / 0.333 | 0.895 / 0.886 | 1.016 / 1.023 |
| f64 4T | 0.990 / 0.992 | 0.468 / 0.472 | 0.911 / 0.916 | 0.852 / 0.900 |
| c64 1T | 1.011 / 1.006 | 0.966 / 0.954 | 1.006 / 0.992 | 0.956 / 0.956 |
| c64 4T | 0.999 / 0.996 | 0.825 / 0.826 | 0.991 / 0.990 | 0.863 / 0.889 |

Three cells of the earlier version of this table could not be reproduced from the retained CSVs and are replaced: `ao2mo` f64 1T (was 0.319), CCSD(T) f64 1T (was 0.978) and CCSD(T) f64 4T (was 0.835). One reading changes with them: at f64 1T the CCSD(T) family is not ahead at the per-case best — it reads 1.016 / 1.023, TBLIS ahead by 2% in both passes, inside the A/A spread. Per case the sign flips between the two passes (`abcijk-jkma-mibc`: 0.93 / 1.03), so that cell is a tie, not a finding.

Base-relative penalty `max P_e` (worst/base) over the grouped family, as **median (max)** across the cases of a family, with the 1T/4T range of the median:

| case family | plan, f64 | plan, c64 | TBLIS, f64 | TBLIS, c64 |
| --- | --- | --- | --- | --- |
| `ijkl` (11) | 1.00–1.01 (1.06) | 1.00 (1.01) | 1.14–1.18 (1.22) | 1.00–1.01 (1.02) |
| `ao2mo` (3) | 1.00–1.66 (2.77) | 1.03–1.08 (1.11) | 1.58–1.60 (1.85) | 1.00–1.12 (1.16) |
| `ij-ik-kj` | 1.09–1.13 (1.13) | 1.01–1.02 (1.02) | 1.13–1.15 (1.15) | 1.00–1.02 (1.02) |
| `abcijk` (3) | 1.23–1.28 (1.34) | 1.00–1.03 (1.06) | 1.00 (1.42) | 1.47–1.79 (1.91) |

The `aqrs-pa-pqrs` f64 4T cell showed `P = 2.77` in the first pass; the A/A re-run read 1.36, so the 2.77 is a 1 ms-case transient, not a reproducible layout penalty. The c64 `abcijk` TBLIS penalty is the clearest layout effect in the data (its canonical order is its worst); the plan's c64 penalty is ~1.0.

The `--permute all` 2-case run (A/A-backed):

- f64 `ijkl` 1T/4T: plan best `A=imjn;B=nkml;C=ijkl` (interleaved B-only) 88.3/23.39 ms; canonical 89.1/23.56; TBLIS best 90.2/23.90 (grouped/reverse); plan/TBLIS best 0.987/0.978.
- f64 `ij-ik-kj` 1T/4T: plan best base 42.8/11.3 ms; TBLIS best 47.9/12.3; plan/TBLIS 0.787/0.835.
- c64 `ijkl` 1T/4T: plan best canonical 336.4/87.16 ms; TBLIS best 333.1/87.56; plan/TBLIS 1.010/0.995.
- c64 `ij-ik-kj` 1T/4T: plan 175.0/45.15 ms; TBLIS 173.2/46.20; plan/TBLIS 1.007/0.944.

**Size probe (feasibility, not a measurement).** 1T, f64, one rep, 100 ms prime, `perf` off, direct `pinned.sh`:

| size | case | m / n / k | plan GF/s | packed | ttgt | tblis | 4 engines, 1 rep | max RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 16 MiB | `ij-ik-kj` | 1464/1448/1464 | 147.5 | 138.9 | 73.8 | 114.7 | ~0.5 s | — |
| 16 MiB | `ijkl-imjn-lnkm` | — | 74 | — | — | — | ~0.5 s | — |
| 200 MiB | `ij-ik-kj` | 5136/5120/5136 | 135.6 | 133.4 | 75.0 | 129.3 | 26.0 s | 1.69 GiB |
| 200 MiB | `ijkl-imjn-lnkm` | 5184/5184/5184 | 132.0 | 132.0 | 74.9 | 128.0 | 26.8 s | 1.70 GiB |
| 1 GiB | `ij-ik-kj` | 11592/11584/11592 | 133.9 | 133.1 | 76.1 | 132.4 | 230.9 s | 8.48 GiB |
| 1 GiB | `ijkl-imjn-lnkm` | 12960/12960/11664 | 132.2 | 132.1 | 75.7 | 132.0 | 290.6 s | 10.01 GiB |

The nominal is the **max-rank tensor**, not every tensor: at 1 GiB `abcijk` has C ≈ 1.5 GiB but A/B (rank 4) only ≈ 2.6 MiB; `ijkl`/`ij-ik-kj` have all three ≈ 1 GiB; the total RSS is 8.5–10 GiB for f64 (≈17–20 GiB for c64), well inside the 251 GiB host. The rates at 200 MiB/1 GiB are 132–136 GF/s; the 16 MiB `ij-ik-kj` is 147 and the 16 MiB `ijkl` 74, so the size effect is case-dependent and cannot be extrapolated.

**What the evidence says.** On the 16 MiB pilot tcontract's layout handling is not the weak side of the comparison on this host: f64 is ahead at the per-case best (0.98–0.99); c64 1T is within 0.6% at the per-case best (the c64 complex methods are the gap, not the layout); c64 4T is ahead (0.99). TBLIS is the more layout-sensitive engine on the `abcijk`/`ao2mo` families, and its own best layout is often not the canonical one. The 1T/4T picture is consistent; the small cases (`abcijk`, `ao2mo`, and the 1 ms `aqrs`) carry the A/A noise. The 200/1 GiB claims are **not** made from this pilot; they are the fresh timing-v2 measurement.

**What the evidence does not say.** The old version of this page quoted 57–62 GF/s, a 0.89–0.97 range and a median 1.19× from another host. Those numbers are **not** the epyc's and are not used as this topic's premise: the epyc's 18-case data are the ones above, and the old numbers should be read as a historical other-host observation, not as a baseline for this plan. The c64 complex penalty (plan c64/f64 ≈ 3.6–4.4×, TBLIS ≈ 1.8–3.7×) is the next measurable gap and belongs to its own topic/issue.

## Publication

Publication follows only if the [200 MiB pre-publish test](topic-3-200m-test.md) passes its gates. If it does, the 18-case grouped grid (or the chosen screen level) is published as a **new `tcbench-layout` suite** under the existing `tcbench` campaign, not by extending the frozen 49-case `tcbench` suite:

- a new suite id/regime `tcbench-layout`, with `family_groups` = the 18 tagged families and one population (`groups: [tcbench-layout]`, `n: ['200']`, `batch: 1`, `regime: tcbench-layout`); the `family` is `case@A=...;B=...;C=...`; the recorder runs timing-v2 (`--aa 2`, `--rotate-rows`, 5 reps, 1500 ms, median, boost off, observer, whole-node);
- rows `plan,ttgt,tblis`; `packed` stays an author-level diagnostic unless the review asks to add it to the descriptor's `engines` map and the suite's rows;
- `features: [blas, tblis]`; TBLIS from its existing `skx` prefix (recorded through `scripts/tblis_providers_json.py`); OpenBLAS from `~/opt/openblas-lp64`;
- `scripts/gen_suite_from_census.py` gets a `tcbench-layout` `HARNESSES` entry (census command with the 18 tagged families and `--permute all` or the tag-implied selection); the generated YAML is committed; `scripts/check_suite_declarations.py` gets the new suite's granularity note;
- the campaign descriptor (`benchmarks/campaign-tcbench.yaml`)'s `engines` map already covers `plan`/`ttgt`/`tblis`; only `packed` would need an addition if the review publishes it; the `csv_columns`/report note if the `layout` column is consumed; the CI campaign loops already cover the `tcbench` campaign;
- the pin moves to the branch's merge commit; the existing 49-case suite is re-recorded at the new pin (its census is unchanged because `--permute none` is the default); `gen_index --write`, `campaign-check-generated`, `campaign-check-pin-recorded`, `validate_run` pass;
- the page carries the 18-case tables, the A/A, the TBLIS/OpenBLAS identities, the CPU sets, the timing policy, the boost/observer state and the exclusive-host role.

The `--permute all` results, the 49-case full corpus, the 8T point and the ragged/random stress stay author-level (or a second appendix page); they are not the publish suite.

## Acceptance criteria

The topic is done when:

1. the branch is merged and the `--permute` knob is part of `tcbench`;
2. the 18-case grouped suite is recorded in the campaign at the pin with the timing-v2 recorder (`--aa 2`, `--rotate-rows`, 5 reps, 1500 ms, median, boost off, observer, whole-node), and its page carries the per-case/per-family table at 1T/4T in f64/c64, with the A/A;
3. tcontract's per-case best is within 1–2% of TBLIS's on f64 and within ~1% on c64 1T (or the gap is attributed and recorded); c64 4T is at least at parity;
4. the layout penalties and the direction of the difference are reported, and the c64 complex penalty is separated out;
5. the default 49-case census and the existing suite/page are unchanged by the knob;
6. the `packed` diagnostic, the `all` appendix and the 49-case full corpus are either published under their own labels or explicitly left author-level;
7. the 16 MiB cache control and the 1 GiB memory arm are recorded under the same timing policy or explicitly labelled author-level with their own size.

## Risks and open questions

- **18 vs 49.** The 18-case subset is the publish level; the full 49 is author-level/later. Is the 18 selection accepted as the published corpus for this topic?
- **16 MiB vs 200 MiB vs 1 GiB.** The 16 MiB pilot is author-level; the publish is 200 MiB (the `tcbench` default) with the 16 MiB as a cache control; the 1 GiB is a separate 2-case memory arm. The existing `tcbench` suite's `n=1` is the smallest control, not the publish. The 200/1 GiB cost (3–4 days / 4–5 days) is the review decision; the 4-case 200 MiB (~1–2 days) is the cheaper publish grid.

- **Timing-v2 gaps in the 16 MiB pilot.** The pilot used the direct `tcbench`, so it has no `--aa 2`/`--rotate-rows` rotation, no boost/observer gate and no whole-node exclusive. Its per-case numbers are provisional; the publish 200/1 GiB must be recorded with the recorder's timing-v2 on an exclusive host. The A/A second pass is a weaker check than the rotated two-process set; it is not a substitute.
- **grouped vs all.** The publish family is grouped; the `all` interleaved best is an author-level appendix. Is the grouped `2^3` enough for the published claim, with the all deck as evidence?
- **packed.** The controlled arm is author-level; the campaign's engine map has no `packed`. Publish `packed` or keep it diagnostic?
- **Host.** `ps` is a shared development host (`IDLE+DRAIN` for a GRES/GPU reason; direct `pinned.sh`, not SLURM); its profile says an exclusive allocation, the measured domain idle and boost off. The 16 MiB 1T/4T pilot had a quiet CCX but not the whole-node exclusivity; the 200/1 GiB DRAM arms need an exclusive host (HPC2 or an allocation), not the shared `ps`. The host role is a review decision.
- **TBLIS configuration.** The epyc uses `skx` (AVX-512); the old page's `zen3` was the AVX2 host. The TBLIS `skx` prefix and its hash must be the page's recorded provider.
- **c64 complex.** The c64 1T `ijkl`/GEMM 0.9–1.0% gap is the complex penalty, not layout; a separate issue/topic.
- **Small-case noise.** The 1–11 ms `abcijk`/`ao2mo` cells carry the >5% A/A outliers; the published table must quote the A/A spread and not read a single small-case cell as a layout finding.
- **Branch merge.** The branch changes `benchmarks/benchmarks/tcbench` and the QC bins' shared modules; the merge needs the full local gate (fmt/clippy/test/skill check) and the campaign's `invalidated_by`/pin update.

## Output

- the `--permute` knob and its declared families in `tcbench` (branch `benchmarks/tcbench-layout-knob`, `b5d2581a` on `070b4bd8`, tests);
- the 18-case grouped rows at 1T/4T, f64/c64, **200 MiB** with the timing-v2, the 16 MiB cache control, the 1 GiB 2-case memory arm, and the `--permute all` 2-case appendix; the 16 MiB pilot table is labelled author-level;
- the `tcbench-layout` suite, its campaign page, and the re-recorded 49-case page at the pin;
- the per-family table and the verdict above, with the c64 complex separated;
- the raw CSVs and the manifest (commit, binary hash, TBLIS/OpenBLAS identities, CPU sets, idle guards, exact argv).

## Changes from the previous version of this page

- **One family → four.** The previous "interleaved is the only new family; reversed is a special case" was wrong for rank-2 operands and could not isolate A/B/C. The page now declares base, reverse, grouped, canonical and interleaved; reverse is first-class.
- **Aligned arm restored.** The previous "no aligned-layout arm" is replaced by the canonical grouped order. It is one named layout, not the reference for every penalty: the penalties are against the base (`P_e`) and against the canonical (`C_e`), and the engine's own range (`R_e`) is layout-free.
- **Correctness strengthened.** Cross-engine agreement is no longer treated as sufficient: the layout-invariance check and TBLIS's label order are part of `verify`.
- **Threads.** The previous "single-threaded and on the thread ladder" is now **1T/4T** (the campaign's declared budgets); 8T is an optional author-level CCX point; no 12T on this host.
- **Evidence replaced.** The previous 57–62 GF/s / 0.89–0.97 / median 1.19 numbers are from another host and are not this topic's premise; the epyc 18-case A/A data above replace them. The `zen3` TBLIS line is corrected to the epyc's recorded `skx`.
- **Timing policy and size.** The 16 MiB numbers are a pilot, not the publish: the publish is 200 MiB with the campaign's timing-v2 (`--aa 2`/`--rotate-rows`, boost off, observer, whole-node); the 1 GiB is a separate 2-case memory arm; the 200/1 GiB are fresh, not scaled from 16 MiB. The pilot's missing rotation, boost/observer and whole-node are recorded as author-level limits.
- **Publication isolated.** The page no longer proposes a layout family inside the 49-case suite; it proposes a separate `tcbench-layout` suite, leaving the existing suite's declaration and pages intact.
- **c64 separated.** The complex penalty is not attributed to transposes; it is a separate gap.

**Corrections of 2026-12-13** (same page, no new measurement):

- **Pin.** The branch was rebased on 2026-12-12 from `d70676c4` to `070b4bd8` on `22d802d3` (same patch, pushed, not merged). Every number on this page was measured with the `d70676c4` binary; a 30-process interleaved census on `aqrs-pa-pqrs` f64 1T finds the rebased binary's `plan` row ~16% slower at its two fastest layouts, so the numbers are re-recorded at the pin before publication.
- **Evidence level.** The 200 MiB Stage 1/2 runs are a pre-check (turbo on, no rotation, not timing-v2); the timing-v2 confirm is not recorded, and the 1 GiB arm has only the one-rep probe.
- **Family geomean.** Three cells that could not be reproduced from the retained CSVs are replaced; at f64 1T the CCSD(T) family is no longer ahead at the per-case best (1.016 / 1.023, a tie inside the A/A spread).
- **Canonical.** It is not a neutral reference: at 200 MiB it is TBLIS's worst layout on both `abcijk` cases and within 1.00–1.04 of its best on `aqrs-pa-pqrs`, where in c64 4T it is at once TBLIS's best and the planner's worst. `D` is dropped as a summary; the layout verdict is `R_e` and the per-engine best.
- **200 MiB layout range.** The per-engine range table `R_e` (forced packed, plan, TBLIS, TTGT) is in the [Stage 3 decision memo](topic-3-200m-decision.md): TBLIS's range is the wider one in 21 of the 24 cells, the three exceptions being c64.
- **Harness (12-13).** `verify` proves the layout invariance of every declared non-base variant under the planner's configuration and under the packed driver forced, and an unmatched `--family` entry is an error instead of a shorter grid; committed as `b5d2581a` on 2026-12-14.

## For the review

The claims to check against the data:

1. the per-case best medians 0.983/0.986 (f64 1T), 0.979/0.979 (f64 4T), 1.006/1.002 (c64 1T), 0.993/0.990 (c64 4T), and the family geomeans;
2. the layout penalties and the `abcijk`/`ao2mo` direction — TBLIS being the more layout-sensitive engine is the substantive result;
3. the `ijkl` interleaved B-only best in f64 and the c64 canonical best, with the all A/A;
4. the A/A noise and the small-case caveat;
5. the 18-case selection, the **200 MiB publish / 16 MiB control / 1 GiB memory arm**, the grouped publication family, the `packed` decision, the timing-v2 and the host role.

The implementation and the raw data are on the branch and under `out/pilot/` on `ps`; the local `tmp/` holds the CSVs used here.
