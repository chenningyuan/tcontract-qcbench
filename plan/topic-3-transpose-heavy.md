# Topic 3 · Part 2 — The layout effect at 200 MiB

> **Part 2 (measurement and publication) of Topic 3; the harness change it uses is [Part 1 — the layout knob in `tcbench`](topic-3-harness.md). Orthogonal to Topic 1: it is built on `tcbench`, the TCCG bench in tcontract-rs, and takes nothing from the qcbench harness.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: [Part 1](topic-3-harness.md) (merged) · **deferred (2026-12-15)**: no publication now · Owner: ______*

**Status.** **Deferred (2026-12-15).** The harness it uses is merged (Part 1). Publication is not pursued now: the publish-level protocol (launch-level repetition in the recorder and the toolkit) is a [Topic 2](topic-2-cheaper-tests.md) decision that is not settled, and the 200 MiB / 1 GiB runs need an exclusive host. What exists is author-level, not timing-v2 and not a published page: the 18-case 16 MiB grouped pilot with its A/A, the 2-case `--permute all` run, a 200 MiB / 1 GiB feasibility probe, and a 200 MiB pre-check whose [Stage 3 decision memo](topic-3-200m-decision.md) records the split (plan-ahead `abcijk`/`aqrs`, TBLIS-best-layout `ijkl`/`minl`, config-dependent `ij-ik-kj`). The pre-check numbers were measured with the `d70676c4` binary; the four cases of its decision table were re-recorded at the merged pin at author level on 2026-12-16 (four configurations, 10 launches — the [decision memo](topic-3-200m-decision.md) carries the table and the reading), while 8T and the remaining cases are not re-recorded.

## The question

For a fixed case, shape, dtype and thread budget:

1. How large is each engine's **layout penalty** — its time on a permuted layout relative to its own base layout, and its range over the declared layouts?
2. Does **tcontract** keep a GEMM-like rate on the layouts where TBLIS is fast, and vice versa?
3. Which layout families separate the engines — grouped orders, full reverse, or the interleaved orders that no grouped combination contains?
4. Does the picture hold at **1T and 4T**, in **f64 and c64**, on the 18-case subset that spans the corpus's families?
5. What remains after the layout effect is accounted for — in particular, the c64 complex penalty is a separate question and is not attributed to transposes here.

A layout verdict is **within-case, across-layout**; cross-case comparisons of absolute rates are not used to infer alignment.

## Metrics and references

- **Penalties and range.** The base is the case's own layout: `P_e(L) = t_e(L) / t_e(base)` is the base-relative penalty. The canonical grouped order A = m,k; B = k,n; C = m,n is the named reference: `C_e(L) = t_e(L) / t_e(canonical)`. `R_e = max_L t_e(L) / min_L t_e(L)` is the engine's own layout range. The absolute `t_tcontract(L) / t_tblis(L)` is the "is tcontract efficient" number; `D = C_tcontract / C_tblis` is not used as a summary, because on `abcijk` it favours tcontract by construction. The layout verdict is `R_e` and the per-engine best.
- **canonical** is one named layout, not a neutral reference: at 200 MiB it is TBLIS's worst layout on both `abcijk` cases in all four configs (1.65–2.41× its best), while it is tcontract's near-best.
- **TBLIS** (`--features tblis`, v2.0-beta2 `skx`) is the independent reference; **TTGT** (`--features blas`) the naive transpose-then-GEMM baseline; tcontract **`packed`** the forced packed driver (a `plan`/`packed` gap is a planner/fusion effect, not layout); tcontract **`plan`** the default route, reported separately.
- **A/A** is the second complete run on the same grid; a difference below both runs' spread is inconclusive.
- **Publish grouped, keep the rest author-level.** The grouped `2^3` family is the publication grid. Reverse and interleaved are declared families but author-level in the publication: the reverse is the only non-base order a rank-2 operand has, and the interleaved family is the "which operand is transposed" dimension — the `ijkl` pilot's best f64 layout is one of its orders. Seeded random permutations are not declared.

## Measurement grid

**The pre-publish 200 MiB test plan is [topic-3-200m-test.md](topic-3-200m-test.md).**

**Publish level** (the `tcbench-layout` suite candidate):

- 18 cases: the 11 `ijkl-*`, the 3 `ao2mo` (`aqrs-pa-pqrs`, `abrs-qb-aqrs`, `abcs-rc-abrs`), `ij-ik-kj`, and 3 CCSD(T) (`abcijk-ijma-mkbc`, `abcijk-eiab-jkec`, `abcijk-jkma-mibc`);
- `--permute grouped` (base + 8 grouped orders), **200 MiB** per-tensor nominal size (the `tcbench` default; 1 MiB `n=1` and 16 MiB are smaller controls, not the publish);
- 1T (CPU 0) and 4T (CPUs 0-3); f64 and c64;
- timing-v2: `--aa 2` with `--rotate-rows`, 5 reps, 1500 ms priming, median, boost off, observer on 8-63,72-127, whole-node exclusive, the full `verify` first, raw `samples_ms` retained; A/A;
- engines `plan`, `ttgt`, `tblis`; `packed` is the author-level controlled arm;
- TBLIS v2.0-beta2 `skx`, OpenBLAS 0.3.26 ZEN; the exclusive host.

**Controls and author level:** the 16 MiB cache control (same 18 cases, 1T/4T, f64/c64; author-level; 1.5 h); the 1 GiB memory arm (2 cases `ij-ik-kj`, `ijkl-imjn-lnkm`; 1T/4T, f64/c64; ~4–5 days); the 2-case `--permute all`; the 8T one-CCX point (0-7); the 49-case full corpus; `ragged`; the seeded random sample. Not in the grid: 12T, 16T, GPU. The 200 MiB and 1 GiB numbers are fresh measurements, not extrapolated from the 16 MiB pilot (~3–4 days for the 18-case 200 MiB grid, ~1–2 days for 4 cases).

**Code placement (2026-12-14, author-level on `ps`).** On EPYC 9575F (Zen 5) a `plan` row through the private GEMM's AVX-512 kernels follows the physical placement of the executable's pages: 27–28 ms at the fastest and 1.3–1.8× in one to three launches in ten, with the same checksum; same-process repetitions and an ordinary relaunch (the A/A, the `--aa 2` starts) stay on one placement. Counters on `ps` (2026-12-15) put the extra time in load-data stalls of the 48-row micro-kernel's inner loop, with the same instructions and memory operations. Not reproduced on Xeon 8358P, nor on Zen 3 with AVX-256 kernels (a weaker effect is not excluded); one thread only; the other engines' libraries were not screened. Until the recorder does otherwise: drop the executable's cached pages before each launch, take the minimum over 30 independent launches (10 for a scan), run one roll at a time, and screen a new host first (`72×72×373248`, 40 launches, about 2 minutes). The publish-level protocol is a [Topic 2](topic-2-cheaper-tests.md) decision (its §9).

## Author-level evidence

The 16 MiB pilot: 18-case grouped, direct `tcbench` (`--reps 5 --prime-ms 1500 --statistic median`), `pinned.sh`, idle guard, full `verify`, A/A; no recorder `--aa 2`/`--rotate-rows`, no boost/observer gates, not whole-node — direction only.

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

Base-relative penalty `max P_e` (worst/base) over the grouped family, median (max) across the cases of a family, 1T/4T range of the median:

| case family | plan, f64 | plan, c64 | TBLIS, f64 | TBLIS, c64 |
| --- | --- | --- | --- | --- |
| `ijkl` (11) | 1.00–1.01 (1.06) | 1.00 (1.01) | 1.14–1.18 (1.22) | 1.00–1.01 (1.02) |
| `ao2mo` (3) | 1.00–1.66 (2.77) | 1.03–1.08 (1.11) | 1.58–1.60 (1.85) | 1.00–1.12 (1.16) |
| `ij-ik-kj` | 1.09–1.13 (1.13) | 1.01–1.02 (1.02) | 1.13–1.15 (1.15) | 1.00–1.02 (1.02) |
| `abcijk` (3) | 1.23–1.28 (1.34) | 1.00–1.03 (1.06) | 1.00 (1.42) | 1.47–1.79 (1.91) |

The `aqrs-pa-pqrs` f64 4T cell's 2.77 is a 1 ms-case first-pass transient (the A/A re-run read 1.36). The c64 `abcijk` TBLIS penalty is the clearest layout effect in the data; the plan's c64 penalty is ~1.0.

**What the evidence says.** At 16 MiB, tcontract's layout handling is not the weak side of the comparison on this host: f64 is ahead at the per-case best (0.98–0.99); c64 1T is within 0.6% at the per-case best (the c64 complex methods are the gap, not the layout); c64 4T is ahead (0.99). TBLIS is the more layout-sensitive engine on `abcijk`/`ao2mo`, and its best layout is often not the canonical one. The c64 complex penalty (plan c64/f64 ≈ 3.6–4.4×, TBLIS ≈ 1.8–3.7×) belongs to its own issue. The 200 MiB numbers are in the [Stage 3 decision memo](topic-3-200m-decision.md).

## Publication (if resumed)

The 18-case grouped grid (or the chosen screen level) is published as a **new `tcbench-layout` suite** under the existing `tcbench` campaign, not by extending the frozen 49-case `tcbench` suite:

- suite id/regime `tcbench-layout`: 18 tagged families (`case@A=...;B=...;C=...`), `n: ['200']`, `batch: 1`, `regime: tcbench-layout`, rows `plan,ttgt,tblis` (`packed` author-level);
- `features: [blas, tblis]`; TBLIS from its `skx` prefix, OpenBLAS from `~/opt/openblas-lp64`;
- `gen_suite_from_census.py` gets a `HARNESSES` entry, `check_suite_declarations.py` a granularity note, the campaign descriptor's `engines` map covers the rows (only `packed` would need an addition); the pin moves to the merge commit; the 49-case suite is re-recorded at the new pin unchanged (`--permute none` is the default);
- the page carries the 18-case tables, the A/A, the TBLIS/OpenBLAS identities, CPU sets, timing policy, boost/observer state and host role.

`--permute all`, the 49-case full corpus, 8T and ragged/random stay author-level.

## Acceptance criteria (when resumed)

This part is done when:

1. the 18-case (or chosen) grouped suite is recorded in the campaign at the pin with the timing-v2 recorder, and its page carries the per-case/per-family table at 1T/4T in f64/c64 with the A/A;
2. tcontract's per-case best is within 1–2% of TBLIS's on f64 and within ~1% on c64 1T (or the gap is attributed), and c64 4T is at least at parity;
3. the layout penalties and the direction of the difference are reported, and the c64 complex penalty is separated out;
4. the `packed` diagnostic, the `all` appendix and the 49-case full corpus are either published under their own labels or explicitly left author-level;
5. the 16 MiB cache control and the 1 GiB memory arm are recorded under the same timing policy or explicitly labelled author-level with their own size.

## Output

- the 18-case grouped rows at 1T/4T, f64/c64, **200 MiB** with timing-v2; the 16 MiB cache control; the 1 GiB 2-case memory arm; the `--permute all` 2-case appendix;
- the `tcbench-layout` suite and its campaign page;
- the per-family table and the verdict, with the c64 complex separated;
- the raw CSVs and the manifest (commit, binary hash, TBLIS/OpenBLAS identities, CPU sets, idle guards, exact argv).
