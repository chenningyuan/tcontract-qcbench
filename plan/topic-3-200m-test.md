# Topic 3 · 200 MiB pre-publish test plan

> **Sub-plan of [Topic 3](topic-3-transpose-heavy.md).** It tests the layout effect at **200 MiB** and decides (a) whether the layout comparison is publishable, (b) which cases, families, dtypes, thread budgets and engines to publish, and (c) whether a `tcbench-layout` suite is worth building. It is a measurement plan, not a publication and not a suite.

- [ ] *Needs: [Part 1](topic-3-harness.md) merged; the HPC exclusive host; no publish · **deferred (2026-12-15)** · Owner: ______*

## Purpose

The 16 MiB pilot produced a clear but cache-adjacent result: f64 plan ahead, c64 1T within ~1%, c64 4T ahead, TBLIS the more layout-sensitive engine. At 16 MiB the largest tensor is smaller than a 32 MiB CCX L3 and the three-tensor working set is near it; the size is not representative. **200 MiB is the size for the decision**: it is the `tcbench` default and far above the caches.

The test answers three questions and nothing else:

1. **Is the 16 MiB direction still there at 200 MiB** — per-case best, layout penalties, and the c64 gap — or does the larger working set remove it?
2. **Which parts are robust enough to publish** — which cases, layout family (grouped vs all), dtypes, thread budgets, engines and rows; and which small cases must be flagged or left out.
3. **Is the publish grid affordable and defensible** — the full 18-case grouped grid, a 4–6-case screen grid, or no publish.

It does **not** decide the 1 GiB arm, the suite id, the campaign pin, or the page.

## Timing policy (mandatory)

The test is a **timing-v2** measurement, not the direct `tcbench` pilot:

- the campaign recorder (`record_run.py`) with **`--aa 2`** and **`--rotate-rows`**, **`--reps 5`**, **`--prime-ms 1500`**, **`--statistic median`**; publish rows **`plan`,`tblis`** (2 engines, so `--aa 2` is one rotation-cycle);
- **boost off** (`cpufreq_boost=0`) and the **`performance`** governor, verified in-step;
- the **observer on 8-63,72-127**, off the measured L3;
- a **whole-node exclusive** allocation; the measured domain (0-7 for 1T/4T) idle; no concurrent build or benchmark;
- **`verify` first** at the same size and thread budgets (known-value fixture, cross-engine and layout-invariance checks);
- **raw `samples_ms`**, `spread`, `prepare_s` and the complete census retained; **A/A** second pass;
- **code placement**: the launch-level protocol (drop cached pages, 30 launches, one roll at a time) and the host screening are in the [Topic 3 measurement grid](topic-3-transpose-heavy.md#measurement-grid); whether the recorder does it is a [Topic 2](topic-2-cheaper-tests.md) decision;
- **`--no-publish`** for this plan. These are test artifacts; nothing is a campaign page until the decision below.

The 16 MiB direct-`tcbench` pilot is **author-level only**; its missing `--aa 2`/rotation, boost/observer gate and whole-node are not carried into this plan.

## Stages

### Stage 0 — preflight (before any paid allocation)

- HPC host: exclusive allocation, boost/`performance` readable on an owned CPU, observer cpus, measured domain idle, 251 GiB memory, TBLIS `skx` prefix and `libtblis.so` hash, OpenBLAS 0.3.26, the merged harness binary (PR #262, `b5f82a24`) and its hash;
- 200 MiB single-case smoke: `ij-ik-kj`, 1T, f64, `plan,packed,ttgt,tblis`, 1 rep; confirm the realized shapes (`m=n=k≈5136`), the ~1.7 GiB RSS, and the runtime (~26 s for four engines at 1 rep);
- 200 MiB `verify` on the screen cases (f64/c64, 1T/4T) — the expensive part; abort before timing if it fails;
- the recorder's `--no-publish` manifest, the `--aa 2`/`--rotate-rows` plumbing, the A/A, and the analysis script.

### Stage 1 — screen (the publishability test)

**Stage 1a — 1T f64, 4 cases** (`ij-ik-kj`, `ijkl-imjn-lnkm`, `aqrs-pa-pqrs`, `abcijk-ijma-mkbc`), grouped 9, 200 MiB, 5/1500/median, `--aa 2`, A/A. ~3–4 h. The cheap stop/go: if the 200 MiB direction is gone at 1T f64, stop and record a no-publish.

**Stage 1b — full screen, 6 cases**, adding `ijkl-minl-njmk` (the 16 MiB TBLIS 1T edge) and `abcijk-jkma-mibc` (the c64 canonical sensitivity): 1T/4T, f64/c64, grouped 9, 200 MiB, timing-v2, A/A. ~1–1.5 days.

**Stage 1c — full-CCX point**, the 4 Stage 1a cases, **8T on 0-7** (one complete CCX, 32 MiB L3), f64, grouped 9, 200 MiB, timing-v2. ~1–2 h. The 4T runs use 0-3, half a CCX; 8T 0-7 is the natural 8-core/L3 unit. 16T and 64T are optional author-level throughput points.

Per case and config record: the per-case plan/TBLIS best, the base/canonical/worst, the family, the `--aa 2` spread, the A/A, the `samples_ms`, the realized `(m,n,k)`/MAC/RSS.

### Stage 2 — family screen (grouped vs all)

Two cases (`ij-ik-kj`, `ijkl-imjn-lnkm`), `--permute all` (8 and 14 layouts), 1T/4T, f64/c64, 200 MiB, timing-v2, A/A. ~0.5–1 day. Decides whether the grouped `2^3` is enough to publish or whether the all deck (the f64 `ijkl` interleaved B-only best at 16 MiB) must be an appendix.

### Stage 3 — decision (no new runs)

Recompute the per-case table, the family geomean, the base/canonical/worst penalties, the TBLIS sensitivity, the c64 gap, the small-case noise, and the A/A/`--aa 2` spread. Apply the gates below. Write the decision memo: publish / no-publish, the publish grid, the excluded cases and the timing-policy version. The [Stage 3 decision memo](topic-3-200m-decision.md) is recorded from the 200 MiB pre-check.

### Stage 4 — confirm (only if Stage 3 says publish)

The 18-case grouped grid, 1T/4T, f64/c64, 200 MiB, timing-v2, A/A, plus the 16 MiB control (1.5 h) at the same policy. ~3–4 days. Not run; deferred (2026-12-15).

## Publishability gates

The test publishes only if **all** of these hold:

1. **Direction.** The 200 MiB per-case plan/TBLIS best has the 16 MiB sign on the screen cases — f64 plan ahead; c64 1T within ~1%; c64 4T at parity or ahead. A reversal on a screen case is a no-publish trigger for that case.
2. **Resolution.** The effect is larger than the `--aa 2`/A/A spread and the 5% floor; an unresolved cell is reported as unresolved.
3. **TBLIS layout sensitivity.** The `abcijk`/`ao2mo`/`ijkl` TBLIS penalty (the canonical being its worst on c64 `abcijk`) reproduces; without it the topic loses its reference contrast.
4. **c64.** The c64 1T `ijkl`/GEMM gap is ≤1% or attributed to the complex kernel and separated; c64 4T parity reproduces.
5. **Family.** Grouped is publishable on its own, or the all deck is included; the `ijkl` interleaved B-only result is reproduced and included as an appendix or labelled a 16 MiB pilot finding.
6. **Small cases.** `abcijk`, `ao2mo` and the 1 ms `aqrs` are resolved at 200 MiB or flagged; no single small-case cell is a layout finding.
7. **Cost.** The chosen grid is affordable within the budget below.
8. **Host/frequency.** Exclusive, boost-off, observer and frequency are recorded; a run that cannot state its frequency state is not publishable.

## What to publish

| option | cases | family | dtypes | threads | rows | cost | when |
|---|---|---|---|---|---|---|---|
| **A — full** | 18 | grouped | f64/c64 | 1T/4T | plan,ttgt,tblis | ~3–4 d | Stage 3 passes; confirm Stage 4 |
| **B — screen** | 4–6 | grouped | f64/c64 | 1T/4T | plan,ttgt,tblis | ~1–1.5 d | 18 is too costly but the screen is robust |
| **C — all appendix** | 2 | all | f64/c64 | 1T/4T | plan,ttgt,tblis | ~0.5–1 d | the grouped-only claim is insufficient |
| **D — no publish** | — | — | — | — | — | — | any gate fails |

`packed` stays author-level; the 16 MiB control is a size check, not a publish row. The 1 GiB arm is out of scope. The c64 complex penalty is a separate issue. The decision memo must name the chosen option, the excluded cases, the family, the dtypes/threads, the rows, the exact timing policy, and the suite `n` (200) if a suite follows.

## Cost

| stage | wall |
|---|---|
| Stage 0 preflight + 200 MiB verify | ~0.5 d |
| Stage 1a (1T f64, 4 cases) | ~3–4 h |
| Stage 1b (6 cases, 1T/4T, f64/c64) | ~1–1.5 d |
| Stage 1c (4 cases, 8T 0-7, f64) | ~1–2 h |
| Stage 2 (all, 2 cases) | ~0.5–1 d |
| Stage 3 decision | ~0 |
| Stage 4 confirm (18 cases, only if publish) | ~3–4 d |
| **total** | **~5–6 d** (with confirm), ~2.5–3 d without; +1–2 h for the 8T point |

The 16 MiB control is 1.5 h; the 1 GiB arm is not run.

## Risks

- **The 200 MiB effect may be smaller than the 16 MiB cache-adjacent one**; Stage 1a is the early stop.
- **The c64 1T 0.6% gap** is within the 16 MiB noise; at 200 MiB it may grow or vanish. The gate requires attribution, not a forced verdict.
- **Small-case noise**: the 1–11 ms `abcijk`/`ao2mo` cells carry the >5% A/A outliers.
- **The HPC host**: exclusive/boost/observer are the hard preconditions; a shared host makes the 200 MiB DRAM arm non-publishable.

## Output

- the Stage 1/2 raw CSVs, the A/A and `--aa 2` tables, the 200 MiB per-case/family table;
- the Stage 3 decision memo: publish/no-publish, the option (A/B/C/D), the cases/families/dtypes/threads/rows, the excluded cases, the timing policy;
- the Stage 4 confirm only if the decision is publish;
- the 16 MiB control;
- the suite/page is **not** part of this plan; it follows only after the decision.

---

← [Topic 3 · Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md) · [Work list](README.md)
