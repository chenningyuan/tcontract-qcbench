# Topic 3 · Transpose-heavy binary-contraction benchmarks

> **Parallel with Topic 1.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: the layout mechanics of [2.1](2.1-all-knobs.md) for the integration and recording steps; the case set and the two references can be built before it · Owner: ______*

**Why this topic.** Transpose-heavy binary contractions are where a contraction
engine's layout handling decides its speed, and tcontract has no bench for them.
No ready-made suite exists to copy: in Matthews's papers and repositories,
transposed layouts appear only as a uniform random shuffle of index order, and
his fixed case lists are inherited from the Tensor Contraction Benchmark (the
TBLIS paper's Figure 8 is the TCB's `_sortedTCs` verbatim). The pieces to reuse
are the TCB's case list and its bandwidth-to-compute ordering, his
random-permutation generator, and TTC's 57-case design for parameterizing
transposes. See the background pointers at the bottom.

- **Declare the transpose knobs.** Which operands are permuted (A, B, C, or all
  three); the permutation family (grouped, interleaved, reversed, or random with
  a declared seed); a leading-extent ladder that goes below the register block;
  whether any operand lacks a stride-1 direction in its streamed bundle; and the
  shape class (compute-bound or memory-bound). Permutations are materialized
  outside the timed region, and the realized layout and the planner route are
  recorded per row — the mechanism of [2.1](2.1-all-knobs.md).
- **The case set has four families.** (1) Grouped transposes, which are cheap
  for TBLIS, as the baseline. (2) Interleaved output orders in memory-bound
  shapes. (3) Leading extents below the register block. (4) Operands with no
  stride-1 direction in the streamed bundle. Start from the TCB cases —
  including `abcde-efcad-bf`, the TBLIS paper's own worst family — and from
  seeded random permutations.
- **Two reference lines per case.** The plain GEMM of the same `(m, n, k)`, and
  TBLIS on the aligned layout. They separate the loss that comes from the shape
  from the loss that comes from the transposes; without them a slow case cannot
  be attributed.
- **Correctness precedes timing.** Every layout variant of every case is checked
  against an explicit-loop reference before it is timed, as in the probe work
  that motivated this topic.
- **Record per case** against TBLIS (v2.0-beta2) and the same-BLIS dgemm, in
  f64 and c64, single-threaded and on the thread ladder. Raw samples are kept;
  a run spoiled by host load is discarded, not published.
- **Verdict per family.** Whether tcontract keeps GEMM-level performance, where
  it loses against TBLIS, and whether the cause is the shape or the layout. A
  loss returns to the planner mechanism ([2.1](2.1-all-knobs.md)) or to the case
  configuration ([2.2](2.2-corpus-integration.md)); only that family is re-run.
- **Output** — the transpose case table (seeds, extents, permutation families),
  the recorded rows, and a per-family verdict table.

**Background pointers.**

- TBLIS paper, arXiv:1607.00291: §9.2 the random-permutation generator, §7.3 the
  layout heuristics, §9.3 the fixed cases that are the TCB's `_sortedTCs`.
- Tensor Contraction Benchmark, arXiv:1607.00145: the case list and its
  bandwidth-to-compute ordering (`HPAC/tccg/benchmark/benchmark.py`).
- TTC, arXiv:1603.02297: a purpose-built transpose benchmark, 19 transpositions
  × 3 extent configurations = 57 cases, categorized stride-1 / inverse / general,
  published at `github.com/HPAC/TTC/benchmark`.
- Spin Summations, arXiv:1705.06661: a 21-permutation case list — permutation
  by design, but for sums of transpositions, not for contractions.

---

← [Topic 2 · Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md) · [Work list](README.md) · [Topic 4 · MO-based RI-AXK in the bench at the efficiency of manual blocking](topic-4-ri-axk.md) →
