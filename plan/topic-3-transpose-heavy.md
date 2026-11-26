# Topic 3 · Transpose-heavy binary-contraction benchmarks

> **Orthogonal to Topic 1. It is built on `tcbench`, the TCCG bench in tcontract-rs, and takes nothing from the qcbench harness.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing from Topic 1 · Owner: ______*

**Why this topic.** A contraction engine's speed on transposed layouts is
decided by its layout handling, and `tcbench` today measures only the layouts
the TCCG case strings happen to write. Every tensor is column-major and its
axis order is fixed by the case, so there is no knob for the layout itself.
The topic adds that knob and reads what it does.

- **Build on `tcbench`, not on a new bench.** `benchmarks/benchmarks/tcbench`
  in tcontract-rs already carries the 49 TCCG cases, passes each tensor's
  extents and signed strides to every engine unchanged, times only the
  execution, and records the planner route per row.
- **One knob: the axis order of each tensor.** In `size_case_stressed`, let a
  declared permutation reorder the axes of A, B and C before their layouts are
  built. One family is added: *interleaved*, an axis order that is neither the
  column-major order nor its reverse. Reversed is a special case of it and is
  not a family of its own; seeded random shuffles are not added, because they
  only sample the same space unevenly.
- **Irregular extents are already there.** `--stress ragged` subtracts one from
  every extent. Measured on all 49 cases (f64, one thread, 16 MiB): it moves
  the cases with an irregular register block from 2 to 45 of 49, and slows the
  worst case by a quarter. No separate leading-extent ladder is built.
- **The reference lines are the existing engines.** TTGT (`--features blas`)
  and TBLIS (`--features tblis`) run the same permuted layout as tcontract. How
  good a layout is, is read from TBLIS's own speed on the case: its best cases
  are the well-aligned ones. No aligned-layout arm is added, and the planner's
  route is not used as a proxy for alignment — measured, the two disagree.
- **What the unpermuted corpus already shows.** All 49 cases, f64, one thread,
  16 MiB, TBLIS v2.0-beta2 on BLIS `zen3`, on a host with another CPU, so the
  ratios stand and the absolute rates do not carry over. TBLIS is fastest on
  the eleven `ijkl-*` contractions, 57–62 GF/s, and nine of its ten best cases
  are among them; on them tcontract is within 0.89–0.97 of TBLIS. The planner
  picks the copy-free GEMM route on two cases only, and one of them,
  `aqrs-pa-pqrs` with `(m, n, k) = (48, 64000, 48)`, is among TBLIS's slowest
  at 24 GF/s, 37 % of its best: the route follows the shape, not the alignment.
  Over the 47 cases on the packed driver, tcontract is a median 1.19 times
  TBLIS and slower on 15. Under `--stress ragged` the picture is close: the
  `ijkl-*` cases sit at 0.92–1.02, the median is 1.26 and tcontract is slower
  on 11.
- **Correctness is the existing `verify`.** It compares the planner, the forced
  packed driver, TTGT and TBLIS with each other and against a known-value GEMM.
  A permuted layout is an ordinary signed-stride layout, which is what these
  engines already cross-check.
- **Record and report.** Run every permuted case against TBLIS and TTGT, in f64
  and c64, single-threaded and on the thread ladder, under the procedure of
  the tcontract-benchmark skill. Report per case and per family: the time
  against TBLIS and TTGT, TBLIS's own rate on the case, the planner route and
  `regular_a`.
- **Output** — the `--permute` knob in `tcbench`, its rows for the interleaved
  family beside the unpermuted ones, and a per-family table of time against
  TBLIS and TTGT with the planner route.

---

← [Topic 2 · Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md) · [Work list](README.md) · [Topic 4 · MO-based RI-AXK, whole Algorithm 1, blocked against unblocked](topic-4-ri-axk.md) →
