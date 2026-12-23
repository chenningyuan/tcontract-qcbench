# QCbench / ZQCbench Revision — Plan

> **How to read.** Every target has its own page: the heading is the target, the bullets are what it has to satisfy, and **Output** names the artifact that marks it done. Open problems are not listed in advance — each is solved inside the target that meets it.
> **Vocabulary.** **L1** — routine published rows at each reference system's extents. For `zqcbench`, L1 runs all rows on the deterministic seed generator at the reference extents (the hash-checked anchor bundle is external statistical evidence and is not loaded by normal L1 runs); the routine L1 population is the 55 tier-1 rows, while the 15 tier-2 rows (peak `A+B+2C` ≥ 48 GiB or per-call MAC ≥ 1e11) do not enter routine L1. For `qcbench` (`f64`), the tier rule remains memory-only (61 tier 1, 4 tier 2) and its L1 data path is decided by the `qcbench` owner. **L2** — controlled diagnostics derived from the selected corpus using the seed generator; diagnostic-only rows that do not enter L1 publish pages (`result-v2`) or `gen_index`. For `zqcbench`, L2 reuses the full 70-row corpus (not only the 55 routine L1 rows), subject to structural and control boundaries (ordinary tier-2 rows require explicit `--tiers 2`, transformed extents ≠ reference, and the realized operand footprint cap `--max-gib`). **L3** — a whole algorithm or sub-algorithm run as a sequence of binary contractions, compared in two implementations; its own corpus, separate from the L1 and L2 one. **Knob** — one harness input that changes exactly one declared quantity. **Probe** — a case that runs L2 diagnostic conditions.
> **What this changes (2026-12-23).** Aligns ZQCBench vocabulary and Section 2/3 handoff wording with all-seeded L1, the 55/15 routine/tier-2 split, and diagnostic-only L2 over the full 70-row ZQCBench corpus; leaves `qcbench` L1 data-path decisions and rules to the `qcbench` owner.
> **Usage.** Tick the box when the target is met and fill in the owner. `Needs` lists what must exist first.
> **Ownership.** The Corpus owner drives Section 1 and the Harness owner drives Section 2. They work in parallel: 2.1 needs only agreed contracts and synthetic fixtures. Step 2.2 is the integration handoff between them.

## Mind map

![Mind map of the revision. Topic 1, improving qcbench / zqcbench, runs Section 1 Corpus and generic Harness step 2.1 in parallel, integrates them in 2.2, then proceeds through Section 3 Test & publish. Topic 2 runs in parallel, and its decision is needed before 3.1. Topic 3 adds transpose-heavy binary-contraction benchmarks, built on the TCCG bench in tcontract-rs and orthogonal to Topic 1. Topic 4 adds L3, the MO-based RI-AXK algorithm run whole and blocked against unblocked, as a third layer with its own corpus. Dashed arrows a to b are feedback loops, explained in the map's legend.](mindmap.svg)

The static map shows the topics, targets, dependencies and feedback loops; it contains no hyperlinks. Use the target links below to open the requirement pages. [`mindmap.html`](mindmap.html) is a standalone static viewer for the same figure.

## Topic 1 · Improve qcbench / zqcbench

The main line. Target: both suites run on contractions whose shapes and value distributions come from real QC calculations (`zqcbench` runs on its deterministic seed generator at reference extents; `qcbench`'s L1 data path is decided by the `qcbench` owner), and the harness can change one quantity at a time in diagnostic L2 runs to explain a measured difference.

### Section 1 · Corpus — what is measured (Corpus owner)

**Current state.** The selection rules and the reference systems are in [`corpus/selection_rules.md`](../corpus/selection_rules.md), and [`corpus/selection/selection.csv`](../corpus/selection/selection.csv) selects 135 of the 346 pool rows (rebuilt 2026-12-09 with Rule 2A k-fusion and periodic call-multiplicity weighting). Building and verifying the pool belongs to 1.1, and the reference systems that select from it to 1.3; corrections are rechecked in 1.2 before those targets close.

- [ ] **[1.1 The pool is built and verified](1.1-method-list-and-case-set.md)** — needs nothing; closes only after every candidate pool row has passed verification and the resulting edits have been rechecked in [1.2](1.2-corpus-conventions.md).
- [ ] **[1.2 Corpus wording and notation follow the conventions](1.2-corpus-conventions.md)** — needs the candidate case table of [1.1](1.1-method-list-and-case-set.md); rechecks every later selection or transcription edit.
- [ ] **[1.3 Reference systems fix the shapes and select the benchmark corpus](1.3-reference-system.md)** — needs [1.1](1.1-method-list-and-case-set.md) and [1.2](1.2-corpus-conventions.md); the selection serves both L1 and L2 and stays open to what the verification in [1.1](1.1-method-list-and-case-set.md) finds.
- [ ] **[1.4 The data generator is built](1.4-data-generator.md)** — needs the selection of [1.3](1.3-reference-system.md), which names the corpus to generate for.
- [ ] **[1.5 The L2 condition set and the random generator are defined](1.5-l2-condition-set.md)** — needs the reference extents of [1.3](1.3-reference-system.md) for its shapes and the tensors the data generator of [1.4](1.4-data-generator.md) produces for its fill.
- [ ] **[1.6 Extremely heavy cases are separated](1.6-heavy-cases.md)** — needs the cost table of [1.3](1.3-reference-system.md). Heavy cases are separated by peak memory and, for ZQCBench only, per-call MACs; f64 remains memory-only.

### Section 2 · Harness — how it is measured (Harness owner)

- [ ] **[2.1 Generic harness implements all knobs](2.1-all-knobs.md)** — needs agreed, versioned contracts and synthetic fixtures; runs in parallel with Section 1 and does not wait for its final artifacts.
- [ ] **[2.2 The selected corpus is integrated and accepted](2.2-corpus-integration.md)** — needs [2.1](2.1-all-knobs.md), the verified case table and convention check of [1.1](1.1-method-list-and-case-set.md)–[1.2](1.2-corpus-conventions.md), the reference declaration, extents and cost table of [1.3](1.3-reference-system.md), and the condition set of [1.5](1.5-l2-condition-set.md); the manifest contract of [1.4](1.4-data-generator.md) now (for ZQCBench, L1 acceptance verifies the seed manifest, golden fixture, reference extents, and cross-engine agreement rather than loading an anchor bundle; `qcbench`'s L1 data-path acceptance is decided by the `qcbench` owner). Selection feedback reruns affected acceptance checks.

### Section 3 · Test & publish — recorded, checked, released

- [ ] **[3.1 The suites are re-recorded with the updated harness](3.1-re-record.md)** — needs [2.2](2.2-corpus-integration.md) and [Topic 2](topic-2-cheaper-tests.md)'s decision.
- [ ] **[3.2 The control tests confirm the knobs deliver what is needed](3.2-control-tests.md)** — needs [3.1](3.1-re-record.md).
- [ ] **[3.3 The revised benchmark is officially published](3.3-official-publish.md)** — needs [3.2](3.2-control-tests.md).

## Topic 2 · Test conditions cost less at unchanged reliability

- [ ] **[Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md)** — needs nothing. It runs in parallel with Topic 1, whose official recording ([3.1](3.1-re-record.md)) waits for its decision.

## Topic 3 · Transpose-heavy binary-contraction benchmarks

- [ ] **[Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md)** — needs nothing from Topic 1; it is built on `tcbench`, the TCCG bench in tcontract-rs. The knob is the axis order of each tensor, with base, reverse, grouped, canonical and interleaved families; the canonical grouped order is the aligned reference, TBLIS and TTGT run the same layout, and correctness is the existing `verify` plus a layout-invariance pass. The 16 MiB pilot is author-level; the **200 MiB pre-publish test plan** ([topic-3-200m-test.md](topic-3-200m-test.md)) decides whether/what to publish, and its **[Stage 3 decision memo](topic-3-200m-decision.md)** records the split (plan-ahead `abcijk`/`aqrs`, TBLIS-best-layout `ijkl`/`minl`, config-dependent `ij-ik-kj`). Only after that decision would a separate `tcbench-layout` suite be built, leaving the 49-case suite unchanged.

## Topic 4 · MO-based RI-AXK, whole Algorithm 1, blocked against unblocked

- [ ] **[MO-based RI-AXK, whole Algorithm 1, blocked against unblocked](topic-4-ri-axk.md)** — needs nothing from Topic 1. It is orthogonal to it: a third layer, L3, with its own corpus, which shares nothing with the L1 and L2 corpus. The whole algorithm at one frequency point, with `S`, `X`, `f₂(q)^½` and `G` given, every step a binary contraction; the whole-run time of the unblocked route against the blocked one, on tcontract, TBLIS or TCCG. *(Tip: the bottom of `topic-4-ri-axk.md` also records an optional future Periodic L3 candidate — Rule 2A per-slice loops vs. Rule 2B `contract_batched` over `3×3×3` diamond DRAM arrays — as the right home for the remaining short cold-slice + batched PBC gap rather than modifying L1.)*

---

*The map is drawn by `mindmap.py` in the benchmark workspace (`figure/qcbench_revision_todo/`). Run it again when the plan changes; it rewrites `mindmap.svg` and the static `mindmap.html` here.*
