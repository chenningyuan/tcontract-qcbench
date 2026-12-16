# QCbench / ZQCbench Revision — Plan

> **How to read.** Every target has its own page: the heading is the target, the bullets are what it has to satisfy, and **Output** names the artifact that marks it done. Open problems are not listed in advance — each is solved inside the target that meets it.
> **Vocabulary.** **L1** — real operands at its reference system's shape; these are the published rows. **L2** — the same cases at solver-chosen shapes with declared random values; diagnostic rows only. **L3** — a whole algorithm run as a sequence of binary contractions, compared in two implementations; its own corpus, separate from the L1 and L2 one. **Knob** — one harness input that changes exactly one declared quantity. **Probe** — a case that also runs the L2 conditions.
> **Usage.** Tick the box when the target is met and fill in the owner. `Needs` lists what must exist first.
> **Ownership.** The Corpus owner drives Section 1 and the Harness owner drives Section 2. They work in parallel: 2.1 needs only agreed contracts and synthetic fixtures. Step 2.2 is the integration handoff between them.

## Mind map

![Mind map of the revision. Topic 1, improving qcbench / zqcbench, runs Section 1 Corpus and generic Harness step 2.1 in parallel, integrates them in 2.2, then proceeds through Section 3 Test & publish. Topic 2 runs in parallel, and its decision is needed before 3.1. Topic 3 adds transpose-heavy binary-contraction benchmarks, built on the TCCG bench in tcontract-rs and orthogonal to Topic 1. Topic 4 adds L3, the MO-based RI-AXK algorithm run whole and blocked against unblocked, as a third layer with its own corpus. Dashed arrows a to b are feedback loops, explained in the map's legend.](mindmap.svg)

The static map shows the topics, targets, dependencies and feedback loops; it contains no hyperlinks. Use the target links below to open the requirement pages. [`mindmap.html`](mindmap.html) is a standalone static viewer for the same figure.

## Topic 1 · Improve qcbench / zqcbench

The main line. Target: both suites run on contractions whose shapes and values come from real QC calculations, and the harness can change one quantity at a time to explain a measured difference.

### Section 1 · Corpus — what is measured (Corpus owner)

**Current state.** The selection rules and the reference systems are in [`corpus/selection_rules.md`](../corpus/selection_rules.md), and [`corpus/selection/selection.csv`](../corpus/selection/selection.csv) selects 135 of the 346 pool rows (rebuilt 2026-12-09 with Rule 2A k-fusion and periodic call-multiplicity weighting). Building and verifying the pool belongs to 1.1, and the reference systems that select from it to 1.3; corrections are rechecked in 1.2 before those targets close.

- [ ] **[1.1 The pool is built and verified](1.1-method-list-and-case-set.md)** — needs nothing; closes only after every candidate pool row has passed verification and the resulting edits have been rechecked in [1.2](1.2-corpus-conventions.md).
- [ ] **[1.2 Corpus wording and notation follow the conventions](1.2-corpus-conventions.md)** — needs the candidate case table of [1.1](1.1-method-list-and-case-set.md); rechecks every later selection or transcription edit.
- [ ] **[1.3 Reference systems fix the shapes and select the benchmark corpus](1.3-reference-system.md)** — needs [1.1](1.1-method-list-and-case-set.md) and [1.2](1.2-corpus-conventions.md); the selection serves both L1 and L2 and stays open to what the verification in [1.1](1.1-method-list-and-case-set.md) finds.
- [ ] **[1.4 The data generator is built](1.4-data-generator.md)** — needs the selection of [1.3](1.3-reference-system.md), which names the corpus to generate for.
- [ ] **[1.5 The L2 condition set and the random generator are defined](1.5-l2-condition-set.md)** — needs the reference extents of [1.3](1.3-reference-system.md) for its shapes and the tensors the data generator of [1.4](1.4-data-generator.md) produces for its fill.
- [ ] **[1.6 Extremely heavy cases are separated](1.6-heavy-cases.md)** — needs the cost table of [1.3](1.3-reference-system.md). Heavy cases are separated by peak memory alone.

### Section 2 · Harness — how it is measured (Harness owner)

- [ ] **[2.1 Generic harness implements all knobs](2.1-all-knobs.md)** — needs agreed, versioned contracts and synthetic fixtures; runs in parallel with Section 1 and does not wait for its final artifacts.
- [ ] **[2.2 The selected corpus is integrated and accepted](2.2-corpus-integration.md)** — needs [2.1](2.1-all-knobs.md), the verified case table and convention check of [1.1](1.1-method-list-and-case-set.md)–[1.2](1.2-corpus-conventions.md), the reference declaration, extents and cost table of [1.3](1.3-reference-system.md), and the condition set of [1.5](1.5-l2-condition-set.md); the manifest contract of [1.4](1.4-data-generator.md) now, and its generated data gates L1 data-path acceptance. Selection feedback reruns affected acceptance checks.

### Section 3 · Test & publish — recorded, checked, released

- [ ] **[3.1 The suites are re-recorded with the updated harness](3.1-re-record.md)** — needs [2.2](2.2-corpus-integration.md) and [Topic 2](topic-2-cheaper-tests.md)'s decision.
- [ ] **[3.2 The control tests confirm the knobs deliver what is needed](3.2-control-tests.md)** — needs [3.1](3.1-re-record.md).
- [ ] **[3.3 The revised benchmark is officially published](3.3-official-publish.md)** — needs [3.2](3.2-control-tests.md).

## Topic 2 · Test conditions cost less at unchanged reliability

- [ ] **[Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md)** — needs nothing. It runs in parallel with Topic 1, whose official recording ([3.1](3.1-re-record.md)) waits for its decision.

## Topic 3 · Transpose-heavy binary-contraction benchmarks

- [x] **[Part 1 · The layout knob in `tcbench`](topic-3-harness.md)** — merged in tcontract-rs `main` (PR #262, `b5f82a24`, 2026-12-16): the axis order of each tensor is a knob (`--permute none|reverse|grouped|canonical|interleaved|all`), `verify` proves layout invariance of every declared variant, and the three benches refuse an unmatched `--family` entry, an empty selection and `run --reps 0` before a thread pool is built; `--permute none` keeps the 49-case census.
- [ ] **[Part 2 · The layout effect at 200 MiB](topic-3-transpose-heavy.md)** — **deferred (2026-12-15)**: the measurement and publication that use the knob. The 16 MiB pilot and the 200 MiB pre-check ([test plan](topic-3-200m-test.md), [Stage 3 decision memo](topic-3-200m-decision.md): plan-ahead `abcijk`/`aqrs`, TBLIS-best-layout `ijkl`/`minl`, config-dependent `ij-ik-kj`) are author-level; publication waits on the placement decision of [Topic 2](topic-2-cheaper-tests.md) and an exclusive host.

## Topic 4 · MO-based RI-AXK, whole Algorithm 1, blocked against unblocked

- [ ] **[MO-based RI-AXK, whole Algorithm 1, blocked against unblocked](topic-4-ri-axk.md)** — needs nothing from Topic 1. It is orthogonal to it: a third layer, L3, with its own corpus, which shares nothing with the L1 and L2 corpus. The whole algorithm at one frequency point, with `S`, `X`, `f₂(q)^½` and `G` given, every step a binary contraction; the whole-run time of the unblocked route against the blocked one, on tcontract, TBLIS or TCCG. *(Tip: the bottom of `topic-4-ri-axk.md` also records an optional future Periodic L3 candidate — Rule 2A per-slice loops vs. Rule 2B `contract_batched` over `3×3×3` diamond DRAM arrays — as the right home for the remaining short cold-slice + batched PBC gap rather than modifying L1.)*

---

*The map is drawn by `mindmap.py` in the benchmark workspace (`figure/qcbench_revision_todo/`). Run it again when the plan changes; it rewrites `mindmap.svg` and the static `mindmap.html` here.*
