# QCbench / ZQCbench Revision — Plan

> **How to read.** Every target has its own page: the heading is the target, the bullets are what it has to satisfy, and **Output** names the artifact that marks it done. Open problems are not listed in advance — each is solved inside the target that meets it.
> **Vocabulary.** **L1** — real operands at its reference system's shape; these are the published rows. **L2** — the same cases at solver-chosen shapes with declared random values; diagnostic rows only. **Knob** — one harness input that changes exactly one declared quantity. **Probe** — a case that also runs the L2 conditions.
> **Usage.** Tick the box when the target is met and fill in the owner. `Needs` lists what must exist first.
> **Ownership.** The Corpus owner drives Section 1 and the Harness owner drives Section 2. They work in parallel: 2.1 needs only agreed contracts and synthetic fixtures. Step 2.2 is the integration handoff between them.

## Mind map

![Mind map of the revision. Topic 1, improving qcbench / zqcbench, runs Section 1 Corpus and generic Harness step 2.1 in parallel, integrates them in 2.2, then proceeds through Section 3 Test & publish. Topic 2 runs in parallel, and its decision is needed before 3.1. Topic 3 adds transpose-heavy binary-contraction benchmarks in parallel. Topic 4 adds the MO-based RI-AXK algorithm in parallel; its corpus feeds 1.1 and its comparison waits for 2.2. Dashed arrows a to b are feedback loops, explained in the map's legend.](mindmap.svg)

The static map shows the topics, targets, dependencies and feedback loops; it contains no hyperlinks. Use the target links below to open the requirement pages. [`mindmap.html`](mindmap.html) is a standalone static viewer for the same figure.

## Topic 1 · Improve qcbench / zqcbench

The main line. Target: both suites run on contractions whose shapes and values come from real QC calculations, and the harness can change one quantity at a time to explain a measured difference.

### Section 1 · Corpus — what is measured (Corpus owner)

**Current state.** The selection rules and the reference systems are in [`corpus/selection_rules.md`](../corpus/selection_rules.md), and [`corpus/selection/selection.csv`](../corpus/selection/selection.csv) selects 122 of the 346 pool rows. Verification of every candidate pool row and production of the L1 data belong to 1.1; any corrections are rechecked in 1.2 and costed in 1.3 before those targets close.

- [ ] **[1.1 Method list and verified case set are final](1.1-method-list-and-case-set.md)** — needs the corpus of [Topic 4](topic-4-ri-axk.md); closes only after every candidate pool row has passed verification and the resulting edits have been rechecked in [1.2](1.2-corpus-conventions.md) and costed in [1.3](1.3-reference-system.md).
- [ ] **[1.2 Corpus wording and notation follow the conventions](1.2-corpus-conventions.md)** — needs the candidate case table of [1.1](1.1-method-list-and-case-set.md); rechecks every later selection or transcription edit.
- [ ] **[1.3 Reference systems fix the L1 shapes](1.3-reference-system.md)** — needs [1.1](1.1-method-list-and-case-set.md) and [1.2](1.2-corpus-conventions.md); stays open to what the verification in [1.1](1.1-method-list-and-case-set.md) finds.
- [ ] **[1.4 The L2 condition set and the random generator are defined](1.4-l2-condition-set.md)** — needs the reference extents of [1.3](1.3-reference-system.md) for its shapes and the extracted tensors of [1.1](1.1-method-list-and-case-set.md) for its fill.
- [ ] **[1.5 Extremely heavy cases are separated](1.5-heavy-cases.md)** — needs the cost table of [1.3](1.3-reference-system.md). Heavy cases are separated by peak memory alone.

### Section 2 · Harness — how it is measured (Harness owner)

- [ ] **[2.1 Generic harness implements all knobs](2.1-all-knobs.md)** — needs agreed, versioned contracts and synthetic fixtures; runs in parallel with Section 1 and does not wait for its final artifacts.
- [ ] **[2.2 The selected corpus is integrated and accepted](2.2-corpus-integration.md)** — needs [2.1](2.1-all-knobs.md), the verified case table and convention check of [1.1](1.1-method-list-and-case-set.md)–[1.2](1.2-corpus-conventions.md), the reference declaration, extents and cost table of [1.3](1.3-reference-system.md), and the condition set of [1.4](1.4-l2-condition-set.md); the L1-manifest contract now, and the [1.1](1.1-method-list-and-case-set.md) L1 bundle gates L1 data-path acceptance. Selection feedback reruns affected acceptance checks.

### Section 3 · Test & publish — recorded, checked, released

- [ ] **[3.1 The suites are re-recorded with the updated harness](3.1-re-record.md)** — needs [2.2](2.2-corpus-integration.md) and [Topic 2](topic-2-cheaper-tests.md)'s decision.
- [ ] **[3.2 The control tests confirm the knobs deliver what is needed](3.2-control-tests.md)** — needs [3.1](3.1-re-record.md).
- [ ] **[3.3 The revised benchmark is officially published](3.3-official-publish.md)** — needs [3.2](3.2-control-tests.md).

## Topic 2 · Test conditions cost less at unchanged reliability

- [ ] **[Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md)** — needs nothing. It runs in parallel with Topic 1, whose official recording ([3.1](3.1-re-record.md)) waits for its decision.

## Topic 3 · Transpose-heavy binary-contraction benchmarks

- [ ] **[Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md)** — needs the layout mechanics of [2.1](2.1-all-knobs.md) for integration and recording; the case set and the two reference lines can be built before it. Runs in parallel with Topic 1. Four case families (grouped, interleaved output, short leading extent, no stride-1 direction), each measured against the plain GEMM of the same `(m, n, k)` and against TBLIS on the aligned layout.

## Topic 4 · MO-based RI-AXK in the bench at the efficiency of manual blocking

- [ ] **[MO-based RI-AXK is in the bench at the efficiency of manual blocking](topic-4-ri-axk.md)** — needs nothing for the corpus and its route, which feed the verification and L1 data production in [1.1](1.1-method-list-and-case-set.md); the comparison needs [2.2](2.2-corpus-integration.md). Runs in parallel with Topic 1, at one frequency point.

---

*The map is drawn by `mindmap.py` in the benchmark workspace (`figure/qcbench_revision_todo/`). Run it again when the plan changes; it rewrites `mindmap.svg` and the static `mindmap.html` here.*
