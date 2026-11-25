# QCbench / ZQCbench Revision — Plan

> **How to read.** Every target has its own page: the heading is the target, the bullets are what it has to satisfy, and **Output** names the artifact that marks it done. Open problems are not listed in advance — each is solved inside the target that meets it.
> **Vocabulary.** **L1** — real operands at the reference system's shape; these are the published rows. **L2** — the same cases at solver-chosen shapes with declared random values; diagnostic rows only. **Knob** — one harness input that changes exactly one declared quantity. **Probe** — a case that also runs the L2 conditions.
> **Usage.** Tick the box when the target is met and fill in the owner. `Needs` lists what must exist first.
> **Ownership.** The Corpus owner drives Section 1 and the Harness owner drives Section 2. They work in parallel: 2.1 needs only agreed contracts and synthetic fixtures. Step 2.2 is the integration handoff between them.

## Mind map

[![Mind map of the revision. Topic 1, improving qcbench / zqcbench, runs Section 1 Corpus and generic Harness step 2.1 in parallel, integrates them in 2.2, then proceeds through Section 3 Test & publish. Topic 2 runs in parallel, and its decision is needed before 3.1. Dashed links a to d are feedback loops, explained in the map's legend.](mindmap.svg)](mindmap.html)

**[Open the interactive map](mindmap.html) and click a target to open its requirements.** Opened from disk, every target opens the Markdown file beside the map. On a GitHub Pages site the same page opens the rendered pages on github.com instead, because Pages serves the Markdown as text. GitHub shows an HTML file as source, so to view the map itself, either open `plan/mindmap.html` from the file manager or serve the folder:

```sh
python3 -m http.server 8000          # from the repository root
```

Then open `http://localhost:8000/plan/mindmap.html`.

## Topic 1 · Improve qcbench / zqcbench

The main line. Target: both suites run on contractions whose shapes and values come from one real QC calculation, and the harness can change one quantity at a time to explain a measured difference. Section 1 and step 2.1 run in parallel. Step 2.2 is the integration gate; Section 3 starts after it.

### Section 1 · Corpus — what is measured (Corpus owner)

- [ ] **[1.1 Method list and case set are final](1.1-method-list-and-case-set.md)** — needs nothing.
- [ ] **[1.2 One reference system fixes the L1 shapes and values](1.2-reference-system.md)** — needs [1.1](1.1-method-list-and-case-set.md).
- [ ] **[1.3 The L2 condition set and the random generator are defined](1.3-l2-condition-set.md)** — needs the extents of [1.2](1.2-reference-system.md).
- [ ] **[1.4 Extremely heavy cases are separated (optional)](1.4-heavy-cases.md)** — needs the cost table of [1.2](1.2-reference-system.md) and the smoke test in [3.1](3.1-re-record.md).

### Section 2 · Harness — how it is measured (Harness owner)

- [ ] **[2.1 Generic harness implements all knobs](2.1-all-knobs.md)** — needs agreed, versioned contracts and synthetic fixtures; runs in parallel with Section 1 and does not wait for its final artifacts.
- [ ] **[2.2 The selected corpus is integrated and accepted](2.2-corpus-integration.md)** — needs [2.1](2.1-all-knobs.md), the case table of [1.1](1.1-method-list-and-case-set.md), the reference declaration, extents and cost table of [1.2](1.2-reference-system.md), and the condition set of [1.3](1.3-l2-condition-set.md); the L1 bundle only for L1 data-path acceptance.

### Section 3 · Test & publish — recorded, checked, released

- [ ] **[3.1 The suites are re-recorded with the updated harness](3.1-re-record.md)** — needs [2.2](2.2-corpus-integration.md) and [Topic 2](topic-2-cheaper-tests.md)'s decision.
- [ ] **[3.2 The control tests confirm the knobs deliver what is needed](3.2-control-tests.md)** — needs [3.1](3.1-re-record.md).
- [ ] **[3.3 The revised benchmark is officially published](3.3-official-publish.md)** — needs [3.2](3.2-control-tests.md).

## Topic 2 · Test conditions cost less at unchanged reliability

- [ ] **[Test conditions cost less at unchanged reliability](topic-2-cheaper-tests.md)** — needs nothing. It runs in parallel with Topic 1, whose official recording ([3.1](3.1-re-record.md)) waits for its decision.

---

*The map is drawn by `mindmap.py` in the benchmark workspace (`figure/qcbench_revision_todo/`). Run it again when the plan changes; it rewrites `mindmap.svg` and `mindmap.html` here.*
