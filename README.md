# tcontract-rs QCbench / ZQCbench

Corpus, benchmark blueprint, and revision plan.

QCbench and ZQCbench measure `tcontract` against TBLIS on dense binary contractions that carry real QC work — real orbitals in `f64`, Kramers spinors in `c64`. This repository holds the transcribed corpus, the blueprint of the final benchmark, and the plan that turns the current suites into it.

## 1 · Corpus

### The transcribed cases

[`corpus/resource/`](corpus/resource/) holds the cases in two groups:

- [`corpus/resource/real_corpus/`](corpus/resource/real_corpus/) — 9 corpora for `qcbench` (`f64`, real orbitals), under `general/` and `ri_df/`;
- [`corpus/resource/complex_corpus/`](corpus/resource/complex_corpus/) — 12 corpora for `zqcbench` (`c64`, Kramers spinors), under `general/` and `ri_cd/`.

Each corpus carries `CORPUS.md`, `cases.csv` and `validation.json`; most also carry the build and verification scripts and the paper they were transcribed from. The case format is [`cases_csv_format.md`](corpus/cases_csv_format.md), the checking procedure is [`corpus_check_runbook.md`](corpus/corpus_check_runbook.md), and the index is [`corpus_index.csv`](corpus/corpus_index.csv).

Which rows are benchmarked is decided by [`selection_rules.md`](corpus/selection_rules.md), which also declares the reference systems that fix every shape. [`corpus/selection/selection.csv`](corpus/selection/selection.csv) lists each of the 346 rows with its cost, whether it is selected and why; `build_selection.py` beside it builds the table.

### Method atlas

The three-dimensional map of the same 21 corpora, using three coordinates:

- **X — Relativity:** non-relativistic / relativistic
- **Y — Periodicity:** molecular / periodic (PBC)
- **Z — ERIs:** non-factored (direct) / factored (RI/DF, GDF, CD)

The image is an SVG, so it remains sharp at any zoom. Use [`3D_Fig/method-atlas.html`](3D_Fig/method-atlas.html) for mouse interaction, or [`3D_Fig/index.html`](3D_Fig/index.html) when serving the folder.

[![Three-dimensional atlas of the selected tcontract-rs benchmark methods](3D_Fig/assets/method-atlas.svg?v=2)](3D_Fig/method-atlas.html)

**21 method corpora · 346 transcribed cases · 7 occupied regions**

Each point represents one method corpus; bubble area is proportional to its number of cases. The source is [`3D_Fig/data/corpus-index.csv`](3D_Fig/data/corpus-index.csv). The viewer also provides a complete method table as a text alternative.

## 2 · Bench blueprint

[![Bench blueprint. Declared reference systems fix the shapes; one selection rule serves both suites; L1 runs at the reference extents, with real operands in the anchor bundle and seeded operands outside it, and L2 runs the same generator at solver-chosen extents; the real-versus-fill gate licenses a comparison at the measured shape only; correctness precedes timing; the knobs sit beside the flow; every row records what was asked and what ran; the output separates the publish level from the author level.](plan/bench_blueprint.svg)](plan/bench_blueprint.png)

The blueprint is the target structure of the final benchmark, not the current state:

- **Declared reference systems** fix `o`, `v`, `nao`, `naux`, `nso` and the k selection. The shapes are outputs of those systems, never solved from a memory cap.
- **One selection rule** serves both suites, and L2 adds no case to L1. A few cases are paired across the suites; a real-versus-complex comparison is one case run in both dtypes at one shape.
- **L1** runs at the extents of its reference system on operands from the deterministic seed generator, at the same extents and from the same manifest. **L2** runs that same generator at solver-chosen shapes, ships nothing, and runs on the probes. The ZQCBench seed manifest is [`corpus/seed_generator/zqcbench_seed_manifest.json`](corpus/seed_generator/zqcbench_seed_manifest.json), the runtime contract a run reads; its evidence — scope provenance, recordings, canonical-call choices, policies — is [`zqcbench_seed_provenance.json`](corpus/seed_generator/zqcbench_seed_provenance.json), and the recorded operands of the 13 rows that fit 64 MiB are kept outside the suite as the hash-checked anchor bundle of [`corpus/anchor_bundle/`](corpus/anchor_bundle/), used only for the real-versus-seeded statistics. The generator, its coverage and its limitations are under *The seed and scope package for zqcbench* in [1.4](plan/1.4-data-generator.md).
- **Real vs. fill** is measured at the reference shape. It licenses a comparison between the layers at that shape only; elsewhere the pair is `unverified`.
- **L3** is a separate layer with its own corpus: a whole algorithm, run as a sequence of binary contractions in two implementations and compared on whole-run time. It takes the same contraction libraries as L1 and L2 and nothing else from them.
- **Correctness precedes timing.** Every row records what was asked, what ran and all its samples. The output separates the **publish level** (full corpus, 1T and 4T) from the **author level** (more points per knob, on the probes, with the total cost bounded).

The figure is generated from `figure/bench_blueprint/blueprint.py` in the benchmark workspace. Its L1 and L2 boxes predate the seed and scope package (2026-12-10) and have not been redrawn: they still show every L1 operand as real and the L2 fill as a per-tensor scale. The bullets above are the current model.

## 3 · To-do

The revision plan is a list of targets, one page each under [`plan/`](plan/README.md). Section 1 belongs to the Corpus owner and Section 2 to the Harness owner; generic harness development in 2.1 runs in parallel with the corpus work, and 2.2 is their integration handoff. The static mind map shows the topics, targets, dependencies and feedback loops, with no hyperlinks; the table below reaches every requirement page directly.

![Mind map of the QCbench / ZQCbench revision plan: Topic 1 with its three sections and eleven targets, Corpus and generic Harness work in parallel, Topic 2 in parallel, Topic 3 adding transpose-heavy binary-contraction benchmarks on the TCCG bench in tcontract-rs, Topic 4 adding L3 with the MO-based RI-AXK algorithm run whole, blocked against unblocked, and the dependencies and feedback loops between the tasks](plan/mindmap.svg)

| | Targets |
|---|---|
| **Topic 1** · Section 1 · Corpus | [1.1 The pool is built and verified](plan/1.1-method-list-and-case-set.md) · [1.2 Corpus wording and notation follow the conventions](plan/1.2-corpus-conventions.md) · [1.3 Reference systems fix the shapes and select the benchmark corpus](plan/1.3-reference-system.md) · [1.4 The data generator is built](plan/1.4-data-generator.md) · [1.5 The L2 condition set and the random generator are defined](plan/1.5-l2-condition-set.md) · [1.6 Extremely heavy cases are separated](plan/1.6-heavy-cases.md) |
| **Topic 1** · Section 2 · Harness | [2.1 Generic harness implements all knobs](plan/2.1-all-knobs.md) · [2.2 The selected corpus is integrated and accepted](plan/2.2-corpus-integration.md) |
| **Topic 1** · Section 3 · Test & publish | [3.1 The suites are re-recorded with the updated harness](plan/3.1-re-record.md) · [3.2 The control tests confirm the knobs deliver what is needed](plan/3.2-control-tests.md) · [3.3 The revised benchmark is officially published](plan/3.3-official-publish.md) |
| **Topic 2** · in parallel | [Test conditions cost less at unchanged reliability](plan/topic-2-cheaper-tests.md) |
| **Topic 3** · on `tcbench`, orthogonal to Topic 1 | [Transpose-heavy binary-contraction benchmarks](plan/topic-3-transpose-heavy.md) |
| **Topic 4** · L3, orthogonal to Topic 1 | [MO-based RI-AXK, whole Algorithm 1, blocked against unblocked](plan/topic-4-ri-axk.md) |

## Related repositories

[tcontract-rs](https://github.com/tensor4all/tcontract-rs) · [tcontract-benchmark](https://github.com/tensor4all/tcontract-benchmark) · [campaign-toolkit](https://github.com/tensor4all/campaign-toolkit) · [tensor4all-agent-rules](https://github.com/tensor4all/tensor4all-agent-rules)

## License

This repository is licensed under the MIT License (see [`LICENSE`](LICENSE);
`SPDX-License-Identifier: MIT`). Copyright (c) 2026 Ning-Yuan Chen.

Unless a file or directory says otherwise, the license covers every file in
this repository: `corpus/` (the corpus definitions, the reference builders
and verifiers, the selection, and the seed generator with its data),
`plan/`, `3D_Fig/` and `skills/`. Material that is not the author's own is
not covered by it: such a file states its own license and terms in place.
The papers a corpus transcribes are cited by DOI or arXiv in its `CORPUS.md`
and in `corpus/paper_sources.json`; they are not copied into the repository.
