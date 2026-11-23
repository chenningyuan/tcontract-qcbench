# Tensor4All Corpus Method Atlas

A three-dimensional map of the selected benchmark methods, using three coordinates:

- **X — Relativity:** non-relativistic / relativistic
- **Y — Periodicity:** molecular / periodic (PBC)
- **Z — ERIs:** non-factored (direct) / factored (RI/DF, GDF, CD)
## Vector preview

The image below is an SVG, not a raster screenshot; it remains sharp at any zoom level. Use [`3D_Fig/method-atlas.html`](3D_Fig/method-atlas.html) for mouse interaction, or [`3D_Fig/index.html`](3D_Fig/index.html) when serving the folder.

[![Three-dimensional atlas of the selected Tensor4All benchmark methods](3D_Fig/assets/method-atlas.svg)](3D_Fig/method-atlas.html)

**21 method corpora · 346 benchmark cases · 7 occupied regions**

## Data and scope

The source is [`3D_Fig/data/corpus-index.csv`](3D_Fig/data/corpus-index.csv). Each point represents one method corpus; bubble area is proportional to its number of cases. Points are slightly distributed within each octant to prevent overlap. The viewer also provides a complete method table as a text alternative.

## Revision plan

The plan for revising QCbench / ZQCbench is a list of targets, one page each under [`plan/`](plan/README.md). The mind map shows the topics, the targets and the links between them. Open [`plan/mindmap.html`](plan/mindmap.html) to click a target and jump to its requirements; the table below reaches every page directly.

[![Mind map of the QCbench / ZQCbench revision plan: Topic 1 with its three sections and eight targets, Topic 2 in parallel, and the links between the tasks](plan/mindmap.svg)](plan/mindmap.html)

| | Targets |
|---|---|
| **Topic 1** · Section 1 · Corpus | [1.1 Method list and case set are final](plan/1.1-method-list-and-case-set.md) · [1.2 One reference system fixes the L1 shapes and values](plan/1.2-reference-system.md) · [1.3 The L2 condition set and the random generator are defined](plan/1.3-l2-condition-set.md) · [1.4 Extremely heavy cases are separated (optional)](plan/1.4-heavy-cases.md) |
| **Topic 1** · Section 2 · Harness | [2.1 All knobs are implemented](plan/2.1-all-knobs.md) |
| **Topic 1** · Section 3 · Test & publish | [3.1 The suites are re-recorded with the updated harness](plan/3.1-re-record.md) · [3.2 The control tests confirm the knobs deliver what is needed](plan/3.2-control-tests.md) · [3.3 The revised benchmark is officially published](plan/3.3-official-publish.md) |
| **Topic 2** · in parallel | [Test conditions cost less at unchanged reliability](plan/topic-2-cheaper-tests.md) |
