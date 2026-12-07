# Topic 3 · 200 MiB Stage 3 decision memo

> **Sub-plan of the [200 MiB pre-publish test](topic-3-200m-test.md).** This records the Stage 3 decision from the runs already completed (no new runs). It is not a publication.

- [x] *Stage 3 recorded · Owner: ______*

## Inputs

- 16 MiB pilot (`run-16m-*`, `run-18case-*`): the 16 MiB direction, author-level.
- 200 MiB runs: `run-200m-1a-f64-1t`, `run-200m-1b-{1,4}t-{f64,c64}`, `run-200m-1c-f64-8t`, `run-200m-2-{1,4}t-{f64,c64}`, and their verifies.
- Timing policy: the 200 MiB runs are **pre-check**, not timing-v2 — turbo-on (`boost=1`, `schedutil`, 1.5 GHz), no `--aa 2` rotation, no boost-off/observer gate. The Stage 2 job was a genuine whole-node `research --exclusive --mem=200G` allocation, but still turbo-on.

## The 200 MiB result

Per-case plan/TBLIS **best** over the declared layouts (grouped, plus all for Stage 2):

| case | f64 1T | f64 4T | c64 1T | c64 4T | 8T f64 |
| --- | --- | --- | --- | --- | --- |
| `abcijk-ijma-mkbc` | **0.904** | **0.896** | **0.937** | **0.884** | **0.939** |
| `abcijk-jkma-mibc` | **0.905** | **0.892** | **0.949** | **0.886** | — |
| `aqrs-pa-pqrs` | **0.336** | **0.451** | **0.973** | **0.908** | **0.661** |
| `ij-ik-kj` | 1.027 | **0.985** | 1.022 | 1.032 | **0.988** |
| `ijkl-imjn-lnkm` | 1.045 | 1.042 | 1.015 | 1.025 | 1.040 |
| `ijkl-minl-njmk` | 1.051 | 1.052 | 1.016 | 1.019 | — |

Stage 2 (`--permute all`) does not change the picture: `ijkl` stays TBLIS-ahead (1.023–1.036) in every config, `ij-ik-kj` stays mixed (0.988–1.037), and the all deck's best plan layout is the B-only interleaved order for f64 (`A=imjn;B=nkml;C=ijkl`) with a ~1% gain over grouped.

## Stage 3 decision

**Do not publish a uniform “tcontract is faster” claim.** The 200 MiB result is a split:

1. **Plan-ahead:** `abcijk-ijma`, `abcijk-jkma`, `aqrs-pa-pqrs` — 0.33–0.95 across 1T/4T/c64/8T. These are the publishable positive cases; the `abcijk`/`ao2mo` families are where TBLIS's canonical/base layouts are its worst.
2. **TBLIS-best-layout negative:** `ijkl-imjn-lnkm`, `ijkl-minl-njmk` — 1.015–1.052 across every config, including 8T and the all deck. This is stable and must be reported as a negative, not hidden.
3. **Config-dependent:** `ij-ik-kj` — plan wins at f64 4T and 8T (0.985/0.988), TBLIS wins at f64 1T and c64 (1.022–1.037). It should be reported, but not used in a plan-ahead claim.
4. **c64 complex:** the c64 gap (plan c64/f64 3.6–4.4× vs TBLIS 1.8–3.7×) is not a layout effect and stays a separate issue.

**Publish level (candidate):** **Option B**, the 6-case screen — `abcijk-ijma`, `abcijk-jkma`, `aqrs-pa-pqrs`, `ijkl-imjn-lnkm`, `ijkl-minl-njmk`, `ij-ik-kj` — at 200 MiB, 1T/4T, f64/c64, grouped, with the `all` deck as an appendix. Option A (18 cases) remains the confirm only if the split is accepted and the 200 MiB timing-v2 confirm is wanted.

## Timing-policy caveat

The 200 MiB numbers are **not** timing-v2: turbo-on, no `--aa 2`/rotation, no whole-node for 1a/1b/1c, no boost-off/observer gate. They are valid for direction and the split, not for the absolute rates or a 1–2% claim. The confirm must be recorded with:

- `research --exclusive --mem=200G` (the Stage 2 job shows this allocation works) or an equivalent whole-node allocation;
- boost off / `performance`, or an explicit turbo-on label;
- `--aa 2` with 2 publish engines (`plan`,`tblis`; `ttgt` author-level), `--rotate-rows`, 5 reps, 1500 ms, median;
- the full `verify` at 200 MiB, 1T/4T, f64/c64.

## Excluded / deferred

- the 1 GiB memory arm (out of this stage);
- the 16 MiB pilot as publish evidence (author-level only);
- the c64 complex penalty (separate issue);
- the 1 ms `aqrs`-like small cells as layout findings (noise; use A/A);
- the 49-case full corpus (author-level/later).

## Next

1. If the split is accepted: record the 6-case 200 MiB timing-v2 confirm on `research --exclusive --mem=200G` with boost off.
2. If the confirm reproduces: build the `tcbench-layout` suite at `n=200` with the 6 cases grouped + the `all` appendix; otherwise keep the split as an author-level note.
3. Keep the `ijkl` negative and the `ij-ik-kj` config dependence in the page; do not round them into a plan-ahead claim.

## Artefacts

- raw CSVs: `out/pilot/` on `ps`; local `tmp/run-200m-*`.
- code branch: `benchmarks/tcbench-layout-knob @ d70676c4` (local; not pushed).
- this memo is the Stage 3 deliverable; the 200 MiB test page is the plan; the suite/page is not part of this stage.
