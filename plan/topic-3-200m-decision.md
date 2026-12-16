# Topic 3 · 200 MiB Stage 3 decision memo

> **Sub-plan of the [200 MiB pre-publish test](topic-3-200m-test.md).** This records the Stage 3 decision from the runs already completed (no new runs). It is not a publication.

- [x] *Stage 3 recorded · Owner: ______*

## The 200 MiB result

The 200 MiB runs (`run-200m-1a-f64-1t`, `run-200m-1b-{1,4}t-{f64,c64}`, `run-200m-1c-f64-8t`, `run-200m-2-{1,4}t-{f64,c64}` and their verifies) are **pre-check**, not timing-v2: turbo-on, no `--aa 2` rotation, no boost-off/observer gate (Stage 2 was a whole-node `research --exclusive --mem=200G` allocation, still turbo-on).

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

### The layout effect itself (added 2026-12-13)

The table above puts each engine at its own best layout — a cross-case comparison of rate, not the layout effect. The layout effect is each engine's **layout range** `R_e = t_e(worst declared layout) / t_e(best declared layout)`, from the same Stage 1b CSVs:

| case | layouts | forced packed | plan | TBLIS | TTGT |
| --- | --- | --- | --- | --- | --- |
| `abcijk-ijma-mkbc` | 9 | 1.04–1.15 | 1.04–1.15 | 1.66–2.41 | 5.88–12.06 |
| `abcijk-jkma-mibc` | 9 | 1.04–1.14 | 1.04–1.14 | 1.65–2.41 | 3.44–12.07 |
| `aqrs-pa-pqrs` | 8 | 1.13–1.43 | 1.13–1.98 | 1.36–1.91 | 1.48–3.61 |
| `ij-ik-kj` | 8 | 1.01–1.02 | 1.01–1.28 | 1.03–1.13 | 1.03–1.32 |
| `ijkl-imjn-lnkm` | 9 | 1.04–1.07 | 1.04–1.07 | 1.08–1.13 | 1.02–1.13 |
| `ijkl-minl-njmk` | 9 | 1.04–1.07 | 1.04–1.07 | 1.02–1.11 | 1.01–1.11 |

Each cell is the range of `R_e` over the four Stage 1b configs (f64/c64 × 1T/4T).

- **Gate 3 reproduces: TBLIS is the more layout-sensitive engine** in 21 of the 24 cells; the three exceptions are c64 (`aqrs-pa-pqrs` 4T, a marginal 5%, and `ijkl-minl-njmk` at 1T and 4T).
- **The `plan` and forced `packed` rows differ only where `plan` routes to faer**: on `ij-ik-kj` and `aqrs-pa-pqrs` in f64 the `plan` row's notes read `faer` in every layout, and its range (up to 1.28 and 1.98) is faer's response to the operand order.
- **TTGT** is the most sensitive engine on `abcijk` (up to 12×) and the least sensitive on `ijkl`.

**`canonical` is not a neutral reference.** At the canonical order over the engine's best: tcontract 1.00–1.07 on five cases (on `aqrs-pa-pqrs` up to 1.43, where it is the plan's worst layout in c64 4T); TBLIS 1.00–1.09 on four cases, but on both `abcijk` cases the canonical is TBLIS's **worst** layout in all four configs (1.65–2.41), and on `aqrs-pa-pqrs` it is its best in c64 4T, the cell where it is the plan's worst; TTGT 1.00–1.04 everywhere. So `C_e` is read per engine beside the best, and `D = C_tcontract / C_tblis` favours tcontract by construction on `abcijk` and reverses on `aqrs-pa-pqrs` c64 4T. The layout verdict is carried by `R_e` and the per-engine best.

### Author-level re-record at the merged pin (2026-12-16)

The four cases of the table above were re-recorded on `ps` with the binary at the merged pin
`b5f82a24` (sha256 `696d7cdc…`): jobs 614 (f64 1T), 618 (f64 4T), 619 (c64 4T), 620 (c64 1T), each
10 launches of 68 rows, all `ok`.  Placement protocol, author-level: per launch the cached pages of
the binary and its libraries are dropped, a random 8–1024 MiB of anonymous 4 KiB pages is held
until the launch ends, the process is pinned to a quiet whole core, one launch at a time; a cell's
value is the minimum over the 10 launches.  200 MiB, `--permute grouped`, rows `plan,tblis`.  Turbo
on, a co-tenant job (`551_2`) on the node — author-level, not timing-v2.

plan/TBLIS, best over the grouped layouts, minimum over the 10 launches (the pre-check in
brackets):

| case | f64 1T | f64 4T | c64 1T | c64 4T |
| --- | --- | --- | --- | --- |
| `abcijk-ijma-mkbc` | **0.918** (0.904) | **0.892** (0.896) | **0.942** (0.937) | **0.933** (0.884) |
| `aqrs-pa-pqrs` | **0.317** (0.336) | **0.452** (0.451) | **0.938** (0.973) | **0.897** (0.908) |
| `ij-ik-kj` | 1.035 (1.027) | 1.021 (0.985) | 1.034 (1.022) | 1.022 (1.032) |
| `ijkl-imjn-lnkm` | 1.034 (1.045) | 1.026 (1.042) | 1.027 (1.015) | 1.013 (1.025) |

**The split holds in all four configurations** — plan-ahead on `abcijk-ijma-mkbc` and
`aqrs-pa-pqrs`, TBLIS's best layout ahead on `ijkl-imjn-lnkm` (1.013–1.034) — and 12 of the 16
ratios are within 2% of the pre-check's.  The four exceptions:

- `aqrs-pa-pqrs`, f64 1T (−5.6%) and c64 1T (−3.6%): TBLIS's cell read 83.8 / 149.7 ms in the
  pre-check's pass of 2026-11-30 and 88.0 / 155.8 ms here, at both dtypes, while plan's cell
  agrees (28.1→27.9, 145.6→146.1 ms).
- `abcijk-ijma-mkbc`, c64 4T (+5.6%): plan's cell 19.1→20.1 ms, TBLIS's the same (21.6 ms); the
  pre-check's 0.884 is the low edge of this scan's per-launch envelope (0.884–0.966).
- `ij-ik-kj`, f64 4T (+3.7%): the pre-check's plan win (0.985) **does not reproduce** — TBLIS's
  best layout is ahead here (1.021) in nine launches of ten (per launch 0.998–1.035); both engines
  were faster in the pre-check's pass (plan by 7.9%, TBLIS by 4.0%, same code path and thread
  count); the cause was not found.

Resolution: the long cases are precise (the first five launches against the last five agree within
1% in the ratio at every configuration); a 4T short cell (8–25 ms a sample) moves 5–10% between
launches in both engines, so ten launches fix a 4T short-cell ratio to about ±5%.  `R_e` is within
2.9% of the pre-check's except plan on the two short cases at f64 4T (1.136→1.238, 1.982→2.162 —
the minimum over launches lowering plan's best cell most) and `aqrs-pa-pqrs` at c64 1T (plan
1.131→1.182, TBLIS 1.471→1.386); TBLIS stays the more layout-sensitive engine on `abcijk` and
`ijkl`, plan on `aqrs`.  Absolute times on the long cases read 0.2–1.9% (1T) and 2.6–7.9% (4T)
above the pre-check's pass in both engines, at 4.8–5.0 GHz on the cores, so not a lower clock; not
attributed.

Not scanned: 8T, `abcijk-jkma-mibc` and `ijkl-minl-njmk` (the other two cases of the six-case
screen), the `ttgt` and `packed` rows, `--permute all`.

## Stage 3 decision

**Do not publish a uniform "tcontract is faster" claim.** The 200 MiB result is a split:

1. **Plan-ahead:** `abcijk-ijma`, `abcijk-jkma`, `aqrs-pa-pqrs` — 0.33–0.95 across 1T/4T/c64/8T. The publishable positive cases.
2. **TBLIS-best-layout negative:** `ijkl-imjn-lnkm`, `ijkl-minl-njmk` — 1.015–1.052 across every config, including 8T and the all deck. Stable; report as a negative.
3. **Config-dependent:** `ij-ik-kj` — TBLIS's best layout wins in all four scanned configurations at the merged pin (1.021–1.035, above); the pre-check's plan wins at f64 4T (0.985) and 8T (0.988) do not reproduce at f64 4T, and 8T is not re-recorded. Report it; not used in a plan-ahead claim.
4. **c64 complex:** the c64 gap (plan c64/f64 3.6–4.4× vs TBLIS 1.8–3.7×) is not a layout effect and stays a separate issue.

**Publish level (candidate):** **Option B**, the 6-case screen — `abcijk-ijma`, `abcijk-jkma`, `aqrs-pa-pqrs`, `ijkl-imjn-lnkm`, `ijkl-minl-njmk`, `ij-ik-kj` — at 200 MiB, 1T/4T, f64/c64, grouped, with the `all` deck as an appendix. Option A (18 cases) remains the confirm only if the split is accepted and the 200 MiB timing-v2 confirm is wanted.

## Timing-policy caveat

The 200 MiB numbers are **not** timing-v2: turbo-on, no `--aa 2`/rotation, no whole-node for 1a/1b/1c, no boost-off/observer gate. They are valid for direction and the split, not for absolute rates or a 1–2% claim. A timing-v2 confirm needs `research --exclusive --mem=200G` (or equivalent), boost off / `performance`, `--aa 2` with the 2 publish engines and `--rotate-rows`, 5 reps, 1500 ms, median, the full `verify` at 200 MiB, and the binary at the pin. The numbers above were recorded with the `d70676c4` binary (colmat 0.34) and no control of code placement; a rebased binary (`070b4bd8`) shows the same time once the placement is controlled (controlled census, job 430 on `ps`, 2026-12-15; the code-placement effect is in [Topic 3, Measurement grid](topic-3-transpose-heavy.md#measurement-grid)). At the merged pin only the author-level 4-case re-record above exists (10 launches, placement-controlled, turbo on) — it is not timing-v2 either; the table still needs a timing-v2 confirm on an exclusive host before publication.

## Excluded / deferred

- the 1 GiB memory arm (out of this stage);
- the 16 MiB pilot as publish evidence (author-level only);
- the c64 complex penalty (separate issue);
- the 1 ms `aqrs`-like small cells as layout findings (noise; use A/A);
- the 49-case full corpus (author-level/later);
- publication and the timing-v2 confirm (deferred 2026-12-15; see [Topic 3, Part 2](topic-3-transpose-heavy.md)).

## Artefacts

- raw CSVs: `out/pilot/` on `ps`; local `tmp/run-200m-*`.
- the code-placement measurements on `ps`: `out/bench-controlled/` and `scratch/attr16/`; the old/new census of 2026-12-12 and its re-rolled launches: `out/census036/`, `out/bench-controlled/run-smoke-v3`, `run-smoke-v4`, `run-430/`.
- the six cases at 200 MiB on every layout `all` declares, cross-checked with TBLIS on HPC2 (job `14511589`, 2026-12-13, EPYC 7763, TBLIS v2.0-beta2 `zen3`): 73 variants at 1T and 4T in f64 and c64, all within tolerance, no cell skipped. A correctness check on another host, not a timing.
- code: the runs above used `benchmarks/tcbench-layout-knob @ d70676c4` (rebased as `070b4bd8`, same patch); the harness changes of 2026-12-13 and the review fixes were merged as PR #262 (`b5f82a24`, 2026-12-16).
- the author-level re-record at the merged pin: on `ps` `out/tcbench-layout-author/` (`run-614`, `run-f64-4t-618`, `run-c64-4t-619`, `run-c64-1t-620`, each with its raw CSVs, `cells.csv`, `summary.fixed.txt` and `SHA256SUMS`); on the workstation `tmp/tcbench-layout-author/` (its `README.md` carries the protocol, the job table and the reading; `scripts-614/` and `scripts-618-620/` hold the scripts as the jobs ran them); the binary at the pin, `scratch/tcbench-b5f82a24/tcbench`, sha256 `696d7cdc76476bfb2de67911d2b217119a9ba8052d4cbacde4168f2864061a09`.
