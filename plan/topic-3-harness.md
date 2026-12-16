# Topic 3 · Part 1 — The layout knob in `tcbench`

> **Part 1 (the harness change) of [Topic 3](topic-3-transpose-heavy.md). It is built on `tcbench`, the TCCG bench in tcontract-rs, and takes nothing from the qcbench harness.** [Work list](README.md) · [Mind map](mindmap.html)

- [x] *Needs: nothing from Topic 1 · Owner: ______*

**Status.** **Merged** in tcontract-rs `main` as PR #262 (merge commit `b5f82a24`, 2026-12-16). The HPC2 gate of the final head (`9effad00`, job `14568377`) passed all 15 steps: `fmt` and `clippy` clean, 987 workspace tests and the 10 integration tests of `benchmarks/tests/tcbench.rs` passed, 46 CLI probes and 27 review probes passed, and `verify --permute all` at 1 MiB checked 675 variants (2504 invariance rows, 1352 cross-check rows) and the six-case screen 73 variants (268, 148), all `ok`; the default run still declares the 49 cases under their bare ids. The measurement and publication that use the knob are [Part 2](topic-3-transpose-heavy.md), deferred (2026-12-15).

## Why this part

The TCCG corpus is the "contraction without transposition" benchmark: every case's operands already carry arbitrary axis orders, and the engines are expected to absorb them in packing. But the layout was a property of the case string, not a knob, so a library's layout handling was confounded with the case's shape, rank, arithmetic intensity and kernel choice: TBLIS being fast on `ijkl-*` said something about those cases, not necessarily about alignment. `--permute` makes the axis order a controlled variable: it declares which operand orders exist, the tagged family selects them, and `verify` checks each declared variant for layout invariance.

## Design principles

- **Frozen shapes.** TCCG's sizing rule rounds a label that is stride-1 in any operand up to 24 and every other label to 4. The extents are always solved from the base case; only each operand's axis order, label order and strides move.
- **The base layout is a no-op.** `--permute none` is the default and keeps the bare case id; a default run's census is the 49-family grid the existing suite declares.
- **Identity is the tag.** The base variant keeps the bare case id (`ij-ik-kj`); a variant is `case@A=...;B=...;C=...` (semicolons, not commas, because `--family` is a comma-separated list).
- **Correctness is invariance, not agreement.** A layout/label mismatch is another *valid* contraction that every engine would agree on, so `verify` moves the same logical tensor between two layouts and compares the logical output, and TBLIS receives the variant's label order.

## The knob

`--permute none|reverse|grouped|canonical|interleaved|all`, in `benchmarks/benchmarks/tcbench/main.rs`; the generic layout code is in `benchmarks/benchmarks/tcbench/layout.rs`, shared with the QC benches through `#[path]`.

| mode | what it declares |
| --- | --- |
| `none` | the case's own column-major order; the default and the only mode whose census is the existing 49-family grid |
| `reverse` | every operand fully reversed; the classic transposed layout and the only non-base order a rank-2 operand has |
| `grouped` | role-grouped orders: each operand's axes are grouped by role (A: m\|k, B: k\|n, C: m\|n) and the group order is chosen per operand, up to `2^3` combinations with the case order inside each group |
| `canonical` | the one grouped combination a GEMM wants: A = m,k; B = k,n; C = m,n; one named layout, not a neutral reference |
| `interleaved` | one operand at a time rotated by one axis, then all three; for a rank-2 operand the rotation is its transpose, so this family is also "which operand is transposed" |
| `all` | every family above, de-duplicated |

`--permute` is obeyed as given, `none` included. Without the flag a `--family` entry is an exact id: the bare case name is the base cell; a tagged id is that one variant and implies `permute=all` for the run (the campaign recorder never passes the flag, and a suite's family is the tagged id). With `--permute <mode>` a bare case name is every variant the mode declares for that case. A tagged entry beside an explicit `--permute none` is refused. An unmatched `--family` entry, a selection that names no case, and `run --reps 0` stop `run` and `verify` in `tcbench`, `qcbench` and `zqcbench` with exit 2, the message on stderr, nothing on stdout, and before a thread pool is built. The `--stress` modes remain orthogonal: `ragged` subtracts one from every extent and `padded` pads the leading dimension, which for a variant is the first axis of its order; neither is the layout variable.

## Correctness

`verify` runs before timing, in every requested dtype:

- the known-value GEMM (A = B = 1 ⇒ D = K) and the full-output residual;
- the planner, the forced packed driver, TTGT and TBLIS against each other;
- the **layout invariance** of every declared non-base variant: `ijkl-imjn-lnkm` at every order of `all` whatever the selection, plus each other selected case's declared variants, at the 256-byte nominal size, under the planner's configuration (`plan`) and the forced packed driver (`packed`). The two are one configuration when `TCBENCH_PARTITION` pins a partition; a knob that forces the packed driver without pinning one leaves two, both on that driver. A cell that cannot be planned prints `SKIPPED` with its reason and is not a failure; it is cross-checked at the run's size only when the run's grid holds that variant;
- TBLIS's label order matching the variant's strides;
- the default census (49 families, no tag) unchanged; the QC bins declare the base order only and their census is unchanged;
- the feature build: `blas` and `tblis` must both be present for the cross-check to be meaningful.

## Acceptance criteria (met)

1. the branch is merged and `--permute` is part of `tcbench`;
2. the default 49-case census and the existing suite/page are unchanged (`--permute none` keeps the bare case id);
3. `verify` proves the layout invariance of every declared non-base variant, the three benches refuse an unmatched `--family` entry, an empty selection and `run --reps 0` before a thread pool is built, and the benchmark README and skill describe the knob.

## Output

- the merged `benchmarks/tcbench-layout-knob` branch (PR #262, merge commit `b5f82a24`), its tests, and `benchmarks/benchmarks/tcbench/README.md`, the skill and the two QC READMEs.
