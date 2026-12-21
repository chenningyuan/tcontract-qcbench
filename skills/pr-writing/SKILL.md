---
name: pr-writing
description: Write a Tensor4all pull request title and body that survives the organization's adversarial review. Use when asked to draft, open, or update a PR in a tensor4all repository — claim the issue first, keep one decision per PR, add the line-initial Model disclosure and the required Verification evidence block, give every number evidence, and follow the house formatting rules (no fixed-width wrapping; no xreview:requested unless the operator asks).
---

# Writing a Tensor4all pull request

This is the complement of [`pr-review`](../pr-review/SKILL.md): the reviewer reads the PR as a set of claims and tries to falsify them, so this skill makes every claim true, checkable, and easy to find before the reviewer sees it. The organization's contract is short — one decision, a model line, `## Verification` with real output, evidence for every number — and most of the work is making that pleasant to read and hard to misread.

A green CI is not a substitute for a body that says what was checked: the org has merged green PRs whose test never ran, whose `cargo package` only built, and whose threshold contradicted its own measurement. Write for the reviewer who has the diff but not your terminal history.

## Operator overrides (this program)

These are more specific than the shared rules and win where they conflict:

- **Do not manually manage xreview labels.** The repository workflow owns `xreview:requested`, `xreview:done`, and `verdict at head`. Use only its supported review-request route; do not add, remove, or repair labels by hand. Do not add `hold:` lines, draft/ready toggles, review requests, or auto-merge unless the operator or repository protocol explicitly assigns that action to you.
- **Do not hard-wrap the PR body at a fixed width.** Write each paragraph, bullet, and quoted sentence as one line and let GitHub wrap. A 72/80-column hard-wrapped body is ugly in the raw view, painful to edit later, and turns a one-sentence description fix into a noisy diff. Commit messages keep the conventional 72-column wrap; the no-wrap rule is for the PR body and PR comments.
- **Writing is not publishing.** Push a branch, open a PR, and change its body only when the operator asked for that action. Never merge, close, or reopen as part of this skill.

## The non-negotiable gates

1. **One PR, one decision.** A behavior change and a performance change are separate PRs even when they touch the same file. A bundled PR is acceptable only for several small same-kind changes in one crate; say so in the body. **Open every PR ready** for review after the local gate: work in progress stays on the branch. Use draft only for an external wait or a merge hold. An external wait puts `Waiting on: <upstream issue/PR or uncontrolled measurement>` on the first body line and becomes ready on the same PR when the wait ends.
2. **A line-initial `Model:` line.** The body carries one line starting `Model: <provider>/<model>` per model that wrote code — for example `Model: deepseek/deepseek-flash`. Use the exact identity supplied by the execution environment; if it is unavailable, say so explicitly (e.g. `Model: openai/gpt-6 (exact runtime identifier unavailable)`), do not invent it. A human-only change writes `Model: none/human`. A PR without the line is converted to draft by the patrol.
3. **`## Verification`, exact heading, with real evidence.** The visible level-2 heading contains a fenced or indented command/output block, the repository checker's accepted prose-evidence form, or `Not measured <reason>` with at least three words of reason. The org checker strips HTML comments, rejects placeholders, ignores commented-out headings, and has an explicit `<!-- skip-verification-check: <reason> -->` opt-out that a reviewer must see and accept. The caller is per repository; `tcontract-rs` currently does not carry that workflow, so there the section is enforced by the reviewer and org policy. Answer what would fail if the change were wrong, which commands ran and what they printed, and what was not measured and why.
4. **No claim stronger than the evidence.** Every number says how it was produced (command, host, commit). Counts match the code and name what was counted. "Faster", "safer", "fixed", "same behavior" need a before/after observation, not reasoning. A test that would pass with the change removed is not evidence. Do not generalize from three cases.
5. **Disclose what the diff cannot show.** Shared-module or seam changes, hand-copied tables that are not machine-checked, dtype/verifier or batch quirks, feature-gated memory behavior, known unverified claims, and follow-ups that are intentionally not in the PR. Link the work log or design record instead of repeating it in full.
6. **A review is bound to one head SHA.** A push after a review voids it; do not update a reviewed PR without telling the operator that the review must be re-run.

## 1. Load the applicable rules

Read, in this order, and only what the task needs:

- The org contribution policy for Rust repositories: [`tensor4all-meta/docs/contributing/rust-repositories.md`](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/rust-repositories.md) — issue-first, one decision per PR, the `## Verification` body contract, the gates, the review and version rules.
- The workflow overview: [`meta/docs/contributing/README.md`](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/README.md) — model line, review gate, labels, `hold:`.
- The shared agent rules: [`rules/index.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/index.md), then [`common/superagent.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/superagent.md), [`common/provenance.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md), [`common/repository.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/repository.md), [`common/assignment.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/assignment.md).
- The repository's `AGENTS.md`, `REPOSITORY_RULES.md`, `CONTRIBUTING.md`, `PERFORMANCE_TIPS.md`, and the org PR template [`pull_request_template.md`](https://github.com/tensor4all/.github/blob/main/pull_request_template.md) (applied to repositories without their own; tenferro-rs has its own).
- Benchmarks: [`rules/benchmark/index.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/index.md) and its `measurement.md`, `evidence.md`, `tables.md`. A benchmark PR is not a result page; do not present unrecorded measurements.
- Rust: `rules/rust/index.md`, plus `rules/rust/numerical.md` or `rules/rust/performance.md` when the change touches numerics or an inner loop.

A more specific repository-local rule overrides shared policy; record the conflict in the body when it affects the change.

## 2. Preflight before writing

- **Issue and claim.** Every change that is not a one-line typo starts from an issue with acceptance criteria; claim it before work. Re-read the assignees immediately before opening the PR: an issue now assigned to someone else means stop and consult the assignee or repository owner, not open. Read `NON-GOALS.md` before proposing a feature or refactor; cite and drop anything it rejects.
- **Duplicate check.** Search open PRs by title, by `Closes #<n>`/`Fixes #<n>` in the body, and by branch names ending `-<n>`. Two live PRs for one issue is a conflict between people; do not open the second one.
- **Branch state.** Start from current `origin/main`; rebase if main moved; the tree must be clean and the gate green. Check the branch is pushed and CI is running before claiming the PR is ready.
- **Gate.** Run the repository's local gate (for `tcontract-rs`: `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo build --profile ci -p tcontract-capi` then `cargo test --profile ci --workspace`, `cargo test -p tcontract --release`, `cargo deny check bans`, `scripts/check-no-public-rayon.sh`, the aarch64 check, and the MSRV build) and keep the real output — that output is the `## Verification` block, not a summary of it.
- **Read the diff.** The body describes what the diff does, not what the plan said it would. Walk the changed files and their callers once before writing a sentence about them.

## 3. Title

Match the repository's recent titles rather than inventing a style; the org does not mandate one format, but the Rust repositories converge on:

```
<type>(<scope>): <imperative summary> [ (#<issue>)]
```

- `type`: `feat`, `fix`, `perf`, `refactor`, `docs`, `test`, `ci`, `build`, `chore`, `release`; benchmark-suite members use the bare `benchmarks:` scope in `tcontract-rs` (`benchmarks: add zqcbench, the 35-case complex-orbital binary-contraction member`); a new capability may use a scope that names it (`capability:` in tenferro-rs).
- `scope`: the crate, module, or component the reader needs to locate the change (`plan`, `capi`, `linalg`, `perm`, `lu`, `partitionedtreetn`). Multiple scopes (`fix(doc, capi test):`) are acceptable when the change is genuinely one fix across them.
- End with the issue reference when one exists: `(#176)` or `(#175, step 1)`; the org's PRs put the issue in the title and `Closes`/`Refs` in the body.
- No trailing period, no "this PR", no "WIP" in the final title; a draft carries the state, not the title.

## 4. The body

### Skeleton

Use the repository template's headings when it has one; otherwise this is the safe shape. `## Verification` must be exactly that heading. Keep each paragraph on one line (no hard wraps).

````markdown
Model: <provider>/<model>

Closes #<n>. <One or two sentences: what this changes and why; say "Refs" when it must not close the issue.>

## What and why

<One paragraph: the problem, the change, the user-visible or measured effect.>

## What changed

- <file- or behavior-level change; group by area, not by commit.>
- <the important decision: why this shape rather than the obvious alternative.>

## Verification

```
$ <exact command>
<the real output, trimmed to the lines that matter>
```

- <the scenario that would fail if the change were wrong, and that it passes.>
- Not run: <what> — <why (missing hardware, toolchain, feature, data)>.
- Not measured: <what> — <why (no host, no prefix, not a recording)>.

## Claims ↔ evidence

| Claim in this description | Evidence |
|---|---|
| <every number, "faster", "fixed", "same behavior"> | <command/output, test name, or the row that proves it> |

## Scope / not in this PR

- <shared modules/seams touched, public API changes, or "none"; migrations; follow-ups in another PR.>

## Review

- <head SHA; reviewer model/provider and verdict; what the review asked for and how it was answered. Do not claim a human review that did not happen.>
````

### `## Verification` is the section reviewers merge on

- Put the **commands and the real printed lines** in a fenced block. A summary, a checklist of command names without output, or "CI green" is not evidence.
- Say **what would fail** if the change were wrong, and that the test/probe exercises it. A regression test that passes with the fix removed is not evidence; say which one you added (regression guard) and which one you observed failing first (red-first).
- State the **environment** when it matters: host/CPU, commit SHA, profile, feature set, thread count, pinning, dataset. For a benchmark, this is mandatory.
- State **what was not run** in the same section, not in a footnote: missing MSRV, aarch64, Windows, GPU, a proprietary/prefix library, or hosted CI at the reviewed SHA.
- If nothing was measured, write `Not measured: <what> — <reason with at least three words>`; never invent a number and never delete the obligation.
- Run the section through the org checker mentally: a `## Verification` heading outside HTML comments, and inside it either a fence with one non-blank non-comment line or the `Not measured` sentence.

### `## Claims ↔ evidence`

Use the table whenever the description contains a number or a comparative word. One row per claim; the evidence cell names the command, test, or measured cell. If a row says "not verified", say the same thing in the prose — do not let a claim stand on reasoning alone. For benchmark PRs, the table is also where the census counts, footprint numbers, and the pre/post measurement cells live.

### Disclosures the reviewer will look for

These come from the org's review practice and from the corrections that adversarial reviews actually made:

- **Counts match the code.** "35 cases / 105 families / 13 tests" must be the numbers the code produces; say what you counted and how (`corpus/tests.rs` pins it, the command prints it).
- **Memory is a model, not a slogan.** Separate the **operand footprint** from the **process peak**, name the binding case, and state the feature conditions: a `blas` feature that runs an unconditional TTGT arm adds buffers; a no-`blas` verify peak differs. Give the per-element size and the A/B/C multipliers, not only a total.
- **Shared modules and seams.** If the change edits a module the sibling harnesses include by `#[path]`, say which files and why, and that the siblings' behavior is unchanged (or how you re-ran them). If the intent was "no shared changes", verify it with `git diff` and say so.
- **Hand-copied data is not machine-checked here.** When the corpus/tables come from an external file or a paper, say that the tests compare against a second copy rather than the paper, and name the source in the code/module doc. Do not let "tests pass" imply paper fidelity.
- **dtype/verifier quirks.** If the driver accepts only one dtype while the shared verifier always runs its known-value check for two, say so; a verify log carries a row the driver would reject. The same for a batch sentinel or a fixed-extent corpus that ignores a size hint.
- **Follow-ups are separate.** Campaign wiring, CI smoke jobs, recording, publishing, and a shared-module PR are their own items with their own PRs/owners; list them under "not in this PR" rather than half-doing them here.

### Formatting rules

- **No fixed-width hard wrapping.** One line per paragraph, bullet, table row, or quoted sentence; blank line between blocks. The raw body stays editable and the rendered body is identical.
- Do not leave the template's HTML comments or placeholder instructions in the final body; the org check strips comments, but a reviewer still reads them. Fill or delete every placeholder.
- Use fenced blocks for commands/output with the language tag (`bash`, `text`); use a table for numbers; use inline code for files, symbols, flags, and SHAs; link papers/issues/worklogs.
- Prefer a short body with the exact evidence over a long one that restates the worklog. The worklog/design record carries decisions; the PR carries what the reviewer needs to check the head.
- Write in English. Keep the subject in the title and the issue reference in the body; do not duplicate the full changelog.

## 5. Variants

### Benchmark member or campaign PR

- State the suite/member and exactly what is new: the case count, families, selection rule, extents/derivation, and the memory model (operand vs process, feature conditions).
- Name the corpus source and the transcription caveat; link the corpus register/README rows that changed.
- Distinguish the harness from the results: this PR adds the capability; no measurement is claimed unless a recorded run is linked with its commit, host, and suite.
- List the campaign wiring, CI smoke, recording, and any shared-module change as follow-ups or as a separate, disclosed section.
- Verification: the test count and which tests pin the contract; a small `run`/`verify` smoke is not a published result — label it as a smoke, not a measurement.

### Performance PR

- Before/after numbers with the command, host, commit, thread count, pinning, and sample policy; state the noise floor and how the delta was read against it.
- Separate the measured result from recomputed arithmetic and from unmeasured claims. If the strict gate failed, write "not resolved" and the numbers, not a softer story.
- Keep behavior changes out; if there is one, it is a separate PR or a clearly labelled section.
- Verification: the allocating/correctness regression tests and the exact benchmark cells; state what was not run (MSRV/aarch64/GPU) and why.

### Fix PR

- Name the root cause and the failing scenario; show the red-first test or the observed failure, then the fix and the regression guard.
- Keep the fix minimal and state the scope ("no public API change", "this is a bug-fix, not the redesign in the issue").
- If the issue asks for more, list the rest as follow-ups.
- `Closes #<n>` only when the acceptance criteria are actually met; `Refs #<n>` otherwise.

### Feature / API / refactor PR

- Lead with the contract: the new public surface, the semantics, the errors, and the compatibility decision.
- Give the test that pins each semantic decision, and say what is intentionally not in the PR.
- For an API change, state the migration (or that the crate is pre-1.0 and the path is removed); update the docs/CHANGELOG the repository requires.

### Release PR

- Versions, the publish order/DAG, and what was validated; publication itself needs the maintainer's per-release approval and is not part of the PR-writing step.

### Review follow-up (a second push, not a new PR)

- Answer findings in the PR, not only in the commit: what changed, where, and the new head SHA.
- Re-run the affected checks and update the `## Verification` evidence; say which earlier evidence still applies because the delta did not touch it.
- Do not push under a **live review claim** on your PR; wait for its verdict unless the fix cannot wait. Do not push a reviewed head and leave the old review text standing; the operator/reviewer must re-review the delta at the new SHA, using `git range-diff` for a conflict-only rebase where applicable.
- If the review asked for a hold, the draft state is the hold; do not mark it ready unless the operator or the hold setter asks.

## 6. Publish only when asked

- Push the branch first; confirm the remote SHA equals the local head.
- Create the PR with the operator's title/body, base `main`, and the current head; `gh pr create --base main --head <branch> --title <title> --body-file <body.md>` (or the API when `gh` is unavailable). Do not add labels or change draft state unless asked.
- After opening, report the URL, the head SHA, the model line, and the CI state. Do not summarise the PR as "ready to merge" before the review gate (`xreview:done` from a different provider) exists.
- Updating a PR: new commits first, then amend the body if the claims changed; re-run the checks; tell the operator that the push invalidates the previous review.
- Comments are publications too: if the operator asks for one, start it with the line-initial `Model:` line and the provenance footer required by `common/provenance.md` (`**Provenance** — Written by AI (model: <provider>/<model>) at the operator's request.`); otherwise do not post.

## 7. Final checklist

- [ ] The title matches the repo's recent titles and names the issue when there is one.
- [ ] `Model:` line-initial and exact (one per model that wrote code).
- [ ] One decision; behavior and performance are not mixed.
- [ ] `## Verification` exists, is visible, and contains a fence with a real command and real output (or a `Not measured` sentence with a reason).
- [ ] Every number/comparative claim is in the claims↔evidence table and matches the code/test that produced it.
- [ ] Memory claims separate footprint from process peak and name the feature/binding conditions.
- [ ] Shared-module, transcription, dtype, batch, and follow-up disclosures are present where they apply.
- [ ] No template comments/placeholders; no hard-wrapped paragraphs; no `xreview:requested` or labels unless the operator asked.
- [ ] The tree is clean, the branch is based on current `main`, and the CI at the head is reported as it is.

## Reference patterns and policy sources

Bodies worth copying the shape of:

- [tcontract-rs#187](https://github.com/tensor4all/tcontract-rs/pull/187) — a benchmark member: counts, corpus register, fixed extents, the operand-vs-process memory model with feature conditions, the transcription caveat, verification, follow-ups (pre-dates the `Model:` rule; add the line).
- [tcontract-rs#195](https://github.com/tensor4all/tcontract-rs/pull/195) — a performance change: measured field sizes, warm-execution table with noise, "not run here", preserved behavior, the review record.
- [tcontract-rs#198](https://github.com/tensor4all/tcontract-rs/pull/198) — an API-plan change: the contract in prose, then a `## Verification` code block with the real commands and outputs.
- [tcontract-rs#197](https://github.com/tensor4all/tcontract-rs/pull/197) — a benchmark correction: the finding, the rule, the change, the census delta, the vocabulary note.
- [tcontract-rs#199](https://github.com/tensor4all/tcontract-rs/pull/199) — a review-driven fix: the hold, the second review, the fixture fix, and the reply with the before/after numbers.
- [tenferro-rs#2615](https://github.com/tensor4all/tenferro-rs/pull/2615) — the org template's `## Type`/`## Related issue`/`## Work log`/`## Checklist` plus a `## Review` chain.
- [strided-rs#484](https://github.com/tensor4all/strided-rs/pull/484) — measured before/after with host, noise, and the not-measured statement.
- [colmat-rs#210](https://github.com/tensor4all/colmat-rs/pull/210) — profiling-led performance PR with measurement conditions.
- [tensor4all-rs#1326](https://github.com/tensor4all/tensor4all-rs/pull/1326) — a `hold:` line and follow-up sections in one body.

Policy sources:

- [Rust-repository contribution rules](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/rust-repositories.md) (§2 one decision, §3 the `## Verification` contract, §5 gates, §6 review, §8 model/provenance).
- [Workflow in one screen](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/README.md).
- [Org default PR template](https://github.com/tensor4all/.github/blob/main/pull_request_template.md) and its body checker [`check_pr_body.py`](https://github.com/tensor4all/.github/blob/main/scripts/check_pr_body.py).
- [Shared rules index](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/index.md), [superagent](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/superagent.md), [provenance](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md), [repository](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/repository.md), [assignment](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/assignment.md).
- [Benchmark rules](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/index.md).
- The companion review skill: [`pr-review`](../pr-review/SKILL.md).
