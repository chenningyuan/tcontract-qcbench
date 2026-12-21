---
name: pr-review
description: Write an independent, evidence-backed GitHub pull request review. Use when asked to review or audit a PR, especially a Tensor4all or Rust PR. Enforces one claimed review per exact head, a reviewer from a different provider than every PR author model, complete-diff coverage, reproducible findings, explicit unverified claims, head-SHA binding, and AI provenance.
---

# Independent adversarial PR review

Produce a review like the structured agent reviews on closed `tcontract-rs` PRs:
look for counterexamples, check the claims that tests do not pin, and separate
observed defects from unavailable evidence. Be skeptical without inventing
problems. A review with no findings is useful when it records what was checked.

This is a Markdown skill rather than a shell wrapper because the important work
is semantic: establishing contracts, following callers, testing a suspected
counterexample, and deciding whether evidence supports a finding. Use `gh` and
`git` for the mechanical steps; do not reduce review quality to a generated diff
plus a generic prompt.

## Non-negotiable gates

1. **Use a different provider.** The reviewer must run in a separate session and
   use a model from a provider different from every line-initial
   `Model: <provider>/<model>` in the PR body. Two models from one provider do
   not count. A different account, CLI, API endpoint, or model name does not by
   itself make the provider different.
2. **Use actual model identity.** Set `REVIEW_MODEL` to the exact
   `<provider>/<model>` supplied by the review execution environment. Never
   infer it from the GitHub account or copy it from an example. If the provider
   or model is unknown, do not claim a qualifying `xreview` review.
3. **Review one exact head.** Record the full head SHA before reading the diff.
   Every finding, line reference, test, and probe must refer to that tree.
4. **Read the whole diff.** No skipped or truncated files. Read surrounding
   source context as well. If complete coverage is impossible, mark the review
   `PARTIAL`, name what was omitted, and do not add `xreview:done`.
5. **Do not turn uncertainty into a defect.** Use `UNVERIFIED` for a claim that
   could not be checked. Reserve `NEEDS_CHANGES` and `CRITICAL` for supported
   problems.
6. **Writing is not publishing.** Produce a local draft by default. Post
   comments, change labels, convert draft state, or alter auto-merge only when
   the operator requested that specific GitHub action. Never merge as part of
   this skill.

## Inputs

- `REPO`: `OWNER/REPOSITORY`.
- `PR`: pull request number.
- `REVIEW_MODEL`: actual reviewer identity, for example
  `provider/exact-model-identifier`.
- An existing clean checkout whose `origin` is `REPO`, or a fresh clone. Use a
  new detached worktree for the review; never disturb the author's worktree.
- Optional output path for the Markdown draft. Keep review scratch outside the
  PR worktree.

The operator is responsible for launching this skill with a suitable provider.
If the preflight finds overlap, stop and request a reviewer from another
provider instead of proceeding as a qualifying review.

## 1. Load the applicable rules

Use the task's **bound rules checkout** and its provenance record. If no checkout is bound, resolve and record the latest online
[`tensor4all-agent-rules`](https://github.com/tensor4all/tensor4all-agent-rules) before starting. Never switch revisions during a review.
Read `rules/index.md`, then load only relevant files:

- Always: `rules/common/superagent.md`, `rules/common/provenance.md`,
  `rules/common/repository.md`, and `rules/common/docs-and-tests.md`.
- Rust: `rules/rust/index.md`; add `rules/rust/numerical.md` for numerical,
  linear-algebra, C-API, or binding changes.
- Performance: `rules/common/performance.md` and `rules/rust/performance.md` as
  applicable. Review changed numerical inner loops even when no benchmark was
  requested.
- Benchmarks: `rules/benchmark/index.md` and the evidence/measurement/table
  files relevant to the claims. Do not mistake a diff-scoped review for the
  separate performance-gated experiment protocol.

Read repository-local `AGENTS.md`, `REPOSITORY_RULES.md`, and equivalents. Read `NON-GOALS.md` before proposing a finding: cite and drop a finding that contradicts an entry instead of asking to implement a rejected design. A
more specific local rule overrides shared policy; record a conflict when it
affects the review. Code, tests, and CI configuration are the source of truth:
do not treat a design document or review prompt as permission to restore stale
behavior.

## 2. Snapshot the PR and fail closed

The following commands use `gh`; set `REPO`, `PR`, and `REVIEW_MODEL` first.
Keep the saved JSON so later head comparisons use the same interface.

```bash
scratch=$(mktemp -d)
gh pr view "$PR" --repo "$REPO" \
  --json url,title,body,author,baseRefOid,headRefOid,isDraft,labels,files,comments,statusCheckRollup \
  > "$scratch/pr.json"
HEAD_SHA=$(gh pr view "$PR" --repo "$REPO" --json headRefOid --jq .headRefOid)
BASE_SHA=$(gh pr view "$PR" --repo "$REPO" --json baseRefOid --jq .baseRefOid)
```

Read the PR body and every `Model:` line from the saved JSON.

- Missing author model disclosure: report that process defect; this review
  cannot satisfy the shared cross-provider merge requirement until authorship
  is disclosed.
- Reviewer provider equal to any disclosed author provider: stop. Another model
  from the same provider is still the same provider.
- `Model: none/human` records human authorship; it is not an AI provider.
- `human-approve-required`: do not merge or remove the label. A review may
  collect evidence, but the required human decision remains separate.
- Check the current labels and comments for an existing hold or unanswered
  steering comment. Do not override either.

For a fork contribution, check author association:

```bash
gh api "repos/$REPO/pulls/$PR" --jq .author_association
```

For authors outside the organization, follow the shared rule: read the diff
without building or running PR code. Use static evidence and mark runtime
claims unverified. Do not treat a green workflow as permission to execute an
untrusted change locally.

## 3. Claim one review before reading the diff

A second complete review of the same head adds nothing. Claim only an open, non-draft PR without `merge:maintainer`, with an eligible provider, no verdict or live claim at the current head, no failed fast check, and no other live claim held by this reviewer. Formatting, lint/clippy, and repository-rules dry runs are fast checks unless the repository says otherwise; slow tests may still run.

Post one comment immediately before reading:

```text
Review in progress at <full-head-sha> — Model: <provider>/<model> — until <UTC-ISO-8601>
```

Re-read the comments: the earliest live claim wins, and a later claimant deletes its own comment. The deadline is **30 minutes** by default, **60 minutes** for a large diff, with at most one progress extension and **90 minutes** total. A head change ends the claim. Do not start the claim line with `Verdict:`.

Finish by **editing the claim comment** into the complete review. If the review stops because of a crash, exhausted context, or an unmanageable diff, edit the same comment to `Review withdrawn`, name any files read, and do not earn `xreview:done`. In the tcontract fleet these writes are program-owned by `fleet_github_write.py`; the reviewer produces only the local draft and must not duplicate the claim or publication.

## 4. Materialize and account for the complete diff

Fetch the base and PR head into the review checkout, then create a detached
worktree at the recorded head:

```bash
git -C "$checkout" fetch origin "$BASE_SHA" "pull/$PR/head"
git -C "$checkout" worktree add --detach "$scratch/worktree" "$HEAD_SHA"
git -C "$scratch/worktree" diff --name-status "$BASE_SHA...$HEAD_SHA"
git -C "$scratch/worktree" diff --stat "$BASE_SHA...$HEAD_SHA"
git -C "$scratch/worktree" diff "$BASE_SHA...$HEAD_SHA" > "$scratch/full.diff"
```

The three-dot range starts at the merge base. Confirm that the worktree's
`HEAD` equals `HEAD_SHA`. Account for every changed file in a private coverage
checklist. Page through a large diff; terminal truncation is not coverage. When the packet supplies a local **diff manifest**, verify its base, merge-base, and exact head, read every patch chunk, and account for every listed file including generated and vendored files. A GitHub HTTP 406 diff-size response is a transport limitation, not a reason to mark the review partial or split an otherwise coherent PR.
Read each changed file at the head with enough surrounding context to
understand ownership and control flow, and read the base version when behavior
is disputed.

Read the linked issue, relevant design record, and linked work log for intent.
They explain the contract but do not prove the implementation satisfies it.
Do not feed the PR author's self-review to the independent reviewer as an
established conclusion.

## 5. Review adversarially

### Contracts and correctness

- Derive the required behavior from existing public contracts, callers, tests,
  and the linked request. Check behavior, not just types or shapes.
- Probe boundary cases suggested by the change: empty and singleton inputs,
  extreme sizes, overflow, aliasing, invalid inputs, error paths, cleanup,
  repeated calls, concurrency, and feature/backend combinations where relevant.
- For numerical code, use known values, algebraic identities, reconstruction,
  residuals, or an independent oracle. Check layout, dtype, conjugation,
  scaling, output/accumulation semantics, and validation phase as applicable.
- For unsafe or FFI code, locate the proof for every safety precondition and
  check ownership, buffer order, residency, error semantics, and bindings.
- Where an `// INVARIANT:` marker applies, re-verify its stated bound or owning
  contract. Do not flag the marked pattern merely because it resembles a common
  problem; report it only if the invariant no longer holds.

### Missed instances

Search beyond the edited lines: all callers, matches over changed enums,
parallel implementations, sibling backends, public wrappers, FFI/binding
surfaces, serialization, examples, documentation, and tests. A correct local
edit can still leave one route on the old contract.

### Tests and claim checking

- Ask what each new test would catch. A test that passes with the fix removed
  does not pin the claimed property. When practical, run the test against the
  base or sabotage only the relevant fix in the scratch worktree; restore the
  reviewed head afterward.
- Exercise a suspected counterexample with a minimal probe. Record the input,
  expected result, actual result, and whether the probe was committed or
  temporary. Do not widen the PR by committing review fixtures unless asked.
- Check PR-body and work-log claims independently: counts, complexity,
  retained memory, API compatibility, symbol sets, benchmark arithmetic, and
  statements that a test asserts a particular property.
- Rerun focused checks when safe and useful. Do not claim the whole suite was
  run when only a focused test was run. Green CI is evidence for the jobs it
  ran, not proof of every PR claim.
- For performance changes, inspect allocation, coordinate decoding, dynamic
  dispatch, hidden transfers, and per-element branches. Distinguish measured
  results, recomputed arithmetic, and unverified performance claims.

### Scope

Note unrelated refactors, generated files, public contract changes, dependency
or release changes, and documentation that now describes old behavior. Do not
request unrelated cleanup merely because it is nearby.

## 6. Make every finding checkable

A `CRITICAL` or `NEEDS_CHANGES` item should contain:

1. A short title and the affected `path:line` at the reviewed head.
2. The mechanism: which contract or route fails and under what conditions.
3. Evidence: a minimal reproduction, counterexample, or a complete source-level
   argument with the relevant caller/callee chain.
4. Expected versus actual behavior and the practical impact, without inflating
   severity.
5. A small fix direction and, when the guard is missing, the regression test
   that would fail without the fix.

Do not pad the review with style preferences or speculative findings. If an
initial suspicion is disproved, leave it out or briefly record the decisive
check under `Checked and fine` when that prevents a repeated false positive.

Use `UNVERIFIED` for unavailable hardware, external files, unrun toolchains,
unread paper tables, or claims that exceed what the committed test pins. State
what is missing and what, if anything, was checked indirectly. An unverified
claim is not automatically a requested code change.

## 7. Write the review

Use this structure for a complete review. Keep the headings and counts even
when a section is empty. Replace every placeholder; do not copy example model
names or SHAs.

The complete final review must be at most 12,000 characters; target 11,000 or
fewer to leave margin. If the evidence does not fit, shorten narrative,
`Correctness`, and `Checked and fine` first. Never drop a blocking finding, its
`path:line` evidence, a required heading, a count, or the footer merely to fit.
The hard limit and structure are validated synchronously while you work through
the submission command in the review task: write the draft to the packet draft
path, run that command, and if it rejects the draft (including over-limit), revise
and rerun until it prints `Review accepted` before you finish. The capture reads
the accepted submission; do not rely on post-output rejection.

```markdown
## <model> adversarial review

Model: <provider>/<exact-model>
Reviewed head: <full-head-sha>
Coverage: full diff, <N> changed files; <focused checks/probes run, or static-only review>

CRITICAL: none
NEEDS_CHANGES: <N>
UNVERIFIED: <N>

## Critical (must not merge)

None.

## Needs changes

1. **<short title>** — `<path>:<line>`
   - **Mechanism:** <contract and failing conditions>
   - **Evidence / reproduction:** <input, expected, actual, or source chain>
   - **Impact:** <bounded practical consequence>
   - **Fix direction:** <smallest sound correction and regression guard>

## Unverified claims

1. **<claim>** — <what could not be checked, why, and any indirect check>.

## Correctness

- <verified behavior, boundary analysis, oracle results, or remaining concern>.

## Missed instances

- <callers, routes, bindings, sibling implementations, and docs checked>.

## Scope and CI

- <scope observations and exactly which checks were run, read, or not run>.

## Checked and fine

- <important suspected failure modes that were checked and rejected>.

---
Verdict: <APPROVE|CHANGES_REQUESTED> <full-head-sha>
_Reviewed head: `<full-head-sha>` at <RFC-3339 timestamp with timezone>. This review is valid only for that commit; a later head requires re-review._
_This records the review verdict at the head; it is not a merge or release authorization._
```

If there are critical findings, replace `CRITICAL: none` with their count and
list them under the critical heading. Count individual `Needs changes` and
`Unverified claims` items accurately. For a partial review, put
`PARTIAL: <omitted files or checks>` prominently at the top and do not describe
coverage as complete.

The `Verdict:` line is machine-read by the repository's xreview workflow. It
must be a literal, unindented, top-level line outside any code fence or block
quote, with the full reviewed head SHA on that same line and no other 40-hex
SHA on it:

- `Verdict: APPROVE <full-head-sha>` only for a complete review with no
  `CRITICAL` or `NEEDS_CHANGES` findings.
- `Verdict: CHANGES_REQUESTED <full-head-sha>` for any critical or
  needs-changes finding, or for a `PARTIAL` review.

The workflow reads that line from the posted issue comment or review body and
maintains `xreview:requested`, `xreview:done`, and the `verdict at head` check.
Do not put an example verdict inside the final review's fenced evidence blocks;
it would be ignored by the workflow and rejected by the capture validator.

Add a visible provenance footer to every AI-written GitHub comment:

- Human-requested post:

  ```markdown
  **Provenance** — Written by AI (model: `<provider>/<exact-model>`) at <requester>'s request.
  ```

- Automated post without a human request for that specific comment:

  ```markdown
  **Provenance** — Written by the `<agent>` agent on `<account>`'s account, **not** on a human request: <actual trigger/action> targeting <PR URL>. Model `<provider>/<exact-model>`, <timestamp with timezone>. Review it before relying on it.
  ```

Do not claim a human reviewed or endorsed the text unless that actually
happened. Keep the model disclosure and provenance in the published body, not
only in HTML metadata or a local log.

## 8. Publish only when explicitly requested

Immediately before posting, re-read live state:

```bash
gh pr view "$PR" --repo "$REPO" \
  --json headRefOid,isDraft,labels,comments,statusCheckRollup
```

Compare the live head with the reviewed SHA and read comments newer than the
review. If the head moved, stop; do not post the old review as current. A push
voids the previous verdict at that head: review the delta at the new head and
carry forward earlier evidence only where the affected code and conditions are
unchanged. A new review must name the new full head SHA and carry a new
`Verdict:` line for it.

For an authorized post of a complete, qualifying review, publish by **editing the claim comment** into the output that includes the canonical top-level `Verdict:` line and required provenance footer. Never add a second review comment for the same claim. Use the repository's guarded writer when available; the generic API form is:

```bash
gh api -X PATCH "repos/$REPO/issues/comments/$CLAIM_COMMENT_ID" -F body=@"$OUTPUT"
```

An incomplete attempt instead edits that same comment to `Review withdrawn`; a partial review does not earn `xreview:done`.

Do **not** add or remove `xreview:requested` or `xreview:done` by hand. The
shared xreview workflow reads the posted `Verdict:` line, updates those labels,
and writes the `verdict at head` check. Verify that the workflow updated the
labels/check rather than duplicating its state manually. `Verdict: APPROVE`
records a complete different-provider review at that SHA; it is not a
substitute for CI, explicit human merge authorization, or release approval. A
partial, truncated, same-provider, or stale-head review must never carry
`Verdict: APPROVE`.

Current shared-workflow limitation: it treats any `APPROVE` verdict at the head
as approving even if a later `CHANGES_REQUESTED` at the same head exists. Do not
assume a later blocking verdict clears an earlier approval at an unchanged
head; escalate that case to the maintainer rather than toggling labels by hand.

When requesting changes or asking to stop a merge, include a line beginning
`hold: ` with the reason in the review and, in the same publishing action,
convert the PR to draft if it is not already a draft:

```bash
gh pr ready "$PR" --repo "$REPO" --undo
```

Only the hold setter or a maintainer may mark it ready again. Re-enabling
auto-merge is a separate explicit action and is outside this skill.

## Reference patterns and policy sources

The format is distilled from these closed-PR reviews:

- [tcontract-rs#195](https://github.com/tensor4all/tcontract-rs/pull/195):
  claim checking, an outer-product counterexample probe, exact retained-size
  checks, and explicit host/toolchain limitations.
- [tcontract-rs#197](https://github.com/tensor4all/tcontract-rs/pull/197):
  adversarial insertion tests, operand-swap canonicalization, sabotage checking
  of the regression guard, and correction of overstated documentation claims.
- [tcontract-rs#198](https://github.com/tensor4all/tcontract-rs/pull/198):
  query-versus-execution equivalence, a minimal width mismatch reproduction,
  re-review at the corrected head, and exact verification counts.

Policy sources:

- [Shared rules index](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/index.md)
- [Superagent and cross-provider review rules](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/superagent.md)
- [AI provenance](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md)
- [Repository and final integration review rules](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/repository.md)
- [Documentation and tests](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/docs-and-tests.md)
- [Rust rules](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/rust/index.md)
