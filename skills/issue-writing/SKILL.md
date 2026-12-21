---
name: issue-writing
description: Draft and file a Tensor4all GitHub issue that a maintainer can act on and an agent can implement. Use when asked to raise, file, open, refine, or triage an issue, or when a finding needs a tracked decision before code — classify it, check duplicates and assignees, clear the `ai-ready` bar, give every number its evidence, and carry the mandatory AI Provenance footer with the exact model.
---

# Raising a Tensor4all issue

An issue is the organization's unit of work and its unit of decision: it is where a finding becomes a scoped problem with acceptance criteria, and where a maintainer decides whether an agent may implement it. It is also permanent — an issue body is quoted back at implementation and review time, so a wrong sentence in it costs more than a wrong sentence in a PR.

This is the complement of [`pr-writing`](../pr-writing/SKILL.md). The PR closes the issue, so the body written here has to work as a contract for the implementer and as evidence for the reviewer. The organization's own account of why the rules exist is [tensor4all-meta#93](https://github.com/tensor4all/tensor4all-meta/issues/93): an issue filed without being claimed produced two implementations, a PR merged past a change request, and a PR closed as a duplicate of one that was already closed. Several gates below are those three failures turned into rules.

## Operator overrides (this program)

These are more specific than the shared rules and win where they conflict:

- **Drafting is not filing.** Write the body to a scratch file outside the repository tree and show it. Run `gh issue create`, edit, comment, label, assign, close or link only when the operator asked for that exact action; "write an issue for it" is a request for a draft unless they say "file it".
- **Do not set `ai-ready` or `human-approve-required`.** `ai-ready` is "human-reviewed issue authorized for autonomous AI implementation" and only a maintainer (or a maintainer's agent) adds it; `human-approve-required` is set by anyone who sees the need and removed only by a human. An author who applies either has skipped the review the label stands for. A `bug`/`enhancement` label that a repository template applies automatically is the template's decision, not yours.
- **No fixed-width wrapping.** One line per paragraph, bullet, table row, or quoted sentence, and let GitHub wrap. A 72/80-column hard-wrapped body is painful to edit and turns a one-sentence correction into a noisy diff.
- **Do not invent the model.** Use the exact identity the execution environment supplied; when it is unavailable, say so (`model: unavailable in this runtime`) instead of guessing or copying the model from an example.
- **Upstream is two separate permissions.** A likely bug in a third-party library is reported to the operator first; preparing an upstream-facing issue needs one explicit yes, and creating it needs another. Permission to draft is not permission to submit ([`common/provenance.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md)).
- **Writing is not publishing.** Do not close an issue, mark it duplicate, transfer it, or edit someone else's body/comment as part of this skill.

## The non-negotiable gates

1. **One issue, one decision.** A behavior defect and a design change are separate issues even when they touch the same file. If a finding genuinely spans several changes, file an umbrella issue whose body lists the sub-issues, or split it — never a single body that asks for three unreviewable decisions.
2. **A claim, or an explicit reason there is none.** If you already hold or intend to write the fix, file with `--assignee @me` in the same step ([`common/assignment.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/assignment.md)); an unassigned issue invites a patrol to start a second implementation. If you are filing for someone else to decide, say who owns the decision.
3. **A visible AI provenance footer inside the body.** Every AI-written issue and issue comment discloses that it was written by AI and names the model, in the published text, not only in hidden metadata or a local log ([`common/provenance.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md)). Preserve it when editing.
4. **Every number says how it was produced.** The command, the host, the revision. A number from a different revision, a different host, or a patched harness says so in the same sentence. A claim you could not measure is written as `Not measured: <what> — <why>`, not deleted and not softened into an unquantified sentence.
5. **Acceptance criteria that do not need a new design decision.** The `ai-ready` bar is exactly this: intended behavior, scope, non-goals, affected crates/features, and every required decision are already settled, and the acceptance list is precise enough for an implementer to execute. If your issue still contains an open design question, it is a design issue and must say which decision is being requested.
6. **Not someone else's issue, and not a second copy.** Read the assignees, the open issues, and the open PRs before filing; an issue already assigned, already answered by an open PR, or already closed as a duplicate is a conflict between people, not a technical problem.
7. **A benchmark claim is not a result page.** An issue may report that a recorded number is wrong or biased; it may not present an unrecorded measurement as if it were a published cell. Name the run directory, pin, host and suite for a recorded number, and label an estimate as an estimate ([`rules/benchmark/evidence.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/evidence.md)).
8. **No secrets.** A token, key, private host name, or unredacted path that a maintainer would not publish stays out of the body, the reproducer, and any pasted log.

## 1. Load the rules

Read, in this order, and only what the task needs:

- [`rules/index.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/index.md) — the loading policy: before creating or editing an issue or an issue comment, load `common/provenance.md` and include its authorship disclosure. Load `common/assignment.md` whenever the issue is going to be worked on.
- [`rules/common/provenance.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md) — the AI disclosure, the upstream-return gate, and the rule that the model comes from the environment.
- [`rules/common/assignment.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/assignment.md) — claiming, the assignee read-back, and the "not mine" rule.
- [`rules/common/repository.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/repository.md) — work logs, the design-record rule, and layering, when the issue proposes an architecture or a public surface.
- [`tensor4all-meta/docs/contributing/README.md`](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/README.md) — the workflow in one screen and the labels every repository carries. [`rust-repositories.md`](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/rust-repositories.md) §1 (issue-first, acceptance criteria) and §8 (provenance) are the Rust-repository contract.
- Benchmarks: [`rules/benchmark/index.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/index.md), then `evidence.md` (what a run records) and `tables.md` (what a table may compare) when the issue is about a measurement or a page.
- The target repository's `AGENTS.md`, `REPOSITORY_RULES.md` and `CONTRIBUTING.md`, and its issue templates under `.github/ISSUE_TEMPLATE/` when present. Read `NON-GOALS.md` before proposing a feature, refactor, or finding: cite and drop anything it explicitly rejects. Of the repositories this skill is written for, `tcontract-rs`, `tcontract-benchmark` and `campaign-toolkit` carry no issue template today, while `tenferro-rs` and `tensor4all-rs` do, so an untemplated repository uses the skeleton in §5.

A repository-local rule overrides shared policy; when the conflict affects the issue, record it in the body rather than silently following one.

## 2. Classify

Classification decides the body shape and who may act on the issue. Pick one:

| Type | Use when | The body must carry |
|---|---|---|
| Bug | An intended path returns a wrong result, panics, or fails to build/run | Expected vs actual, a minimal reproducer, the affected revision and feature set, what would fail if the fix were wrong |
| Measurement or harness defect | A recorded number is produced by something the policy forbids or excludes asymmetrically | The mechanism with file:line, the affected rows/pins, the direction and size of the bias, the fix, and the re-record consequence |
| Design / feature | A new public API, dependency, backend, operation family, or behavior | Goal, current friction, proposed direction, invariants, alternatives, acceptance criteria, out of scope |
| Documentation | A missing, stale, or contradictory explanation | The stale claim and the workflow that exposed it, the exact page/command that is evidence, the canonical destination, a proposed correction |
| Campaign or evidence process | What a page may say, which rows a suite declares, how a cell is recorded | The file and sentence at issue, what it currently implies, the proposed sentence, and the cost of re-recording |
| Upstream reference bug | A third-party library misbehaves in a way our work depends on | Evidence and reproducer, plus the permission gate; the draft goes to the operator, not to the upstream tracker |

A defect in a harness is a **bug** in the repository that owns the harness, and its body must say which published cells it invalidates; a defect in a *declaration* (what a page claims, which rows a suite declares) is a **campaign or evidence process** issue in the campaign repository. Do not mix the two in one body: they have different owners and different fixes.

## 3. Preflight before writing

- **Search first, by three routes.** Open and closed issues by keyword; open PRs by title, by `Closes #<n>`/`Fixes #<n>` in the body, and by a branch name ending `-<n>`; and the issue's own assignees. Match the number whole — `#12` must not match `#123`. State in the body that the search was done, or what it found.
- **Read the state, not the snapshot.** `gh api repos/tensor4all/<repo>/issues/<n> --jq '{number,state,assignees:[.assignees[].login],labels:[.labels[].name]}'` is the read; a body that looks unstarted may already be held by a parallel session.
- **Claim when you hold the fix.** `gh issue create returns` a new issue URL in the normal CLI path, not a JSON object whose assignees prove the claim. Immediately run the JSON read-back (`gh api repos/<owner>/<repo>/issues/<n>` or `gh issue view <n> --json number,assignees`), require `number` and `assignees`, and verify your login. Re-read the full assignee set and resolve a race by each current assignee's latest uninterrupted assignment time: the earliest claim wins and the later claimant withdraws.
- **Check the network reality.** If GitHub access is unavailable, say so and produce the same draft for the user to file; do not pretend to have checked duplicates.

## 4. Title

The organization does not mandate a format, and the repositories do not share one. The observed patterns, in the order they are worth copying:

- **Name the condition and the consequence** — `faer item time on Xeon 9242: the slow-band term grows with the work, so large f64 GEMMs run serially at budgets 2–4` ([#215](https://github.com/tensor4all/tcontract-rs/issues/215)). This is the strongest shape for a bug: the reader knows the symptom before opening it.
- **Name the wrong behavior as a sentence** — `Faer item-parallel width rule picks widths at which small rank-2 GEMMs run slower than at width 1` ([#194](https://github.com/tensor4all/tcontract-rs/issues/194)).
- **Name the capability as a noun phrase** for an implementation-ready design issue — `Fused execution of a heterogeneous GEMM job list in one packed-driver traversal` ([#208](https://github.com/tensor4all/tcontract-rs/issues/208)).
- **Name the file and the change** in a campaign repository — `The per-shape table compares two modes of tprims; drop packed and compare plan against TBLIS` ([tcontract-benchmark#25](https://github.com/tensor4all/tcontract-benchmark/issues/25)).

Sentence case, no trailing period, no `WIP`, no "Issue with …", and no `[Bug]:` prefix unless the repository's template supplies it (that is a template convention, not a title style). A title that needs the body to be understood is too long; a title that could describe three issues is too short.

## 5. The body

### Skeleton

Use the repository's template headings when it has one (and fill or delete every HTML comment — no checker strips issue bodies today, so a leftover placeholder is the author's defect). Otherwise this is the safe shape; keep the sections that carry information and drop the rest rather than writing "N/A" five times.

````markdown
## Summary

<What is wrong or what is being proposed, in two or three sentences, with the one fact that makes it actionable.>

## Condition

<The current behavior: the path, the file:line, the failing scenario. For a defect, say what would fail if the claim were wrong.>

## Evidence

<How the number was produced: command, host, revision, features, and the cells or run directory. A table when there are several numbers; a fenced block when the evidence is a command and its output. `Not measured: <what> — <why>` for the gaps.>

## Proposed direction

<The fix or design. Say which part is decided and which is a maintainer decision; give the alternative you rejected and why.>

## Acceptance criteria

- [ ] <An observable outcome an implementer can check, not a restatement of the proposal.>
- [ ] <The regression test or verification coverage.>
- [ ] <The documentation, worklog, or design record the change must update.>

## Out of scope

- <What this issue deliberately does not cover, and where it lives instead.>

## Impact

- <Who is hurt today, by how much, on which paths.>

## Ownership

<Who holds the decision, who will implement, and whether the author wants to send the fix. "The error is ours, and we would like to send the fix" is a useful sentence; silence is not a claim.>

## References

- <Related issues and PRs as full links (`tensor4all/<repo>#<n>`), design records, papers, upstream sources.>

---
**Provenance** — <see §6>
````

### What makes a body survive review

- **The finding, before the proposal.** A reviewer who cannot see the defect will not evaluate the fix. Lead with the condition and the evidence; put the design second.
- **One table per set of numbers, with a header that names the units and the subject.** Rows are the cases or arms being compared; do not put an internal comparison and a cross-implementation comparison in one table ([`rules/benchmark/tables.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/tables.md)).
- **Separate a recorded number from an estimate.** "The committed cell reads 6 % higher" and "the copy is ~0.6 ms at 30 GB/s, an estimate on a different host" are different claims and must look different. An issue that blurs them will be quoted as if both were measured.
- **Say what would make the issue wrong.** A defect body that names its own falsifier ("if the arm were not rebuilding the header, this row would be unchanged") is much harder to over-claim.
- **Name the blast radius.** Which cells, pages, or downstream repositories become stale, and what has to be re-recorded or re-published. The maintainer's first question on a measurement issue is "what does fixing this invalidate".
- **Do not restate a worklog or a design record.** Link it. The issue carries the decision; the record carries the reasoning.
- **Cross-repository links are full URLs** (`https://github.com/tensor4all/<repo>/issues/<n>`); a bare `#n` is read in the wrong repository by everyone, including the automation.

### For an `ai-ready` candidate

The maintainer-controlled **AI-Ready Issue Burn** label has description `Human-reviewed issue authorized for autonomous AI implementation` and color `7057FF`. Agents never apply it during ordinary intake. Before proposing it, human review must confirm all of the following:

- Intended and current behavior, scope, acceptance criteria, and non-goals are explicit.
- Focused regression or verification coverage is precise enough to require no new design decision.
- Affected packages, public APIs, dependencies, backends, devices, dtypes, feature flags, **numerical and AD behavior**, documentation, language bindings, cross-repository impact, and design records are identified or explicitly not applicable.
- Public-API, dependency, architecture, backend, numerical, provenance, compatibility, product, roadmap, and **landing-order** decisions are accepted.
- Reproduction details, source locations, references, and **provenance constraints** are present.

The label authorizes implementation, focused validation, and preparation of a reviewable PR, not merge, release, external communication, scope expansion, or bypassing human review and CI. If implementation exposes a missing decision, stop and request maintainer clarification.

## 6. The Provenance footer

The footer is part of the body, visible in rendered text, and it names the **actual** model from the execution environment. Two forms, chosen by how the post came about:

- Human-requested:

  > **Provenance** — Written by AI (model: `deepseek-v4.1-flash`) at Hiroshi's request.

- Automated, with no human request for that specific post:

  > **Provenance** — written by the `tensor4all` agent on Hiroshi's account, **not** on a human request: scheduled issue sweep that answered [#2563](https://github.com/tensor4all/tenferro-rs/issues/2563). Model `deepseek-v4.1-flash`, 2026-11-10 17:26 JST. Review it before relying on it.

Both examples carry a model string to show the shape only; write the identity the environment reports, not the example's. Rules that are easy to get wrong: a human *request* is not a human *review* — say "not reviewed by a human before posting" when that is true, and never claim endorsement that did not happen; keep the footer when editing the body later; and if the exact model identifier is unavailable, disclose that rather than writing a plausible one.

## 7. Create, only when asked

Write the body to a scratch file outside the repository tree (so it cannot be committed by accident), then:

```bash
gh issue create --repo tensor4all/<repo> \
  --title "<title>" \
  --body-file /tmp/<slug>.md \
  --assignee @me            # only when you hold or will hold the fix
```

- Add `--label bug` (or `enhancement`, `documentation`) only when the operator asked for the label or the repository's template would have applied it. Never `ai-ready`, never `human-approve-required`.
- Read the result back and report it: `gh api repos/tensor4all/<repo>/issues/<n> --jq '{number,state,url,assignees:[.assignees[].login],labels:[.labels[].name]}'`.
- Without `gh`, print the title and body for the operator to paste, and say that no duplicate check or claim was performed.

## 8. After the issue exists

- **Report the state, not a summary.** Number, URL, title, model, labels, assignees, and whether a claim was verified. Do not call it "ready for an agent" — `ai-ready` is not yours to add.
- **Updates are appended, not rewritten.** A later finding goes in a dated section (`## Update (2026-11-20): the job format`) so the original text stays quotable; rewriting a body that a PR already cites breaks the link between the two.
- **Comments are publications too.** The same provenance footer and the same evidence rules apply.
- **Close from the pull request.** `Closes #<n>` in a PR body is the normal path, and a PR may only carry it when the acceptance criteria are actually met; otherwise `Refs #<n>`. Do not close an issue by hand to tidy the tracker.

## 9. Variants

### A defect in a measurement harness

- Quote the timed region as `file:line`, and say which arms it affects and in which direction.
- Give the size of the bias three ways where possible: the recorded rows it moves, the rows it cannot move (and why), and the mechanism's own cost. Do not present the mechanism estimate as a measurement.
- Name the re-record consequence: which cells become stale, and whether the timing-policy version changes (it usually must not — the harness commit in the manifest is the marker).
- Add a "what would this not explain" paragraph: the reviewer's first question is whether the finding is confounded.

### A campaign or evidence-process issue

- Put the file and the current sentence in the body, then the proposed sentence, then the cost (a re-record for a declaration-only change is routine in this program).
- Decide explicitly whether the fix is a declaration change, a generator change (which lives in the pinned toolkit, not the campaign repository), or a new measurement, and say which repository owns each.

### A design or feature request

- Lead with the user-visible goal and the current friction; the proposal can wait.
- State the invariants the change must preserve, and the alternatives you rejected.
- Keep the acceptance list small enough to be a checklist; move anything speculative to out-of-scope so the implementer is not asked to invent scope.

### A documentation gap found while working

Report it to the operator with the stale claim, the exact command/error/page that exposed it, the intended audience and canonical destination, and a proposed correction — then treat it as a documentation issue. Do not fix it silently in an unrelated PR, and do not turn it into a compatibility shim ([tenferro `issue-intake.md`](https://github.com/tensor4all/tenferro-rs/blob/main/ai/contribution-workflows/issue-intake.md)).

### An upstream reference bug

Evidence and a minimal reproducer first; the draft goes to the operator; posting needs the second explicit permission. A fork carries the fix and the reproducer, not a bot-authored issue ([`common/provenance.md`](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md)).

## 10. Final checklist

- [ ] One decision in this body; no second unrelated request smuggled into a bullet.
- [ ] Classification chosen, and the body carries that type's required parts.
- [ ] Duplicate search done (issues, PRs by `Closes`/`Fixes`/branch, assignees) and its result stated.
- [ ] Claim handled: `--assignee @me` when you hold the fix, verified with a JSON read-back; otherwise the owner of the decision is named.
- [ ] Title is sentence case, names the condition and consequence, and has no trailing period.
- [ ] Every number has command, host and revision; every estimate is labelled as one; every gap is `Not measured: … — …`.
- [ ] Acceptance criteria are observable and executable without a new design decision.
- [ ] Out of scope is written, not implied.
- [ ] Blast radius named: what becomes stale and what must be re-recorded/re-published.
- [ ] Visible provenance footer with the exact model and an accurate request/review statement.
- [ ] No `ai-ready`, no `human-approve-required`, no labels or assignees beyond what was asked.
- [ ] Cross-repository references are full URLs; no secret, private path, or token in the body.
- [ ] No hard-wrapped paragraphs; no template comments or placeholders left behind.

## Reference patterns and policy sources

Bodies worth copying the shape of:

- [tcontract-rs#215](https://github.com/tensor4all/tcontract-rs/issues/215) — a measurement defect: condition, reproduction, the term-by-term source of the time, suggested direction, ownership, impact.
- [tcontract-rs#194](https://github.com/tensor4all/tcontract-rs/issues/194) — a reporting/decision defect: prediction vs measurement table, repro, request, acceptance in one sentence.
- [tcontract-rs#208](https://github.com/tensor4all/tcontract-rs/issues/208) — an implementation-ready design issue: background, proposed design, invariants, checklisted acceptance, out of scope, references, dated update.
- [tcontract-benchmark#25](https://github.com/tensor4all/tcontract-benchmark/issues/25) — a campaign issue: the file, the change, the follow-up that is not this one.

Policy sources:

- [Shared rules index](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/index.md), [provenance](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/provenance.md), [assignment](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/assignment.md), [repository](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/common/repository.md).
- [Workflow in one screen](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/README.md) (labels, `ai-ready`, "issues without `ai-ready` are not picked up") and [Rust-repository rules](https://github.com/tensor4all/tensor4all-meta/blob/main/docs/contributing/rust-repositories.md) §1, §3, §8.
- [Issue-intake workflow](https://github.com/tensor4all/tenferro-rs/blob/main/ai/contribution-workflows/issue-intake.md) — the only step-by-step intake procedure in the organization, and the source of the draft/confirm/create split and the `ai-ready` conditions.
- Issue templates: [tenferro-rs](https://github.com/tensor4all/tenferro-rs/tree/main/.github/ISSUE_TEMPLATE) and [tensor4all-rs](https://github.com/tensor4all/tensor4all-rs/tree/main/.github/ISSUE_TEMPLATE); the repositories this skill was written for carry none, which is why §5 is written to stand alone.
- Benchmark evidence: [rules/benchmark/index.md](https://github.com/tensor4all/tensor4all-agent-rules/blob/main/rules/benchmark/index.md), `evidence.md`, `tables.md`.
- The companion skills: [`pr-writing`](../pr-writing/SKILL.md) (the PR that closes this issue) and [`pr-review`](../pr-review/SKILL.md) (how the reviewer will read it).
