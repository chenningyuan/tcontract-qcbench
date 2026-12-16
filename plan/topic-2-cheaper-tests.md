# Topic 2 · Test conditions cost less at unchanged reliability

> **Parallel with Topic 1.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing. Parallel with Topic 1: it runs on today's suites, and Topic 1 does not wait for its work, only for its decision (last bullet) · Owner: ______*

- Measure where a campaign's time goes today — priming, repetitions and statistic, verification at full size, the set of hosts — instead of assuming.
- Decide each condition that could be reduced on evidence. Repeated runs of the same binary under the reduced condition may show no more spread than under today's; a difference that is resolvable today must stay resolvable. A condition is relaxed only when the conclusion it supports is unchanged; otherwise it stays, with the reason recorded.
- Cover the cost the new design adds — the L2 conditions, the thread ladder, the layout variants — and not only the published run.
- **Output** — the revised set of test conditions, with the evidence for each change, recorded as a timing-policy change.
- **One deadline.** The decision has to exist before [3.1](3.1-re-record.md). Changing priming, repetition count or statistic after the official recording would mean recording twice, and results are not comparable across timing-policy versions.

---

## 0. Cost guard and the question

The order of work is therefore:

1. mine the existing raw samples, logs and failed attempts;
2. separate the claims that need a control from the claims that do not;
3. test one proposed relaxation at a time in a short, paired experiment;
4. adopt it only if it preserves the declared conclusions and has positive net savings after validation cost;
5. keep the current condition and record the reason otherwise.

The objective is **lower cost at unchanged reliability**, not a shorter benchmark that answers a smaller question while presenting the old answer. A narrower claim is allowed only if it is explicitly renamed and is not substituted for the original published claim.

## 1. Do not mix the three existing protocols

There are three materially different evidence classes in the records.

| Class | Actual settings | What it can support |
|---|---|---|
| Published timing-v2 | `--reps 5 --aa 2 --prime-ms 1500`, median, one complete two-engine rotation, two process sets, 1T/4T, full verification first | The current per-cell engine comparisons, with descriptive within- and between-start spread |
| Timing smoke | minimum `--reps 2 --aa 2 --prime-ms 50`, `--no-publish` | Pipeline and coverage checks only, not performance conclusions |
| Memory-peak / architecture scans | normally `--reps 1 --prime-ms 200 --statistic median`, one process set, often whole-node exclusive allocations | Peak RSS, OOM/failure behaviour and coarse within-window ratios; not uncertainty, not published timing-v2 evidence |

Sources: the current [qcbench manifest](../../tcontract-benchmark/data/v2-results/qcbench/epyc-9575f/qcbench/20261117T075019Z-pub-20261117-qcbench/run.yaml), [zqcbench manifest](../../tcontract-benchmark/data/v2-results/zqcbench/epyc-9575f/zqcbench/20261117T083842Z-pub-20261117-zqcbench/run.yaml), [smoke instructions](../../tcontract-benchmark/docs/v2-layout.md), and [memory-scan policy](../../../recorder/807183f/epyc-9575f/README.md).

Two documentation traps matter:

- `docs/timing-policy.md` still contains the frozen v1 **best-of-five** rule. The live v2 manifests and reports use **median within each process and descriptive statistics across process medians**. Use the manifest and raw CSV as the authority.
- `a045446` and `807183f` differ in corpus membership, plan engine and timing harness. Their absolute times and ratios cannot be pooled. The old records are useful for cost, peak memory and failure analysis only. See the [revision warning](../../../recorder/a045446/README.md) and [deletion log](../../../recorder/DELETION-LOG.md).

## 2. Complete inventory of the current conditions and their intentions

“Current” below means the published v2 campaign unless a row explicitly names the memory scans or the revised L1/L2 design. A condition is not necessarily ideal; the last column records its known limitation.

### 2.1 Workload, comparison identity and timed boundary

| Condition | Intention | Limitation / cost |
|---|---|---|
| Every selected family runs; no silent case skipping | Preserve the declared corpus and prevent a cheaper or more favourable subset from masquerading as the suite | The slow tail is intentional. Current suites have 72 qc and 105 zq families per thread/process pass |
| Both `plan` and `tblis` at 1T and 4T | Per-case paired implementation comparison and a regression check that threading works | Two points do not measure a parallel-efficiency curve |
| The L2 thread ladder is separate: 1/2/4/8 on probes | Support an actual strong-scaling diagnostic without charging the full corpus | Adds a new cost that Topic 2 must include; 8T topology must be declared |
| Fixed dtype per current suite (`f64` / `c64`) | Prevent corpus, shape and dtype from changing together | Full-suite qc/zq ratios are not a dtype experiment |
| Contiguous column-major, `alpha=1`, `beta=0`, declared batch | Define one dense binary-contraction operation | Results do not cover other layouts, accumulation semantics or general tensor libraries |
| Current extent packages are fixed; revised L1 uses reference-system shapes | Make the workload identity reproducible; revised shapes come from QC rather than a memory-budget back-solve | Changing extents is a new campaign, not a cheaper timing policy |
| Inputs, layouts, plans, pools and provider handles are prepared before the clock; completion synchronisation is inside it | Measure warm steady-state execution with a live output | Excludes first-call planning, allocation and cold-data costs |
| `prepare_s` is retained for planning/descriptor work | Make the excluded preparation visible and permit a separate one-shot sensitivity calculation | It is not a full end-to-end wall-time ledger; the prepared and unprepared ratios answer different questions |
| TBLIS per-call analysis remains inside its call | Measure the API TBLIS actually exposes; do not invent a prepared TBLIS plan | The prepared `plan` versus unprepared TBLIS boundary is asymmetric and must be stated |
| Same deterministic operands across engines and repeats | Remove input values as a confounder | Repeated calls are not samples over operand values; a new fill is a separate experimental axis |
| Realized `(m,n,k)`, MAC, footprint/intensity, route and layout are recorded | Attribute a time difference to the intended quantity | A suite-level memory cap is not each case's cache regime |
| Planner-internal `TCBENCH_*` tuning is frozen/out of scope unless separately declared | Prevent an undeclared tuning search from changing the route or multiplying campaign cost | The selected route and blocking still belong in the evidence |
| Warm cache / pre-planned operation is the published regime | Answer the repeated-kernel question | Replacing it with cold or one-shot timing changes the claim rather than reducing its cost |

Sources: [qcbench README](../../tcontract-rs/benchmarks/benchmarks/qcbench/README.md), [zqcbench README](../../tcontract-rs/benchmarks/benchmarks/zqcbench/README.md), [timing implementation](../../tcontract-rs/benchmarks/benchmarks/tcbench/engines/run.rs), [timing-v1 boundary documentation that remains applicable](../../tcontract-benchmark/docs/timing-policy.md), and [L1/L2 conventions](README.md).

### 2.2 Host, placement, exclusivity and power

| Condition | Intention | Limitation / cost |
|---|---|---|
| One measurement at a time; no concurrent benchmark or build | Prevent self-inflicted contention | Running suites concurrently would save wall time but invalidate the comparison; independent physical hosts may run concurrently |
| A campaign lock serialises recording | Enforce the rule mechanically | It does not detect every unrelated process on a shared host |
| `taskset` on every process, including 1T | Prevent migration and make the measured location reproducible | “Pinned” alone does not specify physical core, CCX, socket or SMT policy |
| Published 1T uses CPU 0; 4T uses CPUs 0–3 in one 32 MiB L3/CCX domain | Keep cache locality and thread placement fixed | Other hosts and the 8T ladder need their own explicit topology |
| Primary hardware threads are used; SMT siblings are included in the idle check | Prevent hidden sharing of a physical core | SMT may remain enabled; disabling it requires administration and is unnecessary if siblings are idle |
| The observer/recorder is pinned outside every measured L3 domain (`8-63,72-127` on `ps`) | Keep the agent, recorder and reporting work out of the measured cache domain | This currently makes a single-L3 host unusable by the recorder, even when the whole host could otherwise be quiet |
| Observing-side and whole-machine activity checks run before build/verify | Fail before paying for a contaminated run | A preflight cannot guarantee future quiet |
| `pinned.sh` checks 3 s before and after, at most 5% busy, 3 attempts, 30 s waits | Reject a spoiled timing window; “idle” means this threshold, not literally zero activity | It sees endpoints only, not an interruption in the middle; a long failed post-check can discard hours |
| Whole-node exclusive allocation on shared measurement hosts | Remove other jobs' core, L3 and DRAM contention | This is the largest cost multiplier, especially when only 1 or 4 cores execute |
| Measured domains stay idle, not only the allocated logical CPUs | Catch another job sharing a CCX/L3 even when own-CPU counters look clean | The idle guard alone cannot make a shared node safe for DRAM-bound work |
| NUMA/L3 layout and core sets are recorded | Bound the claim to the measured topology | Multi-socket memory placement and spin/yield policy are not consistently controlled in the scratch scans; they must be explicit for the ladder |
| Scheduler binding leaves room for explicit `taskset` placement (`--cpu-bind=none` in the Slurm scans) | Prevent Slurm and the harness from fighting over the process mask | It is not a substitute for the subsequent explicit affinity and topology checks |
| Live CPU model, logical CPU count, SMT sibling sets and L3 sets are checked against the declared profile before recording | Detect a changed machine before paying for a run whose numbers no longer share a profile | The preflight cannot prove that the machine remains unchanged afterwards |
| Builds use a portable explicit ISA baseline or run on the target node; toolchain, flags and `target-cpu` are recorded | Avoid a newer login node producing an illegal-instruction binary and preserve build identity | TBLIS also needs its matching compiler/runtime (`glibc`/`libstdc++`) and exact loader path checked |
| Boost off on the reference host | Remove frequency-level changes between process starts and make absolute rates comparable; in the toolkit's motivating `cholesky` observation, boost-off reduced the process-median range from 40–73% to 1.5–5% | Boost off does not remove thermal, power or bandwidth variation |
| `performance` governor on every policy | Avoid low/power-saving frequency states | Governor and turbo are different controls; `performance` can still turbo |
| `--cpu-freq=Performance` plus scheduler Prolog where available | Ask the scheduler to apply the state without user `sudo` | Slurm's request is best-effort and can fail while the job continues |
| Actual boost, governor and `scaling_cur_freq` are recorded in the job/step | Verify rather than assume the requested state | Read on an owned CPU inside the step; historical `cpu0` readings outside the allocation were invalid |
| `FBENCH_ALLOW_BOOST=1` exists only as an explicit deviation | Permit diagnostic evidence where boost cannot be changed | It cannot be presented as equivalent to the boost-off reference policy |
| No login-node measurement; exclusive compute partition | Avoid shared interactive load and unsuitable resources | The old interactive bigmem login node was busy and power-uncontrolled |
| CPU model, ISA, OS, cache/NUMA, SMT and allocation are recorded | Prevent absolute rates from being compared across unlike hosts | A same-budget point on another machine is not a machine-performance scaling point |
| TBLIS configuration follows host capability (`skx` for AVX-512, `zen3` for AVX2) | Avoid comparing an AVX-512 plan against an unnecessarily weaker ISA baseline | `skx` on Zen5 is capability-matched, not Zen5-tuned; host and TBLIS build remain confounded |
| Memory request covers actual `A+B+2C` peak with headroom | Prevent OOM and avoid confusing declared cell bytes with process peak | qc is output-dominated and peaks near 2× budget; the zq binding reduction peaks near 1×; do not use one multiplier for both |
| 1T then 4T, and paired qc/zq steps adjacent in one window in the memory scans | Reduce drift between compared conditions | The exact order is not sacred; some resumed pairs occupied separate windows and are labelled weaker |

Sources: [campaign rules](../../tcontract-benchmark/AGENTS.md), [benchmark rules](../../tcontract-rs/benchmarks/AGENTS.md), [observer and power gates](../../campaign-toolkit/campaign_toolkit/record_run.py), [idle guard](../../tcontract-rs/benchmarks/scripts/idle_cpus.py), [published host profile](../../tcontract-benchmark/benchmarks/profiles.yaml), [memory pair script](../../../recorder/807183f/epyc-9575f/condition/run-pair.sh), [HPC2 frequency note](../../../docs/hpc2-slurm-cpu-frequency.md), and [recording failures](../../../docs/qcbench-500gib-hpc2-recording.md).

### 2.3 Priming, repetitions, order and statistic

| Condition | Intention | Limitation / cost |
|---|---|---|
| Time-based priming, currently 1500 ms per engine/case/process | Settle clock and execution state equally on both arms | A fixed call count biases arms with different call durations; fixed priming is charged even on tiny cases |
| 500 ms is not accepted for publication | A measured 2 ms case showed a 40% first-arm latency bias; 1500 ms removed it in that experiment | This validates 1500 ms for the measured cases, not every possible shorter adaptive scheme |
| Prime every arm for the same wall duration | Avoid giving one engine more warm work | For a call longer than 1500 ms, one full untimed call already satisfies the rule |
| Five chronological timed calls per engine/case/process | Estimate a central value and retain short-term scatter | These calls share process, thermal, frequency and cache state; they are not independent replicates |
| Two complete process sets (`--aa 2`) | Observe process-to-process variation and provide one complete plan/TBLIS rotation | Two starts give descriptive spread, not a reliable confidence interval |
| A new process start is an independent start (`--aa 2`, A/A) | Observe process-to-process variation | On a host showing the code-placement effect ([Topic 3](topic-3-transpose-heavy.md)), a relaunch without dropping the executable's cached pages stays on the same physical placement, so the two starts and the A/A can share a slow placement (§9) |
| Engine order rotates by one between process starts | Avoid always charging the first-position effect to `plan` | Position removal assumes a shared, start-invariant position effect |
| Median within each process | Avoid best-of hiding a slow or unsettled process | Reducing to one call removes the within-process unsettled-run diagnostic |
| Median of process medians and rotation-averaged log ratios for reporting | Give starts equal weight and avoid ratio-of-pooled-medians | Between-start spread can exceed the effect being read |
| Every chronological sample is retained | Permit retrospective policy checks and auditing | Existing files can evaluate fewer-call rules but cannot recreate missing independent starts |
| Combined between-start SD with a 5% floor for resolved/flagged comparisons | Avoid presenting differences within observed spread as findings | The 5% floor is a reporting convention, not proof of accuracy or a confidence interval |
| A/A or same-driver/same-grid checks | Detect priming and position artefacts where two labels ought to agree | This check must remain when priming is changed |
| Raw samples, spread and `N` accompany a result | Keep uncertainty visible | No p10/p90 or confidence interval should be inferred from five calls or two starts |

Sources: [current timing code](../../tcontract-rs/benchmarks/benchmarks/tcbench/engines/mod.rs), [recorder loop](../../campaign-toolkit/campaign_toolkit/record_run.py), [evidence validator](../../campaign-toolkit/campaign_toolkit/timing_evidence.py), [report statistics](../../campaign-toolkit/campaign_toolkit/report_run.py), and the current [qcbench report](../../tcontract-benchmark/data/v2-results/qcbench/epyc-9575f/qcbench/20261117T075019Z-pub-20261117-qcbench/report.md).

### 2.4 Correctness, evidence and reproducibility

| Condition | Intention | Limitation / cost |
|---|---|---|
| Correctness precedes every timing grid | Never pay for or publish a known-wrong result | Full-size verification repeats expensive contractions |
| Current `verify` checks the full corpus at every published thread budget | Cover planner, forced-packed and TBLIS paths at 1T and 4T | This is several full-size executions per case before timing |
| A known-value small fixture runs before corpus verification | Catch a basic provider/driver failure independently of the corpus | It does not independently validate every transcribed contraction |
| Timed runs also compare later engines with the first engine's full output | Keep a correctness check inside the measured path | The current check happens after the repeated calls, so wrong work can consume the whole timing budget |
| Full-output relative Frobenius error, normally `1e-10` for f64/c64 | Compare complete results across providers | A global norm can hide local errors; shared incorrect case metadata can agree across providers |
| Small independent naive/brute-force checks at reduced extents | Validate equation semantics independently of a fast provider | Reduced extents do not certify every large-shape resource/path behaviour; both layers are needed |
| Revised L1 verifies input hashes and pinned reference-output certificates before timing | Make real operands immutable and independently reproducible | A certificate still requires each implementation to execute; it does not make execution free |
| Library, harness and toolkit commits are clean and fetchable | Make a result traceable to source | Dirty scratch data must remain explicitly non-publication evidence |
| Binary SHA-256, feature set, corpus patch and source stability are checked | Prevent a worktree or binary from changing identity mid-run | The wrong-version `a045446` recordings show why this is a hard gate |
| TBLIS tag, commit, bundled BLIS, build configuration and `libtblis.so` hash are recorded | Pin the independent baseline | Rebuilding or replacing the prefix creates a different comparison |
| Exact thread budgets are set and read back; inherited vendor thread variables are removed | Prevent a nominal 1T/4T row from using a different pool | A flag without the observed budget is insufficient |
| Guards, censuses, raw CSVs, preparation data and failures are retained | Permit a run to be audited rather than trusted | Selectively retrying favourable cases is prohibited; complete paired evidence is required |
| Smoke runs and full-corpus preflight precede expensive runs | Catch harness, extent, link, case-count and memory errors before a long allocation | Smoke is not a measurement and cannot replace published repetitions |
| Peak RSS comes from in-step `/usr/bin/time -v`; Slurm `sacct` is a cross-check | Measure the benchmark process rather than the small `srun` client | `sacct` sampling under-reported some peaks |
| Per-tier semantics stay identical; Tier 2 is selected by memory, never runtime | Separate resource-heavy cases without hiding or shrinking them | A tier label cannot be changed by a smoke timing |

Sources: [verification/run code](../../tcontract-rs/benchmarks/benchmarks/tcbench/engines/run.rs), [recorder verification gate](../../campaign-toolkit/campaign_toolkit/record_run.py), [corpus acceptance](2.2-corpus-integration.md), [heavy-case rule](1.6-heavy-cases.md), and [112 GiB verification record](../../../recorder/a045446/epyc-9575f/112g/README.md).

### 2.5 Additional conditions introduced by the revised design

These are part of the cost envelope, not optional extras to discover after Topic 2 finishes.

| Condition | Claim it supports | Minimum that cannot be removed without changing that claim |
|---|---|---|
| Four log-spaced MAC points | Fixed-overhead and slope with a residual degree of freedom | Fewer than four would assume rather than check the fit |
| `v/o` points bracketing the reference aspect | Aspect response at fixed work | Realized extents and all unconstrained quantities must be recorded; aux-bearing confounds remain labelled |
| Paired fixed-MAC/fixed-footprint points | Separate footprint from work | A `mem` row without its `mac` pair is not reportable |
| Layout permutations, materialized outside timing | Layout/packing cost at fixed shape and values | Route changes must be recorded; only a few rank-appropriate probes and at most two rules each |
| Thread ladder on probes | Parallel efficiency per implementation | Identical actual work, values, layout and build at every `p`; core/CCX/socket placement, spin/yield policy, worker budget, SMT, governor and boost recorded |
| Same contraction in both dtypes at one shape | Isolate dtype from corpus and shape | Whole-suite real/complex comparisons are not a substitute |
| Real-versus-random check at the reference shape | Decide whether L1 and L2 can be compared there | Both value sources need the same repetition policy; other shapes remain `unverified` |
| Deterministic fill with per-tensor identity, scale, zeros and symmetry preserved | Prevent artificial operand differences and denormal slowdowns | Seed/distribution/FTZ/DAZ/rounding and subnormal evidence must be declared; denormals showed 75–150× slowdowns in an indicative GEMM |
| No default Cartesian product | Keep diagnostics affordable | Every requested diagnostic still needs its declared points and applicability/`n/a` rows |
| Published target around 30 min and probe scan around 5 min | Bound routine cost | Do not hide cases, reduce priming silently, or shrink the reference workload just to meet the number; revise the anchor/tier explicitly |

Sources: [L2 conditions](1.5-l2-condition-set.md), [control tests](3.2-control-tests.md), and the [controlled-experiment design](../../../docs/qcbench_controlled_experiments_plan.md).

## 3. Existing cost evidence

### 3.1 Published recordings: priming and timed calls

The following was computed offline from every raw `samples_ms` entry in the two current published runs. “Other” is wall time not decomposed by the existing artifacts: build, full verification, input creation, output clones/comparisons, guards and orchestration. It is a residual, not a measured verification-only number.

| Suite | Reported wall | Fixed priming | Timed samples | Priming + samples | Unallocated residual |
|---|---:|---:|---:|---:|---:|
| qcbench | ≈48 min | 14.40 min | 22.26 min | 36.66 min | ≈11.34 min |
| zqcbench | ≈2 h 33 | 21.00 min | 88.55 min | 109.55 min | ≈43.45 min |

The per-process charges are:

- qcbench: 144 engine rows × 1.5 s = 216 s priming; four files give 14.4 min.
- zqcbench: 210 engine rows × 1.5 s = 315 s priming; four files give 21.0 min.

Moving five calls to the **first three existing calls** would have saved 20% of timed-sample work: approximately **4.45 min qc** and **17.71 min zq**. It does not remove any priming or verification. Estimated whole-recording savings are therefore roughly 9% and 12%, not 40%.

Cost is concentrated enough to target verification and scheduling rather than treat every case equally:

- qc's largest timed-sample total is `ov_20/gamma.abcd`: 469.6 s across the two 1T process files; `ov_20/gamma.aibc` is another 191.2 s across those same two files.
- zq's `ov_03/krccsd.t2.vvvv` accounts for 737.3 s across the two 1T process files. The next several o³v³/o²v⁴ heads each cost about 250 s at 1T.

The wall-time figures come from the [real](../../../docs/tcontract-chem-real-benchmark-plan.md) and [complex](../../../docs/tcontract-chem-complex-benchmark-plan.md) recording plans. The phase totals come from the current raw CSVs linked above.

### 3.2 Memory scans: hosts and exclusive allocations dominate

For the retained `807183f` memory-scan artifacts, summing only final benchmark-process `time -v` elapsed values gives:

| Host | Final steps | Benchmark elapsed | Largest contributors | Allocation-weighted lower bound* |
|---|---:|---:|---|---:|
| `i64m512u` | 12 | 36.42 h | 128 GiB: 28.46 h; 64 GiB: 6.89 h | 2,331 CPU-h at 64 CPUs |
| `a128m512u` | 8 | 11.56 h | 64 GiB: 10.11 h | 1,480 CPU-h at 128 CPUs |
| `epyc-9575f` | 14 | 7.27 h | 64 GiB: 4.81 h; 112 GiB qc: 1.36 h | 931 CPU-h at 128 CPUs |
| **Total** | **34** | **55.26 h** | — | **4,742 CPU-h** |

\*This is `elapsed × requested CPUs`, not an invoice. It excludes queueing, builds, failed/cancelled attempts and all historical `a045446` work. Actual exclusive-node billing may differ. The old 500 GiB qc point alone took another 7 h 23 at 1T and 3 h 06 at 4T and is not included in this total.

Consequences:

- The memory scans already use one timed call; reducing their repetition count is not a meaningful saving.
- Their main avoidable costs are redundant hosts/sizes, whole-node time, duplicated full-size verification, wrong-version/build failures and whole-run retries.
- Full-size verification can be as important as timing. At the old 112 GiB qc point, 1T verification took 59:32 and the 4T verification was later cancelled before completion; those are `a045446` cost facts, not comparable performance numbers.
- A smoke/preflight failure is much cheaper than a wrong-version or post-guard failure after hours. Keep and automate those checks.

## 4. What the tensor-library papers actually support

The papers in `basic_tensor_contraction` do not define one universally correct protocol. They support matching the measurement to the claim.

| Source | Measurement method | Useful lesson for Topic 2 |
|---|---|---|
| Matthews, **TBLIS** (`1607.00291v4.pdf`, §9.1) | Repeated warm-cache runs and lowest time; threads pinned; practical peak measured with large MKL GEMM; whole suite run twice and second used to stabilise turbo; equivalent GEMM, shape sweeps and 1/12-core comparisons | Pinning and an equivalent GEMM/practical peak are useful. Turbo-on is valid only as a declared condition. Best-of is not a reason to discard our raw spreads |
| Springer & Bientinesi, **GETT/TCCG** (`TAPP.pdf`, §7) | SpeedStep and TurboBoost disabled; minimum of three with caches cleared between runs; naive-loop correctness; equivalent GEMM upper bound; performance profiles; controlled `k`/intensity sweep; model limits candidate search | Cold data is a different claim, not a cheaper substitute for our warm protocol. Controlled intensity and reference upper bounds are valuable; restricting candidates by evidence can save real cost |
| Huang et al., **Strassen TC** (`1704.03092v1.pdf`, §6) | Stable clock rates declared at 1 and 10 cores; hyper-threading disabled; `KMP_AFFINITY=compact` also keeps memory on the same socket; shape/permutation sweeps and model-guided implementation choice | Frequency must be declared per thread count, and memory locality belongs with affinity. The text does not justify copying a repetition count |
| Van Zee et al., **mixed BLIS** (`3402225.pdf`, §8) | Best of three; randomized column-major inputs; sequential/one-socket/two-socket scaling; SMT disabled on ThunderX2 but one logical thread per physical core enforced by affinity on Xeon; full 768 graphs in appendix, representative subset in main text | One thread per physical core can replace administrative SMT-off. Publish a small analysis set while retaining complete raw evidence |
| Brandejs et al., **TAPP standard** (`TCCG.pdf`, §5) | Interface/conformance work; comprehensive randomized benchmarks and Multi-TAPP are future work | It supplies no timing protocol to relax ours |
| **Beyond RPA thesis** (`qt8wg315rx.pdf`, §2.5.4) | Whole-application wall hours over molecular/basis benchmark sets on one 20-core workstation with an 80 GiB cap | Useful application-level cost/scaling context, not a kernel repetition or host-control method |

The strongest current protocol elements—raw chronological samples, process repeats, rotation and explicit spread—should not be downgraded merely because older papers report best-of-three.

## 5. Necessary, conditionally relaxable, and replaceable conditions

### 5.1 Keep for the same published claim

These are not on the cost-cutting table without changing the claim itself.

1. **Corpus and tier identity.** Every selected case, its reference shape, dtype, layout, semantics and tier remains. No silent shrinking or dropping.
2. **The timed boundary.** Warm prepared execution remains the published quantity. Add cold/one-shot as a separate diagnostic if wanted; never substitute it.
3. **Correctness before timing and complete evidence.** Input hashes, independent small-shape semantics, reference-output checks, censuses, raw samples, failures and complete provenance remain mandatory.
4. **Exact source/provider identity.** Revision, binary, features, TBLIS build and corpus declaration cannot change during a comparison.
5. **Sequential measurement and explicit effective thread budgets.** No same-host concurrent benchmark/build; no inherited ambient thread count.
6. **Placement and topology evidence.** Affinity, physical-core/SMT policy, CCX/socket and NUMA claims remain explicit. Affinity itself is cheap and should stay even on long runs.
7. **Settled execution state.** Some priming remains necessary. The open question is how it is achieved, not whether cold first calls are publishable as warm results.
8. **Independent process-level repeatability and complete engine rotation for the current published comparison.** One process cannot supply between-start spread or a two-engine rotation.
9. **A robust central statistic and raw spreads.** Median remains; best-of is not the replacement.
10. **A quiet measurement environment appropriate to the regime.** Whole-node exclusivity remains the default for shared-host DRAM/large-case and reference recordings.
11. **Frequency identity for absolute or cross-run rates.** The reference host remains boost-off/`performance`; turbo-on data is a different labelled condition.
12. **Diagnostic minima.** Four MAC points, matched attribution pairs, identical-work thread ladders and the real/random gate stay where their corresponding claims are published.
13. **No cross-policy or cross-revision silent comparisons.** A changed timing policy gets a version and a new official recording.

### 5.2 Candidates to relax or replace after a targeted equivalence test

| Current condition | Candidate | When it is admissible |
|---|---|---|
| Five timed calls | **Three timed calls, still median and both process starts** | All currently resolved conclusions stay resolved in the same direction; ratio and spread changes pass the predeclared margin; raw samples remain |
| 1500 ms priming independently on every arm | **Process-level clock settling plus short per-arm warm-up**, or an adaptive settling rule with a hard cap and fail-closed fallback | Same-driver/A-A and position checks pass; no first-arm bias; actual prime time/calls are recorded; an unsettled run is refused |
| Two complete full-size `verify` grids plus repeated timed calls | **Independent small-shape checks + full-size certificates + checking the first untimed output before the remaining prime/timed calls** | Every engine still produces a checked full-size output for every new binary/data/layout; 4T scheduling is tested independently; complete census remains |
| Whole-node exclusivity for every small case | **Exclusive/dedicated CCX with idle SMT siblings and a quiet observer for compute-bound small cases** | Only after same-window equivalence on the target regime; never infer DRAM safety from own-CPU idleness |
| At least two L3 domains, imposed by observer separation | **Single-L3 host under whole-host exclusivity and a minimal/sleeping observer** | A measured observer-overhead check passes; this is an implementation restriction, not a law of benchmarking |
| Boost-off everywhere | **Turbo-on allowed for adjacent, same-window paired ratios only** | The page is explicitly turbo-on; absolute rates and boost-off comparisons are forbidden; frequency/governor are recorded |
| Full corpus on every host and every memory budget | **One canonical full-corpus host + small discriminating probe sets on secondary hosts** | Only host-specific full claims are published; architecture claims use the cases that previously discriminated them |
| Full timing on extreme memory cases | **One execution for peak/failure evidence, with coarse timing explicitly descriptive** | The claim is memory/failure, not a confidence interval or timing-v2 row |
| One long process per whole corpus | **Checkpointed case chunks with continuous lightweight host observation and resumable manifests** | Rotation, complete evidence and no-selective-retry rules are preserved; only spoiled chunks are repeated |
| SMT disabled administratively | **SMT enabled but one primary thread per core and all siblings idle** | Sibling-aware guard and placement records pass |
| Exact qc-before-zq or 1T-before-4T order | **Counterbalanced order where drift is a concern** | Runs remain sequential and compared conditions adjacent; no concurrency |

Not candidates:

- best-of replacing median;
- one process or one timed call for published timing-v2;
- removing raw samples or between-start evidence;
- replacing warm with cold timing while retaining the warm claim;
- dropping slow cases or L2 points to meet a budget;
- a full host × size × layout × thread Cartesian product;
- a new 500 GiB run just to validate a cheaper protocol.

## 6. Retrospective repetition study already completed (zero new runs)

The current raw samples were replayed offline. For each cell, process medians and the current resolved rule were recomputed. “Resolved flip” means a cell changed resolved/unresolved status under the same 5%-floored rule.

| Replacement tested on saved data | qc: 144 cells | zq: 210 cells | Interpretation |
|---|---|---|---|
| Median of first 3 in each of 2 starts | 0 direction flips; 0 resolved flips; worst ratio movement 5.116% | 0 direction flips; 0 resolved flips; worst ratio movement 3.936% | **Promising candidate**, not yet independent proof |
| First call only in each of 2 starts | 0 direction/resolved flips in this replay; worst ratio movement 7.001% | 0 direction/resolved flips; worst movement 5.178% | Reject: removes within-process diagnostics and is supported only by this one replay |
| Best of all 5 | 0 direction/resolved flips; worst movement 5.170% | 0 direction flips; **1 resolved flip**; worst movement 3.969% | Reject as policy; hides slow/unsettled calls and saves nothing |
| Best of first 3 | 0 direction/resolved flips | 0 direction flips; **1 resolved flip** | Reject as policy |
| Only start 0 | 0 direction flips; worst ratio movement 11.175% | **1 direction flip**; worst movement 6.240% | Reject: no between-start spread or rotation |
| Only start 1 | 0 direction flips; worst movement 10.052% | **2 direction flips**; worst movement 6.655% | Reject for the same reason |

The retrospective three-sample result covers **354/354 cells** and **275/275 currently resolved cells** without losing a resolved verdict. This is stronger than intuition but still has three limits:

1. it is one campaign on one host;
2. the first three calls are a subset of the five that defined the baseline, not an independent candidate run;
3. preserving verdicts is not proof that the sampling distributions are equivalent.

There is also a deliberate warning against weakening the acceptance rule after seeing the data: under Stage 2's recommended **5% per-cell equivalence cap**, qc `ov_20/gradient.X` at **5.116% is already a retrospective miss**. Verdict preservation alone therefore does not pass every proposed gate. If an independent paired check confirms a miss above the predeclared cap, five calls stay; the cap must not be raised post hoc to admit three.

The cells with largest three-sample ratio movement name useful validation probes: qc `ov_20/gradient.X` (1T) and zq `ov_20/jk.response.coulomb.matrix` (4T). Add short, noisy, near-threshold, both-route and dominant-cost cases; do not validate only on the convenient small cells.

## 7. One-factor implementation and validation sequence

Do not change priming, repetition, verification and host scope in one experiment. Each candidate gets its own timing-policy version and acceptance record.

### Stage 0 — Add the missing cost ledger first

Record per `(case, engine, thread, process start)`:

- allocation, queue, build, verify, input creation, priming, timed calls, output comparison and report wall time;
- actual prime calls and prime duration, not only requested `prime_ms`;
- process peak and per-case logical footprint;
- measured/observer CPU sets, SMT siblings, CCX/socket/NUMA and memory placement;
- governor, boost and actual frequency samples at beginning/end and periodically for long runs;
- retry/discard reason and the cost of the discarded chunk;
- L1 versus each L2 control, so the new design is included in the total.

This belongs in the recorder/manifest and the harness's actual run output. The existing residual wall time cannot be allocated honestly without it.

### Stage 1 — Fixture-level correctness, no benchmark measurement

1. Permit the candidate repetition count and retain exact `N` per row; reject missing or inconsistent samples.
2. Record actual priming and timing phases.
3. If certificate reuse is tested, check the first untimed output and abort before further calls on mismatch.
4. Preserve complete rotation, coverage, census and applicability rows.
5. Test the report's resolved mask and ensure `unresolved` never becomes “no difference.”

Retain the preflight lessons from the failed paid runs before any long allocation:

- exact `HEAD`, allowed dirty files and corpus patch; binary newer than its corpus; expected family/engine row counts; a case filter can never silently select zero cases;
- exact TBLIS prefix/hash and `ldd` resolution, plus the required `glibc`/`libstdc++` runtime and loader path;
- Slurm and toolchain paths inside the compute step, not only in the login shell;
- actual allocated CPU mask, governor/boost read on an owned CPU, and memory request derived from `A+B+2C` with headroom;
- a one-family pipeline smoke on each new machine, and the full selected corpus at minimal repetitions before the official recording on each host, as required by [3.1](3.1-re-record.md).

Relevant implementation seams are the [harness timing function](../../tcontract-rs/benchmarks/benchmarks/tcbench/engines/mod.rs), [engine run path](../../tcontract-rs/benchmarks/benchmarks/tcbench/engines/run.rs), [recorder](../../campaign-toolkit/campaign_toolkit/record_run.py), [evidence validator](../../campaign-toolkit/campaign_toolkit/timing_evidence.py), and [report generator](../../campaign-toolkit/campaign_toolkit/report_run.py).

### Stage 2 — Repetition candidate only: 5 → 3

Use the same binary, operands, layout, provider, host, power state, CPU sets and 1500 ms priming. Current and candidate protocols run sequentially in counterbalanced order on a small but discriminating probe set.

Include:

- sub-20 µs dispatch-dominated and other short cases;
- a near-5%-effect / currently unresolved case;
- the retrospective outliers named above;
- each planner route and a memory-bound case;
- one dominant-cost case per suite, but no Tier-2 commissioning.

Predeclare the acceptance rule before looking at candidate results. Recommended default, aligned with the existing reporting convention:

1. correctness, coverage and provenance are unchanged;
2. every currently resolved effect remains resolved in the same direction, and no engine direction flips;
3. no per-cell ratio moves by more than 5%, and the suite's declared aggregate moves by less than 1 percentage point;
4. no new >5% between-start warning appears without being labelled `unresolved`;
5. end-to-end saving, including verification and added L2 work, is positive after amortised validation cost;
6. otherwise retain five calls and record the failed margin.

Do not use “not statistically significant” as equivalence. If the validation cannot resolve the required margin, the result is `unresolved`, and the current policy stays.

### Stage 3 — Priming candidate only

Freeze the repetition decision before testing this. Compare current 1500 ms per-arm priming against one alternative:

1. run an independent architecture-matched settling workload once per process until successive window medians are stable to a predeclared tolerance;
2. perform the required correctness check and a short warm call on each arm;
3. re-settle only after a declared idle gap or failed stability check;
4. cap the process and refuse/fall back to the current policy if stability is not reached.

Acceptance additionally requires:

- same-driver/same-grid rows agree within the current spread;
- no >5% position effect;
- first and later arms show no systematic bias across counterbalanced starts;
- actual settling time and calls are retained.

A shorter fixed time is not adopted by analogy. The records already show 500 ms failing and 1500 ms passing for the measured 2 ms case.

### Stage 4 — Verification reuse, with timing frozen

1. Keep independent naive/brute-force checks for every contraction at small extents.
2. Generate the L1 reference certificate once from the pinned reference implementation.
3. On each new binary, real-input bundle, dtype and layout, execute every published engine at full size and check its first untimed output before continuing.
4. Cover 4T scheduling and provider-thread behaviour at small extents; keep any full-size check required for a thread-dependent route or numerical order.
5. Emit the same complete verification census as today.

This removes duplicate executions, not correctness obligations. If the first output cannot be certified independently, keep the existing full `verify` path.

### Stage 5 — Host, exclusivity and scope decisions by claim

Make these as a separate decision table, not as a side effect of timing changes:

- **Host-specific full-corpus publication:** one canonical controlled host is enough.
- **ISA/architecture claim:** retain AVX2 and AVX-512 probe evidence with capability-matched TBLIS builds; do not compare absolute GF/s across hosts.
- **DRAM/shared-host claim:** retain whole-node exclusivity.
- **Small compute-bound secondary probe:** an isolated CCX may be tested as a replacement.
- **Peak-memory/failure claim:** one execution suffices; keep the scratch label and peak evidence.
- **500 GiB / Tier 2:** run only when its own resource/failure claim requires it and a host is explicitly approved.

Use existing discriminating results to choose secondary probes. For example, the c64 AVX2-versus-AVX-512 reversal is visible in the completed `i64m512u`/`a128m512u` records; repeating every family and every budget is unnecessary to watch that known signal.

### Stage 6 — Net-cost and adoption review

For each candidate compute:

```text
net_saving = (baseline_full_campaign_cost - candidate_full_campaign_cost)
             × declared_number_of_future_recordings
             - validation_cost
             - additional_L2_and_maintenance_cost
```

Include priming, timed calls, full verification, L2 conditions, thread ladder, layout variants, retries, exclusive CPU/node allocation and all intended hosts. Adopt only when the value is positive and all reliability gates pass. A candidate that saves five minutes per recording but needs another multi-host campaign to validate is rejected.

## 8. Provisional decision before the experiments

**Safe to do now, with no new measurements:**

- use the existing raw data and failed-run records first;
- preserve the published/smoke/memory-scan distinction;
- stop wrong-version and link/extent mistakes through preflight;
- checkpoint long jobs and make discarded chunks resumable without selective retries;
- restrict secondary-host work to declared discriminating probes;
- use one-execution peak/failure evidence instead of pretending it has timing uncertainty;
- keep the next paid allocation at zero until a claim and net-saving calculation exist.

**Most promising cheap changes, in order:**

1. five → three timed calls, with two starts and median retained;
2. process-level clock settling plus short per-arm warm-up;
3. fold full-size correctness into the first untimed execution while adding independent small-shape checks;
4. replace whole-node exclusivity only for validated small compute-bound probes;
5. reduce repeated full-corpus hosts/sizes to a canonical host plus discriminating probes.

**Must remain until evidence says otherwise:** current 1500 ms priming, two independent process sets, median/raw samples, correctness before timing, exact provenance, sequential execution, affinity/SMT/topology records, boost-off reference policy for absolute rates, whole-node exclusivity for shared DRAM/reference runs, and all corpus/diagnostic claims.

## 9. Code placement — a condition the inventory did not have (added 2026-12-15)

[Topic 3](topic-3-transpose-heavy.md) found on `ps` (EPYC 9575F, Zen 5) that the time of a `plan` row through the private GEMM's AVX-512 kernels follows the physical placement of the executable's pages: the fastest launches take 27–28 ms (turbo on) or 39 ms (boost off) and one to three launches in ten take 1.3–1.8× (up to 1.25× at boost off, job 430), with the same instructions, memory operations and checksum. The placement stays while the page cache keeps the pages, so the repetitions inside a process and an ordinary relaunch (the A/A, the `--aa 2` starts) stay on it; it is drawn again only when the executable's cached pages are dropped and read back. No current condition covers it: timing-v2 assumes two starts give two draws, which on such a host they do not. In the 2026-12-15 screen (two binaries × 10 placements, six cases at their base layout, rows `plan`/`packed`/`tblis`, 1T and 4T, turbo on, shared node) only `aqrs-pa-pqrs` `plan` 1T followed the canary row; the other 35 rows' variation over the run was a common time drift shared by every engine, not a placement response.

**Candidate: a placement gate, a small increment (proposed 2026-12-15; not implemented).** Before a process set of the recorder:

- drop the executable's cached pages (`posix_fadvise(DONTNEED)`) so that the next launch draws a new placement;
- launch the placement canary first — a row known to be placement-sensitive on the host (for the six-case `tcbench` screen, `aqrs-pa-pqrs` `plan` 1T) — and accept the placement only when the canary is within a declared ratio of its reference (job 430 accepted at 1.12× the fastest); otherwise drop and retry, recording every draw;
- run the timing process on the accepted placement without dropping again (the pages stay), and check the canary once more at the end that the placement did not change;
- record the canary values, the number of draws and whether the gate was used in the manifest; enable the gate only on a host that was screened positive first (`72×72×373248`, 40 independent launches, about two minutes; [Topic 3](topic-3-transpose-heavy.md), Measurement grid).

Cost: one canary call (under 2 s at 200 MiB) per process set and the retries (a slow canary was drawn in about one to three launches of ten). Open questions, to settle with the owner: where the gate lives (the recorder owns the retry loop and the manifest; the drop can be in the launcher `pinned.sh` or a wrapper); which row each suite declares as its canary; how a slow draw is recorded when the retries are exhausted; what changes for the other suites; and whether `--aa 2` and the A/A change at all under a gate.

---

← [3.3 The revised benchmark is officially published](3.3-official-publish.md) · [Work list](README.md) · [Topic 3 · Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md) →
