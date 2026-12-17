# `cases.csv` format — the corpus file the benchmark harness is built from

**Status:** normative spec for every binary-contraction corpus under
`corpus/resource/real_corpus/` and `corpus/resource/complex_corpus/`. It is
handed to the corpus builder/rechecker together with
[`corpus_check_runbook.md`](corpus_check_runbook.md), which says how to verify
a corpus against it. File paths in this file are written relative to the
repository root; bare fragments such as `<group>/<corpus>/…` and `_common/…`
name the layout inside a corpus directory.

**Why this file exists.** `cases.csv` is not documentation — it is the direct
input from which the benchmark harness is transcribed. In the real-orbital
benchmark, `qcbench/corpus.rs` in the `tcontract-rs` harness
copies from each row exactly: the case id (`name = <group>/<case_id>`), the
three index strings (`c`, `a`, `b` — i.e. the `equation` split), and the
letter→domain map (`doms` — i.e. `index_domains`), with extents resolved from
the domain names. Which rows are timed is decided by
[`selection_rules.md`](selection_rules.md); that rule is likewise reproducible
from `cases.csv` and the reference extents it declares: it reads each row's
`equation`, `index_domains` and, on a packed row, `pair_extents`. So
a wrong or drifting `cases.csv` becomes a wrong benchmark, silently.

**Reference material.**
`corpus/resource/real_corpus/general/rccsd_corpus/` is the one
corpus that already satisfies this spec exactly (its `cases.csv` passes the
runbook lint with zero findings, including strict header mode). Other real
corpora deviate in small ways (§9) — those deviations are history to be aware
of, **not** styles to copy. The complex corpus is expected to follow this
spec uniformly, because it will be built in one pass by one builder with one
shared builder module.

---

## 1. The corpus unit and the hard invariants

One corpus = one paper (or one tightly coupled paper set) = one directory
with `cases.csv`, `CORPUS.md`, `build_corpus.py`, `verify_paper_route.py`, and
`validation.json`. Cite canonical DOI/arXiv links in `CORPUS.md` and register
them in `paper_sources.json`. Optional local reference copies listed as
`local_pdf_paths` are gitignored and are never required by verification.
Each row of `cases.csv` is:

1. **One binary contraction.** `equation` is a literal two-operand einsum
   `<A>,<B>-><C>` over single-character labels, with fixed extents per index
   domain. Permutations of a term, linear combinations, >2-operand forms,
   denominator application, and packed/unpacked twins are **metadata**
   (`transform`, `also_equations`, `coefficient`), never extra rows.
2. **Executable as written.** `np.einsum(equation, A, B)` with operand
   shapes taken from `A_shape`/`B_shape` at any extents must succeed and
   produce shape `C_shape`. This is machine-checked (runbook step 3); it is
   the acceptance test for every column that describes the contraction,
   packed rows included (§6).
3. **Paper-sourced.** The row transcribes what the paper prints; the
   numerical verifier only certifies the transcription. Reference
   implementations never *select* the binaries.
4. **Shapes, equations, counts only.** No tensor data, no molecules, no
   dtype, no timings, no host names. (The benchmark dtype — f64 for the real
   corpus, c128 intended for the complex one — is a suite-declaration
   concern, not a CSV cell; nothing in the CSV depends on it.)

## 2. Canonical schema

One header line, columns in exactly this order. The trailing block is the
corpus's fixed extent-domain list (`ao`, `o`, `v`, `naux`, …), one
`<name>_exponent` column per declared extent domain, always in
the same order, always all present (zero filled). `g` is not a legal extent
domain — there is no `g_exponent` column (§3):

```
sequence,case_id,stage,source,source_detail,paper_term,equation,
A_indices,A_domains,A_shape,B_indices,B_domains,B_shape,
C_indices,C_domains,C_shape,summed_indices,summed_domains,index_domains,
coefficient,transform,domain,packed,packed_equation,pair_extents,
also_equations,macs,macs_exact,macs_ref,degree,<extents...>_exponent
```

(all on one line; wrapped here for readability). This is byte-for-byte the
header of `rccsd_corpus/cases.csv` with `ao,o,v,naux` as the extent block.
Every column is always present in every corpus — optional information is an
empty cell, not a dropped column. The file is written by the corpus's
`build_corpus.py` (via a shared builder module) and never hand-edited
(§5).

### Column reference

| Column | Filled | Contents |
|---|---|---|
| `sequence` | always | 1..N row number in the corpus's formal-scaling order (§5). |
| `case_id` | always | Unique, stable id. Lowercase letters, digits, `.`, `_`. **No `/`** — harness family ids are `<group>/<case_id>`. Renaming an id strands harness pins; don't. Ids read `<stage>.<term>[.<qualifier>]`, and the `<term>` token follows the cross-corpus vocabulary (§2.1): the same physical quantity keeps the same token in every corpus. |
| `stage` | always | Short token for the paper's pipeline stage (`t2`, `h`, `jk`, `response`, `intermediate`, `T2`, …). The vocabulary is free but must be listed in `CORPUS.md`. |
| `source` | always | Citation key + locator, e.g. `SJS1988 Table II`, `HPTB2004(36)`. Keys resolve to the paper(s) named in `CORPUS.md`. |
| `source_detail` | optional | Finer locator: the term/line within the source, or a note like "packed pair indices". |
| `paper_term` | always | The printed term itself, in the paper's own notation (one term — a group of terms lowered through an intermediate gets one row per binary with the grouping explained in `transform`/`source_detail`). |
| `equation` | always | The executable einsum. Labels are single characters; no ellipsis, no broadcasting. Output may be empty (full contraction to a scalar): then `C_indices` is empty and `C_domains`/`C_shape` read `scalar`. |
| `A_indices` `A_domains` `A_shape` | always | Operand-1 labels as they appear in `equation`; per-label `c:domain` map; comma-joined domain list. |
| `B_indices` `B_domains` `B_shape` | always | Same for operand 2. |
| `C_indices` `C_domains` `C_shape` | always | Same for the output (`scalar` when empty). |
| `summed_indices` `summed_domains` | always | The contracted labels: those occurring in both operands and not in the output. Derived, not authored. |
| `index_domains` | always | `c:domain` for every label of A, B, C in first-appearance order (A, then B, then C). **This column is the source of truth** for the harness's `doms` map — the harness reads domains, never letter case or position. |
| `coefficient` | always | The scalar multiplying this binary in the paper's assembly (§7). |
| `transform` | optional | Free text: everything the caller does around the einsum (§7). |
| `domain` | packed rows | Per-letter packing order rule, `P=a>b; Q=x>y; R=u>v`. Empty for dense rows; compound roots state their rule inside `packed` instead (e.g. the s3root row). |
| `packed` | packed rows | The packing definition: which labels are pair roots/syms, `P=root(a,b), Q=root(x,y), …`. Non-empty **iff** the row is packed. |
| `packed_equation` | packed rows (req.) | The readable named form: `bA[P,Q], tauA[R,P] -> A[R,Q]`. On dense rows it may carry a readable alias (`ccsd_gradient` style); empty is the default. |
| `pair_extents` | packed rows | Per-letter extent formulas: `P=v(v-1)/2, Q=v(v-1)/2, R=o(o-1)/2`. Non-empty iff `packed` is (an `—` dash counts as empty). |
| `also_equations` | optional | Alternate executable einsums, `\|`-separated, each with `->`: the dense literal of a packed row, the permuted twin, the expanded pieces of a grouped row. |
| `macs` | always | Formal MAC-count monomial over domain names (§4). |
| `macs_exact` | packed rows (req.) | `macs` with the packed domains spelled out: `(v(v-1)/2)^2*(o(o-1)/2)`. Recommended everywhere. |
| `macs_ref` | req. when resolvable | The exact integer MAC count at the corpus's reference extents (the `dimensions` recorded in `validation.json`, e.g. o=5, v=19 → `292410`). |
| `degree` | always | Total formal degree = sum of the base-domain exponents (§4). |
| `<extents...>_exponent` | always | One column per declared extent domain, base-domain power per row (§4). |

### 2.1 Cross-corpus term vocabulary (same physical term ⇒ same token)

The case id is the only name a contraction keeps once it is in a benchmark:
family ids, census tables, selection notes, and published pages all reuse
it, and nothing else records that two corpora compute *the same physical
quantity*. So the `<term>` token is a project-wide register, not a per-corpus
choice — two corpora computing the same quantity (possibly in a different
basis or factorization, hence with **different** equations) use the same
token, and the paper's own symbol (`J`, `K`, `σ`) lives in
`paper_term`/`source`, never in the id:

| Quantity | Canonical token | Existing ids (status) |
|---|---|---|
| Coulomb kernel/build (papers' `J`) | `coulomb` | complex `response.coulomb.matrix`, `coulomb.*` — conforming; real `ri_jk_response` `J.fit`, `J.matrix` — **frozen** (transcribed into the merged qcbench harness) |
| Exchange kernel/build (papers' `K`) | `exchange` | complex `response.exchange.matrix`, `exchange.*` — conforming; real `K.aux`, `K.matrix` — **frozen** (in the harness) |
| EOM σ vectors | `sigma0/1/2`, `sigma.*` | both corpora aligned |
| amplitudes | `t1.*`, `t2.*` | aligned |
| two-particle density | `gamma.*` | real `ccsd_gradient` |
| RI/CD fitting, AO→MO transform | `df.*`, `ao.*` | real `df.factor`; complex `cd_ri_ao2mo` (single canonical home for the shared transform) |

Rules:

- New or rechecked corpora use the canonical token. Ids already transcribed
  into a harness (`K.aux`, `K.matrix`, `J.*` in the real qcbench) are
  grandfathered as aliases — renaming strands pins — and their `CORPUS.md`
  records the equivalence (`J` ≡ `coulomb`, `K` ≡ `exchange`).
- The stage prefix and qualifier are free (`response.`, `gradient.`,
  `.matrix`, `.aux`); the constraint is on the term token only.
- Sameness is at the *term* level: `response.coulomb.matrix` (AO/spinor,
  dense `ao^4` route, Desmarais 2021) and the real `J.matrix` (MO RI route,
  Neese–Olbrich 2002) are the same Coulomb response kernel in different
  bases. The alias line states that pairing; it does **not** make the rows
  duplicates — equations, `macs`, and selection stay per corpus.

## 3. Index domains

A domain is a named extent. A corpus declares its extent block once
(`build_corpus.py`'s `extents` tuple) and `CORPUS.md` documents each domain.
The standard vocabulary:

- `o`, `v` — occupied / virtual orbital counts. Which orbital basis they
  count is the corpus's orbital family (see the extent-relation rule below):
  spatial MOs, or complex spinors.
- `ao` — atomic-orbital count: always the **spatial (scalar) AO basis**.
  Never the spinor-AO basis — a letter running over the 2-component AO
  (spinor) basis rides `nso`, not `ao`. The scalar basis's angular space is
  part of the corpus declaration when Cartesian and spherical counts differ.
- `nso` — spinor-AO basis count. Its standard row-domain map is the **affine
  domain** `nso = 2*ao`: like a packed pair it is not in the extent block (no
  `nso_exponent` column), a letter of domain `nso` counts as its base domain
  `ao` to the first power in `degree`/`*_exponent`, and `macs` keeps the `nso`
  name. Declared once per corpus (the §6.4 declaration discipline) whenever a
  corpus's rows carry both spatial-AO and spinor-AO letters. Precedent:
  `complex_ri_ghf_gks`, whose Coulomb rows contract the real spatial
  three-center integrals (`ao`) while its density/exchange/energy rows run
  over the spinor-AO basis (`nso`) — the same letters meaning different bases
  per row, told apart only by that row's `index_domains`. The affine shortcut
  is valid when `ao` is the spherical scalar basis underlying the spinors. A
  corpus whose AO-labelled rows use a different scalar integral space declares
  `nso` independently instead of inferring it from that `ao`. The X2CAMF
  reference is the precedent: `nso=352` from 176 spherical functions, while
  its Cholesky `ao=185` is Cartesian; its rows do not use the `nso` domain.
- `naux` — auxiliary (RI/DF/CD) dimension. The flavor — fitted auxiliary
  basis vs. Cholesky rank — is physics the `CORPUS.md` names explicitly; it
  never changes the column or its counting.
- `nk` — crystal-momentum (k-point mesh) dimension in periodic corpora, extent
  `Nk` (`nk = 27` for the 3×3×3 diamond reference). Under the **conserved-sector
  algebraic-reuse rule (Rule 2A)**, a periodic corpus first factors out its
  minimal conserved momentum channel (transfer momentum `q` or pair momentum
  `Q`) as call metadata so no `kconserv` indirection or structural zero enters
  the einsum; any remaining direct momentum index whose GEMM role is
  **contracted (`K`)** or **operand-reusing free (`M`/`N`)** — and whose
  multi-k operand is realized by the route — enters `equation` with domain `nk`
  (labels `r,s,t` by convention) and an `nk_exponent` column in the extent
  block. Pure-batch (`B`) momentum indices and conserved channel/outer momenta
  remain call metadata.
- `g` — **forbidden.** No corpus declares a `g` domain and no `cases.csv`
  carries a `g_exponent` column. The letter was historically used for two
  different things, and both now have a canonical home: momentum indices that
  enter a contraction use the explicit `nk` domain above (while outer/channel
  and pure-batch momentum loops remain call metadata entering only through
  `coefficient` normalization monomials, call-multiplicity tables, and
  `CORPUS.md`), and general-MO indices ride `ao`, which is exact for the
  full-MO routes (`nmo = o+v = nao` per k point — the `cd_ri_ao2mo_corpus`
  and G0W0 precedents). Do not revive `g`.
- `component` — fixed extent 3 (Cartesian spin–orbit/response components).
  Special: it appears in shapes but is **excluded** from `macs`, `degree`, and
  the exponent columns — it is a fixed-size tag, not a scaling dimension.
- Packed pair domains (§6): `oroot` `osym` `vroot` `vsym` `ao_root`, plus
  corpus-declared compound roots.

**Extent relations (orbital families).** The relation between the AO/spinor
space and the MO domains is corpus-level metadata with two family forms, and
every `CORPUS.md` states which one its corpus is in (an "Extent relation"
line in its index/extent section):

- **spatial (non-spinor) family:** `ao = o + v` — the MO basis spans the AO
  basis; `o`/`v` count spatial MOs.
- **spinor (two-component) family:** `o + v = nso` — `o`/`v` count complex
  spinors spanning the spinor space `nso` (a corpus whose rows never use `v`
  still states the relation; the unused domain is the remainder
  `v = nso - o`). When the spinors come directly from the spherical scalar AO
  basis, the standard affine map gives `nso = 2*ao` and hence
  `o + v = 2*ao`. That equality is a special case, not the family invariant:
  at the DIRAC X2CAMF reference, `nso=352` comes from 176 spherical functions
  while the Cholesky rows' `ao=185` is the separate Cartesian integral space.

One corpus, one family. The relation is a scaling identity, not an extent
column — no row's `macs`/`degree` changes with it — but every consumer that
resolves extents from domain names (the lint's executability pass at
verification extents, a harness sizing cells from o/v/ao/naux ratios) needs
it, so the `CORPUS.md` statement is mandatory and the verifier's `dimensions`
must agree with it at the declared verification system. The selected benchmark
reference separately records any Cartesian/spherical split. A spinor corpus
records its spinor `o`/`v` (and `nso` where the domain is declared), never the
spatial halves. Doubling an extent silently is forbidden — a spinor-sized basis
is expressed by the `nso` domain, never by mentally reading `ao` as `2*ao`.

Letters are assigned per corpus by convention (`i,j,k,l,m,n` occupied;
`a,b,c,d,e,f` virtual; `u,v,x,y` external; `P,Q` auxiliary; `r,s,t` k-points
of domain `nk`; `x,y` sometimes components) — but **conventions are documentation, not
semantics**: any letter may carry any domain, `index_domains` is what counts,
and uppercase is *not* reserved for packed labels (the complex
`cd_ri_ao2mo_corpus` uses `P` for `naux`, while `rccsd_corpus` uses `P,Q,R`
for pair roots).

### 3.1 One call of a Rule 2A row: where its operands are declared

`cases.csv` describes a row as a binary: its equation, its index domains,
its coefficient. It does not say how a periodic route builds one call's two
operands from the quantities it holds — which block of which tensor, gathered
at which k-points. For the rows that have a recording at the reference extents
the recording is that statement. For the 14 `pbc_rccsd` and `pbc_rccsd_t`
rows, which have none at any extent of their Rule 2A equations, the statement
is made once, in `corpus/seed_generator/registry.py` (`REALIZATIONS`), and
carried by the seed manifest as `rows[].realization`:

- each parent tensor carries every momentum axis the route indexes its
  quantity by (domain `nk`, labels `r,s,t`) before its block axes;
- a row's realization names the call's metadata (a channel such as `q`, or a
  (T) momentum sextuple) and, per operand, the parent, an index expression per
  momentum axis — an operand label, a metadata name, the Gamma point, or
  `K(a, b, c)` for the route's `kconserv[a, b, c]` on the reference mesh
  (derived from the manifest's `momentum.mesh` by `momentum.py`; the table is
  never stored) — the operand's labels on the parent's
  block axes, and whether the route conjugates the block;
- the calls the route makes around it are counted by the selection (`calls`)
  and are never an axis of a tensor.

**One row is one call: the canonical recorded site.** A recording may hold
several parallel call sites of the same equation (the same binary at different
outer-loop momenta or call numbers). The row's executable call is the
lexicographically smallest recorded site tag; the other sites are
`retired_sites` provenance with their recording and the reason, never active
`recording.sites`, tensors, anchor files or generation work. (The row
records these paragraphs name — `canonical_call`, `retired_sites`, `calls`,
`unrecorded_sites`, `recording` — are fields of
`zqcbench_seed_provenance.json:rows`; the runtime manifest carries the
resolved call only.) The three multi-site rows and their choices are
`pbc_r_ri_gdf_hf_corpus/exchange.matrix` (`k0`, with `k1` retired),
`pbc_r_ri_bse_corpus/response.static` (`call001`, with `call002` retired) and
`pbc_r_ri_bse_corpus/screened.left` (`k0`, with `k1` retired).
`zqcbench_seed_provenance.json:rows[].canonical_call.external_momentum` says
what the call's outer momentum is, read off the recordings rather than
assumed:
`not_applicable` (a molecular row, a site-less row, or a periodic binary
called once over the whole array), `recorded_site_tag` (the tag carries the
k-point indices, as `k0` and `k0-1` do), `recorded_kptij` (the recording's
`kptij` carries them and the tag is only a call number, as for the GW
`sigma.contract` and `sigma.green`), `unknown_fixed_representative` (a call
made several times whose momentum nothing records: `response.static`, whose
recorder kept neither site's q index, and the GW `screened.left`; no value is
claimed), or `realization_metadata` (a Rule 2A row). The `k0` choices are
fixed recorded tags, not newly inferred physics, and the retired sites did
not distribute like them (plan 1.4, limitations). The provenance artifact's
`rows[].calls` and `rows[].unrecorded_sites` remain the application's
outer-loop provenance: they say how often the route makes the call and are
never enumerated by generation, verify or run. The six
alternate tensors (`periodic:p_iu@k1`, `periodic:k_matrix@k1`,
`periodic:mo3c_ov@call002`, `periodic:mo3c_vo@call002`,
`periodic:polarizability@call002`, `periodic:epsilon_inv@k1`) are retired from
the active registry; their raw recordings are not deleted. This changes the
seed manifest from 127 tensors, 46 anchor-bundle files and 225,942,512 bytes to
121 tensors, 37 files and 159,054,256 bytes. Earlier gate and smoke results were
run on the old manifest and do not cover this changed contract.

`verify_call_realizations.py` checks every realization against the fork's
routes, call by call, at small extents, and `build_manifest.py` builds the
manifest only from a record that passed. A row may state its call sites this
way and still be never planned or generated (status `plan_only`): the two
tier-2 rows are, and their statements are checked the same way. Plan 1.4
(*The seed and scope package for zqcbench*) has the checks and what they do
not show.

**Runtime manifest and provenance (2026-12-16).** `build_manifest.py` writes
two files from one build. `zqcbench_seed_manifest.json` (schema
`zqcbench-seed-manifest/2`) is the only per-corpus case/tensor artifact a run
reads: the systems' extents, every tensor's index domains (labels and extents
derive from them; the two side files without domains carry labels and
extents), the storage dtype where a recording states it, the generator's
inputs (`zero_frac`, `im_frac`, `exactly_real`, `abs_quantiles_log2`), every
row's equation, index domains, tier, concrete operand tensors and views and
Rule 2A realization, and the reference mesh (`domain`, `nk`, `mesh`,
`gamma_index`), from which `momentum.py` derives kconserv. It holds no prose,
no recording, no anchor and no number that can be derived: a row's operand
bytes, footprint, peak and GEMM sides are derived (`derive.py`) and checked
against the selection. The generator's normative constants — quantile levels,
denormal floor, Philox multipliers, Weyl constants, rounds, stream label,
generator id — are `generator_contract.json`'s, read by Python and by the
Rust port from the same bytes. `zqcbench_seed_provenance.json`
(`zqcbench-seed-provenance/1`) is the evidence: the policies, the citation,
the evidence files and recordings, the systems' recorded flags, every tensor's
full scope table and provenance, every row's selection numbers, recording
sites and status, canonical-call choice and outer momentum, retired and
unrecorded sites, notes, anchor record and full realization, the anchor
index's summary and a coverage block the builder derives from the rows and
tensors; it names the runtime manifest's SHA-256. The anchor files themselves
are `corpus/anchor_bundle/index.json`, written and checked by
`corpus/anchor_bundle/build.py` (the same 37 files, 159,054,256 bytes):
external statistical and validation evidence that no run reads. Until this
date one manifest carried both halves. A row may state its call sites this
way and still be never planned or generated (status `plan_only`): the two
tier-2 rows are, and their statements are checked the same way. Plan 1.4
(*The seed and scope package for zqcbench*) has the checks and what they do
not show.

**Delta-only provenance and the record binding (2026-12-17).**
`zqcbench_seed_provenance.json` is reduced to the evidence the runtime
manifest does not carry: the policies, the citation, the denormal policy,
the evidence files and recordings with the systems' recorded flags, the
reference mesh's lattice and the record check that accepted it, every
tensor's scope provenance (and a side file's recorded shape), every row's
entry reason, outer call count, recording sites and status, canonical-call
choice and outer momentum, retired and unrecorded sites, note and anchor
record, and the bindings to the runtime manifest (file, schema, SHA-256),
`generator_contract.json` and `corpus/anchor_bundle/index.json`. The full
scope tables, the rows' selection numbers and full realizations, the anchor
index's summary and the derived coverage block are gone: the checks join the
two artifacts by row and tensor name, derive every number (`derive.py`)
against the selection and recompute the coverage
(`build_manifest.coverage_of`) from the pair whenever they report it
(17,874 → 6,736 lines). The runtime manifest now binds the executable Rule
2A contract to the record that accepted it (`momentum.record`:
`call_realizations.json`, its schema and SHA-256) — a run that realizes a
call may check its record, and nothing else of the evidence is needed to
run.

## 4. The counted columns (`macs`, `degree`, `*_exponent`)

All three are derived from the label→domain map, under three rules:

- **`component` never counts.**
- **A packed pair letter counts as its base domain squared** (`vroot` →
  `v^2`), and `macs` keeps the packed name while `degree`/exponents use the
  base powers.
- **An affine-domain letter counts as its base domain to the declared
  power** (`nso` → `ao^1`), and `macs` keeps the affine name; `nso` never
  gets an `nso_exponent` column and never counts in `degree` under its own
  name.

Worked example — `rccsd_corpus` `b_tau.A`, `equation=PQ,RP->RQ`,
`P,Q:vroot; R:oroot`:

```
macs           = vroot^2*oroot          (canonical order: dense extents in
                                         extent-block order, then packed
                                         domains in first-appearance order)
v_exponent     = 4        (two vroot letters × 2)
o_exponent     = 2        (one oroot letter × 2)
degree         = 6
macs_exact     = (v(v-1)/2)^2*(o(o-1)/2)
macs_ref       = 292410   (= 171²·10 at o=5, v=19)
```

Dense rows: `macs = o^3*v^3`, `degree = 6`, `o_exponent=3`, `v_exponent=3`.
A monomial `1` (all letters `component` or no scaling letters) is legal.

## 5. Ordering (`sequence`) and generation

- The `sequence` order is the corpus's **formal-scaling order**, produced by
  the shared builder module's sort key: `degree` desc, then `o_exponent`
  asc, then `naux_exponent` desc, then `ao_exponent` desc, then `case_id`
  asc. (Equivalent to the plan's wording "degree desc → o asc → naux desc →
  v desc → case_id" for the pure-o/v corpora; any corpus-specific extension
  is stated in that corpus's `CORPUS.md`.) The selection rule
  ([`selection_rules.md`](selection_rules.md) §3.5) uses this order only to
  break ties between rows of equal cost; no row is selected by its rung.
- `cases.csv` is **always written by `build_corpus.py`**, after
  `verify_paper_route.py` has passed (verify first, build second). The build
  script's AST coverage check must still pass: every literal einsum in the
  verified paper route is covered by exactly one row (or a declared
  `also_equations` alias), with genuinely optimized/packed forms declared as
  extras. Hand-edits to the CSV are forbidden — they drift out of coverage
  on the next rebuild.
- One shared builder module per corpus group, in that group's `_common/`
  (`corpus/resource/real_corpus/general/_common/binary_case.py`,
  `corpus/resource/real_corpus/ri_df/_common/binary_case.py`,
  `corpus/resource/complex_corpus/general/_common/binary_case.py`,
  `corpus/resource/complex_corpus/ri_cd/_common/binary_case.py`) so every
  corpus of the group has literally the same schema and derivation code.
  `_common/` also holds the group's shared fixtures and paper modules, never a
  single-corpus module. The complex groups' modules are the canonical
  rccsd-grade port (packed-domain support, `source_detail`,
  `macs_exact`/`macs_ref`, reference extents, plus the `nso` affine map and
  `reference_dims`); the 2026-11-15 recheck pass upgraded them and rebuilt
  all eleven complex corpora, which are now schema-identical.
  All four groups are on the canonical module; the 2026-11-23 pass moved
  `ea_eomrccsd_corpus` and `ip_eomrccsd_corpus` off the pre-packing variant,
  which rebuilt their `cases.csv` with the seven canonical columns added and
  every existing value unchanged.

## 6. Packed rows (triangular pair indices)

Packing is the paper's trick of storing a symmetric pair of indices
(`a>b` roots, `a>=b` syms) as one index with a triangular extent. It is
*storage*, and it is allowed into a row only under all of the following.

### 6.1 When a row may be packed

**Pack exactly when the paper's own algorithm stores/contracts on the packed
domain** — i.e. when the packed form is what a production code would
actually execute. Real precedents: the SJS-1988 S/A steps of Eqs. (30)/(32)
(`b_tau.S`, `b_tau.A` rows), the Salter-1989 Table-III density contraction
(`gamma.abcd`), the (T) root-energy contraction (`T.energy.root`).

**Never invent packing.** If the paper's quantity is dense, the row stays
dense even when a triangular layout would save memory: the benchmark times
contractions, not caller-side layout choices (this is exactly why
`ri_rhf_gradient`'s `gradient.X` was de-packed on 2026-11-10).

**The row is the paper's computational form; the twin form is metadata.**
A packed row records its dense literal in `also_equations` (and vice versa a
dense row may record a paper-printed packed form there).

### 6.2 The einsum-expressibility rule (hard)

For a packed row, `equation` must still be the literal einsum on the packed
operands: every packed letter behaves as an ordinary free label with a
definite extent. The acceptance test of §1.2 applies unchanged —
`np.einsum(equation, A, B)` on packed-shaped operands yields the packed
output, with no extra semantics.

Concretely, per output/operand:

- **Packing the output is legal exactly when the paper stores the result on
  the pair index.** `gamma.abcd` is the exemplar: `PC,AC->PA` writes
  `Gamma[P,A]` over `ao_root × vroot` directly — the einsum produces the
  packed array, nothing is extracted or scattered afterwards.
- **Illegal: triangle extraction.** A dense contraction claimed to produce
  only the `a>b` block of a dense output (e.g. `ab,cb->ac` "stored as
  `vroot`"). No einsum writes a triangle; either all three tensors are
  genuinely on packed indices (`gamma.abcd` style), or the row is dense.
  Packing only the output of dense operands is this pattern in disguise.
- **Illegal: weights inside the contraction.** If packing needs the paper's
  pair weights (`w=2` for `a>b`, `w=1` for `a=b`, the `sqrt(w)`/`sqrt(2)`
  scaling of Eqs. (30)/(32)) applied while forming the result, they are
  folded into the **operands beforehand** and recorded in `transform`; the
  contraction itself stays a plain GEMM. A packing that would need
  per-element weight tensors inside the contraction is not a plain binary
  contraction.
- **Illegal: post-contraction symmetrization/expansion inside the row.**
  When the paper recovers the full tensor from the packed result by symmetry
  relations (Eq. 31's S-relations) or expansion (Eq. 33's A-expansion), that
  assembly is `transform`/`source_detail` text; the row is the packed GEMM
  itself. Conversely, a row that *needs* such an assembly to make its
  `equation` true is wrong.
- **Illegal: indirect/scatter addressing.** An "index" that is really a
  lookup into a dense tensor (gather/scatter packing) is not an extent; such
  a term is not a plain binary contraction and does not become a row.

If a paper quantity cannot be expressed as one such packed einsum, record it
dense and put the packed story in `also_equations` + `transform` — or leave
it out of the corpus and document why in `CORPUS.md`.

### 6.3 Mandatory metadata on packed rows

`packed`, `packed_equation`, `pair_extents` are filled together (and
`domain` whenever a simple per-letter `P=a>b` rule exists), plus
`macs_exact` and `macs_ref` (the packed monomial is exact, so print it).
Dense rows leave `packed` and `pair_extents` empty, and `packed_equation`
empty unless it serves as the row's readable alias (§2). Extent formulas
use the corpus's domain variables, e.g. `P=v(v-1)/2`, `R=o(o-1)/2`.

### 6.4 Declaring a new packed domain

The standard map is `oroot o(o-1)/2`, `osym o(o+1)/2`, `vroot v(v-1)/2`,
`vsym v(v+1)/2`, `ao_root ao(ao-1)/2` (each = base domain squared in the
exponent counts). A complex corpus needing a new one (e.g. a k-pair root)
declares it **once**: name, base domain(s), base-exponent contribution,
extent formula, ordering rule — in the shared builder module (so counting
stays automatic), in `CORPUS.md`, and via `pair_extents` on every row using
it. Compound roots over compound pairs (like `rccsd_t`'s
`s3root = ov(ov+1)(ov+2)/6`, base exponents o³v³) are the accepted precedent
for one-off declarations; their exponent counts are hand-declared in the row
and the lint skips recomputation for them. Affine domains follow the same
once-per-corpus declaration: the standard map is `nso = 2*ao` (base `ao`,
base exponent 1, §3); a corpus needing a different multiple declares it the
same way — name, base domain, base-exponent contribution, extent formula —
in the shared builder module, in `CORPUS.md`, and the lint carries the map.

## 7. `coefficient` and `transform`

- **`coefficient`** is the scalar multiplying this binary in the paper's
  assembly: a signed rational (`+1`, `-1/2`, `+2`), or a paper-printed
  normalization monomial over the k-extent (`+1/Nk^3`, `+1/(2Nk)`,
  `-1/(pi*Nk)`) — anything that evaluates to a number given the declared
  extents. A symbol that depends on a free index (`+a_x`) or on physics
  constants written out (`alpha^2*gprime/4`, `alpha^(S/T)`) is a deviation:
  normalize it away (fold into `transform`/`paper_term`) or, if the paper
  genuinely prints it per-term, keep it and justify it explicitly in
  `CORPUS.md`; the lint flags either way so the recheck decides once,
  corpus-wide.
- **`transform`** carries every non-contraction move the caller makes:
  index permutations (`Apply P(ia,jb)`), transposes/reorderings, **complex
  conjugation** (`A=GDF(k1,k2); B=C_virt(k1).conj()`), operand-side
  weight folding for packing, diagonal extraction, orbital-energy
  denominators, k-point phase/normalization handling, "formed first"
  groupings of parenthesized sums. If a paper term only becomes binary
  after such a move, the move is described here and `equation` is the
  resulting plain einsum.

## 8. Complex-corpus specifics

The CSV itself is dtype-blind (§1.4); complexness shows up only as:

- **Domains**: `component` (fixed 3, excluded from counts), `nso`
  (spinor-AO domain with standard affine map `2*ao`, counting as `ao^1` — §3),
  and `nk` (periodic k-point extent for contracted/`K` and operand-reusing
  free `M`/`N` momentum axes under Rule 2A — §3) are the complex-specific
  extent vocabulary; `g` remains forbidden (§3), outer/channel and pure-batch
  momentum loops stay call metadata, and general MOs ride `ao`. Each corpus
  also states its orbital family (§3): spatial `ao = o + v` or spinor
  `o + v = nso`. The usual `nso = 2*ao` applies when both use the same
  spherical parent basis; a separate scalar integral space is declared
  explicitly, never handled by silent extent doubling.
- **Conjugation** as `transform` text (einsum has no conjugation operand
  syntax; the harness/verifier applies it operand-side).
- **k-normalization monomials** in `coefficient` (§7).
- Papers whose route is validated against Dirac/PySCF-complex/synthetic
  references rather than plain PySCF-RHF — that is verification business,
  not schema business; see the runbook.

Everything else in this file applies verbatim.

## 9. Known deviations in `corpus/resource/real_corpus/` (history; do not copy)

- **Header drift.** Only `rccsd_corpus` carries the full canonical schema.
  `ip_eomrccsd`, `ea_eomrccsd`, `df_tdhf`, `ri_jk_response`, `ri_rhf`,
  `ri_rhf_gradient` lack `source_detail`/`domain`/`packed`/
  `packed_equation`/`pair_extents`/`macs_exact`/`macs_ref` (older shared
  module); `ri_rhf*` additionally has no `v_exponent` (no `v` domain — benign,
  the extent block is corpus-fixed).
- **`rccsd_t_corpus`** adds a `permutation` column and `general_exponent`,
  lacks `source_detail`/`domain`, and hand-declares its `s3root` row's
  exponents.
- **`ccsd_gradient_corpus`** inserts a `notes` column, moves the packing
  columns next to `equation`, writes `—` in `pair_extents` of dense rows, and
  fills `packed_equation` on every row as a readable alias. The alias habit
  is tolerated (§2) but the `notes` column and the moved columns are its own.
- The complex corpus's former uniform gap (all eleven corpora on the
  pre-packing `_common/binary_case.py`) was closed by the 2026-11-15
  recheck pass: all eleven corpora build from the canonical module (with
  the `nso` affine map) and lint clean in default and `--check-header`
  modes (runbook §4 records the state).

## 10. Worked examples

**Dense row** (`rccsd_corpus`, sequence 3 — grouped lowering, aliases):

```
case_id        jk.summed
stage          jk
source         SJS1988 Table II
source_detail  definitions of j and k, grouped (2j-k)
equation       abij,ujxb->uaxi
index_domains  a:v,b:v,i:o,j:o,u:o,x:v
summed_indices bj
coefficient    +1
transform      parenthesized sums formed first: V=2v_ab-v_ba,
               M=t2^beta b - 1/2 t2^b beta - t1t1; one o3v3 contraction.
               The four expanded j/k pieces are aliases, not separate cases.
also_equations abij,ujbx->uaxi|abij,ujxb->uaxi
macs           o^3*v^3      macs_exact o^3*v^3     macs_ref 857375
degree 6       o_exponent 3  v_exponent 3
```

**Packed row** (`rccsd_corpus`, sequence 2 — legal output-side packing of
operands *and* output, all three tensors on pair domains):

```
case_id         b_tau.S
stage           optimized
source          SJS1988 Eq. (30)     source_detail Eqs. (27)-(29), (31); packed pair indices
equation        PQ,RP->RQ                      ← executable on packed shapes
packed          P=sym(a,b), Q=root(x,y), R=root(u,v)
packed_equation bS[P,Q], tauS[R,P] -> S[R,Q]
pair_extents    P=v(v+1)/2, Q=v(v-1)/2, R=o(o-1)/2
domain          P=a>=b; Q=x>y; R=u>v
index_domains   P:vsym,Q:vroot,R:oroot
A_shape         vsym,vroot      B_shape oroot,vsym      C_shape oroot,vroot
summed_indices  P
transform       packed binary GEMM; only the root block is formed, then
                Eq. (31) expands S to the full tensor
                (the sqrt(w) pair weights of Eq. (30) are folded into the
                bS/tauS operands beforehand — CORPUS.md §packed form)
also_equations  abxy,uvab->uvxy                ← the dense literal twin
macs            vsym*vroot*oroot
macs_exact      (v(v+1)/2)*(v(v-1)/2)*(o(o-1)/2)
macs_ref        324900                          (= 190·171·10 at o=5, v=19)
degree 6        o_exponent 2  v_exponent 4
```

Counter-example (illegal, must be re-expressed): a row written as the dense
`abxy,uvab->uvxy` but claiming `C_shape oroot,vroot` ("only the `u>v`,
`x>y` block is formed") — triangle extraction (§6.2); and its mirror, a
packed row whose `packed_equation` is
`S[R,Q] = sum_P bS[P,Q]·tauS[R,P]·sqrt(w_P)` — a weight inside the
contraction. Both are metadata fixes, not schema variants.

## 11. Acceptance

A corpus conforms when the runbook's lint passes on its `cases.csv` — zero
findings in default mode, and `--check-header` clean once the corpus is on
the canonical schema. The lint is the executable form of §1–§7; when this
document and the lint disagree, fix one of them first.
