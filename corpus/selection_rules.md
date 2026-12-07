# Selection rules for the QC benchmark corpus

**Status:** normative for two decisions: which reference systems fix the shapes
of the pool (§2, §4), and which binary contractions of the pool under
`corpus/resource/` are selected into `corpus/selection/` (§3). It replaces the
top-two-formal-rung rule.

**Scope.** §3 decides selection and nothing else. Its inputs are the pool's
`cases.csv` files and the reference extents. No timing, no recorded result and
no memory budget decides whether a row is selected. How the selected rows are
run — sizes, layouts, threads, engine routes — and how they are reported belong
to the revision plan under `plan/`, not to this file.

**Reading the paths.** File paths are relative to the repository root, and the
corpora are the ones under `corpus/resource/`. Where a reproduction note names
a `tmp/…` directory or an absolute `/home/…` script, that is provenance from
the author's bench workspace; those artifacts are not shipped with this
repository.

**Why it exists.** The rung rule picked rows by their asymptotic monomial. At the
shapes a real system has, that misranks: in `rccsd_corpus` the two selected rungs
hold 11 / 23 / 27 % of the corpus's MACs at v/o = 3 / 10 / 20, and in
`cd_x2camf_ccsd_corpus` the top two rungs hold 74 / 58 / 31 %. It also selects
structural copies (9 of 35 complex rows are one GEMM shape in different index
orders) and never sees a row that is too large to run. The rules below select by
cost at the reference shape and by execution class instead; memory only labels a
selected row with its tier. See
[corpus_check_runbook.md](corpus_check_runbook.md) for how a corpus is verified,
and [cases_csv_format.md](cases_csv_format.md) for the row format.

---

## 1. Terms

- **Pool** — every row of every `cases.csv` under `corpus/resource/`: 346 rows
  in 21 corpora, as listed in [`corpus_index.csv`](corpus_index.csv). A **row**
  is one binary contraction. A row whose equation has an index in one operand
  only is not one, because that index is summed inside the operand: it keeps its
  line in the table and is never selected.
- **Suite** — `qcbench` (`f64`, 8 B per element) or `zqcbench` (`c64`, 16 B).
- **Method** — one corpus of the pool: one method on one implementation route.
  Shares are taken within a method.
- **Reference system** — the molecule or crystal, orbital basis and auxiliary
  basis declared in §2. Its extents fix every row's shape.
- **`A`, `B`, `C`** — the bytes of the row's two operands and of its output at
  the reference shape: the tensor's element count times the suite's bytes per
  element.
- **Footprint** — `A + B + C`: the bytes the contraction reads and writes once.
- **Peak** — `A + B + 2C`: what a checked run holds at once. The second `C` is
  the comparison copy kept for cross-repository checking. Peak is the tier
  quantity (§3.7).
- **Cost table** — one line per pool row at the reference shape: the GEMM sides
  `m, n, k`, batch extent, MACs, `A`, `B`, `C`, footprint, peak, arithmetic
  intensity, execution class and family. Every entry is computed from the row's
  equation and the extents; none is measured.
- **Family** — one contraction up to index order, within one suite and one
  reference system: same GEMM problem and the same role and extent type for
  every index of every tensor. Members differ only in the order in which they
  write those indices.
- **Execution class** — what decides how an engine runs a row:
  1. how many indices fuse into each GEMM side, and whether a batch index exists;
  2. which of the three tensors need three or more contiguous blocks, a block
     being a run of indices of one GEMM side in the order the tensor writes them;
  3. the shape kind — ordinary GEMM, matrix–vector, outer product, dot product,
     batched;
  4. packed extents, and the dtype.
- **Pair** — two pool rows, one per suite, with the same contraction signature
  (§3.3).
- **Weight** — a row's share of its method's cost at the reference shape. Two
  are kept: the **work share** (MACs) and the **footprint share** (§3.2).
- **Entry reason** — the step of §3 that takes a row: `paired`, `dominant` or
  `signature`.
- **Tier** — 1 or 2, by peak alone (§3.7).

## 2. Reference systems

The f64 suite has one reference system. The c64 suite needs three descriptions,
because its corpora come from programs with different constraints: the X2CAMF
corpora need AMFI, which among public programs only DIRAC offers inside a
two-component coupled-cluster code with Cholesky decomposition, and DIRAC's AMFI
refuses contracted basis sets. The PySCF corpora and the periodic corpora have no
such constraint and keep the contracted basis.

| Suite | System | Orbital basis | Auxiliary / potential | Program |
|---|---|---|---|---|
| `qcbench` (f64) | C₂H₃Br, GW100 experimental geometry | cc-pVTZ, 145 spherical functions | cc-pVTZ-RI (DF), `naux` 418 | PySCF 2.14.0 |
| `zqcbench` (c64), X2CAMF corpora | C₂H₃Br | **Dyall `dyall.v2z`**, natively uncontracted: 176 spherical / 185 Cartesian functions | **Cholesky decomposition, threshold 1.0D-4**, rank 897 (measured, §4.3) | **DIRAC 26.1**, X2C + AMFI |
| `zqcbench` (c64), SOMF / JK / GHF corpora | C₂H₃Br | cc-pVTZ-DK, contracted, 145 spherical functions | cc-pVTZ-RI (DF), `naux` 418 | PySCF 2.14.0 |
| periodic (c64) | diamond, two-carbon fcc primitive cell | ccGTO cc-pVTZ-LC | normal cc-pVTZ-LC-fit (GDF); `gth-hf-rev` pseudopotential | PySCF |

**Why DIRAC and an uncontracted basis for the X2CAMF corpora** (decision of
2026-11-25):

- DIRAC's AMFI accepts only decontracted basis sets (`src/amfi/amfi1.F`:
  `AMFI: only decontracted basis sets can be used!`).
- The uncontracted basis that is designed for the purpose is Dyall's. DIRAC's
  manual advises to use Dyall's sets whenever they are available and notes that
  the files are uncontracted (`doc/molecule_and_basis/basis.rst`). The sets are
  natively uncontracted — `dyall.v2z` is H 6s1p, C 10s6p1d, Br 15s11p7d — so no
  `.UNCONTRACT` is needed. Splitting the DK-contracted cc-pVTZ-DK instead would
  not give a designed basis: its contraction coefficients are fitted for the DK
  Hamiltonian.
- **Which zeta (decision of 2026-12-01).** The X2CAMF paper's basis for light
  atoms is contracted cc-pVTZ (Zhang et al., Section 3), which for C₂H₃Br is
  145 spherical functions, `v` = 240 at `o` = 50. `dyall.v2z` is the closest
  uncontracted stand-in: 176 spherical functions, `v` = 302, 26 % more virtual
  spinors. `dyall.v3z` (`v` = 546) was the reference until 2026-12-01; its
  virtual space made the reference window unrecordable on the recording host
  (the plan's 1.4 has the count), and the scope tables turned out to depend on
  the extent, so a narrower window on `dyall.v3z` is not a stand-in either.
- No public program runs X2CAMF coupled cluster with Cholesky decomposition on a
  contracted basis. In CFOUR 2.1 public the `CHOLESKY` and `TOL_CHOLESK` keywords
  are accepted and inert (a test run with `CHOLESKY=ON` wrote ordinary MO
  integral lists), the CC stages contain no complex arithmetic, and its AMFI is
  an interface to an external program; the implementation of the X2CAMF-CD paper
  (Zhang et al., JCTC 2024, 20, 787) is in the internal version. OpenMolcas has
  AMFI and Cholesky decomposition but no two-component CC; PySCF has no AMFI.
- DIRAC's coupled cluster has no DF/RI: Cholesky decomposition is its only route
  with an auxiliary index (`.MOINT_SCHEME 42`, TAL-SH executor).

**Why the PySCF corpora keep the contracted basis, for now.** The three
pure-PySCF corpora (`somf_cpscf`, `complex_jk_response`, `complex_ri_ghf_gks`)
carry their two-electron spin-orbit through explicit integrals and need no
AMFI, so the reason for decontracting does not apply to them. The owner's
principle is nevertheless **one basis and one system for every relativistic
calculation**: the X2CAMF corpora moved to `dyall.v2z` on 2026-12-01, and
whether these three follow is an open item (§6). Only `complex_ri_ghf_gks`
carries an auxiliary index, so only it needs an auxiliary basis, and none is
optimised for Dyall's sets; the two direct corpora need their reference runs
repeated on `dyall.v2z` and nothing more.

**What the split costs.** The c64 suite still does not share one extent set:
`ao` is 145 for the PySCF corpora and 176 / 185 for the X2CAMF corpora, and `v`
is 240 against 302. The gap no longer moves a tier, though: at `dyall.v2z` no
row changes tier between the two extent sets — the seven rows that the move to
`dyall.v3z` had pushed over the 48 GiB line come back under it, and the seven
that remain over (§4.5) are over on either set.

The two-component description is a declared property of the suite, not an extent
doubling: `o` and `v` count complex spinors and `nso` is twice the number of
spherical basis functions. An AO-labelled index takes the integral space of the
program that computes it: 185 for the X2CAMF corpora (DIRAC's Cartesian space,
the one the rank was measured in) and 145 for the PySCF corpora. In the periodic
suite `o` and `v` remain spatial Bloch orbitals per cell; `Nk` is call metadata,
not a tensor extent.

For the periodic row, `gth-hf-rev` is the pseudopotential, not an auxiliary
basis. The auxiliary basis is ccGTO's `normal` fit set. The periodic reference
uses the two-carbon fcc primitive cell at `a = 3.567 Å` and a 3×3×3
Γ-centred mesh (`Nk = 27`); its extents are given in §4.4.

Per-row auxiliary extents come from the reference system's own run: a DF row uses
the fit-basis size, a CD row the rank the decomposition reached at the declared
threshold. The two numbers are recorded separately.

## 3. Selection rules

The selection is a function of the pool and the reference extents: applied to
the same `cases.csv` files and the same §2 table, it returns the same rows.
Steps 1–2 compute what the other steps read. Steps 3–6 decide which rows enter,
in this order; a row that several of them take is selected once, with every
reason recorded. Step 7 labels the rows that entered, and step 8 writes the
result.

**What never decides.** Timing does not: no smoke test, baseline time or
recorded result selects a row. `degree`, the `macs` monomial, `sequence` and the
formal rung describe a row and never select one. Peak memory never removes a
row; step 7 only labels it.

### 3.1 Step 1 — Cost table

For every pool row, at the reference shape of its suite, compute one line of the
cost table. Every entry follows from the row's `equation`, its `index_domains`
and the extents of §4.

| Quantity | How it is obtained |
|---|---|
| GEMM sides `m`, `n`, `k` | The labels in `A` and `C` but not `B` give one side, those in `B` and `C` but not `A` the other, and those in both operands but not in `C` give `k`. Each is the product of the extents of its labels. |
| Batch extent | The product of the extents of the labels that occur in `A`, `B` and `C` alike |
| MACs | The product of the extents of every distinct label of `equation`, one factor per label |
| `A`, `B`, `C` | For each tensor, the product of the extents of its labels times 8 B (`qcbench`) or 16 B (`zqcbench`) |
| Footprint, peak | `A + B + C`, and `A + B + 2C` |
| Arithmetic intensity | MACs divided by footprint, in MACs per byte |
| Execution class, family | §1 |

An extent is the label's domain at the reference shape: a packed pair domain by
its formula, so `vroot` is `v(v − 1)/2`; `nso` as §2 gives it, which for the
X2CAMF corpora is not twice `ao`; `component` as 3. `component` counts in the
MACs here, although the `macs` column of `cases.csv` leaves it out, because the
contraction performs that arithmetic. A periodic row is costed per call; the
number of calls is call metadata (§4.4), recorded beside the cost when it is
known and not part of a share.

### 3.2 Step 2 — Weights

Within each method, every pool row gets two shares of the method's cost:

- **work share** — the row's MACs divided by the method's total MACs;
- **footprint share** — the row's footprint divided by the method's total
  footprint.

Both are kept because they rank rows differently. In the previous campaign's
measured cells, 9 of 72 real and 21 of 105 complex cells had a MAC share below a
third of their time share: arithmetic alone underrates them. The footprint share
finds the rows that are large in bytes, so between them the two shares rank a row
by either kind of cost, and neither needs a timing. Baseline wall time is not a
weight. It may be added to the cost table after a recording as a recorded
property, and it serves one purpose: to audit these rules at the next revision.

### 3.3 Step 3 — Paired rows

A **pair** is two pool rows, one in each suite, with the same contraction
signature: for every index the same domain, in the same position in `A`, `B` and
`C`. (`nso` and `ao` are the same domain for this test.) Both rows of a declared
pair are selected, whatever their shares.

A shared signature makes a row a candidate, not a pair. A candidate is declared
a pair only when

- both rows transcribe the **same published equation**; or
- both rows carry the **same equation of the same method from different papers**,
  once the pair has a canonical owner and their normalizations have been checked
  against each other.

Two rows that share only a **generic shape of three indices or fewer** are not a
pair. The canonical owner is the method the source equation belongs to, and the
other row refers to it. The declared pairs, with owner and source, are listed in
the selection table.

### 3.4 Step 4 — Dominant rows

A row is **dominant** when it carries a measurable part of its method's cost.
Per method, walk the rows twice, once by descending work share and once by
descending footprint share, rows of equal share ordered as in step 5. On each
walk, take a row when

- its share is at least **2 %** of the method's total, and
- the shares already taken on that walk add up to less than **80 %**,

and stop at the first row that fails either test. No walk therefore takes a row
below 2 % or more rows than make up 80 % of the method. A row can be dominant on
one walk and not on the other; it is selected once. The two limits are constants
of this rule, and changing them is a revision of it. They replaced 1 % / 90 % on
2026-11-26: at the §2 reference shapes, the old limits leave 122 of the pool's
346 rows after step 5 and these leave 90, before pairs and signature rows.

Shares are taken within a method, so a method with few rows may have all of them
dominant. That is the outcome of the rule, not backfill.

### 3.5 Step 5 — One row per family

Among the rows taken so far, keep one member of each family and drop the others.
The kept member is the one with the highest work share; at equal share the higher
footprint share wins, then the lower `sequence`, then the corpus that comes
first in `corpus_index.csv`, then `case_id`. A dropped member is not selected:
it names the kept member as the row that represents it and stays available as a
layout variant of it, not as a corpus row. One kind of row is never dropped
here: a row of a declared pair.

A family lies within one suite and one reference system (§1). The same structure
at another shape is another contraction and is measured on its own.

### 3.6 Step 6 — Signature rows

An execution class that no selected row has takes one more row from the pool,
with the classes visited in order of their label: the row of that class with the
highest work share whose family has no selected row, with the tie-breaks of step
5. The row is a **signature** row. Peak memory is not read: a class whose only
rows are over 48 GiB still takes its row, with tier label 2 (§4.6 lists those
classes).

This step runs after step 5, so that a class is never the reason for a second row
of one family. If every pool row of the class is a layout variant of a kept row,
no row is added: the class is recorded in the selection table with the kept row
that carries it. A class made only of rows the pool does not select (§1) asks
for nothing and is not recorded.

### 3.7 Step 7 — Tier label

Read peak from the cost table and label every selected row:

| Tier | Peak (`A + B + 2C`) |
|---|---|
| **1** | below **48 GiB** |
| **2** | 48 GiB and above |

There are two tiers. The label is the only effect memory has on a row: a tier-2
row keeps its place in the selection, and its own peak is its memory
requirement. Time is never read. §4.5 gives the tier split of the pool, §4.6 the
execution classes that live only in tier 2, and §5 what dominates each row above
the line.

### 3.8 Step 8 — Selection table

The result is one table for the whole pool, `corpus/selection/selection.csv`.
The rows themselves stay in `corpus/resource/`, and the table refers to each by
corpus and `case_id`. It carries the cost table and the selection side by side,
so no second table is kept. Every pool row has a line, selected or not:

| Column | Content |
|---|---|
| `record` | `row` for a pool row, `class` for a class record |
| `suite`, `corpus`, `case_id` | Where the row comes from |
| `equation`, `index_domains` | The contraction, as the row writes it |
| `selected` | `yes` or `no` |
| `entry_reason` | Every step that took the row: `paired`, `dominant`, `signature`. Empty on a row that is not selected. |
| `represented_by` | For a row that is not selected while another member of its family is: that member |
| `pair`, `owner` | The pair's id and canonical owner, on the rows of a pair |
| `work_share`, `footprint_share` | Step 2, in percent of the method's total |
| `macs`, `m`, `n`, `k`, `batch` | Step 1: the MACs, the two GEMM sides, the contracted side and the batch extent, in elements |
| `a`, `b`, `c`, `footprint`, `peak` | Step 1, in bytes |
| `intensity` | MACs per byte of footprint |
| `class`, `family` | §1 |
| `tier` | Step 7, on selected rows |

A class left without a row by step 6 is recorded in the same table as a `class`
line: its label, and under `represented_by` the kept row that carries it.

### 3.9 What a correct selection satisfies

- Every selected row has at least one entry reason, and every row with an entry
  reason is selected.
- No two selected rows belong to one family, except rows of a declared pair.
- Every pool row that duplicates a selected row names the row that represents it.
- Every execution class of the pool that holds a binary contraction has a
  selected row or a recorded reason.
- Every selected row has a tier label that agrees with its peak.
- Running the rule again on the same pool and extents changes nothing.

## 4. Obtained extents

All numbers are read from a run, not assumed. `v/o` is the ratio the selection is
measured at; it is an output of the system, not a rung class.

### 4.1 Real suite — C₂H₃Br / cc-pVTZ / cc-pVTZ-RI

| Quantity | Value | Source |
|---|---|---|
| Geometry | 6 atoms, GW100 supporting information (experimental, HCP92) | `nao_scan/ct5b00453_si_001.txt` |
| `nao` | 145 | PySCF 2.14.0, spherical |
| `o` (occupied) | 25 | 50 electrons, closed shell |
| `v` (virtual) | 120 | `nao − o` |
| `v/o` | 4.80 | |
| `naux` (cc-pVTZ-RI) | 418 | PySCF 2.14.0 |
| `naux/nao` | 2.883 | |
| `naux/v` | 3.48 | |

The corpus's rows use the spatial family, `ao = o + v = 145`.

### 4.2 Two-component molecular suite — two descriptions

The six molecular two-component corpora no longer share one basis. The three
X2CAMF corpora run in DIRAC on Dyall's uncontracted valence triple-zeta set; the
three PySCF corpora stay on the contracted cc-pVTZ-DK.

| Quantity | X2CAMF corpora, DIRAC | GHF corpus, PySCF | SOMF and JK corpora, PySCF |
|---|---|---|---|
| Corpus | `cd_x2camf_ccsd`, `cd_x2camf_ccsd_t`, `cd_x2camf_eom_ccsd` | `complex_ri_ghf_gks` | `somf_cpscf`, `complex_jk_response` |
| Basis | `dyall.v2z`, natively uncontracted | cc-pVTZ-DK, contracted | cc-pVTZ-DK, contracted |
| Shells per atom | H 6s1p, C 10s6p1d, Br 15s11p7d | H 14, C 30, Br 43 functions | same |
| Spherical functions | **176** | **145** | **145** |
| Cartesian functions | 185 | 164 | 164 |
| `nso` (spinors) = 2 × spherical | **352** | 290 | not used (spatial orbitals) |
| `o` | **50** | 50 | 25 |
| `v` | **302** | 240 | 120 |
| `v/o` | 6.04 | 4.80 | 4.80 |
| Kramers pairs | 176 | 145 | not used |
| `ao`, extent of an AO-labelled index | **185** | 145 | 145 |
| `naux`, CD rank at 1.0D-4 | **897** | — | — |
| `naux`, cc-pVTZ-RI | — | 418 | not used |
| `naux/ao` | 4.849 | 2.883 | — |
| `naux/v` | 2.970 | 1.74 | — |

For the X2CAMF corpora DIRAC reports 185 orbitals in the symmetry basis, deletes
9 of them by the spherical projection and none for linear dependence (smallest
overlap eigenvalue 1.5e-3), and runs the SCF on `NORB = 176`. `nso = 352`
follows from the spherical count; `ao = 185` is the space of the Cholesky
vectors, see §4.3.

The run: closed shell, 50 electrons, X2C with the molecular mean-field AMFI,
SCF converged in 18 iterations to `E = −2682.023058065291 Ha`.

`dyall.v3z` was the reference until 2026-12-01 (298 spherical / 324 Cartesian,
`nso` 596, `o` 50, `v` 546, CD rank 1544, SCF 19 iterations to
`E = −2682.083740028346 Ha`). Its recordings at `v` = 100, 150 and 236 remain,
as the comparison set of the plan's 1.4.

### 4.3 Measured cost of obtaining the Cholesky rank

| Basis | AO space of the decomposition | Threshold | Vectors | Time | Peak RSS |
|---|---|---|---|---|---|
| **Dyall `dyall.v2z`** | **185 Cartesian** | **1.0D-4** | **897** | **0.8 min total (SCF 18 iterations, decomposition ≈0.5 min)** | **4.5 GiB** |
| Dyall `dyall.v3z` (reference until 2026-12-01) | 324 Cartesian | 1.0D-4 | 1544 | 4.3 min decomposition, 6.9 min total | 5.5 GiB |
| cc-pVTZ-DK, contracted | 164 Cartesian | 1.0D-9 | 2508 | 2.3 min (8 threads) | ≤ 4.6 GiB |
| cc-pVTZ-DK, contracted | 164 Cartesian | 1.0D-6 | 1458 | 2.2 min | 5.4 GiB |
| cc-pVTZ-DK, decontracted | 268 Cartesian | 1.0D-9 | 3546 | 13 min | 11.2 GiB |
| cc-pVTZ-DK, decontracted | 268 Cartesian | 1.0D-8 | 3010 | 9.9 min | 11.6 GiB |
| cc-pVTZ-DK, decontracted | 268 Cartesian | 1.0D-7 | 2565 | 7.6 min | 10.3 GiB |
| cc-pVTZ-DK, decontracted | 268 Cartesian | 1.0D-6 | 2087 | 5.7 min | 9.5 GiB |
| Water, STO-3G decontracted (21 functions) | 21 Cartesian | 1.0D-9 | 168 | 1.2 s | 0.65 GiB |

The first row is the reference. The other rows are kept as history of the
threshold and basis decision.

**Threshold choice.** DIRAC's manual documents only the default, `1.0D-9`, and
DIRAC's own Cholesky tests run at `1.0D-6`. The benchmark declares **1.0D-4**
because that is the threshold the X2CAMF-CD method was published with: the
abstract of Zhang et al., JCTC 2024, 20, 787 states that it suffices for chemical
accuracy. The reference rank is therefore **897**.

**In which AO space the rank lives.** ExaCorr decomposes the two-electron
integrals over *Cartesian* functions: `exacorr_respect.F90` sets
`ao_basis%basis_angular = 1`, and `nfunctions` then returns `l(l+1)/2`
components per shell (`exacorr_global.F90:276`): 1, 3, 6 and 10 for s, p, d, f.
For `dyall.v2z` that space has 185 functions (C 34, H 27, Br 90; `dyall.v3z`:
324, C 60, H 21, Br 141). The SCF runs on the spherical functions (176; 298 for
`dyall.v3z`). The measured ranks therefore belong to the Cartesian count — 164
for the contracted and 268 for the decontracted cc-pVTZ-DK, 185 for `dyall.v2z`,
324 for `dyall.v3z`. An earlier version of this file attributed them to the
spherical counts (145, 243); that was wrong.

**DIRAC's rank is not the intrinsic rank of the basis.** Two properties of the
implementation enter the count.

1. *Scale of the d and f functions.* DIRAC's first Cholesky vector and its first
   diagonal update, printed with `.PRINT 16`, were compared with PySCF 2.14.0
   integrals for the same 324 Cartesian functions. s and p agree exactly. Every
   d function carries a factor 1.09257 and every f function 2.89060 relative to
   the usual per-component normalisation: a pair diagonal is ×1.1937 per d
   function in the pair and ×8.3556 per f function, ×69.82 for an f·f pair. The
   factors are the same for all components of a shell and for all exponents and
   atoms (they equal √(15/4π) and √(105/4π)). An absolute threshold therefore
   weights d- and f-containing pairs far more heavily than a conventionally
   normalised code does.
2. *Within-shell-pair rule.* Once a shell pair holds the largest remaining
   diagonal, DIRAC takes vectors for the pairs of that shell pair down to 1/1000
   of the entry value, and uses each pair at most once
   (`talsh_cholesky_routines.F90`, `decompose_cholesky_eti`).

An independent pivoted Cholesky decomposition with the same stopping rule
(measured for `dyall.v3z`, the reference until 2026-12-01; the same
re-implementation applied to `dyall.v2z` gives the declared 897)
(PySCF 2.14.0
integrals; under ten minutes and at most 2.6 GiB in total) separates the two:

| AO space and normalisation | Plain diagonal pivoting | With the within-shell-pair rule |
|---|---|---|
| 324 Cartesian, usual normalisation | 1145 | 1324 |
| 298 spherical, usual normalisation | 1181 | 1314 |
| 324 Cartesian, DIRAC's d and f scale | 1276 | **1544** |

With both properties reproduced the re-implementation returns **1544**, and its
205 shell-pair visits agree with DIRAC's log one by one (same vector count, same
value; 91 of them list the two shells in the other order). With usual
normalisation the same basis reaches 1.0D-4 after 1145 (Cartesian) or 1181
(spherical) vectors. The benchmark declares the DIRAC value, because DIRAC
is the reference program and the value is reproducible from the recorded input.
It is a conservative count: DIRAC's residual is, pair for pair, at least as small
as the nominal threshold asks. §4.5 shows that the tier split does not depend on
the rank.

- **Host:** this workshop device, 23 GB RAM, 12 cores, shared with other
  sessions that held 13–15 GB. The TAL-SH pool was capped in the input (10 GB in the
  reference run, 6 GB or 12 GB in the earlier runs) and never exceeded: the
  process peaked at 5.5 GiB. Swap use during the run was 337 MB and 0 afterwards.
- **How:** DIRAC 26.1 (`build-mpi-mkl`), `**WAVE FUNCTIONS .EXACC` with
  `**EXACC .MOINT_SCHEME 42` and the threshold in `.CHOLESKY`, on the TAL-SH
  executor, one MPI rank and 8 OpenMP threads. The occupied and virtual windows
  were set to two orbitals each (`.OCCUPIED 49..50`, `.VIRTUAL 51..52`) with
  `.NOITERT`, so that the steps after the decomposition are short. The number is
  printed as `Cholesky decomposition done, used N elements`
  (`src/exacorr/talsh_cholesky_routines.F90:223`) and is not written to any
  structured file.
- **Stages of the run:** SCF 149 s; Cholesky decomposition 259 s; AO→MO
  transformation and MP2 3 s; 6 min 51 s in total.
- **The rank is an output, not an input.** DIRAC exposes only the threshold; the
  count follows from it. The rank does not depend on the Hamiltonian or on the
  occupation, because the decomposition runs on the real AO two-electron
  integrals. A frozen core does not reduce it, and ExaCorr has no frozen-core
  keyword (`.NFROZ` exists only in RELCCSD).
- **Reproduction:** `tmp/cd_rank/dyall_1e4/` (`m.inp`, `m.xyz`, `m.out`,
  `timing.txt`, `rank.txt`) with `tmp/cd_rank/run_dyall.sh`; the cross-check in
  `tmp/cd_rank/pyscf_xcheck/` (`summary.txt`, `cd_rank_pyscf.py`,
  `cd_scaled.py`, traces); the earlier runs in `tmp/cd_rank/{smoke,c2h3br,c2h3br_contr}`
  and `tmp/cd_rank/thr/`.

### 4.4 Periodic suite — diamond / ccGTO cc-pVTZ-LC

The reference is the two-carbon fcc primitive diamond cell, not the older
two-atom simple-cubic fixture in
`corpus/resource/complex_corpus/ri_cd/_common/periodic_reference.py`.

| Quantity | Value | Source |
|---|---|---|
| Geometry | diamond fcc primitive cell, `a = 3.567 Å`, 2 C atoms | ASE `bulk('C', 'diamond', a=3.567)` |
| Orbital basis | ccGTO `basis/gth-hf-rev/cc-pvtz-lc.dat` | ccGTO commit `5735e3ce` |
| Auxiliary basis | ccGTO `auxbasis/gth-hf-rev/normal/cc-pvtz-lc-fit.dat` | ccGTO commit `5735e3ce` |
| Pseudopotential | `gth-hf-rev` | PySCF 2.14.0 |
| k mesh | 3×3×3, Γ-centred, no symmetry reduction | `cell.make_kpts([3,3,3])` |
| `Nk` | 27 | k-point mesh |
| `nao` | 58 | per cell, spherical |
| `o` (occupied) | 4 | 8 valence electrons, closed shell |
| `v` (virtual) | 54 | `nao − o` |
| `v/o` | 13.5 | |
| `ao = o + v` | 58 | per cell |
| `naux` (GDF) | 168 | `cc-pVTZ-LC-fit`, PySCF 2.14.0 |
| `naux/nao` | 2.897 | |
| `naux/v` | 3.111 | |

The periodic pool has two auxiliary classes. GDF rows use `naux = 168`; direct
integrals in `pbc_rccsd_corpus` and `pbc_rccsd_t_corpus` use no auxiliary basis
and therefore record `naux = 0`. The fit-basis size is not copied into the
direct rows.

The k-point mesh is an execution multiplicity, not an extra tensor axis. The
same `(ao, o, v, naux)` extents apply per k point; the cost table records the
number of momentum sectors separately.

Reference run: PySCF 2.14.0, ASE 3.29.0, on `ps`, 2026-11-24. Driver:
`/home/ningyuan/projects/t4a_bench/calculation/diamond_333_reference.py`;
output: `diamond_333_direct-20261124T072529Z.log`. The KRHF/GDF SCF
(`exxdiv=None`) converged to `E = −10.121773462522 Ha` per cell.
SCF took 12.98 s on 16 threads; process wall time was 1:18.98 and peak RSS was
3.970 GiB. At these extents a dense c64 `v⁴` tensor is 0.1267 GiB, an `o³v³`
tensor is 0.1502 GiB, and the full-`Nk²` GDF-factor upper bound is 6.139 GiB.
These are operand sizes, not the `A + B + 2C` tier quantity of §3.7.

### 4.5 Tier composition

Peak is `A + B + 2C`, over the full pool at the §2 reference shapes, against the
48 GiB line of §3.7. Counts are taken before §3 thins the pool, so they are an
upper bound on the tier-2 rows of the selection table.

| Suite | Reference | Pool rows | Tier 1, below 48 GiB | Tier 2, 48 GiB and above |
|---|---|---|---|---|
| Real | cc-pVTZ, `o=25 v=120 ao=145 naux=418` | 176 | 172 | **4** |
| Two-component molecular | X2CAMF: `dyall.v2z`, `o=50 v=302 nso=352 ao=185`, CD rank 897; PySCF corpora: cc-pVTZ-DK | 101 | 94 | **7** |
| Periodic | diamond, `o=4 v=54 ao=58 naux=168` | 69 | 69 | **0** |
| Pool | | 346 | 335 | **11** |

The largest row under budget is 13.17 GiB in the real suite
(`ccsd_gradient/gamma.ao_dot`), 44.44 GiB in the two-component molecular suite
(`cd_x2camf_eom_ccsd/i7.t1_oovv`, 93 % of the budget; 4 molecular rows lie
between 24 and 48 GiB) and 0.31 GiB in the periodic suite.

On `dyall.v3z`, the reference until 2026-12-01, 14 molecular rows were over
budget; seven of them were the price of the uncontracted triple-zeta virtual
space (`ao.eri_direct` 333.3 GiB, `ao.eri_exchange` 333.3, `ao.ladder` 175.9,
`i7.t1_oovv` 253.7, `sigma2.i3` 143.5, `sigma1.i7` 132.4, `response.t2` 121.3)
and are under it at `dyall.v2z` (35.8, 35.8, 21.3, 44.4, 27.3, 23.9, 20.5). The
seven that remain over are over on either basis: they are the (T) rows, whose
`ijkabc` output tensor does not shrink below the line at any affordable `v`.

**Real suite, the 4 rows over budget** — all `rccsd_t_corpus`, all the (T) step:

| Peak | Case | Why |
|---|---|---|
| 402.7 GiB | `T.connected.virtual` | writes the full `ijkabc` tensor |
| 402.4 GiB | `T.connected.occupied` | same |
| 402.4 GiB | `T.disconnected` | same |
| 67.1 GiB | `T.energy.root` | six-index contraction into a scalar |

Nothing else in the real suite is near the line: the next row is at 13.17 GiB.

**Two-component molecular suite, the 7 rows over budget.** All are the (T)
step of `cd_x2camf_ccsd_t`; nothing else in the suite is over the line — the
next row is `cd_x2camf_eom_ccsd/i7.t1_oovv` at 44.44 GiB, 93 % of the budget:

| Peak | Corpus | Case | Why |
|---|---|---|---|
| 105 656 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_direct_outer` | writes the full `ijkabc` tensor |
| 105 656 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_exchange_outer` | same |
| 102 612 GiB | `cd_x2camf_ccsd_t` | `T.connected.occupied` | same |
| 102 611 GiB | `cd_x2camf_ccsd_t` | `T.disconnected.t1_ovov` | same |
| 102 608 GiB | `cd_x2camf_ccsd_t` | `T.energy.w_v` | reads the full `ijkabc` tensor twice |
| 6 100 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_direct_inner` | writes `jkabP`, `o²v²·naux` |
| 6 100 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_exchange_inner` | same |

The rank does not move the tier line: `T.connected.cd_*_inner` are 6 100 GiB at
the declared rank 897 and stay over the line for any rank that keeps the CD
threshold's accuracy. Nor does the AO convention: with the spherical pair the
set is the same.

### 4.6 Tier 2 carries execution classes that tier 1 lacks

Counting by the §1 execution class (GEMM-side fusion, shape kind, batch, packed)
over the full pool, tier 2 is **not** a redundant superset:

| Suite | Classes in the pool | With a tier-1 member | **Only in tier 2** | Straddling the budget |
|---|---|---|---|---|
| Real | 52 | 49 | **3** (4 rows) | 0 |
| Two-component molecular | 41 | 36 | **5** (7 rows) | 6 (7 of their rows over) |

**Every class found only in tier 2 has no member that fits 48 GiB**, so it
cannot be recovered by a better tier-1 selection: the only rows that express it
are too large.

| Suite | Class | Rows | Peaks |
|---|---|---|---|
| Real | GEMM, `K=1`, M fused from 3, N fused from 3 | 2 | 402–403 GiB |
| Real | outer product, M fused from 4, N fused from 2 | 1 | 402 GiB |
| Real | dot product, K fused from 1 on both sides, packed | 1 | 67 GiB |
| Two-component | GEMM, `K=1`, M fused from 4, N fused from 2 | 2 | 105 656 GiB |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 3 | 1 | 102 612 GiB |
| Two-component | outer product, M fused from 2, N fused from 4 | 1 | 102 611 GiB |
| Two-component | dot product, K fused from 6 on both sides | 1 | 102 608 GiB |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 2 | 2 | 6 100 GiB |

What these classes are, physically and for the engine:

- **The `K=1` GEMMs** degenerate to an outer product plus a sum, so there is no
  contraction to fuse at all and packing dominates the call.
- **The six-index dot products** (`T.energy.w_v`, `T.energy.root`) are pure
  reductions to a scalar — the lowest-intensity shape the corpus contains.
- **The high-fusion `M`/`N` cases** interleave many indices into one GEMM side,
  which is exactly where the packed driver's gather path is exercised.

These are the low-intensity and degenerate-GEMM corners, where the two libraries
differ most. The selection does not choose between the tiers: §3 keeps every row
its steps take, and a row of one of these classes enters with the tier label its
peak gives it.

## 5. The two tiers

Tier 1 is below 48 GiB of peak and tier 2 is everything above (§3.7). The rows
above the line are not a single population: they split by which operand
dominates, and that says whether anything but the shape could bring them under
the line.

### 5.1 What dominates each row above tier 1

Splitting `A + B + 2C` into its terms (f64 uses 8 B/element, c64 16):

| Suite | Case | Peak | A | B | 2C | Dominant |
|---|---|---|---|---|---|---|
| Real | `T.connected.virtual` | 402.7 | 0.3 | 0.1 | 402.3 | **2C** |
| Real | `T.connected.occupied` | 402.4 | 0.0 | 0.1 | 402.3 | **2C** |
| Real | `T.disconnected` | 402.4 | 0.1 | 0.0 | 402.3 | **2C** |
| Real | `T.energy.root` | 67.1 | 33.6 | 33.6 | 0.0 | **A and B** |
| Two-component | `T.connected.cd_direct_outer` | 105 655.8 | 3 047.7 | 0.2 | 102 607.9 | **2C** |
| Two-component | `T.connected.cd_exchange_outer` | 105 655.8 | 3 047.7 | 0.2 | 102 607.9 | **2C** |
| Two-component | `T.connected.occupied` | 102 611.9 | 3.4 | 0.6 | 102 607.9 | **2C** |
| Two-component | `T.disconnected.t1_ovov` | 102 611.3 | 0.0 | 3.4 | 102 607.9 | **2C** |
| Two-component | `T.energy.w_v` | 102 607.9 | 51 304.0 | 51 304.0 | 0.0 | **A and B** |
| Two-component | `T.connected.cd_direct_inner` | 6 099.9 | 3.4 | 1.2 | 6 095.3 | **2C** |
| Two-component | `T.connected.cd_exchange_inner` | 6 099.9 | 3.4 | 1.2 | 6 095.3 | **2C** |

Two facts follow.

**The `2C` rows are budget-limited by a decision, not by physics.** Five of the
eleven peaks are the comparison copy of the output; `A` and `B` are small. If
the second C is not required for a row, the row shrinks by roughly half, but no
row comes near the 48 GiB line: `T.connected.virtual` drops to 201.5 GiB,
`T.connected.cd_direct_outer` to 54 052 GiB. So dropping 2C does not move these
rows by itself — it is the `ijkabc` and `jkabP` tensors that do.

**The `A`/`B` rows cannot be helped by any budget.** `T.energy.root` and
`T.energy.w_v` hold a whole amplitude tensor as an operand. There is no
comparison-copy lever; the tensor itself is that large.

### 5.2 Rows in each tier

| Tier | Peak (`A + B + 2C`) | Pool rows at the reference shape |
|---|---|---|
| **1** | **below 48 GiB** | 335: 172 real + 94 two-component molecular + 69 periodic |
| **2** | **48 GiB and above** | 11: the 4 real `rccsd_t` rows (67–403 GiB) and 7 molecular (T) rows (6 100–105 656 GiB) |

Tier 2 has no upper bound in this rule. Its rows span 67 GiB to 105 656 GiB at
the reference shape, and each row's own peak is its memory requirement. A
tier-2 row is never reduced to a smaller shape to fit a host: it keeps the
reference shape of §2, and where it can run is a question for the plan's target
1.6, not for the selection.

### 5.3 Periodic suite

The diamond extents of §4.4 (`ao=58`, `o=4`, `v=54`, `naux=168`, `Nk=27`) give
the whole periodic pool a peak **below 1 GiB**:

| | Rows | Largest peak | Rows over 48 GiB |
|---|---|---|---|
| Periodic (all six corpora) | 69 | 0.31 GiB (`pbc_rccsd_t/T.connected.virtual`) | **none** |

Every periodic row fits tier 1 with two orders of magnitude to spare, so the
periodic suite is not a budget question. **The periodic reference is never
enlarged.** A periodic calculation loops over the k points and does many small
contractions; the large tensors are stored and small slices are taken out at
compute time. The suite should measure exactly that, call overhead included.

## 6. Open items

- **The selection table is built and is not final.** `corpus/selection/selection.csv`
  (rebuilt 2026-12-01 for the `dyall.v2z` reference) selects 126 of the 346 pool
  rows with no pair declared: 65 real (46 dominant, 19 signature) and 61 complex
  (48 dominant, 13 signature). Nine of them are tier 2, and five execution
  classes are recorded without a row. The move from `dyall.v3z` took one
  selected row out (`fmi.tau_oovv`, no longer dominant at the smaller `v`) and
  brought five in (`wmbej.cd_outer_m`, `ao.virtual_transform_e`,
  `t2.ao_project_b`, `sigma2.foo`, `response.t3`). The verification in the
  plan's 1.1 may still change the pool.
- **One pool row is not a plain binary contraction.**
  `cd_x2camf_ccsd/fae.cd_outer_v` is written `fP,Pae->ae`: `f` occurs in the
  first operand only, so the row sums `f` inside that operand before it
  contracts over `P`. Its `macs` (`v^3*naux`) counts `f` as if it were
  contracted. The row is listed with `S1` in its class and is never selected. It
  goes back to the transcription (plan 1.1).
- **Little is shared between the suites, and that is accepted.** Inside the
  pool, 15 structures are shared, with 31 case-level candidates, and the
  selection keeps three of them on both sides:

  | Contraction | qcbench row | zqcbench row |
  |---|---|---|
  | `iuP,ivP->uv` | `ri_rhf/exchange.matrix` | `complex_ri_ghf_gks/exchange.matrix` |
  | `uvQ,uv->Q` | `df_tdhf/response.coulomb.aux` | `complex_ri_ghf_gks/coulomb.aux_density` |
  | `PQ,Q->P` | `df_tdhf/response.coulomb.metric` | `complex_ri_ghf_gks/coulomb.metric` |

  The last two are generic shapes of three indices or fewer. In the first the
  complex extents are doubled (`o` 50 and `nso` 290 against `o` 25 and `ao` 145).
  The one candidate that transcribes the same published equation on both sides,
  `ip_eomrccsd/I6.t1_oovv` with `cd_x2camf_eom_ccsd/i6.t1_oovv`, is kept on the
  real side only. Small sharing is accepted (decision of 2026-11-26), so nothing
  requires widening the pool for pairing; the RI-EOM-CCSD corpora that hold the
  other same-equation candidates of the shared-binaries survey (benchmark
  workspace, `docs/qcbench_shared_binaries_survey.md`, 2026-11-23) are not under
  `corpus/resource/`.
- **Where tier-2 rows run.** Tier 2 has no upper bound (§5.2), and its seven
  largest rows, all `cd_x2camf_ccsd_t`, need 6 100–105 656 GiB. Their host is
  the plan's target 1.5.
- **Periodic loop representation.** The periodic rows stay at the diamond
  reference. What is not decided is how the harness expresses the k loop: the
  number of calls per recording and the slicing offsets into the stored tensors
  are execution metadata and need a place in the cost table. Until the number of
  calls is recorded, the shares of a periodic method rank its rows per call.
- **Headroom above the largest tier-1 row.**
  `cd_x2camf_eom_ccsd/i7.t1_oovv` needs 44.44 GiB of the 48 GiB budget and
  three further molecular rows lie between 24 and 48 GiB. The harness's own
  overhead has to fit beside them on the 64 GiB machine; that is checked when
  the rows are recorded.
- **Rank convention.** `naux = 897` is DIRAC's count in its 185-function
  Cartesian space (`dyall.v2z`); the `dyall.v3z` counts were 1544 Cartesian /
  1181 spherical. When a CD rank from another program is compared with DIRAC's,
  the d and f scale of §4.3 has to be taken into account first.

- **The PySCF relativistic corpora still run on cc-pVTZ-DK.** The owner's
  principle is one basis and one system for every relativistic calculation, so
  `complex_ri_ghf_gks`, `somf_cpscf` and `complex_jk_response` follow the
  X2CAMF corpora to `dyall.v2z` unless that breaks what they measure. What the
  move needs was read on 2026-12-07 and is in the four items below. Until the
  move is made the two extent sets stay split (§2).
- **PySCF carries the same set as DIRAC.** Under the name `dyall-v2z` every
  exponent of H, C and Br is identical to DIRAC's file, and C₂H₃Br has 176
  spherical and 185 Cartesian functions there as well, with no linear
  dependence in the spherical space (smallest overlap eigenvalue 1.5e-3).
- **Two of the three corpora move by re-running.** `somf_cpscf` and
  `complex_jk_response` carry no auxiliary index: they need their reference
  runs repeated on `dyall.v2z` (`o` = 25, `v` = 151, `ao` = 176) and nothing
  more. No row of `somf_cpscf` is selected, so its basis does not reach the
  selection table.
- **`complex_ri_ghf_gks` needs an auxiliary basis** (`o` = 50, `v` = 302,
  `nso` = 352, `ao` = 176). None is optimised for Dyall's sets. The
  off-the-shelf candidates for this molecule count 418 functions (cc-pVTZ-RI,
  today's), 455 (cc-pVTZ-JKFIT), 470 (def2-universal-JKFIT), 541
  (aug-cc-pVTZ-RI) and 594 (aug-cc-pVTZ-JKFIT). Their error against exact J/K
  is not measured; it decides which one is taken.
- **What the move would cost the selection.** Rebuilt in memory with `naux` =
  470, the table is the same 126 rows and none of the three corpora comes near
  the 48 GiB line: their largest row is `complex_jk_response` at 14.3 GiB
  (6.6 today). At `naux` = 541 the row `coulomb.matrix` of
  `complex_ri_ghf_gks` leaves and `pbc_r_ri_gw/sigma.green` enters; the count
  stays 126. The seed test's recordings of the reference system for this
  corpus (`ghf_ri@c2h3br`) and the generator's extent entry for it
  (`make_variants.py`) are made again on the new basis; its small-system cases
  (HBr, water) are not affected.
