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
cost at the reference shape and by execution class instead; peak memory and,
for ZQCBench, per-call compute only label a selected row with its tier. See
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
  the comparison copy kept for cross-repository checking. Peak and, for c64,
  per-call MACs are the tier quantities (§3.7).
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
- **Tier** — 1 for routine memory-and-compute sized rows, 2 for big-memory or
  big-compute rows; f64 remains memory-only (§3.7).

## 2. Reference systems

The f64 suite has one reference system. The c64 suite needs three descriptions,
because its corpora come from programs with different constraints: the X2CAMF
corpora need AMFI, which among public programs only DIRAC offers inside a
two-component coupled-cluster code with Cholesky decomposition, and DIRAC's AMFI
refuses contracted basis sets. That is why the basis of the relativistic side is
uncontracted. The three PySCF two-component corpora run on the same basis since
2026-12-08 by the owner's decision (one basis and one system for every
relativistic calculation), not by a constraint. The periodic corpora keep the
contracted basis.

| Suite | System | Orbital basis | Auxiliary / potential | Program |
|---|---|---|---|---|
| `qcbench` (f64) | C₂H₃Br, GW100 experimental geometry | cc-pVTZ, 145 spherical functions | cc-pVTZ-RI (DF), `naux` 418 | PySCF 2.14.0 |
| `zqcbench` (c64), X2CAMF corpora | C₂H₃Br | **Dyall `dyall.v2z`**, natively uncontracted: 176 spherical / 185 Cartesian functions | **Cholesky decomposition, threshold 1.0D-4**, rank 897 (measured, §4.3) | **DIRAC 26.1**, X2C + AMFI |
| `zqcbench` (c64), SOMF / JK / GHF corpora | C₂H₃Br | **Dyall `dyall.v2z`**, the same set: 176 spherical functions | GHF corpus: **`def2-universal-JKFIT`**, the exchange-fitting set of the corpus's paper (Weigend 2008), `naux` 470; SOMF and JK corpora: none | PySCF 2.14.0 |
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

**Why the PySCF corpora are on `dyall.v2z` as well** (decision of 2026-12-08).
The three pure-PySCF corpora (`somf_cpscf`, `complex_jk_response`,
`complex_ri_ghf_gks`) carry their two-electron spin-orbit through explicit
integrals and need no AMFI, so no program forces an uncontracted basis on them.
The owner's principle is **one basis and one system for every relativistic
calculation**, and they follow the X2CAMF corpora: PySCF carries the same set
as DIRAC under the name `dyall-v2z`, with every exponent of H, C and Br equal
to DIRAC's file. The three routes were run on the new basis on 2026-12-08, and
each agrees with PySCF's own implementation (§4.2).

**The auxiliary basis of `complex_ri_ghf_gks` is the paper's.** Only this
corpus has an auxiliary index, and the corpus's source fixes the kind of basis:
Armbruster, Weigend, van Wüllen and Klopper state in §II B 5 that RI-J sets
optimised for one-component procedures may be used unchanged, and that the
RI-JK sets (their ref. 22) are suited to two-component treatments; §II C names
them — "RI-J auxiliary basis sets were taken from ref. 28, RI-JK auxiliary
basis sets from ref. 22". Ref. 22 is Weigend, *J. Comput. Chem.* 2008, **29**,
167: auxiliary basis sets fitting exchange and Coulomb potentials in
Hartree–Fock treatments for H to Rn, with RI-JK energy errors "below
approximately 1 meV per atom" for triple- and quadruple-zeta orbital bases
(ref. 28 is his Coulomb-fitting set, *PCCP* 2006, **8**, 1057). In PySCF that
pair is `def2-universal-JKFIT`, keyed to that paper in the Basis Set Exchange;
`cc-pVTZ-JKFIT`, which the corpora's verification fixtures use, is a JK-fitting
set as well but Weigend's 2002 RI-K set, not ref. 22.

On C₂H₃Br / `dyall.v2z` it has **470 functions**, `naux/ao` 2.670 and
`naux/v` 1.556 — inside the 2.2–3.8 the benchmark plan requires of the declared
auxiliary basis. Nothing was optimised for Dyall's uncontracted sets, so its
accuracy was measured anyway (HPC2, 2026-12-08; `aux_error.py` and
`aux_detail.py` of `script/pyscf-qcbench-dyall/`): RI J and K at the density of
a direct-integral spin-free X2C GHF against the exact ones, the error of the
Fock matrix `J − K/2` in the MO basis of that reference, and the converged
RI-JK SCF against the direct one.

| Auxiliary basis | Functions | Largest error in an element of K | Largest error in the occupied–virtual Fock block | E(RI) − E(direct) |
|---|---|---|---|---|
| cc-pVTZ-RI | 418 | 12 Ha, 46 % of the largest element of K | 4.9 Ha | −3.07 Ha |
| cc-pVTZ-JKFIT | 455 | 1.4 Ha, 5.4 % | 23 mHa | −0.27 mHa |
| **def2-universal-JKFIT (the paper's, ref. 22)** | **470** | **1.4 Ha, 5.6 %** | **25 mHa** | **−0.29 mHa** |
| PySCF's even-tempered generator (an interim of 2026-12-07) | 738 | 1.5e-4 Ha, 6e-6 | 2.5e-5 Ha | +0.023 mHa |

The 5.6 % sits in the element of K between the bromine 2p primitives, the
tightest in the molecule; 1 meV per atom is 0.22 mHa for six atoms, and the
measured error of the energy is 0.29 mHa. The correlation-fitting `cc-pVTZ-RI`
is the outlier of the table: it is not a J/K basis at all for a molecule with
bromine (PySCF's bromine entry has no exponent above 141, so nothing represents
the core density), and its three-hartree error is the fault of the corpus's
recording of 2026-11-28, whose contractions were right (the paper route and
PySCF's RI-JK agreed to 1e-8 on the same operands). On the contracted
cc-pVTZ-DK, where the tight primitives sit inside contractions, the same set is
within 0.4 mHa.

**An interim of one day, for the record.** On 2026-12-07, before the paper's
requirement was read, the basis was chosen by accuracy alone: PySCF's
even-tempered generator (738 functions, the last row), the only candidate
within 1e-5. It is right on the route and outside the plan's `naux/ao` range, so
it was replaced the next day. Its recording and its variants were deleted from
HPC2 on 2026-12-08 (jobs 14399408 and 14399623; their checksum lists are kept
with the seed test); nothing in this table or in `selection.csv` referred to
them.

**The J of the paper route is judged against the largest element of J.** The
route forms `V^-1` explicitly, because that matrix is the corpus's
`coulomb.metric`, and the rounding of an explicit inverse grows with the
condition number of the metric. Measured on the reference system
(`metric_check.py`, job 14404223): with the paper's basis, κ(V) = 3.7e9 and the
route's J differs from the exact J of its own integrals by 1.0e-6 Ha, 5.6e-9 of
its largest element; solving `V w = ρ` instead, by LU or by Cholesky, lands at
1e-11, and PySCF's own J — which screens its three-center integrals — is the
same with the screening off to the last digit, so the screening plays no part.
The 1e-7 gate of the recordings is therefore applied to `max|ΔJ| / max|J|`,
which leaves a margin of about twenty over the rounding and still catches any
fault of the route by seven orders of magnitude; `max|ΔK|` stays absolute.

**What the move changed.** The six corpora now share one set of extents: `o`
50, `v` 302, `nso` 352 for the spinor routes and `o` 25, `v` 151 for the
spatial ones, all on 176 spherical functions. With `naux` 470 the table comes
out the same 126 rows as before the move (the generated basis had traded
`complex_ri_ghf_gks/coulomb.matrix` for `pbc_r_ri_gw/sigma.green`; at 470 the
row keeps its class). The RI-JK rows grow from at most 0.70 GiB on cc-pVTZ-DK
to 1.11 GiB (`exchange.occupied_transform`), and
`complex_jk_response/response.coulomb.matrix` from 6.59 to 14.30 GiB, from 290
to 352 spinors. All stay tier 1: no row of the three corpora crosses either the
48 GiB line or the 1e11 per-call-MAC line in either direction.

The two-component description is a declared property of the suite, not an extent
doubling: `o` and `v` count complex spinors and `nso` is twice the number of
spherical basis functions. An AO-labelled index takes the integral space of the
program that computes it: 185 for the X2CAMF corpora (DIRAC's Cartesian space,
the one the rank was measured in) and 176 for the PySCF corpora (PySCF's
spherical space of the same basis). In the periodic
suite `o` and `v` remain spatial Bloch orbitals per cell, and crystal momentum
enters a contraction with domain `nk` (`Nk = 27` on the 3×3×3 Γ-centred mesh)
under the conserved-sector algebraic-reuse rule (Rule 2A,
[`cases_csv_format.md`](cases_csv_format.md) §3): momentum indices that are
contracted (`K`) or give `Nk`-fold operand reuse (`M`/`N`) inside a conserved
channel become explicit tensor axes (`r, s, t`), while conserved channel
momenta and pure-batch (`B`) momentum loops remain outer-loop call
multiplicities (`calls` in §3.2, §4.4).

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
formal rung describe a row and never select one. Peak memory and per-call MACs
never remove a row; step 7 only labels it.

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
X2CAMF corpora is not twice `ao`; `nk` as 27 for the 3×3×3 periodic mesh where
Rule 2A folds crystal momentum into the binary; `component` as 3. `component`
counts in the MACs here, although the `macs` column of `cases.csv` leaves it
out, because the contraction performs that arithmetic. A periodic row's `macs`,
`footprint` and `peak` are costed **per call** (one execution of the binary
contraction), while the remaining outer-loop call multiplicity `calls` (§4.4) is
recorded beside them and weights the method shares in §3.2.

### 3.2 Step 2 — Weights

Within each method, every pool row gets two shares of the method's total cost,
weighted by its outer-loop call multiplicity `calls` (`1` for non-periodic
corpora; exact route multiplicity at `Nk = 27`, `Nw = 100` for periodic
corpora, §4.4):

- **work share** — `calls × macs` divided by the method's total `sum(calls × macs)`;
- **footprint share** — `calls × footprint` divided by the method's total
  `sum(calls × footprint)`.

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
5. The row is a **signature** row. Peak memory and per-call MACs are not read: a class whose only
rows are over 48 GiB still takes its row, with tier label 2 (§4.6 lists those
classes).

This step runs after step 5, so that a class is never the reason for a second row
of one family. If every pool row of the class is a layout variant of a kept row,
no row is added: the class is recorded in the selection table with the kept row
that carries it. A class made only of rows the pool does not select (§1) asks
for nothing and is not recorded.

### 3.7 Step 7 — Tier label

Read peak and per-call MACs from the cost table and label every selected row:

| Suite | Tier | Peak (`A + B + 2C`) | Per-call MACs |
|---|---|---|---|
| **qcbench / f64** | **1** | below **48 GiB** | not read |
| **qcbench / f64** | **2** | 48 GiB and above | not read |
| **zqcbench / c64** | **1** | below **48 GiB** | below **1e11** |
| **zqcbench / c64** | **2**, big-memory | 48 GiB and above | any value |
| **zqcbench / c64** | **2**, big-compute | any value | 1e11 and above |

Tier 1 is routine memory-and-compute sized; tier 2 is big-memory **OR** big-compute. The c64 MAC test reads `cost["macs"]` for one call and never multiplies it by `calls`. The f64 rule is unchanged and remains memory-only. The label is the only effect memory or compute has on a row: a tier-2 row keeps its place in the selection, its reference extents are unchanged, and its own peak is its memory requirement. Time is never read. §4.5 gives the tier split of the pool, §4.6 the execution classes that live only in tier 2, and §5 what dominates each big-memory row.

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
| `calls` | Outer-loop call multiplicity per method step (`1` for non-periodic corpora; exact `Nk = 27` / `Nw = 100` route multiplicity for periodic corpora, §4.4) |
| `work_share`, `footprint_share` | Step 2, in percent of the method's call-weighted total |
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
- Every selected row has a tier label that agrees with its peak and, for c64, its per-call MACs.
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

### 4.2 Two-component molecular suite — one basis, two programs

The six molecular two-component corpora share one basis, Dyall's natively
uncontracted valence double-zeta set `dyall.v2z` (the X2CAMF corpora since
2026-12-01, the three PySCF corpora since 2026-12-08). The three X2CAMF corpora
run in DIRAC 26.1, the three PySCF corpora in PySCF 2.14.0.

| Quantity | X2CAMF corpora, DIRAC | GHF corpus, PySCF | SOMF and JK corpora, PySCF |
|---|---|---|---|
| Corpus | `cd_x2camf_ccsd`, `cd_x2camf_ccsd_t`, `cd_x2camf_eom_ccsd` | `complex_ri_ghf_gks` | `somf_cpscf`, `complex_jk_response` |
| Basis | `dyall.v2z`, natively uncontracted | `dyall.v2z`, the same set | `dyall-v2z`, the same set |
| Shells per atom | H 6s1p, C 10s6p1d, Br 15s11p7d | same | same |
| Spherical functions | **176** | **176** | **176** |
| Cartesian functions | 185 | 185 | 185 |
| `nso` (spinors) = 2 × spherical | **352** | **352** | not used (spatial orbitals) |
| `o` | **50** | **50** | **25** |
| `v` | **302** | **302** | **151** |
| `v/o` | 6.04 | 6.04 | 6.04 |
| Kramers pairs | 176 | 176 | not used |
| `ao`, extent of an AO-labelled index | **185** | **176** | **176** |
| `naux`: CD rank at 1.0D-4 | **897** | — | — |
| `naux`: fitting basis of RI-JK | — | **470**, `def2-universal-JKFIT` (the paper's ref. 22) | not used |
| `naux/ao` | 4.849 | 2.670 | — |
| `naux/v` | 2.970 | 1.556 | — |

For the X2CAMF corpora DIRAC reports 185 orbitals in the symmetry basis, deletes
9 of them by the spherical projection and none for linear dependence (smallest
overlap eigenvalue 1.5e-3), and runs the SCF on `NORB = 176`. `nso = 352`
follows from the spherical count; `ao = 185` is the space of the Cholesky
vectors, see §4.3. Thus the X2CAMF spinor relation is `o + v = nso = 352`, not
`o + v = 2*ao`: the native recorder's packed spinor-AO axis has extent
`2*185 = 370`, but that axis is route-storage metadata, neither the corpus's
scalar Cartesian `ao` domain nor its spinor `nso`, and is never used to cost
an AO-labelled corpus row.

The run: closed shell, 50 electrons, X2C with the molecular mean-field AMFI,
SCF converged in 18 iterations to `E = −2682.023058065291 Ha`.

The PySCF runs (2026-12-08, HPC2; the fork at `9afc83977`, which changes
Python only, on the compiled libraries of PySCF 2.14.0). `nso = 352` follows
from the spherical count and `ao = 176` is PySCF's spherical AO space. The
RI-JK object of the corpus, `scf.GHF(mol).x2c().density_fit()` with the 470
fitting functions, converged in 15 iterations to
`E = −2682.0348088989 Ha`; the direct-integral spin-free X2C GHF in 15
iterations to `E = −2682.0345170406 Ha`, 0.29 mHa below. The RHF of the SOMF
route converged to
`E = −2649.8540310212 Ha`, with `o` = 25 and `v` = 151. Each route was checked
against PySCF's own implementation at these extents: the RI-JK paper route
within 1.2e-6 (J, 6.3e-9 of its largest element; see §2 on the explicit `V^-1`)
and 1.8e-10 (K) of PySCF's RI-JK at the same density; the J/K
response route within 1.9e-14 (J) and 1.5e-13 (K); SOMF/CP-SCF within 1.3e-17,
1.3e-18, 3.9e-15 and 4.2e-16 in its four checks. The PySCF SCF is spin-free
X2C, the DIRAC SCF X2C with the AMFI spin–orbit term.

`dyall.v3z` was the reference until 2026-12-01 (298 spherical / 324 Cartesian,
`nso` 596, `o` 50, `v` 546, CD rank 1544, SCF 19 iterations to
`E = −2682.083740028346 Ha`). Its recordings at `v` = 100, 150 and 236 remain,
as the comparison set of the plan's 1.4. cc-pVTZ-DK was the basis of the three
PySCF corpora until 2026-12-08: 145 spherical / 164 Cartesian functions,
`nso` 290, `o` 50, `v` 240 for the spinor route and `o` 25, `v` 120 for the
spatial ones, with 418 fitting functions of cc-pVTZ-RI.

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

Under **Rule 2A** ([`cases_csv_format.md`](cases_csv_format.md) §3), contracted
(`K`) and operand-reusing (`M`/`N`) momentum axes inside a conserved momentum
sector enter the binary with domain `nk = 27` (labels `r, s, t`). Remaining
conserved channel momenta (`Q`/`q`), uncoupled outer momenta, pure-batch (`B`)
k-loops (`cd_ri_ao2mo_corpus`, `pbc_rccsd_t_corpus`, and pure-batch rows of
GDF-HF/GW/BSE/CCSD), and GW imaginary-frequency loops (`Nw = 100`, PySCF
`KRGWAC` default `nw = 100`, `nw_sigma = Nw + 1 = 101` under the verified
`fullsigma=True, rdm=True` route contract) remain outer-loop call multiplicities
(`calls` in `selection.csv`):

- `cd_ri_ao2mo_corpus`: `Nk² = 729` calls per row (one full ordered-pair sweep).
- `pbc_r_ri_gdf_hf_corpus`: `Nk = 27` for `density.occupied` and `exchange.matrix`; `1` for full-mesh `coulomb.*` and `energy.*`.
- `pbc_r_ri_gw_corpus`: `Nk·Nw = 2,700` for `response.polarizability` and `screened.left`; `Nk²·Nw = 72,900` for `sigma.contract`; `Nk²·Nw·(Nw + 1) = 7,362,900` for `sigma.green`; `Nk = 27` for `sigma.exchange`.
- `pbc_r_ri_bse_corpus`: `Nk = 27` for `response.static`, `screened.left`, `screened.right`, and `bse.screened_left`; `Nk² = 729` for `bse.screened`; `1` for `bse.coulomb` and `bse.sigma`.
- `pbc_rccsd_corpus`: `4` for `tau.t1_outer`; `2·Nk = 54` for `woooo.t1` and `wvvvv.t1`; `1` for the 9 full-mesh contractions (`fkc.t1`, `lki.w`, `lac.vovv`, `energy.w`, `energy.t1_fov`, `t1.outer_sv`, `t1.outer_so`, `t1.fov_theta`, `t1.w`); `Nk = 27` for the remaining 28 channel- or single-k-loop contractions.
- `pbc_rccsd_t_corpus`: exact `paper_kccsd_t_rhf` counts on the 3×3×3 Γ-centred mesh (`ℤ₃³`): `90,661,356` each for `T.connected.virtual` and `T.connected.occupied`, `591,948` for `T.disconnected`, and `2,663,766` for `T.energy.pw_rw`.

Per-call `macs`, `footprint`, and `peak` keep the exact single-contraction cost
benchmarked by a tensor library, while `calls` weights `work_share` and
`footprint_share` in §3.2 so method shares reflect real periodic workloads.

Reference run: PySCF 2.14.0, ASE 3.29.0, on `ps`, 2026-11-24. Driver:
`/home/ningyuan/projects/t4a_bench/calculation/diamond_333_reference.py`;
output: `diamond_333_direct-20261124T072529Z.log`. The KRHF/GDF SCF
(`exxdiv=None`) converged to `E = −10.121773462522 Ha` per cell.
SCF took 12.98 s on 16 threads; process wall time was 1:18.98 and peak RSS was
3.970 GiB. At these extents a single-sector c64 `v⁴` tensor is 0.1267 GiB, an
`Nk²·v⁴` `Q`-sector virtual tensor (`W_vvvv`) is 92.37 GiB, an `o³v³` tensor is
0.1502 GiB, and the full-`Nk²` GDF-factor upper bound is 6.139 GiB.
These are operand sizes, not the `A + B + 2C` tier quantity of §3.7.

### 4.5 Tier composition

Peak is `A + B + 2C` and MACs are per call, over the full pool at the §2 reference shapes, against the two §3.7 limits. Counts are taken before §3 thins the pool, so they are an upper bound on the tier-2 rows of the selection table. The f64 counts are memory-only; each c64 row is tier 1 only when it is below both limits.

| Suite | Reference | Pool rows | Tier 1, below both applicable limits | Tier 2, big-memory OR big-compute |
|---|---|---|---|---|
| Real | cc-pVTZ, `o=25 v=120 ao=145 naux=418` | 176 | 172 | **4** |
| Two-component molecular | `dyall.v2z` for all six corpora: `o=50 v=302 nso=352`, `ao=185` in DIRAC and `176` in PySCF, `o=25 v=151` for the spatial routes; `naux` 897 (CD rank) and 470 (RI-JK) | 101 | 77 | **24** |
| Periodic | diamond, `o=4 v=54 ao=58 naux=168 nk=27` (Rule 2A) | 69 | 61 | **8** |
| Pool | | 346 | 310 | **36** |

The real suite's four tier-2 rows are big-memory. Among the 24 molecular and 8 periodic c64 tier-2 rows, respectively 7 and 2 cross the memory limit, while 17 and 6 additional rows cross only the per-call-compute limit. The rest of this subsection's peak discussion characterizes the big-memory subset; it is not a complete list of tier-2 rows.

The largest row under budget is 13.17 GiB in the real suite
(`ccsd_gradient/gamma.ao_dot`), 44.44 GiB in the two-component molecular suite
(`cd_x2camf_eom_ccsd/i7.t1_oovv`, 93 % of the budget; 4 molecular rows lie
between 24 and 48 GiB) and 27.37 GiB in the periodic suite
(`pbc_rccsd/energy.w`, full-mesh `rstijab,rstijab->` dot product).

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

**Periodic suite, the 2 rows over budget.** Under Rule 2A (`nk = 27`), the two
full-virtual `Q`-sector contractions of `pbc_rccsd_corpus` cross 48 GiB because
they hold an `Nk²·v⁴` (`27² × 54⁴`, 92.37 GiB) `W_vvvv` sector:

| Peak | Corpus | Case | Why |
|---|---|---|---|
| 191.6 GiB | `pbc_rccsd` | `wvvvv.t1` | writes the `Nk²·v⁴` `rsabcd` sector (`2C = 184.7 GiB`) |
| 93.9 GiB | `pbc_rccsd` | `t2.vvvv` | reads the `Nk²·v⁴` `rsabcd` sector (`A = 92.4 GiB`) |

Every other periodic row stays below 48 GiB (the next largest is
`pbc_rccsd/energy.w` at 27.37 GiB).

### 4.6 Tier 2 carries execution classes that tier 1 lacks

Counting by the §1 execution class (GEMM-side fusion, shape kind, batch, packed) over the full pool, tier 2 is **not** a redundant superset:

| Suite | Classes in the pool | With a tier-1 member | **Only in tier 2** | Straddling the tier boundary |
|---|---|---|---|---|
| Real | 52 | 49 | **3** (4 rows) | 0 |
| Two-component molecular | 41 | 31 | **10** (18 rows) | 1 |
| Periodic | 30 | 30 | **0** (0 rows) | 2 |

The two periodic big-memory rows (`pbc_rccsd/t2.vvvv` in `GEMM M3 N3 K3 blocks 3-3-3` and `pbc_rccsd/wvvvv.t1` in `GEMM M5 N1 K1 blocks 3-2-3`) still share their classes with tier-1 members (`t2.oooo` and `t2.virtual_dress`, respectively). Across the full `c64` suite (62 classes total), 8 classes live only in tier 2 (16 rows) and 5 classes straddle the tier boundary. The cross-system `dot product M0 N0 K6` class pairs tier-1 `pbc_rccsd_t/T.energy.pw_rw` with tier-2 `cd_x2camf_ccsd_t/T.energy.w_v`.

**Every class found only in tier 2 has no member below both applicable limits.** For f64 this remains a memory-only statement; for c64 a class can be tier-2-only because every member is big-compute even when some or all fit 48 GiB.

| Suite | Class | Rows | Why no tier-1 member |
|---|---|---|---|
| Real | GEMM, `K=1`, M fused from 3, N fused from 3 | 2 | big memory |
| Real | outer product, M fused from 4, N fused from 2 | 1 | big memory |
| Real | dot product, K fused from 1 on both sides, packed | 1 | big memory |
| Two-component | GEMM, `K=1`, M fused from 4, N fused from 2 | 2 | big memory |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 3 | 1 | big memory |
| Two-component | outer product, M fused from 2, N fused from 4 | 1 | big memory |
| Two-component | dot product, K fused from 6 on both sides | 1 | big memory |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 2 | 2 | big memory |
| Two-component | GEMM `M2 N1 K2 blocks 3-2-2` | 1 | big compute |
| Two-component | GEMM `M2 N2 K1 blocks 2-2-2` | 1 | big compute |
| Two-component | GEMM `M2 N2 K2 blocks 2-2-2` | 5 | big compute |
| Two-component | GEMM `M2 N2 K2 blocks 3-3-2` | 1 | big compute |
| Two-component | GEMM `M2 N2 K2 blocks 3-3-3` | 3 | big compute |

The big-memory classes include low-intensity and degenerate-GEMM corners: the `K=1` GEMMs degenerate to an outer product plus a sum, the six-index dot products are pure reductions to a scalar, and the high-fusion `M`/`N` cases exercise packed gathers. The big-compute-only classes add ordinary fused GEMMs whose peaks fit 48 GiB but whose per-call MACs do not fit the routine-compute limit. The selection does not choose between the tiers: §3 keeps every row its steps take, and a row enters with the tier label its peak and, for c64, per-call MACs give it.

## 5. The two tiers

Tier 1 is routine memory-and-compute sized: below 48 GiB of peak for f64, and below both 48 GiB of peak and 1e11 per-call MACs for c64. Tier 2 is big-memory **OR** big-compute (§3.7); f64 remains memory-only. The big-memory rows are not a single population: they split by which operand dominates, and that says whether anything but the shape could bring them under the memory line.

### 5.1 What dominates each big-memory row

This table covers the 13 pool rows over the memory limit, not the additional c64 rows that are tier 2 only because of per-call compute. Splitting `A + B + 2C` into its terms (f64 uses 8 B/element, c64 16):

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
| Periodic | `pbc_rccsd/wvvvv.t1` | 191.6 | 6.8 | 0.0 | 184.7 | **2C** |
| Periodic | `pbc_rccsd/t2.vvvv` | 93.9 | 92.4 | 0.5 | 1.0 | **A** |

Two facts follow.

**The `2C` rows are budget-limited by a decision, not by physics.** Six of the
thirteen peaks (including `pbc_rccsd/wvvvv.t1`) are the comparison copy of the
output; `A` and `B` are small. If the second C is not required for a row, the
row shrinks by roughly half, but no row comes near the 48 GiB line:
`pbc_rccsd/wvvvv.t1` drops to 99.2 GiB, `T.connected.virtual` to 201.5 GiB,
`T.connected.cd_direct_outer` to 54 052 GiB. So dropping 2C does not move these
rows by itself — it is the `ijkabc`, `jkabP`, and `Nk²·v⁴` `W_vvvv` tensors
that do.

**The `A`/`B` rows cannot be helped by any budget.** `T.energy.root`,
`T.energy.w_v`, and `pbc_rccsd/t2.vvvv` hold a whole amplitude or `Q`-sector
virtual-ladder tensor as an operand. There is no comparison-copy lever; the
tensor itself is that large.

### 5.2 Rows in each tier

| Tier | Rule | Pool rows at the reference shape |
|---|---|---|
| **1** | **below 48 GiB** for f64; **below 48 GiB AND below 1e11 per-call MACs** for c64 | 310: 172 real + 77 two-component molecular + 61 periodic |
| **2** | **48 GiB and above OR, for c64, 1e11 per-call MACs and above** | 36: 4 real, 24 two-component molecular (7 big-memory + 17 big-compute-only), and 8 periodic (2 big-memory + 6 big-compute-only) |

Tier 2 has no upper bound in either dimension. Each row keeps its own peak as its memory requirement and its own per-call MACs as its compute cost. A tier-2 row is never reduced to a smaller shape to fit a host: it keeps the reference shape of §2, and where it can run is a question for the plan's target 1.6, not for the selection. The 70-row c64 selection and all reference extents are unchanged by this labeling rule.

### 5.3 Periodic suite

Under Rule 2A at the diamond extents of §4.4 (`ao=58`, `o=4`, `v=54`,
`naux=168`, `Nk=27`), the periodic pool spans both small pure-batch k-sector
kernels and realistic multi-k conserved-sector contractions:

| | Rows | Largest tier-1 peak | Rows over 48 GiB | Tier-2 rows, memory OR compute |
|---|---|---|---|---|
| Periodic (all six corpora) | 69 | 27.37 GiB (`pbc_rccsd/energy.w`) | **2** (`pbc_rccsd/wvvvv.t1` 191.6 GiB, `t2.vvvv` 93.9 GiB) | **8** |

Sixty-one of the 69 periodic pool rows (27 of the 30 selected periodic rows) fit tier 1, ranging from 2–30 MiB per-k / pure-batch kernels (`sigma.green`, `sigma.contract`, `bse.screened`, `cd_ri_ao2mo`) through 0.2–8 GiB fused k-sector contractions (`coulomb.*`, `screened.left`, `bse.coulomb`, `bse.sigma`, `t1.svovv`, `wvovo.t1_virtual`) up to 27.37 GiB (`pbc_rccsd/energy.w`). The two full-virtual `Nk²·v⁴` contractions of `pbc_rccsd` cross into tier 2 by memory, and six more periodic pool rows cross by per-call compute alone, including selected `pbc_rccsd/t2.wvoov_exchange`. **The periodic reference system itself is never enlarged:** the 3×3×3 diamond cell (`Nk=27`) stays fixed, and the cost table records both per-call cost and exact outer-loop call multiplicity (`calls`). Tiering reads only the former, never `calls × macs`.

## 6. Open items

- **The selection table is built and is not final.** `corpus/selection/selection.csv`
  (rebuilt 2026-12-01 for the `dyall.v2z` reference of the X2CAMF corpora,
  2026-12-08 for the three PySCF corpora, and 2026-12-09 for periodic Rule 2A
  plus call-multiplicity weighting) selects **135 of the 346 pool rows** with
  no pair declared: **65 real** (46 dominant, 19 signature; 61 tier 1, 4 tier 2)
  and **70 complex** (44 dominant, 26 signature; 55 tier 1, 15 tier 2). Nineteen
  selected rows are tier 2 (4 real `rccsd_t`, 12 molecular, and 3 periodic);
  eight c64 rows are tier 2 by per-call compute alone. Six execution classes are recorded without a
  row. Relative to the pre-Rule-2A table (126 rows), folding `nk = 27` into the
  four modified periodic corpora and weighting periodic method shares by exact
  outer-loop call counts (`calls`) adds 13 rows (8 periodic, 5 molecular
  two-component signature rows uncovered when periodic rows moved to higher-rank
  multi-k execution classes), drops 4 rows (`pbc_rccsd/t2.virtual`,
  `pbc_rccsd/t1.outer_so`, `pbc_rccsd_t/T.energy.pw_rw`, and
  `complex_ri_ghf_gks/coulomb.matrix`), and moves `pbc_rccsd/t2.vvvv` and
  `pbc_rccsd/wvvvv.t1` from tier 1 to tier 2. The real suite is unchanged.
  The c64 compute condition relabels exactly eight additional selected rows from tier 1 to tier 2; it changes no selected row or reference extent.
  The verification in the plan's 1.1 may still change the pool.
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
  complex extents are doubled (`o` 50 and `nso` 352 against `o` 25 and `ao` 145)
  and `naux` is 470 against 418.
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
- **Periodic loop representation (partially resolved 2026-12-09).** Under
  Rule 2A (`cases_csv_format.md` §3), contracted and operand-reusing momentum
  axes enter the binary contractions with domain `nk = 27`, and the remaining
  outer-loop call counts are now recorded in `selection.csv`'s `calls` column
  and weight periodic method shares (§3.2, §4.4). What remains open for the
  benchmark harness is how slicing offsets into stored multi-k tensors are
  expressed for the remaining pure-batch / channel-loop calls.
- **Headroom above the largest tier-1 row.**
  `cd_x2camf_eom_ccsd/i7.t1_oovv` needs 44.44 GiB of the 48 GiB budget and
  three further molecular rows lie between 24 and 48 GiB. The harness's own
  overhead has to fit beside them on the 64 GiB machine; that is checked when
  the rows are recorded.
- **Rank convention.** `naux = 897` is DIRAC's count in its 185-function
  Cartesian space (`dyall.v2z`); the `dyall.v3z` counts were 1544 Cartesian /
  1181 spherical. When a CD rank from another program is compared with DIRAC's,
  the d and f scale of §4.3 has to be taken into account first.
- **The Cholesky corpora are not held to the plan's `naux/ao` range
  (2026-12-08).** The benchmark plan asks 2.2–3.8 of the declared auxiliary
  basis (its §1.2, rule 1). A Cholesky-decomposed route has none: its rank is
  fixed by the decomposition threshold the method declares. The X2CAMF
  corpora's 897 vectors are 4.85 per Cartesian function and are reported as
  they are; the plan carries the same narration now.

- **The PySCF relativistic corpora run on `dyall.v2z` (2026-12-08).** The
  owner's principle is one basis and one system for every relativistic
  calculation, so `complex_ri_ghf_gks`, `somf_cpscf` and `complex_jk_response`
  followed the X2CAMF corpora. The two extent sets are no longer split (§2).
- **PySCF carries the same set as DIRAC.** Under the name `dyall-v2z` every
  exponent of H, C and Br is identical to DIRAC's file, and C₂H₃Br has 176
  spherical and 185 Cartesian functions there as well, with no linear
  dependence in the spherical space (smallest overlap eigenvalue 1.5e-3).
- **The two direct corpora moved by re-running.** `somf_cpscf` and
  `complex_jk_response` carry no auxiliary index: their extents on `dyall-v2z`
  are `ao` 176 and, for SOMF, `o` 25, `v` 151 (§4.2). No row of `somf_cpscf` is
  selected; `complex_jk_response/response.coulomb.matrix` stays tier 1 at
  14.30 GiB (6.59 on cc-pVTZ-DK).
- **`complex_ri_ghf_gks` runs on the auxiliary basis its paper requires**,
  `def2-universal-JKFIT` (Weigend 2008, the paper's ref. 22), 470 functions
  (§2). On this uncontracted basis it leaves 5.6 % in the largest element of K
  and 0.29 mHa in the SCF energy; its size puts `naux/ao` at 2.670, inside the
  plan's range. PySCF's even-tempered generator, 738 functions, was an interim
  of 2026-12-07 chosen by accuracy alone; its data were deleted on 2026-12-08.
- **The seed test's recording of this corpus's reference system is made
  again.** `ghf_ri@c2h3br` on the paper's auxiliary basis: 7 rows, 1305 MiB,
  the paper route within 4.1e-9 of PySCF's RI-JK in J (relative to its largest
  element, §2) and 1.8e-10 in K (against 1.0e-8 and 4.7e-12 on cc-pVTZ-RI);
  the extent entry for it in the seed test's experimental variant generator
  (`make_variants.py`) follows, and its three timing cases are generated again
  from it (HPC2 jobs 14404237 and 14404302). Its water case is not affected;
  its HBr case was recorded again the same day (the item below). All twelve
  timing cases of the seed test were then measured again on HPC2
  (`script/seed-timing/`, jobs 14405652 and 14405695; the fidelity table, job
  14405696), so the evidence of the plan page is one table from one machine.
- **The real suite's auxiliary basis is its paper's, and it leaves 2.44 Ha on
  C₂H₃Br (read and rechecked on 2026-12-08; kept as declared).** cc-pVTZ-RI
  (`naux` 418, §4.1) is the auxiliary basis the real RI corpora declare, and it
  is the one the RI-HF corpus's paper pairs with cc-pVTZ: Barca et al. name
  `cc-pVTZ-RIFIT` from the Basis Set Exchange, and that set and PySCF's
  `cc-pvtz-ri` are one basis, shell for shell, for H, C and Br (418 functions
  here; HPC2 job 14405778). The paper's molecules are light, where it reports
  errors below 100 μEh per atom. On C₂H₃Br the bromine core makes the RI-JK SCF
  2.440 Ha lower than the direct one, with errors of 9.66 Ha in an element of J
  and 11.87 Ha in one of K (largest elements 150 and 47), which the water
  fixtures of the corpus validations cannot show. A dedicated recheck on HPC2
  (job 14411893) confirmed this is not a misuse or misread: a hand-built RI fit
  reproduces PySCF's RI-JK to 5.9e-9 in J and 3.3e-10 in K (all 418 functions
  kept, smallest metric eigenvalue 3.01e-5); splitting the density into core
  and valence isolates the entire misfit to the bromine core (core density alone:
  max|ΔJ| 9.70, max|ΔK| 11.56 vs valence alone 0.039, 0.312; first-order energy
  error −2.44 Ha: core–core Coulomb −9.77, core–core exchange +6.84); and HBr
  shows the same −2.441 Ha whereas C₂H₃Cl is +2.79e-3 Ha and C₂H₄ is −9.15e-5 Ha.
  A JK-fitting set, the kind the two-component corpus's paper requires (§2),
  brings it to +9.8e-5 Ha (`cc-pVTZ-JKFIT`, 455 functions) or +8.5e-5 Ha
  (`def2-universal-JKFIT`, 470). Owner's decision (2026-12-08): keep the
  declared auxiliary basis (`cc-pVTZ-RI`) as it follows the paper.
- **The AO Cholesky vectors of the reference recording have an unscreened ERI
  tail; the seed keeps one rule for every row (2026-12-08).**
  `input_chol_ao` of job 14250998 is the two operands of the selected rows
  `ao.eri_direct` and, through its output, `ao.ladder` — both in the skipped AO
  block, so no recorded binary holds it. It holds no denormal, but 544,936 of
  its 122.8 M elements (0.44 %; 1.7 % of its nonzero elements; 272,468 per spin
  block across all 897 vectors) lie below 2⁻⁵³⁷, the median of them at 2⁻⁷⁷³
  and the smallest at 2⁻¹⁰²¹·⁹⁶: products of two of them are denormal or zero
  in standard IEEE arithmetic. Follow-up checks on HPC2 (jobs 14412056 and
  14412215) establish that these are genuine two-electron repulsion integrals
  produced by DIRAC's unscreened INTEREST/ExaCorr Cholesky code — not a
  mapping, truncation or Fortran defect: all 382 tail elements of the first
  vector match an independent unscreened McMurchie–Davidson formula to
  ≤ 2.1e-12 relative, and 100 % of the 272,468 per-block tail entries are
  two-atom pairs of tight `dyall.v2z` functions (`exp(−rexp·r²) ∈ [2⁻¹⁰²², 2⁻⁵³⁷]`),
  which `libcint` screens to exact zero. The file itself has zero denormals
  because `libtapp.so` (linked by `dirac.x`, built with `-Ofast`) carries
  `set_fast_math` as a constructor (`ldmxcsr 0x8040`): a process that loads
  it computes with FTZ and DAZ set on its main thread and on every thread it
  creates afterwards (job 14412989), so inside DIRAC the products of these
  elements are zero. Outside DIRAC, under IEEE arithmetic, the first binary
  of the block, `ao.eri_direct` (`Pus,Pvr->uvsr`, the vectors as both
  operands), would give a denormal result 8.0e6 times in its 1.68e13
  multiplications (one in 2.1 million) and underflow to zero 4.5e8 times
  (counted in job 14412989, not timed). In the seed test, operands whose
  products go denormal everywhere made tcontract 1.9–48× and TBLIS 1.6–69×
  slower. Owner's decision (2026-12-08): one seed rule for every row, no
  exception for these two rows, and the tail is not kept in the generated
  tensors. As implemented in the seed test's experimental variant generator,
  `corpus/seed_generator/make_variants.py` sets any drawn magnitude below
  `FLOOR = 2⁻⁵¹¹` to `0.0`, while `scope.json` continues to record the real
  quantiles faithfully. (The DIRAC scope script had squared the modulus and
  hidden this tail until 2026-12-08; corrected and tables rewritten in job
  14406272.) The production reference seed implementation keeps the same
  floor: see *`corpus/seed_generator/` holds two generators* below
  (2026-12-10).
- **The seed test's HBr case is recorded again on the corpus's auxiliary
  basis (2026-12-08).** `ghf_ri@hbr`, the seed test's small two-component
  system, was recorded on 2026-11-28 with cc-pVDZ and `cc-pVDZ-JKFIT` (194
  functions): a JK-fitting set, as it should be, but with no g shell on
  bromine, which left the SCF 0.674 Ha above the direct X2C GHF. It is
  recorded with `def2-universal-JKFIT` (284 functions) now, the set of the
  corpus: 4.0e-5 Ha from the direct SCF (HPC2 job 14405608: 12 rows, 104 MiB,
  the paper route within 7.9e-9 of PySCF's RI-JK in J relative to its largest
  element and 3.4e-12 in K), and its timing case (T9) is generated again from
  it (job 14405638). The orbital basis stays cc-pVDZ: the case is a small
  fixture of the seed test, not a row of the corpus.
- **`corpus/seed_generator/` holds two generators (2026-12-10).**
  `make_variants.py` is the seed test's experimental variant generator. It is
  kept unchanged as the evidence of that test, and the items above that name
  it are its record. The production reference seed implementation is
  `generator.py` with `rng.py` and `scope.py`: the one that
  `zqcbench_seed_manifest.json` defines for the 70 selected zqcbench rows and
  `verify_generator.py` checks, and the one that fills the L1 rows outside the
  anchor bundle and every L2 row. It keeps the one seed rule above (a drawn
  modulus below 2⁻⁵¹¹ is an exact zero, so every generated component is zero or
  normal), and its verifier fails on a scope table whose component products
  could fall below 2⁻¹⁰⁷⁴, where they are no longer representable. Its scope
  tables, their provenance (30 rows measured at the reference extents, 40
  declared) and its limitations are listed under *The seed and scope package
  for zqcbench* on the plan's 1.4 page. One row is one call: when a recording
  holds parallel call sites of one equation, the active site is the
  lexicographically smallest recorded tag and the others are `retired_sites`
  provenance, never active sites, tensors, anchor files or generation work.
  The three multi-site rows are `pbc_r_ri_gdf_hf_corpus/exchange.matrix`
  (`k0`), `pbc_r_ri_bse_corpus/response.static` (`call001`) and
  `pbc_r_ri_bse_corpus/screened.left` (`k0`). A canonical call's
  `external_momentum` is read off the recordings (spec §3.1): it is
  `unknown_fixed_representative` for `response.static` and for
  `pbc_r_ri_gw_corpus/screened.left`, whose recorders kept no momentum index
  of a call made several times. The manifest is 121 tensors, 37 anchor-bundle
  files and 159,054,256 bytes; earlier gate and smoke results belong to the
  old 127-tensor manifest.
- **Runtime manifest, provenance and external anchors (2026-12-16).** The seed
  manifest is split in two: `zqcbench_seed_manifest.json` is the runtime
  contract a run reads (extents, index domains, generator inputs, concrete
  operand tensors, Rule 2A realizations, the reference mesh), and
  `zqcbench_seed_provenance.json` is the evidence (policies, recordings, scope
  provenance, canonical-call choices, selection numbers, anchor records, a
  derived coverage block), bound to the runtime manifest by its SHA-256.
  kconserv is derived from the mesh by `momentum.py` — checked against
  `kpts_helper.get_kconserv` on every mesh the routes use and pinned by digest
  — and stored nowhere; the generator's constants are
  `generator_contract.json`'s, read by Python and the Rust port alike. The
  anchor index left the manifest for `corpus/anchor_bundle/index.json` (the
  same 37 files and 159,054,256 bytes), external statistical evidence: every
  L1 row runs on the seed generator, and the bundle serves only the
  real-versus-seeded statistics. The 121 tensors, 70 rows, canonical sites and
  outer momenta above are unchanged, as is every value of the evidence.
- **Delta-only provenance and the record binding (2026-12-17).**
  `zqcbench_seed_provenance.json` keeps only the evidence the runtime
  manifest does not carry (policies, citation, denormal policy, evidence
  files and recordings, the systems' recorded flags, the mesh's lattice and
  the record check that accepted it, each tensor's scope provenance, each
  row's entry reason, call count, scope provenance, recording sites and
  status, canonical-call choice and outer momentum, retired and unrecorded
  sites, note and anchor record) plus the bindings to the runtime manifest
  (file, schema, SHA-256), `generator_contract.json` and
  `corpus/anchor_bundle/index.json`; the full scope tables, the rows'
  selection numbers and full realizations, the anchor index's summary and
  the derived coverage block are gone (17,874 → 6,736 lines). The checks
  join the two artifacts by row and tensor name, derive every number with
  `derive.py` against the selection and recompute the coverage
  (`build_manifest.coverage_of`) from the pair whenever they report it. The
  runtime manifest binds the executable Rule 2A contract to its record under
  `momentum.record` (`call_realizations.json`, its schema and SHA-256): a
  run that realizes a call may check its record, and nothing else of the
  evidence is needed to run. Every value of the evidence that remains is
  unchanged, and the runtime manifest differs only by the added
  `momentum.record`.
