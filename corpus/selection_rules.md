# Selection rules for the QC benchmark corpus

**Status:** normative for choosing which binary contractions of the pool in this
directory are timed. It replaces the top-two-formal-rung rule.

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
measured weight, execution class and feasibility instead. See
[corpus_check_runbook.md](corpus_check_runbook.md) for how a corpus is verified,
and [cases_csv_format.md](cases_csv_format.md) for the row format.

---

## 1. Terms

- **Reference system** — the molecule or crystal, orbital basis and auxiliary
  basis declared in §2. Its extents fix every row's shape.
- **Cost table** — one line per pool row at a reference shape: the GEMM sides
  `m, n, k`, batch extent, MACs, peak memory, arithmetic intensity and, after the
  smoke pass, baseline wall time.
- **Family** — one contraction up to index order: same GEMM problem and the same
  role and extent type for every index of every tensor. Members differ only in
  the order in which they write those indices.
- **Execution class** — what decides how an engine runs a row:
  1. how many indices fuse into each GEMM side, and whether a batch index exists;
  2. which of the three tensors need three or more contiguous blocks;
  3. the shape kind — ordinary GEMM, matrix–vector, outer product, dot product,
     batched;
  4. packed extents, and the dtype.
- **Fusable** — each GEMM side's indices are contiguous in every operand. This is
  tcontract's own test for its copy-free GEMM route
  (`crates/tcontract/src/strategy/faer.rs:134` in tcontract-rs); rows failing it
  take the packed driver.
- **Weight** — a row's share of its method's baseline time at the reference
  shape.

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
| `zqcbench` (c64), X2CAMF corpora | C₂H₃Br | **Dyall `dyall.v3z`**, natively uncontracted: 298 spherical / 324 Cartesian functions | **Cholesky decomposition, threshold 1.0D-4**, rank 1544 (measured, §4.3) | **DIRAC 26.1**, X2C + AMFI |
| `zqcbench` (c64), SOMF / JK / GHF corpora | C₂H₃Br | cc-pVTZ-DK, contracted, 145 spherical functions | cc-pVTZ-RI (DF), `naux` 418 | PySCF 2.14.0 |
| periodic (c64) | diamond, two-carbon fcc primitive cell | ccGTO cc-pVTZ-LC | normal cc-pVTZ-LC-fit (GDF); `gth-hf-rev` pseudopotential | PySCF |

**Why DIRAC and an uncontracted basis for the X2CAMF corpora** (decision of
2026-11-25):

- DIRAC's AMFI accepts only decontracted basis sets (`src/amfi/amfi1.F`:
  `AMFI: only decontracted basis sets can be used!`).
- The uncontracted basis that is designed for the purpose is Dyall's. DIRAC's
  manual advises to use Dyall's sets whenever they are available and notes that
  the files are uncontracted (`doc/molecule_and_basis/basis.rst`). `dyall.v3z`
  is natively uncontracted — H 9s2p1d, C 14s8p2d1f, Br 23s16p10d1f — so no
  `.UNCONTRACT` is needed. Splitting the DK-contracted cc-pVTZ-DK instead would
  not give a designed basis: its contraction coefficients are fitted for the DK
  Hamiltonian.
- No public program runs X2CAMF coupled cluster with Cholesky decomposition on a
  contracted basis. In CFOUR 2.1 public the `CHOLESKY` and `TOL_CHOLESK` keywords
  are accepted and inert (a test run with `CHOLESKY=ON` wrote ordinary MO
  integral lists), the CC stages contain no complex arithmetic, and its AMFI is
  an interface to an external program; the implementation of the X2CAMF-CD paper
  (Zhang et al., JCTC 2024, 20, 787) is in the internal version. OpenMolcas has
  AMFI and Cholesky decomposition but no two-component CC; PySCF has no AMFI.
- DIRAC's coupled cluster has no DF/RI: Cholesky decomposition is its only route
  with an auxiliary index (`.MOINT_SCHEME 42`, TAL-SH executor).

**Why the PySCF corpora keep the contracted basis.** The three pure-PySCF
corpora (`somf_cpscf`, `complex_jk_response`, `complex_ri_ghf_gks`) carry their
two-electron spin-orbit through explicit integrals and need no AMFI, so the
reason for decontracting does not apply to them.

**What the split costs.** The c64 suite no longer shares one extent set: `ao` is
145 for the PySCF corpora and 298 / 324 for the X2CAMF corpora, and `v` is 240
against 546. Seven rows that fitted the 48 GiB budget on one extent set no
longer do (§4.5).

The two-component description is a declared property of the suite, not an extent
doubling: `o` and `v` count complex spinors and `nso` is twice the number of
spherical basis functions. An AO-labelled index takes the integral space of the
program that computes it: 324 for the X2CAMF corpora (DIRAC's Cartesian space,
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

## 3. Rules, in the order they are applied

Rules 1–6 decide **which rows enter**. Rules 7–11 decide **how the entered rows
are run and reported**.

| # | Rule | Statement |
|---|---|---|
| 1 | Cost table | For every pool row at the reference shape, write the GEMM sides, MACs, peak memory and intensity into the cost table. `degree`, the `macs` monomial, `sequence` and the formal rung describe a row; they never select one. |
| 2 | Weight is measured time | Run a smoke pass of the baseline over the whole feasible pool. A row's weight is its share of its method's baseline time. MAC share may not stand in for it: in the previous campaign's measured cells, 9 of 72 real and 21 of 105 complex cells had a MAC share below a third of their time share. |
| 3 | Dominant rows | Per method, take rows in descending weight while each holds at least 1 % of the method's weight and the running total is below 90 %. |
| 4 | Signature rows | An execution class with no dominant row takes the highest-weight pool row of that class. A class whose only rows are over budget is not a declared hole: it is measured at tier 2 under rule 7, and §4.6 lists which classes those are. |
| 5 | Sentinels | After each official recording, pin the worst and the best cell per dtype, route and intensity bin. A sentinel stays until its cause is fixed and for one release after. |
| 6 | One row per family | Among the rows taken so far, keep only the highest-weight member of each family. The dropped members become the levels of the layout knob on the kept row. |
| 7 | Tiers after selection | Only after rules 1–6 have run, read peak memory from the cost table. Peak is `A + B + 2C` (the second C is the comparison copy kept for cross-repository checking) and the tier-1 budget is 48 GiB. A row over budget keeps its place, gets a tier label and its own budget. Time is never a criterion. **A class that exists only in tier 2 is measured at tier 2**, because otherwise the benchmark would silently drop an execution regime it cannot express at 48 GiB (§4.6). |
| 8 | Knobs, not more rows | Size is the work ladder, which also lifts a tiny signature row above call-overhead size. Layout is the family variants from rule 6. Threads are the thread ladder. A fusable row is measured on both engine routes and every row records its route. In c64 tcontract sends every fusable row with `m·n·k > 131072` to its packed driver (`FaerLimit::c64`), so the route comparison needs a harness arm that lifts the limit. |
| 9 | Pairs and floors | A real/complex pair is one family measured in both suites; pairs are the only real-versus-complex rows. Each family also gets a plain GEMM of the same `(m, n, k)` as a companion row, which gives each engine's packing overhead. Companion rows are synthetic, not corpus rows. |
| 10 | Report | Every row records its entry reason (dominant, signature or sentinel), its weight, its tier and its route. The headline is a per-method weighted geometric mean of the speedup; a per-case median answers a different question. |
| 11 | One script, one lint | A script builds the cost table and the case table from `cases.csv` and the reference declaration. The lint fails on two selected rows of one family, an uncovered class with no recorded hole, or an over-budget row without a tier label. |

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
| Basis | `dyall.v3z`, natively uncontracted | cc-pVTZ-DK, contracted | cc-pVTZ-DK, contracted |
| Shells per atom | H 9s2p1d, C 14s8p2d1f, Br 23s16p10d1f | H 14, C 30, Br 43 functions | same |
| Spherical functions | **298** | **145** | **145** |
| Cartesian functions | 324 | 164 | 164 |
| `nso` (spinors) = 2 × spherical | **596** | 290 | not used (spatial orbitals) |
| `o` | **50** | 50 | 25 |
| `v` | **546** | 240 | 120 |
| `v/o` | 10.92 | 4.80 | 4.80 |
| Kramers pairs | 298 | 145 | not used |
| `ao`, extent of an AO-labelled index | **324** | 145 | 145 |
| `naux`, CD rank at 1.0D-4 | **1544** | — | — |
| `naux`, cc-pVTZ-RI | — | 418 | not used |
| `naux/ao` | 4.765 | 2.883 | — |
| `naux/v` | 2.83 | 1.74 | — |

For the X2CAMF corpora DIRAC reports 324 orbitals in the symmetry basis, deletes
26 of them by the spherical projection and none for linear dependence (smallest
overlap eigenvalue 1.8e-3), and runs the SCF on `NORB = 298`. `nso = 596` follows
from the spherical count; `ao = 324` is the space of the Cholesky vectors, see
§4.3. With the spherical pair instead (`ao` 298, rank 1181) no row changes tier
(§4.5).

The run: closed shell, 50 electrons, X2C with the molecular mean-field AMFI,
SCF converged in 19 iterations to `E = −2682.083740028346 Ha`.

### 4.3 Measured cost of obtaining the Cholesky rank

| Basis | AO space of the decomposition | Threshold | Vectors | Time | Peak RSS |
|---|---|---|---|---|---|
| **Dyall `dyall.v3z`** | **324 Cartesian** | **1.0D-4** | **1544** | **4.3 min decomposition, 6.9 min total** | **5.5 GiB** |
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
accuracy. The reference rank is therefore **1544**.

**In which AO space the rank lives.** ExaCorr decomposes the two-electron
integrals over *Cartesian* functions: `exacorr_respect.F90` sets
`ao_basis%basis_angular = 1`, and `nfunctions` then returns `l(l+1)/2`
components per shell (`exacorr_global.F90:276`): 1, 3, 6 and 10 for s, p, d, f.
For `dyall.v3z` that space has 324 functions (C 60, H 21, Br 141). The SCF runs
on the 298 spherical functions. The measured ranks therefore belong to the
Cartesian count — 164 for the contracted and 268 for the decontracted cc-pVTZ-DK,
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
(spherical) vectors. The benchmark declares the DIRAC value, 1544, because DIRAC
is the reference program and the value is reproducible from the recorded input.
It is a conservative count: DIRAC's residual is, pair for pair, at least as small
as the nominal threshold asks. §4.5 shows that the tier split is the same for any
rank from 1145 to 2508.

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
These are operand sizes, not the `A + B + 2C` tier quantity of rule 7.

### 4.5 Tier composition

Peak is `A + B + 2C` at a 48 GiB budget, over the full pool at the §2 reference
shapes. Counts are taken before rules 3–6 thin the pool, so they are an upper
bound on the final case table's tier split.

| Suite | Reference | Pool rows | Tier 1 | Over 48 GiB |
|---|---|---|---|---|
| Real | cc-pVTZ, `o=25 v=120 ao=145 naux=418` | 176 | 172 | **4** |
| Two-component molecular | X2CAMF: `dyall.v3z`, `o=50 v=546 nso=596 ao=324`, CD rank 1544; PySCF corpora: cc-pVTZ-DK | 101 | 87 | **14** |
| Periodic | diamond, `o=4 v=54 ao=58 naux=168` | 69 | 69 | **0** |
| Pool | | 346 | 328 | **18** |

The largest row under budget is 13.17 GiB in the real suite
(`ccsd_gradient/gamma.ao_dot`), 44.42 GiB in the two-component molecular suite
(`cd_x2camf_ccsd/t2.ring_t1t1`, 93 % of the budget; 17 molecular rows lie
between 24 and 48 GiB) and 0.31 GiB in the periodic suite.

**Real suite, the 4 rows over budget** — all `rccsd_t_corpus`, all the (T) step:

| Peak | Case | Why |
|---|---|---|
| 402.7 GiB | `T.connected.virtual` | writes the full `ijkabc` tensor |
| 402.4 GiB | `T.connected.occupied` | same |
| 402.4 GiB | `T.disconnected` | same |
| 67.1 GiB | `T.energy.root` | six-index contraction into a scalar |

Nothing else in the real suite is near the line: the next row is at 13.17 GiB.

**Two-component molecular suite, the 14 rows over budget.** Seven are the rows
that were already over budget on one shared basis, and seven are the price of
the uncontracted Dyall basis, whose virtual space is 2.3 times larger:

| Peak | Corpus | Case | Why |
|---|---|---|---|
| 623 518 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_direct_outer` | writes the full `ijkabc` tensor |
| 623 518 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_exchange_outer` | same |
| 606 383 GiB | `cd_x2camf_ccsd_t` | `T.connected.occupied` | same |
| 606 382 GiB | `cd_x2camf_ccsd_t` | `T.disconnected.t1_ovov` | same |
| 606 371 GiB | `cd_x2camf_ccsd_t` | `T.energy.w_v` | reads the full `ijkabc` tensor twice |
| 34 312 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_direct_inner` | writes `jkabP`, `o²v²·naux` |
| 34 312 GiB | `cd_x2camf_ccsd_t` | `T.connected.cd_exchange_inner` | same |
| 333.3 GiB | `cd_x2camf_ccsd` | `ao.eri_direct` | writes the AO four-index tensor `uvsr` |
| 333.3 GiB | `cd_x2camf_ccsd` | `ao.eri_exchange` | same |
| 253.7 GiB | `cd_x2camf_eom_ccsd` | `i7.t1_oovv` | writes `kacd`, `o·v³` |
| 175.9 GiB | `cd_x2camf_ccsd` | `ao.ladder` | reads `uvsr` |
| 143.5 GiB | `cd_x2camf_eom_ccsd` | `sigma2.i3` | reads `jcab`, `o·v³` |
| 132.4 GiB | `cd_x2camf_eom_ccsd` | `sigma1.i7` | reads `jabc`, `o·v³` |
| 121.3 GiB | `cd_x2camf_eom_ccsd` | `response.t2` | reads `kabc`, `o·v³` |

The rank does not move the tier line: the same 14 rows are over budget for every
rank from 1145 to 2508. The rank enters only `T.connected.cd_*_inner`
(25 448 GiB at rank 1145, 55 728 GiB at rank 2508). Nor does the AO convention:
with the spherical pair (`ao` 298, rank 1181) the set is the same and only
`ao.eri_direct`, `ao.eri_exchange` (238 GiB) and `ao.ladder` (127 GiB) change.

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
| Two-component | GEMM, `K=1`, M fused from 4, N fused from 2 | 2 | 623 518 GiB |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 3 | 1 | 606 383 GiB |
| Two-component | outer product, M fused from 2, N fused from 4 | 1 | 606 382 GiB |
| Two-component | dot product, K fused from 6 on both sides | 1 | 606 370 GiB |
| Two-component | GEMM, `K=1`, M fused from 3, N fused from 2 | 2 | 34 312 GiB |

What these classes are, physically and for the engine:

- **The `K=1` GEMMs** degenerate to an outer product plus a sum, so there is no
  contraction to fuse at all and packing dominates the call.
- **The six-index dot products** (`T.energy.w_v`, `T.energy.root`) are pure
  reductions to a scalar — the lowest-intensity shape the corpus contains.
- **The high-fusion `M`/`N` cases** interleave many indices into one GEMM side,
  which is exactly where the packed driver's gather path is exercised.

These are the shapes a stratified benchmark most needs: the low-intensity and
degenerate-GEMM corners are where the two libraries differ most. **Tier 2 is
therefore a required part of the measurement, not an optional appendix.** Rule 7
says so: a class that exists only in tier 2 is measured at that tier's budget,
and its results are reported with the tier label.

## 5. Tier budgets

Tier 1 is 48 GiB (§3 rule 7). The rows above it are not a single population:
they split by which operand dominates, and that decides whether a row can be
measured at the reference shape at all.

### 5.1 What dominates each row above tier 1

Splitting `A + B + 2C` into its terms (f64 uses 8 B/element, c64 16):

| Suite | Case | Peak | A | B | 2C | Dominant |
|---|---|---|---|---|---|---|
| Real | `T.connected.virtual` | 402.7 | 0.3 | 0.1 | 402.3 | **2C** |
| Real | `T.connected.occupied` | 402.4 | 0.0 | 0.1 | 402.3 | **2C** |
| Real | `T.disconnected` | 402.4 | 0.1 | 0.0 | 402.3 | **2C** |
| Real | `T.energy.root` | 67.1 | 33.6 | 33.6 | 0.0 | **A and B** |
| Two-component | `T.connected.cd_direct_outer` | 623 518.3 | 17 147.2 | 0.6 | 606 370.5 | **2C** |
| Two-component | `T.connected.cd_exchange_outer` | 623 518.3 | 17 147.2 | 0.6 | 606 370.5 | **2C** |
| Two-component | `T.connected.occupied` | 606 382.6 | 11.1 | 1.0 | 606 370.5 | **2C** |
| Two-component | `T.disconnected.t1_ovov` | 606 381.6 | 0.0 | 11.1 | 606 370.5 | **2C** |
| Two-component | `T.energy.w_v` | 606 370.5 | 303 185.2 | 303 185.2 | 0.0 | **A and B** |
| Two-component | `T.connected.cd_direct_inner` | 34 312.3 | 11.1 | 6.9 | 34 294.4 | **2C** |
| Two-component | `T.connected.cd_exchange_inner` | 34 312.3 | 11.1 | 6.9 | 34 294.4 | **2C** |
| Two-component | `ao.eri_direct` | 333.3 | 2.4 | 2.4 | 328.4 | **2C** |
| Two-component | `ao.eri_exchange` | 333.3 | 2.4 | 2.4 | 328.4 | **2C** |
| Two-component | `i7.t1_oovv` | 253.7 | 0.0 | 11.1 | 242.5 | **2C** |
| Two-component | `ao.ladder` | 175.9 | 164.2 | 3.9 | 7.8 | **A** |
| Two-component | `sigma2.i3` | 143.5 | 121.3 | 0.0 | 22.2 | **A** |
| Two-component | `sigma1.i7` | 132.4 | 121.3 | 11.1 | 0.0 | **A** |
| Two-component | `response.t2` | 121.3 | 0.0 | 121.3 | 0.0 | **B** |

Two facts follow, and they set the budget.

**The `2C` rows are budget-limited by a decision, not by physics.** Twelve of the
eighteen peaks are the comparison copy of the output; `A` and `B` are small. If
the second C is not required for a row, the row shrinks by roughly half, but no
row comes near the 48 GiB line: `T.connected.virtual` drops to 201.5 GiB,
`T.connected.cd_direct_outer` to 320 333 GiB. So dropping 2C does not move these
rows by itself — it is the `ijkabc`, `jkabP` and `uvsr` tensors that do.

**The `A`/`B` rows cannot be helped by any budget.** `T.energy.root`,
`T.energy.w_v` and `response.t2` hold a whole amplitude tensor as an operand.
There is no comparison-copy lever; the tensor itself is that large.

### 5.2 The budget ladder

| Tier | Budget (`A + B + 2C`) | Rows at the reference shape | Host requirement |
|---|---|---|---|
| **1** | **48 GiB** | 328: 172 real + 87 two-component molecular + 69 periodic | weekly test machine, 64 GiB RAM |
| **2** | **1 TiB** | 11: the 4 real `rccsd_t` rows (67–403 GiB) and 7 molecular rows (121–333 GiB) | 1.5 TiB RAM node |
| **3** | **measured on a work-ladder point** | 7 molecular rows, all `cd_x2camf_ccsd_t` (34 312–623 518 GiB) | no single node |

The seven tier-3 rows keep their *structure* — the fusion pattern, the `K = 1`
degeneracy, the dot-product reduction — and are measured at the largest size
whose peak fits the tier-2 budget, 1 TiB. Rule 8 provides the mechanism; the
tier label records the realised extents. Two reductions reach that point:

| Rows | Peak at the reference shape | `o` reduced only | `o` and `v` reduced together |
|---|---|---|---|
| `T.connected.cd_direct_outer`, `cd_exchange_outer` | 623 518 GiB | `o` 5, `v` 546 → 778 GiB | `o` 16, `v` 175 → 835 GiB |
| `T.connected.occupied`, `T.disconnected.t1_ovov`, `T.energy.w_v` | 606 371–606 383 GiB | `o` 5, `v` 546 → 606 GiB | `o` 17, `v` 186 → 942 GiB |
| `T.connected.cd_direct_inner`, `cd_exchange_inner` | 34 312 GiB | `o` 8, `v` 546 → 885 GiB | `o` 20, `v` 218 → 876 GiB |

The second column keeps `v/o` at the reference value of 10.9; the first leaves
`v/o` between 68 and 109. The second is the proposed default because it keeps
the shape of the real system; the choice is open (§6).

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

- **Periodic loop representation.** The periodic rows stay at the diamond
  reference. What is not decided is how the harness expresses the k loop: the
  number of calls per recording and the slicing offsets into the stored tensors
  are execution metadata and need a place in the cost table.
- **Tier-3 realised extents are not chosen.** §5.2 gives the two candidate
  reductions and proposes `o` and `v` reduced together. The pick has to be
  recorded before the first tier-3 recording.
- **Headroom above the largest tier-1 row.** `cd_x2camf_ccsd/t2.ring_t1t1`
  needs 44.42 GiB of the 48 GiB budget and 16 further molecular rows lie between
  24 and 48 GiB. The smoke pass has to confirm that the harness's own overhead
  fits beside them on the 64 GiB machine.
- **Weight measurement:** rules 2, 3, 4 and 6 need the smoke pass. The tier
  composition in §4.5 and §5 uses peak memory only and does not depend on
  weights; the *selection* does.
- **Route comparison arm:** the harness cannot currently lift `FaerLimit::c64`
  (no knob sets `faer_limit`), which rule 8 needs.
- **Rank convention.** `naux = 1544` is DIRAC's count in its 324-function
  Cartesian space. If the X2CAMF corpora are ever re-based on a
  spherical-harmonic implementation, the pair is (`ao` 298, rank 1181); no row
  changes tier (§4.5). When a CD rank from another program is compared with
  DIRAC's, the d and f scale of §4.3 has to be taken into account first.
