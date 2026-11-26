# Topic 4 · MO-based RI-AXK in the bench at the efficiency of manual blocking

> **Parallel with Topic 1.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing for the corpus and its route, which feed the verification and L1 data production in [1.1](1.1-method-list-and-case-set.md); the comparison needs [2.2](2.2-corpus-integration.md) · Owner: Corpus for the corpus and the route; ______ for the comparison*

**Why this topic.** The MO-based RI-AXK algorithm is an O(N⁵) method whose
Algorithm 1 loops, by hand, over blocks of occupied orbitals and never forms
its two large matrices whole. It enters the bench at one imaginary-frequency
grid point, to test whether tcontract reaches the efficiency of that blocking
without it.

- **The two N⁵ contractions.** Steps (5) `iaP,jbP->iajb` and (6) `jaP,ibP->iajb`
  of Algorithm 1 in Chen, Agee and Furche, *J. Chem. Theory Comput.* **2018**,
  14, 5701, doi:10.1021/acs.jctc.8b00777 (§3.2; Algorithm 1 is in the SI). Each
  is a Gram matrix of `o·v` rows with `k = naux` and costs `o²v²·naux`;
  together they are 88 % of the method's work at the reference shape. The
  algorithm's other three contractions are transcribed with them; step (7)
  keeps the unrestricted sum, because the printed half-sum counts the pairs
  with `i = j` twice.
- **What Algorithm 1 does.** The block loop starts at step (3). In (3) and (4)
  it only moves where `R` is computed, one orbital at a time. In (5)–(7) it
  changes what is computed: `P` and `(ja|ib)` are formed one pair `(i, j)` with
  `i ≤ j` at a time, inside loops over blocks `I` of occupied orbitals, and
  reduced at once; neither is ever a whole array. The paper gives no GEMM
  shapes, block size or BLAS granularity, and does not call this a split; that
  the pieces make up the two contractions above is an identity, recorded as
  such in `CORPUS.md`.
- **Route.** The whole algorithm is run once, for `S`, `Q`, its
  eigendecomposition and `R`. It is checked against Eqs. (20)–(21) evaluated
  directly and, in the SOX limit (`f` = 1/2), against the SOX energy from
  four-index ERIs, before it produces the L1 operands in
  [1.1](1.1-method-list-and-case-set.md).
- **Selection.** Steps (5) and (6) are one family under the rule: one is a
  corpus row, the other its index-order variant, decided by the case ids. Both
  are measured for the verdict. Record whether that suffices, or the rule
  change that makes both corpus rows.
- **The blocked reference.** Algorithm 1's loops applied to one contraction at
  a time, over all pairs `(i, j)`, writing the same dense output as the bench
  row; a binary contraction can express neither the `i ≤ j` half-sum nor the
  fusion of (5), (6) and (7). Per contraction, not the whole algorithm: as
  printed, line (4) recomputes `R_j` for every block before `j`, so the cost of
  (3) and (4) depends on a block size the paper does not give. Confirm this
  reading with the mentor before the first comparison.
- **Verdict per contraction.** tcontract against the reference, at the
  reference shape and on the work ladder of [1.4](1.4-l2-condition-set.md),
  where the `(o·v)²` output grows from 69 MiB to several GiB. Step (5) takes
  the copy-free GEMM route; step (6), whose output order interleaves the two
  GEMM sides, does not fuse and takes the packed driver (tcontract-rs
  42ae49d1). A contraction is matched when tcontract's time lies within the
  measured spread of the reference's or below it.
- **Output** — the corpus, with its route passing both references; the blocked
  reference; and the verdict table for the two contractions, stating what it
  does not cover: the fused form of Algorithm 1 and the half-sum.

---

← [Topic 3 · Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md) · [Work list](README.md)
