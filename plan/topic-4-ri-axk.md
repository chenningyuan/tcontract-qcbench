# Topic 4 · MO-based RI-AXK in the bench at the efficiency of manual blocking

> **Parallel with Topic 1.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing for the corpus and its route, which [1.1](1.1-method-list-and-case-set.md)–[1.4](1.4-paper-route-data.md) take as an input; the comparison needs [2.2](2.2-corpus-integration.md) · Owner: Corpus for the corpus and the route; ______ for the comparison*

**Why this topic.** The MO-based RI-AXK algorithm is an O(N⁵) method whose
published algorithm blocks by hand over the occupied orbitals. It enters the
bench at one imaginary-frequency grid point, so without numerical integration,
to test whether tcontract reaches the efficiency of that blocking without it.

- **Pin the source.** Chen, Agee and Furche, *J. Chem. Theory Comput.* **2018**,
  14, 5701, doi:10.1021/acs.jctc.8b00777: §3.2, eqs (13), (14), (16), (20)–(23),
  Table 1, and Algorithm 1 of the SI. Chen's dissertation (2019, §2.3.1,
  pp. 29–30) prints the same algorithm. Its §2.3.2 is the AO-based algorithm,
  which computes its integrals on the fly and is not transcribed. The paper and
  the SI are archived with the corpus.
- **Five rows at one frequency point.** The loop over quadrature points is
  dropped; `G` and the weight `w` are inputs. In the order of Algorithm 1:
  (2) `iaP,iaQ->PQ`, (3) `iaQ,QP->iaP`, (5) `iaP,jbP->iajb`, (6) `jaP,ibP->iajb`
  and (7) `iajb,iajb->`. Steps (5) and (6) are the N⁵ ones, `o²v²·naux` each and
  88 % of the method's work at the reference shape. The eigendecomposition of
  `Q`, the elementwise weights and the construction of `S` are transforms, not
  rows.
- **Two references for the route.** Eqs. (20)–(21) evaluated directly with dense
  matrices, and the SOX limit (`f` = 1/2) against the SOX energy from four-index
  ERIs. Both pass before any operand is extracted; the verified route then
  produces the L1 operands in [1.4](1.4-paper-route-data.md).
- **Step (7) is not transcribed as printed.** Algorithm 1 sums the pairs `i ≤ j`
  with the weight `w/π`, which counts the blocks with `i = j` twice; they carry
  `w/(2π)`. The row keeps the unrestricted sum with the coefficient `w/(2π)`.
  `CORPUS.md` records the half-sum and this weight, together with what the
  original implementation did, which is confirmed with the mentor.
- **Both N⁵ steps, or a recorded decision.** Under the selection rule, steps (5)
  and (6) are one family — the same GEMM problem in two output orders — so one
  becomes a corpus row and the other its index-order variant; which one follows
  from the case ids. Decide whether that is enough for the comparison below and
  record the decision, in the rules file if the rule changes.
- **The blocked reference.** Algorithm 1's loop over blocks of occupied
  orbitals, run for one contraction at a time and writing the same dense output
  as the bench row. It uses neither the `i ≤ j` half-sum nor the fusion of (5),
  (6) and (7), because a binary contraction can express neither. Confirm this
  reading of the requirement with the mentor before the first comparison.
- **Verdict per N⁵ row.** tcontract against the reference, at the reference
  shape and on the work ladder of [1.5](1.5-l2-condition-set.md), where the
  `(o·v)²` output grows from 69 MiB to several GiB. Each row records its
  planner route instead of assuming it: at tcontract-rs 42ae49d1, step (5)
  takes the copy-free GEMM route, and step (6), whose output order interleaves
  the two GEMM sides, does not fuse and takes the packed driver. A row is
  matched when tcontract's time lies within the measured spread of the
  reference's or below it; one that is not is reported with its route and the
  ratio.
- **Output** — the corpus directory (`cases.csv`, `CORPUS.md`,
  `build_corpus.py`, `verify_paper_route.py`, `validation.json`) passing the
  lint of [`corpus_check_runbook.md`](../corpus/corpus_check_runbook.md); the
  blocked reference; and the verdict table, with a statement of what it does
  not cover: the fused form of Algorithm 1, and the half-sum, which is a rank-k
  update that tcontract has only as a serial reference kernel.

**Background pointers.**

- The paper's author's version: `escholarship.org/uc/item/5r47j5w3`. The SI
  with Algorithm 1 is on ACS Figshare (`ct8b00777_si_001.pdf`, CC BY-NC 4.0).
- The dissertation: `escholarship.org/uc/item/8wg315rx`, chapter 2, §2.2–2.4.

---

← [Topic 3 · Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md) · [Work list](README.md)
