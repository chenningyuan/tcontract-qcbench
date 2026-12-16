# Topic 4 · MO-based RI-AXK, whole Algorithm 1, blocked against unblocked

> **Orthogonal to Topic 1. It adds a third layer, L3, with its own corpus; that corpus shares nothing with the L1 and L2 corpus.** [Work list](README.md) · [Mind map](mindmap.html)

- [ ] *Needs: nothing from Topic 1. Both routes are built from binary contractions only, so any contraction library can run them · Owner: ______*

**Why this topic.** The MO-based RI-AXK algorithm is an O(N⁵) method whose
published algorithm, Algorithm 1, blocks by hand over the occupied orbitals.
The question is whether that blocking still pays when every step is a binary
contraction. The whole algorithm is run twice, once on whole tensors and once
with the paper's block loops, and the two whole-run times are compared.

- **The whole of Algorithm 1, at one frequency point.** Steps (1)–(7) of
  Algorithm 1 in Chen, Agee and Furche, *J. Chem. Theory Comput.* **2018**, 14,
  5701, doi:10.1021/acs.jctc.8b00777 (§3.2; Algorithm 1 is in the SI). The loop
  over quadrature points is dropped: one imaginary frequency `ω` with its
  weight `w`, and no numerical integration.
- **`S`, `X`, `f₂(q)^½` and `G` are given in advance.** They are inputs of the
  bench. The algorithm therefore starts at step (3); building `S`, building `Q`
  and its eigendecomposition `Q = XqXᵀ` are not part of the timed work.
- **Steps (3), (4) and (7) are rewritten as binary contractions.** As printed
  they are not: (3) and (4) scale by the elementwise weights `2G_ia` and
  `f₂(q)^½`, and (7) multiplies two matrices element by element and sums.
  tcontract takes binary contractions only, so each becomes one contraction:
  - (3) `nm,mP->nP`, where `A` is the diagonal matrix `2G` on the pair index
    `ia` and `B` is `S` reshaped to `(ia, P)`;
  - (4) `nQ,QP->nP`, where `B` is `X` with its columns scaled by `f₂(q_P)^½`;
  - (7) `nm,nm->`, the dot product of `P` and `(ja|ib)` over all their indices,
    carrying `w/(2π)`.
  The factor `2` of `R = 2GSX f₂(q)^½` goes with (3) and the square root with
  (4).
- **Steps (5) and (6) are binary contractions as printed.** (5) `iaP,jbP->iajb`
  and (6) `jaP,ibP->iajb`, each a Gram matrix of `o·v` rows with `k = naux`.
- **Two routes over the same contractions.**
  - *Unblocked:* one contraction on whole tensors per step. Five in all; the
    two `(o·v)²` matrices `P` and `(ja|ib)` are formed whole.
  - *Blocked:* the loops of Algorithm 1 — for each block `I` of occupied
    orbitals, for each `j ≥ min I`, for the `i ≤ j` of `I` — with every step
    still a binary contraction: (3) once per block, (4) once per `j`, and for
    each pair `(i, j)` one `v × v` Gram tile for (5), one for (6) and one dot
    product for (7). No `(o·v)²` matrix is formed.
- **The blocked route visits each pair `(i, j)` with `i ≤ j` exactly once.**
  For `I = (1, 2, 3)` that is (1,1); (1,2), (2,2); (1,3), (2,3), (3,3): six
  pairs, whatever the block size.
- **Step (7) carries the weights that make the two routes equal.** The
  unblocked route is the full sum of Eq. (20), over every `(i, j)` with
  `w/(2π)`. The blocked route sums the `i ≤ j` pairs only, as the original
  implementation does: `w/π` on `i < j` and `w/(2π)` on `i = j`. The product
  `P_iajb (ja|ib)` is unchanged when `(ia)` is swapped with `(jb)`, so the full
  sum is twice the `i < j` pairs plus the `i = j` pairs, and the two sums are
  the same. Algorithm 1 as printed writes `w/π` on every pair; that is the
  shorthand of the paper, not the weight the bench uses.
- **Both routes are checked before anything is timed.** Their energies agree
  to rounding, and the unblocked one agrees with Eqs. (20)–(21) evaluated
  directly.
- **The comparison is of whole runs.** The time of one unblocked run against
  the time of one blocked run, at the same `o`, `v`, `naux`, on the same library
  and the same thread count.
- **Any contraction library runs both routes.** Each route is a sequence of
  calls to one binary-contraction interface, so tcontract, TBLIS or TCCG runs
  it, and the blocked-to-unblocked ratio is measured per library.
- **The block size is a declared input.** Algorithm 1 does not give it. As
  printed, line (4) computes `R_j` for every block `I` with `min I ≤ j`, so the
  number of (4) calls depends on the block size while the numbers of (3), (5),
  (6) and (7) calls do not. The bench records the block size and the number of
  calls of each step.
- **Output** — the L3 corpus: the binary contractions of both routes, their
  shapes and the given inputs. The two routes as code over one
  binary-contraction interface, with their energy agreement. A table of
  whole-run times — unblocked, blocked, their ratio — per library, thread count
  and size.

## Future L3 candidate · Periodic whole-stage batched vs. per-slice (optional)

After Rule 2A (`cases_csv_format.md` §3) folded contracted (`K`) and
operand-reusing (`M`/`N`) crystal-momentum axes into the L1 PBC corpora, 20 of
the 30 selected periodic rows exceed 32 MiB and already stream from DRAM even
under L1's warm single-buffer timing, while `tcbench` at 200 MiB (Topic 3)
already covers generic DRAM-bandwidth-bound low-AI packing. Six dominant
pure-batch PBC rows remain `< 32 MiB` (`cd_ri_ao2mo`'s four rows at
8.6–16.7 MiB, `pbc_r_ri_gw/sigma.contract` at 20.2 MiB, and
`pbc_r_ri_bse/bse.screened` at 8.2 MiB) and stream cold slices from a 6.14 GiB
GDF parent array in `< 1 ms` per call.

Do **not** alter L1's timing protocol or Topic 2 for these six rows — a blunt
cold-cache flush also misrepresents real inter-stage locality (for instance,
`pbc_r_ri_gw/sigma.green` at 3.0 MiB stays L3-hot across 101 inner frequency
calls right after `sigma.contract`). If periodic short-cold-slice streaming and
`contract_batched` (`B = Nk`) need direct evaluation later, add a second L3
benchmark here (orthogonal to Topic 1): run one periodic stage (e.g., GW-AC
`load_q_factors` → `response` → `screened.left` → `sigma.contract` →
`sigma.green`, or RI-BSE AO2MO + kernel) on the `3×3×3` diamond `cc-pVTZ-LC`
reference, comparing **Rule 2A** (per-slice pure-batch $k$-loops over the real
DRAM parent array) against **Rule 2B** ($q$-batched `contract_batched`,
`B = 27`, plus `iw`-fused `sigma.green`) on `tcontract` and TBLIS.

---

← [Topic 3 · Transpose-heavy binary-contraction benchmarks](topic-3-transpose-heavy.md) · [Work list](README.md)
