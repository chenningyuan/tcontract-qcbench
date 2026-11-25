# Conventional closed-shell RCCSD(T) energy binary contraction corpus

## Scope and provenance

This corpus transcribes the four literal binary contractions in the closed-shell CCSD(T) energy route of Gustavo E. Scuseria, *Analytic evaluation of energy gradients for the singles and doubles coupled cluster method including perturbative triple excitations: Theory and applications to FOOF and Cr2*, J. Chem. Phys. **94**, 442–447 (1991), DOI `10.1063/1.460359`. The extraction source is `papers/scuseria1991.pdf`, printed page 443 (PDF page 3). Any other PDF in `papers/` is a survey reference, not a source of these cases. The final Eq. (1) energy is represented by one packed compound-root row using PySCF’s corrected `[ia]>=[jb]>=[kc]` roots; its dense literal equation is recorded in `also_equations`.

Scuseria explicitly presents the closed-shell restricted-HF case of Raghavachari’s CCSD(T). This is a different formulation route from Watts–Gauss–Bartlett’s later general-single-determinant spin-orbital equations. No equations, operand layouts, or coefficients are imported from that paper or from the DF-RCCSD(T) corpus.

### Direct transcription

```text
W_ijk^abc = P_ijk^abc [sum_f (ia,bf) t_kj^cf
                         - sum_m (ia,jm) t_mk^bc] / D_ijk^abc       (2)

V_ijk^abc = (1/2) P_ijk^abc (ia,jb) t_k^c / D_ijk^abc               (3)

R[W]_ijk^abc = 4W_ijk^abc + W_kij^abc + W_jki^abc
               - 2W_kji^abc - 2W_ikj^abc - 2W_jik^abc               (4)

E(T) = 2 sum_ijk sum_{a>=b>=c} (W_ijk^abc + V_ijk^abc)
                         R[W]_ijk^abc D_ijk^abc                      (1)
```

Equation (5) defines six positive, simultaneous occupied/virtual permutations: `(ijk,abc)`, `(jki,bca)`, `(kij,cab)`, `(ikj,acb)`, `(kji,cba)`, and `(jik,bac)`. They are tensor views, not additional binary contractions. Equation (6) defines `D_ijk^abc=f_ii+f_jj+f_kk-f_aa-f_bb-f_cc`.

### Eq. (1) correction

The paper prints `sum_ijk sum_(a>=b>=c)`. PySCF’s `ccsd_t_slow.py` explicitly identifies this as an error and states that the domain should be `[ia] >= [jb] >= [kc]`. The verifier uses that corrected compound-root domain. One repeated compound pair has weight `1/2`, three equal compound roots have weight `1/6`, and all other roots have weight one.

The paper also prints a separate `a=b` or `b=c` factor-of-three sentence. That virtual-index rule is recorded in `validation.json`, but is not applied to the corrected compound-root loop. The corrected compound multiplicities above are the ones that agree with PySCF’s reference implementation; applying the printed virtual-index rule to the corrected roots does not.

### Packed compound-root energy

The literal `T.energy` contraction is `o^3*v^3`. The paper’s printed Eq. (1) root rule (`sum_ijk sum_{a>=b>=c}` with a factor 3) is not used; PySCF’s reference implementation corrects the domain to the compound roots `[ia]>=[jb]>=[kc]`. With `N=o*v`, the number of such roots is `N(N+1)(N+2)/6`. At `o=5,v=19`, `N=95` and the packed contraction has `95*96*97/6 = 147440` MACs instead of `857375`.

The packed row is `A[P], B[P] -> E`, where `P` is one packed compound-root index, `A=W+V`, and `B=R[W]*D*w` (the root weights are folded into `B`). It is the only energy row; its `also_equations` field records the dense literal `ijkabc,ijkabc->` that it lowers. The `Pair extents` column is `P=ov(ov+1)(ov+2)/6`.

The connected and disconnected rows are the leading `o^3*v^4`, `o^4*v^3`, and `o^3*v^3` contractions. They are not reduced by the S3 output symmetry of `W`/`V`: computing the symmetrized `W`/`V` at all roots still requires the full base arrays. The symmetry reduces the final `W`/`V` storage and the Eq. (1) energy loop, which is the packed `T.energy.root` row. The paper’s FPO count `o^3*v^4 + o^4*v^3` is consistent with this.

### Relation to PySCF optimized ccsd_t.py

PySCF’s optimized `ccsd_t.py` does not evaluate the corpus’s three base 6-index contractions separately. It loops over virtual triples `a>=b>=c` (`prange_tril`, `_ccsd_t_gen_jobs`) and point-group irrep blocks, and `contract6`/`get_wv` build the connected and disconnected `o^3` arrays for each triple. `add_and_permute` and `_ccsd_t_get_energy` then form `R[W]` and the energy. So the connected/disconnected work is fused and packed over virtual indices and irreps, not over the corpus’s `iabf,kjcf->ijkabc` equations. The paper does not describe this packing, so the corpus keeps the literal base rows and does not import the C kernel’s virtual-triple schedule.

### Revision note (2026-11-09)

The final energy was previously declared only as the full `ijkabc,ijkabc->` contraction, with the corrected root domain in metadata. It is now represented only by the packed `P,P->` row (`T.energy.root`); the dense literal `ijkabc,ijkabc->` is recorded in `also_equations`. The table also carries explicit `Pair extents`, `Exact MACs`, and `Ref. MACs` columns.

### Revision note (2026-11-08)

The earlier inferred six-case route and the subsequently attempted Watts spin-orbital route have been removed from the generated corpus. Scuseria supplies one disconnected binary with coefficient `1/2`, not three independently selected disconnected cases.

## Indices and conventions

- `i,j,k,m`: occupied spatial orbitals, extent `o`.
- `a,b,c,f`: virtual spatial orbitals, extent `v`.
- `(ia,bf)` is stored as `iabf`; `(ia,jm)` as `iajm`; `(ia,jb)` as `iajb`.
- `t1[i,a]=t_i^a`; `t2[i,j,a,b]=t_ij^ab`.
- These are ordinary four-index chemists’ ERIs. No auxiliary index, DF factor, RI metric, or `naux` row occurs.
- `P` (packed energy row): one corrected compound root `[ia]>=[jb]>=[kc]`, extent `ov(ov+1)(ov+2)/6`.
- `A_domains`, `B_domains`, and `C_domains` specify every index class; the shapes are symbolic extents. The energy output is scalar.

## Scaling and ordering

MACs are the product of all distinct index extents in each literal einsum, counting one MAC per free/summed index tuple. Coefficients, permutations, root weights, and denominator operations do not change that count. The connected terms scale as `o^3*v^4` and `o^4*v^3`; the disconnected base contraction scales as `o^3*v^3`. The packed energy row uses the exact corrected-root count `ov(ov+1)(ov+2)/6`; `Exact MACs` and `Ref. MACs` give the explicit formula and the integer at `o=5,v=19`.

The sequence uses total degree descending, occupied exponent ascending, auxiliary exponent descending, virtual exponent descending, then case id. It is a formal scaling order, not a timing ranking.

Case census by stage: {'connected': 2, 'disconnected': 1, 'optimized': 1}.

## Full corpus, largest formal scaling to smallest

| Seq | Case | Stage | Printed source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `T.connected.virtual` | connected | Scuseria1991 Eq. (2), virtual term | `iabf,kjcf->ijkabc` | — | `o^3*v^4` | `16290125` | +1 |
| 2 | `T.connected.occupied` | connected | Scuseria1991 Eq. (2), occupied term | `iajm,mkbc->ijkabc` | — | `o^4*v^3` | `4286875` | -1 |
| 3 | `T.disconnected` | disconnected | Scuseria1991 Eq. (3) | `iajb,kc->ijkabc` | — | `o^3*v^3` | `857375` | +1/2 |
| 4 | `T.energy.root` | optimized | Scuseria1991 Eq. (1), PySCF-corrected roots | `A[P], B[P] -> E` | P=ov(ov+1)(ov+2)/6 | `ov(ov+1)(ov+2)/6` | `147440` | +2 |

The `paper_term` column records the expression transcribed for each row. `transform` and `permutation` record non-binary operations and the corrected Eq. (1) evaluation domain. `Pair extents`, `Exact MACs`, and `Ref. MACs` give the explicit formulas and the integer count at `o=5,v=19`.

## Verification

`verify_paper_route.py` evaluates the four literal calls above plus the packed corrected-root energy reduction with conventional four-index ERIs and compares against both `pyscf.cc.ccsd_t_slow` and optimized `pyscf.cc.ccsd_t`. PySCF supplies only the reference energies and the documented Eq. (1) correction; it does not select corpus contractions. No density-fitted objects are used.

The test is H2O/cc-pVDZ with `o=5`, `v=19` and PySCF 2.14.0, using canonical closed-shell RHF.

- Random-amplitude errors versus slow/fast PySCF: 1.754e-14 / 2.887e-15 hartree.
- Converged-amplitude errors versus slow/fast PySCF: 2.342e-17 / 4.337e-19 hartree.
- Converged total energy difference: 4.337e-19 hartree.
- CCSD converged: True.
- Corrected-root energy check (verifier-only): random 1.554e-15 / converged 2.168e-18 hartree.
- Corrected root count: 147440 (dense `o^3*v^3` = 857375).

Reproduce verification and corpus generation through Slurm:

```bash
sbatch --wait --job-name=scuseria_t --partition=pyscf \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --time=00:20:00 \
  --wrap="env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 \
  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \
  /home/smalloperator/work/ten4all_bench_job/work_space/tcontract-qcbench/corpus/resource/real_corpus/general/rccsd_t_corpus/verify_paper_route.py && \
  env -u PYTHONPATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 \
  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \
  /home/smalloperator/work/ten4all_bench_job/work_space/tcontract-qcbench/corpus/resource/real_corpus/general/rccsd_t_corpus/build_corpus.py"
```

`build_corpus.py` AST-parses the verified paper function and requires exact coverage of its four literal einsums, and separately declares the packed `P,P->` row. It also checks the supplied Scuseria PDF hash, corrected-root metadata, non-DF validation status, and absence of auxiliary indices. No performance benchmark was run.
