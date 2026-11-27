# CCSD analytic-gradient binary contraction corpus from Salter-Trucks-Bartlett (1989)

## Scope and provenance

This corpus contains 60 two-input contractions for the response-density
CCSD analytic-gradient route of E. A. Salter, G. W. Trucks, and R. J. Bartlett,
*Analytic energy derivatives in many-body methods. I. First derivatives*,
J. Chem. Phys. **90**, 1752-1766 (1989), DOI 10.1063/1.456069 (published
article: https://doi.org/10.1063/1.456069).  Every case is a term the paper itself prints:

- **Table III** - the AO derivative part: the perturbation-independent
  two-particle density Gamma(mu,nu,rho,sigma) built from the r intermediates
  and the MO coefficients, and its dot product with the AO derivative
  integrals generated per degree of freedom.
- **Table IV** - the I_ij, I_ab, I_ai and X_ai intermediates.
- **Eqs. (25) and (26)** - the blockwise AO->MO two-leg transforms that
  produce the ij, ab, ai blocks of Q^X and S^X, including the
  two-electron AO-derivative part of Q^X.
- **Eq. (34)** - the six final dot products.
- **Eqs. (21) and (33)** contribute no binary contractions: the CPHF A
  matrix is an elementwise ERI block over (a,i,b,j) and the Z-vector is a
  linear solve.  They are part of the verified route but not corpus rows.

Converged T and Lambda amplitudes and the density-matrix inputs of Tables I
and II (the D blocks and the six r intermediates) are inputs; the CCSD and
Lambda solvers and the Table I/II construction are outside this corpus, as
in the previous revision.

## Revision note (2026-11-08)

The earlier revision of this directory transcribed the *PySCF*
`grad.ccsd_slow` implementation rather than the paper: it used a general-MO
2-RDM contraction `jqrs,iqrs->ij`, AO-basis CPHF J/K matrices, AO
projections of 2J-K, and per-degree-of-freedom MO transforms of the
derivative ERIs (`xipkl,pj->xijkl` and `pjkl,pi->ijkl`) - contractions that
appear nowhere in the paper and that sweep over general MO indices of
extent nmo.  The paper instead blocks everything into occupied and virtual
parts (Tables I-IV, Eq. (34)) and, on the AO side, transforms the
perturbation-independent densities once (Table III; Eqs. (25,26)).  This
revision keeps only the paper's own terms.  All extents are o, v or ao;
no case uses a general MO index.

## Revision note (2026-11-10)

Packed the dominant Table III `gamma.abcd` term as `PC,AC->PA` with
`P=U>V`, `A=a>b`, `C=c>d`; the packed row uses `ao_root*vroot^2`.
Also corrected the dangling `j` in `Xai.eri5` and `Xai.doo2`
(`(ak||jb)` and `(ki||ja)`).

## Indices and conventions

- `i,j,k,l,m,n`: occupied orbitals, extent `o`.
- `a,b,c,d,e,f`: virtual orbitals, extent `v`.
- `U,V,R,S` (the paper's mu,nu,rho,sigma): AO functions, extent `ao`.
- `x`: Cartesian derivative component; it does not change per-component MAC
  counts.  Full gradients have `3*natm` components.
- `(pq||rs)` are the paper's antisymmetrized integrals;
  `r(ij,ab), r(ab,cd), r(kl,ij), r(ja,bi), r(ai,bc), r(jk,ia)` are the Table II
  intermediates; `D_ij, D_ab` the Table I density blocks and `D_ai` the
  Eq. (33) Z-vector.

Coefficients and the printed r-antisymmetrizers (e.g.
`[r(ik,ab)-r(jk,ab)]`) are recorded per case; a permutation of the leading
binary is not a separate case.  The Table III antisymmetrized coefficient
pairs `(C_Ua C_Vb - C_Ub C_Va)` are outer products whose second term is a
permutation of the first.

## Transcription notes

The 1989 scan's text layer drops glyphs inside some Table IV brackets.
Every Table IV integral pairing kept here is the one consistent with the
target block's free indices (a dimension check) together with the printed
antisymmetrizer; rows whose pairing could not be so fixed are excluded and
listed here:

- `I_ai` line 6 (`-1/2 r(jk,ia) (jk||li)` in the scan) admits no free-index
  pairing and is omitted.
- `Iab.eri3` and `Iai.eri3` carry a dimension-forced index placement noted
  in their `notes` column.

## Scaling and ordering

`gamma.abcd` is the packed Table III `r(ab,cd)` term: `U>V`, `a>b`,
`c>d`, with `ao_root=ao(ao-1)/2`, `vroot=v(v-1)/2`, and
`macs = ao_root*vroot^2`.  Its `Gamma[U>V,a>b]` output is
expanded/antisymmetrized before the `back1_ab`/`back2_ab` legs.  The
remaining rows are full-index; their `Pair extents` entry is `—`.
The sequence is a formal scaling order: total degree descending, occupied
exponent ascending, AO exponent descending, virtual exponent descending,
then case id.  `v > 16o` orders the occupied-heavy classes within a degree;
the exact `macs` column is authoritative for concrete extents.

Case census by stage: {'gamma': 20, 'intermediate': 27, 'perturbation': 7, 'gradient': 6}.

## Full corpus, largest formal scaling to smallest

| Seq | Case | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---:|---:|
| 1 | `gamma.abcd` | Salter Table III | `Cpair[P,C], R[A,C] -> Gamma[P,A]` | P=ao(ao-1)/2, A=v(v-1)/2, C=v(v-1)/2 | `(ao(ao-1)/2)*(v(v-1)/2)^2` | `8070516` | +1 |
| 2 | `gamma.aibc` | Salter Table III | `UVbc,aibc->UVai` | — | `o*v^3*ao^2` | `—` | +1 |
| 3 | `gamma.ijab` | Salter Table III | `UVab,ijab->UVij` | — | `o^2*v^2*ao^2` | `—` | +1 |
| 4 | `gamma.jabi` | Salter Table III | `UVbi,jabi->UVja` | — | `o^2*v^2*ao^2` | `—` | +1 |
| 5 | `gamma.jkia` | Salter Table III | `UVia,jkia->UVjk` | — | `o^3*v*ao^2` | `—` | +1 |
| 6 | `gamma.klij` | Salter Table III | `UVkl,klij->UVij` | — | `o^4*ao^2` | `—` | +1 |
| 7 | `gamma.back2_ab` | Salter Table III | `UVRb,Sb->UVRS` | — | `v*ao^4` | `—` | +1 |
| 8 | `gamma.back2_ja` | Salter Table III | `UVRa,Sa->UVRS` | — | `v*ao^4` | `—` | +1 |
| 9 | `gamma.back1_ab` | Salter Table III | `UVab,Ra->UVRb` | — | `v^2*ao^3` | `—` | +1 |
| 10 | `Iab.eri2` | Salter Table IV | `becd,aecd->ab` | — | `v^5` | `—` | -1/2 |
| 11 | `gamma.back2_ai` | Salter Table III | `UVRi,Si->UVRS` | — | `o*ao^4` | `—` | +1 |
| 12 | `gamma.back2_ij` | Salter Table III | `UVRj,Sj->UVRS` | — | `o*ao^4` | `—` | +1 |
| 13 | `gamma.back2_jk` | Salter Table III | `UVRk,Sk->UVRS` | — | `o*ao^4` | `—` | +1 |
| 14 | `gamma.back1_ai` | Salter Table III | `UVai,Ra->UVRi` | — | `o*v*ao^3` | `—` | +1 |
| 15 | `gamma.back1_ja` | Salter Table III | `UVja,Rj->UVRa` | — | `o*v*ao^3` | `—` | +1 |
| 16 | `Iab.eri4` | Salter Table IV | `bicd,aicd->ab` | — | `o*v^4` | `—` | -1/2 |
| 17 | `Iab.eri5` | Salter Table IV | `dibc,diac->ab` | — | `o*v^4` | `—` | -1/2 |
| 18 | `Iai.eri2` | Salter Table IV | `abcd,ibcd->ai` | — | `o*v^4` | `—` | -1/2 |
| 19 | `Xai.eri4` | Salter Table IV | `dibc,dabc->ai` | — | `o*v^4` | `—` | +1/2 |
| 20 | `gamma.back1_ij` | Salter Table III | `UVij,Ri->UVRj` | — | `o^2*ao^3` | `—` | +1 |
| 21 | `gamma.back1_jk` | Salter Table III | `UVjk,Rj->UVRk` | — | `o^2*ao^3` | `—` | +1 |
| 22 | `Iab.eri1` | Salter Table IV | `ijbc,ijac->ab` | — | `o^2*v^3` | `—` | -1/2 |
| 23 | `Iab.eri3` | Salter Table IV | `ibcj,jaci->ab` | — | `o^2*v^3` | `—` | -1/2 |
| 24 | `Iai.eri4` | Salter Table IV | `ajbc,ijbc->ai` | — | `o^2*v^3` | `—` | -1/2 |
| 25 | `Iai.eri5` | Salter Table IV | `djac,djic->ai` | — | `o^2*v^3` | `—` | -1/2 |
| 26 | `Iij.eri4` | Salter Table IV | `ajbc,aibc->ij` | — | `o^2*v^3` | `—` | -1/2 |
| 27 | `Xai.eri1` | Salter Table IV | `ijcb,ajcb->ai` | — | `o^2*v^3` | `—` | +1/2 |
| 28 | `Xai.eri3` | Salter Table IV | `icbj,acbj->ai` | — | `o^2*v^3` | `—` | +1/2 |
| 29 | `Iab.eri6` | Salter Table IV | `jkib,jkia->ab` | — | `o^3*v^2` | `—` | -1/2 |
| 30 | `Iai.eri1` | Salter Table IV | `kjab,kjib->ai` | — | `o^3*v^2` | `—` | -1/2 |
| 31 | `Iai.eri3` | Salter Table IV | `jabk,jibk->ai` | — | `o^3*v^2` | `—` | -1/2 |
| 32 | `Iij.eri1` | Salter Table IV | `ikab,jkab->ij` | — | `o^3*v^2` | `—` | -1/2 |
| 33 | `Iij.eri3` | Salter Table IV | `iabk,jkab->ij` | — | `o^3*v^2` | `—` | -1/2 |
| 34 | `Xai.eri5` | Salter Table IV | `ikjb,akjb->ai` | — | `o^3*v^2` | `—` | +1/2 |
| 35 | `Xai.eri6` | Salter Table IV | `jkib,jkab->ai` | — | `o^3*v^2` | `—` | +1/2 |
| 36 | `Iij.eri5` | Salter Table IV | `ikla,jkla->ij` | — | `o^4*v` | `—` | -1/2 |
| 37 | `Iij.eri6` | Salter Table IV | `lkia,lkja->ij` | — | `o^4*v` | `—` | -1/2 |
| 38 | `Xai.eri2` | Salter Table IV | `ilkj,alkj->ai` | — | `o^4*v` | `—` | +1/2 |
| 39 | `Iij.eri2` | Salter Table IV | `ilmk,ljmk->ij` | — | `o^5` | `—` | -1/2 |
| 40 | `gamma.ao_dot` | Salter Table III | `xUVRS,UVRS->x` | — | `ao^4` | `—` | +1 |
| 41 | `qx.ao_coulomb` | Salter Eq. (25) | `UVRS,RS->UV` | — | `ao^4` | `—` | +1 |
| 42 | `qx.ao_exchange` | Salter Eq. (25) | `URVS,RS->UV` | — | `ao^4` | `—` | +1 |
| 43 | `gamma.virt_outer` | Salter Table III | `Ua,Vb->UVab` | — | `v^2*ao^2` | `—` | +1 |
| 44 | `gamma.ov_outer` | Salter Table III | `Ub,Vi->UVbi` | — | `o*v*ao^2` | `—` | +1 |
| 45 | `Xai.dvv1` | Salter Table IV | `cb,cabi->ai` | — | `o*v^3` | `—` | +1/2 |
| 46 | `Xai.dvv2` | Salter Table IV | `cb,ciba->ai` | — | `o*v^3` | `—` | +1/2 |
| 47 | `gamma.occ_outer` | Salter Table III | `Uk,Vl->UVkl` | — | `o^2*ao^2` | `—` | +1 |
| 48 | `Xai.doo1` | Salter Table IV | `kj,kaij->ai` | — | `o^3*v` | `—` | +1/2 |
| 49 | `Xai.doo2` | Salter Table IV | `kj,kija->ai` | — | `o^3*v` | `—` | +1/2 |
| 50 | `qx.block_leg1_vir` | Salter Eqs. (25,26) | `aU,UV->aV` | — | `v*ao^2` | `—` | +1 |
| 51 | `qx.block_leg2_vir` | Salter Eqs. (25,26) | `aV,Vb->ab` | — | `v^2*ao` | `—` | +1 |
| 52 | `qx.block_leg1_occ` | Salter Eqs. (25,26) | `iU,UV->iV` | — | `o*ao^2` | `—` | +1 |
| 53 | `qx.block_leg2_vo` | Salter Eqs. (25,26) | `aV,Vi->ai` | — | `o*v*ao` | `—` | +1 |
| 54 | `qx.block_leg2_occ` | Salter Eqs. (25,26) | `iV,Vj->ij` | — | `o^2*ao` | `—` | +1 |
| 55 | `eq34.dvv_qx` | Salter Eq. (34) | `ab,ab->` | — | `v^2` | `—` | +1 |
| 56 | `eq34.ivv_sx` | Salter Eq. (34) | `ab,ab->` | — | `v^2` | `—` | +1 |
| 57 | `eq34.dvo_qx` | Salter Eq. (34) | `ai,ai->` | — | `o*v` | `—` | +2 |
| 58 | `eq34.ivo_sx` | Salter Eq. (34) | `ai,ai->` | — | `o*v` | `—` | +2 |
| 59 | `eq34.doo_qx` | Salter Eq. (34) | `ij,ij->` | — | `o^2` | `—` | +1 |
| 60 | `eq34.ioo_sx` | Salter Eq. (34) | `ij,ij->` | — | `o^2` | `—` | +1 |

The `paper_term` column of `cases.csv` carries the paper expression for
every row, with operand-level domains and shapes.

## Verification

`verify_paper_route.py` validates the route in two layers.

1. **Gradient layer.**  The complete response-density gradient (CCSD with
   converged T and Lambda amplitudes, unrelaxed RDMs, CPHF Z-vector,
   derivative-integral contractions, and the Eq. (34)-type final dot
   products) is compared with `pyscf.grad.ccsd_slow.kernel`, the
   implementation that cites this paper: H2O/cc-pVDZ, conventional
   four-index RHF reference, all-electron, PySCF 2.14.0.
   Maximum gradient element error: 1.219e-16
   hartree/Bohr.

2. **Paper-equation layer.**  The paper's Eq. (21) CPHF A matrix
   `A_ai,bj = [delta_ab delta_ij + (<ab||ij> + <aj||ib>)/(eps_a - eps_i)]`
   and the Eq. (33) Z-vector solve are evaluated directly and compared with
   the response density of the certified route (agreement 5.196e-08,
   relative 4e-6); the Eq. (25) AO J/K contractions, the Eqs. (25,26)
   blockwise two-leg transforms, and the Eq. (34) one-electron dot products
   are checked against the route to 4.857e-17.

Reproduce with:

```bash
env -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \
  /home/smalloperator/work/ten4all_bench_job/work_space/tcontract-qcbench/corpus/resource/real_corpus/general/ccsd_gradient_corpus/verify_paper_route.py
```

`build_corpus.py` checks the case census and reads `validation.json`.
No performance benchmark was run.
