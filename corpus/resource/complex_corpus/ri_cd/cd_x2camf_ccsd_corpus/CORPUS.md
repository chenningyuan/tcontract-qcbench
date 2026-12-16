# X2CAMF-CCSD complex binary contraction corpus

## Scope and provenance

49 binaries implement the CD/AO X2CAMF-CCSD equations of Zhang et al.,
DOI `10.1021/acs.jctc.3c01236`, Eqs. (5)–(12) and Table 2.  The Eq. (5)–(6) setup (the CD of the AO two-electron integrals and the
AO-to-MO transform) is not a CCSD amplitude/intermediate binary and is not
counted here; the AO-to-MO case table is shared from
`../cd_ri_ao2mo_corpus/cases.csv`.  The paper
source is https://doi.org/10.1021/acs.jctc.3c01236 (published article) and
https://arxiv.org/abs/2309.08934 (LaTeX source and supplementary files). The bare
binary, not an optimized integral transformation or GEMM schedule, is the benchmark
unit.

The printed `1/2*tau*<mn||ef>` in W_mnij is intentional. It belongs to the paper's
bare-ladder plus AO-correction route and differs from the conventional dressed-Wvvvv
route. Replacing it by `1/4` without adding the missing quartic ladder term is wrong.

The W_mbej amplitude pieces `1/2 t_jn^fb<mn||ef>` and `t_j^f t_n^b<mn||ef>` are
printed as one parenthesized sum in Table 2, so they are one contraction
(`wmbej.tau`); the expanded equation is recorded in `also_equations`. The o^3v^3
block therefore has three contractions, not four.

The AO-ladder binaries and their projection rows are also invoked by the right EOM-EE
sigma of `../cd_x2camf_eom_ccsd_corpus/`, because both call the same
`_common/x2camf_paper.py:ao_ladder`. The EOM corpus delegates those rows to this file
instead of re-listing them, so this file is their single owner.

## Indices

- `i,j,k,l,m,n`: occupied complex spinors, extent `o`.
- `a,b,c,d,e,f`: virtual complex spinors, extent `v`.
- `u,v,r,s`: scalar AOs, extent `ao` in the AO rows (`ao.*`, `t2.ao_*`); each
  row's `index_domains` is authoritative.
- `P,Q`: Cholesky vectors, extent `naux`.

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `ao` is instead the 185-function
Cartesian integral space of the Cholesky vectors, while `nso = 352` follows
from the 176 spherical functions: `o + v = 352`, independently of
`2*ao = 370`. Here and everywhere, `naux` is a Cholesky rank, not a fitted
auxiliary basis.

MO coefficients are AO by general-spinor matrices. Bra transformations conjugate the
coefficient; the AO amplitude transformations do not conjugate the virtual coefficients.
All tensors are `c64`. Permutations and conjugations are transforms outside the binary.

The native DIRAC route represents the two spinor components by stacking their
coefficients on a spinor-AO axis and embedding the scalar-AO Cholesky tensor in the
two equal diagonal blocks. This is the tensor form of the native α–α plus β–β MO
transform; adding α+β into one scalar-AO coefficient matrix introduces cross terms,
while separate scalar-AO ladders omit independent component pairs. Consequently the
native recording's packed spinor-AO axis has extent `2*ao`: 42 in the compact native
check and 370 at the benchmark reference. This axis is recorder-storage metadata, not
the corpus's scalar Cartesian `ao` domain or its spinor `nso`; corpus AO-labelled rows
continue to use the scalar extent 185 at the benchmark reference.

## Scaling and ordering

MACs are products of distinct extents, including every output and summed index. Sorting
uses total degree, occupied exponent, auxiliary exponent, and AO exponent. The exact
`macs` expression is authoritative; no timing results are asserted.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `ao.ladder` | ao_intermediate | Z2023(9) | `uvsr,ijsr->ijuv` | — | `ao^4*o^2` | `38416` | +1 |
| 2 | `t2.ring_t1t1` | amplitude | Z2023(8) | `imae,mbje->iajb` | — | `o^3*v^3` | `64000` | +1 |
| 3 | `t2.ring_t2` | amplitude | Z2023(8) | `imae,mbej->ijab` | — | `o^3*v^3` | `64000` | +1 |
| 4 | `wmbej.tau` | intermediate | Z2023(Table2) | `jnfb,mnef->mbej` | — | `o^3*v^3` | `64000` | -1 |
| 5 | `t2.oooo` | amplitude | Z2023(8) | `mnab,mnij->ijab` | — | `o^4*v^2` | `25600` | +1/2 |
| 6 | `wmnij.tau` | intermediate | Z2023(Table2) | `ijef,mnef->mnij` | — | `o^4*v^2` | `25600` | +1/2 |
| 7 | `ao.eri_direct` | ao_intermediate | Z2023(5) | `Pus,Pvr->uvsr` | — | `ao^4*naux` | `170471` | +1 |
| 8 | `ao.eri_exchange` | ao_intermediate | Z2023(5) | `Pur,Pvs->uvsr` | — | `ao^4*naux` | `170471` | +1 |
| 9 | `t1.cd_inner` | amplitude | Z2023(7) | `imef,Pme->ifP` | — | `o^2*v^2*naux` | `113600` | +1 |
| 10 | `t2.tprime` | amplitude | Z2023(8) | `iaP,Pbj->iajb` | — | `o^2*v^2*naux` | `113600` | +1 |
| 11 | `wmbej.cd_outer_b` | intermediate | Z2023(Table2) | `jbP,Pme->mbej` | — | `o^2*v^2*naux` | `113600` | +1 |
| 12 | `wmbej.cd_outer_m` | intermediate | Z2023(Table2) | `jmP,Pbe->mbej` | — | `o^2*v^2*naux` | `113600` | -1 |
| 13 | `ao.virtual_transform_f` | ao_intermediate | Z2023(9) | `ijsf,rf->ijsr` | — | `ao^2*o^2*v` | `7840` | +1 |
| 14 | `t2.ao_project_a` | amplitude | Z2023(8) | `ijuv,ua->ijva` | — | `ao^2*o^2*v` | `7840` | +1/2 |
| 15 | `ao.virtual_transform_e` | ao_intermediate | Z2023(9) | `ijef,se->ijsf` | — | `ao*o^2*v^2` | `11200` | +1 |
| 16 | `t2.ao_project_b` | amplitude | Z2023(8) | `ijva,vb->ijab` | — | `ao*o^2*v^2` | `11200` | +1 |
| 17 | `fae.tau_oovv` | intermediate | Z2023(Table2) | `mnaf,mnef->ae` | — | `o^2*v^3` | `16000` | -1/2 |
| 18 | `t2.fvv` | amplitude | Z2023(8) | `be,ijae->ijab` | — | `o^2*v^3` | `16000` | +1 |
| 19 | `t2.ao_occ` | amplitude | Z2023(8) | `ijuv,um->ijvm` | — | `ao^2*o^3` | `3136` | +1/2 |
| 20 | `t2.ao_mb` | amplitude | Z2023(8) | `ijvm,vb->ijmb` | — | `ao*o^3*v` | `4480` | +1 |
| 21 | `fmi.tau_oovv` | intermediate | Z2023(Table2) | `inef,mnef->mi` | — | `o^3*v^2` | `6400` | +1/2 |
| 22 | `t1.ooov` | amplitude | Z2023(7) | `mnae,nmei->ia` | — | `o^3*v^2` | `6400` | -1/2 |
| 23 | `t2.ao_last` | amplitude | Z2023(8) | `ma,ijmb->ijba` | — | `o^3*v^2` | `6400` | -1 |
| 24 | `t2.foo` | amplitude | Z2023(8) | `mj,imab->ijab` | — | `o^3*v^2` | `6400` | -1 |
| 25 | `t2.last_bare` | amplitude | Z2023(8) | `ma,ijmb->ijab` | — | `o^3*v^2` | `6400` | -1 |
| 26 | `wmbej.t1_oo` | intermediate | Z2023(Table2) | `nb,mnej->mbej` | — | `o^3*v^2` | `6400` | -1 |
| 27 | `wmnij.t1` | intermediate | Z2023(Table2) | `je,mnie->mnij` | — | `o^4*v` | `2560` | +1 |
| 28 | `fae.cd_outer_v` | intermediate | Z2023(Table2) | `fP,Pae->ae` | — | `v^3*naux` | `71000` | +1 |
| 29 | `fae.cd_inner_o` | intermediate | Z2023(Table2) | `mf,Paf->amP` | — | `o*v^2*naux` | `28400` | +1 |
| 30 | `fae.cd_outer_o` | intermediate | Z2023(Table2) | `amP,Pme->ae` | — | `o*v^2*naux` | `28400` | -1 |
| 31 | `t1.cd_outer` | amplitude | Z2023(7) | `ifP,Paf->ia` | — | `o*v^2*naux` | `28400` | -1 |
| 32 | `t2.tprime_inner` | amplitude | Z2023(8) | `ie,Pae->iaP` | — | `o*v^2*naux` | `28400` | +1 |
| 33 | `wmbej.cd_inner_b` | intermediate | Z2023(Table2) | `jf,Pbf->jbP` | — | `o*v^2*naux` | `28400` | +1 |
| 34 | `wmbej.cd_inner_m` | intermediate | Z2023(Table2) | `jf,Pmf->jmP` | — | `o^2*v*naux` | `11360` | +1 |
| 35 | `energy.tau_oovv` | energy | Z2023(12) | `ijab,ijab->` | — | `o^2*v^2` | `1600` | +1/4 |
| 36 | `fme.t1_oovv` | intermediate | Z2023(Table2) | `nf,mnef->me` | — | `o^2*v^2` | `1600` | +1 |
| 37 | `t1.fov` | amplitude | Z2023(7) | `imae,me->ia` | — | `o^2*v^2` | `1600` | +1 |
| 38 | `t1.ovov` | amplitude | Z2023(7) | `nf,naif->ia` | — | `o^2*v^2` | `1600` | -1 |
| 39 | `t2.ring_t1t1_outer` | amplitude | Z2023(8) | `ie,ma->imae` | — | `o^2*v^2` | `1600` | +1 |
| 40 | `tau.outer` | intermediate | Z2023(Table2) | `ia,jb->ijab` | — | `o^2*v^2` | `1600` | +1 |
| 41 | `fmi.t1_ooov` | intermediate | Z2023(Table2) | `ne,mnie->mi` | — | `o^3*v` | `640` | +1 |
| 42 | `fae.cd_inner_v` | intermediate | Z2023(Table2) | `mf,Pmf->fP` | — | `o*v*naux` | `2840` | +1 |
| 43 | `fae.fme` | intermediate | Z2023(Table2) | `me,ma->ae` | — | `o*v^2` | `400` | -1/2 |
| 44 | `t1.fvv` | amplitude | Z2023(7) | `ie,ae->ia` | — | `o*v^2` | `400` | +1 |
| 45 | `t2.fvv_dress` | amplitude | Z2023(8) | `mb,me->be` | — | `o*v^2` | `400` | -1/2 |
| 46 | `fmi.fme` | intermediate | Z2023(Table2) | `me,ie->mi` | — | `o^2*v` | `160` | -1/2 |
| 47 | `t1.foo` | amplitude | Z2023(7) | `ma,mi->ia` | — | `o^2*v` | `160` | -1 |
| 48 | `t2.foo_dress` | amplitude | Z2023(8) | `je,me->mj` | — | `o^2*v` | `160` | +1/2 |
| 49 | `energy.t1_fov` | energy | Z2023(12) | `ia,ia->` | — | `o*v` | `40` | +1 |

## Numerical verification

The synthetic check transforms a real-AO Cholesky tensor by a general complex unitary
spinor basis and compares the full CD/AO residual and energy with general-spinor PySCF.

- T1/T2 residual errors: 2.501854e-17, 4.046036e-17.
- CCSD energy real-part error: 1.951564e-18 hartree.
- DIRAC reconstructed electronic-SCF error: 5.218567e-24 hartree.
- DIRAC X2C+AMFI CCSD correlation-energy error: 7.450906e-12 hartree.
- DIRAC active source spinors (1-based): [1, 2, 3, 4, 5, 15, 16, 17, 18, 19, 6, 20, 7, 21].
- Independent reference passed: `True`.

The DIRAC run is `_common/dirac_reference/x2camf_h2o.out`; it uses `.X2C`, which includes
AMFI by default. The active set contains ten occupied spinors and four virtual spinors,
reordered from Kramers-partner blocks rather than taking the first fourteen file indices.

The opt-in native DIRAC scheme 43 independently verifies the recorded paper route on a
compact H2O/STO-3G X2C+AMFI system:

- Recorded contractions: 49 (one full call per corpus case).
- Recorded-binary error: 4.336809e-18.
- AO-to-MO Cholesky and AO virtual-projection errors: 9.992007e-16, 2.138047e-16.
- Native T1/T2 residual errors: 1.734723e-18, 2.035047e-16.
- Native dimensions: {'o': 10, 'v': 4, 'ao': 42, 'naux': 158}.
- Software route passed: `True` (native manifest checks: `True`).
- Overall passed: `True` (requires both independent reference and software route).

The generator is implemented in `src/exacorr/qcbench_x2camf.F90` on the DIRAC fork's
`qcbench-dirac-routes` branch. Set `.MOINT_SCHEME` to `43` in `**EXACC` and set
`QCBENCH_RECORD_DIR` to an absolute output directory to record a calculation:

```bash
QCBENCH_RECORD_DIR=/absolute/path/to/recorded pam --inp=input.inp --mol=geometry.xyz
```

Leaving `QCBENCH_RECORD_DIR` unset runs the paper route without writing corpus files.
Native CCSD continues to use TALSH; paper binaries are evaluated through TAPP.

From the qcbench checkout, run the independent reference checks and a fresh opt-in
native DIRAC recording with one verification command, then regenerate this document.
The runner creates a fresh temporary DIRAC calculation and removes it after native
manifest verification:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_ccsd_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam PYTHONPATH=/path/to/pyscf python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
