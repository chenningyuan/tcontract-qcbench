# X2CAMF-EOM-CCSD complex binary contraction corpus

## Scope and provenance

22 binaries implement the EOM-specific part of a complete right
EOM-EE-CCSD sigma application with the AO virtual-ladder route of Zhang et al.,
DOI `10.1021/acs.jctc.3c01236`, Eqs. (15)–(17).  The AO virtual ladder and the other
contractions this theory shares verbatim with the ground-state equations are not
re-listed here: they are delegated row by row to
`../cd_x2camf_ccsd_corpus/cases.csv` under "Delegated binaries" below, so no
contraction is a row in both corpora.  The verifier still evaluates the complete sigma,
and the build asserts that its literal einsum list equals this corpus's rows plus that
delegation table.  The 3-index CD AO-to-MO transform used by `make_synthetic` is the
shared `../cd_ri_ao2mo_corpus/cases.csv`.  Canonical response intermediates use the
equivalent equations of Epifanovsky et al., DOI `10.1063/1.4820484`, Eqs. (23)–(25) and
Table III.  Each row's `source` states which paper prints it: rows tagged only `E2013`
(the I(6)/T(1)–T(4) factorisation) have no Z2023 printing — Z2023 writes the sigma terms
with H̄ blocks — while rows tagged with both appear in Z2023 Eqs. (15)–(16).
Ground-state CCSD and (T) contractions are in separate repositories.  Ground-state
Fock/W/I3/tau tensors are named inputs; no N-ary product, blocked GEMM, or spin-packed
C-kernel schedule is prescribed.

## Indices and scaling

- `i,j,k,l,m,n`: occupied complex spinors (`o`).
- `a,b,c,d,e,f`: virtual complex spinors (`v`).
- `u,v,r,s`: scalar AOs (`ao`); `P,Q`: Cholesky indices (`naux`).

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `ao` is instead the 185-function
Cartesian integral space of the Cholesky vectors, while `nso = 352` follows
from the 176 spherical functions: `o + v = 352`, independently of
`2*ao = 370`. The delegated AO rows use the ground-state owner's same scalar
Cartesian `ao` convention. Here and everywhere, `naux` is a Cholesky rank, not
a fitted auxiliary basis.

MACs include every distinct output and summed extent. The ordering is descending degree,
occupied exponent, auxiliary exponent, and AO exponent. Exact `macs` values are
authoritative. Permutations and coefficient conjugation are external transforms.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `sigma2.wovvo` | response | E2013(25);Z2023(16) | `mbej,imae->ijab` | — | `o^3*v^3` | `64000` | +1 |
| 2 | `quartic.response_oovv` | ao_response | Z2023(16) | `ijef,mnef->ijmn` | — | `o^4*v^2` | `25600` | +1 |
| 3 | `quartic.tau` | ao_response | Z2023(16) | `mnab,ijmn->ijab` | — | `o^4*v^2` | `25600` | +1/4 |
| 4 | `i7.t1_oovv` | response | E2013(TableIII);Z2023(15) | `la,klcd->kacd` | — | `o^2*v^3` | `16000` | -1 |
| 5 | `response.t4` | response | E2013(TableIII) | `ijbc,ijac->ab` | — | `o^2*v^3` | `16000` | +1/2 |
| 6 | `sigma1.i7` | response | E2013(24) | `jabc,ijbc->ia` | — | `o^2*v^3` | `16000` | -1/2 |
| 7 | `sigma2.fvv` | response | E2013(25);Z2023(16) | `ijac,bc->ijab` | — | `o^2*v^3` | `16000` | +1 |
| 8 | `sigma2.i3` | response | E2013(25) | `jcab,ic->ijab` | — | `o^2*v^3` | `16000` | -1 |
| 9 | `sigma2.t2` | response | E2013(25) | `ad,ijbd->ijab` | — | `o^2*v^3` | `16000` | +1 |
| 10 | `sigma2.t4` | response | E2013(25) | `ad,ijbd->ijab` | — | `o^2*v^3` | `16000` | +1 |
| 11 | `ao.occupied_for_correction` | ao_response | Z2023(16) | `ijva,vm->ijam` | — | `ao*o^3*v` | `4480` | +1 |
| 12 | `ao.t1_correction` | ao_response | Z2023(16) | `mb,ijam->ijab` | — | `o^3*v^2` | `6400` | -1/2 |
| 13 | `i6.t1_oovv` | response | E2013(TableIII) | `id,klcd->klic` | — | `o^3*v^2` | `6400` | -1 |
| 14 | `response.t3` | response | E2013(TableIII) | `jkab,ikab->ij` | — | `o^3*v^2` | `6400` | +1/2 |
| 15 | `sigma1.i6` | response | E2013(24);Z2023(15) | `jkib,jkab->ia` | — | `o^3*v^2` | `6400` | -1/2 |
| 16 | `sigma2.foo` | response | E2013(25);Z2023(16) | `mjab,mi->ijab` | — | `o^3*v^2` | `6400` | -1 |
| 17 | `sigma2.t1` | response | E2013(25) | `il,jlab->ijab` | — | `o^3*v^2` | `6400` | +1 |
| 18 | `sigma2.t3` | response | E2013(25) | `il,jlab->ijab` | — | `o^3*v^2` | `6400` | +1 |
| 19 | `sigma2.wovoo` | response | E2013(25);Z2023(16) | `mbij,ma->ijab` | — | `o^3*v^2` | `6400` | -1 |
| 20 | `response.t2` | response | E2013(TableIII) | `kc,kabc->ab` | — | `o*v^3` | `4000` | +1 |
| 21 | `sigma1.wovvo` | response | E2013(24);Z2023(15) | `maei,me->ia` | — | `o^2*v^2` | `1600` | +1 |
| 22 | `response.t1` | response | E2013(TableIII) | `kc,jkic->ij` | — | `o^3*v` | `640` | +1 |

## Delegated binaries (owned by the ground-state corpus)

The 14 contractions below are invoked by this route but are the same two-operand binary
as a row of `../cd_x2camf_ccsd_corpus/cases.csv`; they are listed here for assembly
only and are **not** rows of this corpus.  A harness must resolve them from the owner
corpus.

| EOM call site | equation | coeff | owner row |
|---|---|---|---|
| `ao.ladder` | `uvsr,ijsr->ijuv` | +1 | `ao.ladder` |
| `ao.eri_direct` | `Pus,Pvr->uvsr` | +1 | `ao.eri_direct` |
| `ao.eri_exchange` | `Pur,Pvs->uvsr` | -1 | `ao.eri_exchange` |
| `ao.virtual_transform_e` | `ijef,se->ijsf` | +1 | `ao.virtual_transform_e` |
| `ao.virtual_transform_f` | `ijsf,rf->ijsr` | +1 | `ao.virtual_transform_f` |
| `ao.project_a` | `ijuv,ua->ijva` | +1/2 | `t2.ao_project_a` |
| `ao.project_b` | `ijva,vb->ijab` | +1 | `t2.ao_project_b` |
| `ao.virtual_for_correction` | `ijuv,ua->ijva` | +1 | `t2.ao_project_a` |
| `sigma0.singles` | `ia,ia->` | +1 | `energy.t1_fov` |
| `sigma0.doubles` | `ijab,ijab->` | +1/4 | `energy.tau_oovv` |
| `sigma1.fov` | `imae,me->ia` | +1 | `t1.fov` |
| `sigma1.fvv` | `ie,ae->ia` | +1 | `t1.fvv` |
| `sigma1.foo` | `ma,mi->ia` | -1 | `t1.foo` |
| `sigma2.woooo` | `mnab,mnij->ijab` | +1/2 | `t2.oooo` |

Notes on the two entries whose coefficient differs from the owner:

- `ao.eri_exchange` is the same `Σ_P L^P(μρ) L^P(νσ)` binary at −1; the owner stores
  it at +1 and subtracts it in its `transform`.
- `ao.virtual_for_correction` is the second call site of `ijuv,ua->ijva` at +1; the
  owner holds the +1/2 call (`t2.ao_project_a`).

The `sigma0`, `sigma1.fov/fvv/foo` and `sigma2.woooo` entries contract the response
vector where the owner contracts the amplitude; the binary itself is identical, which is
why it is delegated rather than duplicated.

Ground-state Fock/W/I3/tau construction stays out of this corpus: it is the other
corpus's subject, and here those tensors are named inputs.

## Numerical verification

- Synthetic CD/AO versus full sigma2 error: 2.194271e-17.
- Synthetic PySCF sigma1/sigma2 errors: 6.992894e-18, 4.166949e-17.
- DIRAC CCSD correlation-energy error: 7.450886e-12 hartree.
- DIRAC EOM-EE first-three-root maximum error: 1.082345e-10 hartree.
- DIRAC roots: [0.4490192180780033, 0.44901923726776555, 0.4490193793192285].
- Independent reference passed: `True`.

The DIRAC spectrum is checked against `_common/dirac_reference_v4/x2camf_h2o.x2camf_h2o`.
The reference eigenvalues are obtained by dense diagonalization of a matrix built from
actual general-spinor EOM sigma calls, avoiding Davidson root-tracking tolerance.

## Native DIRAC generator

With `.MOINT_SCHEME` set to `43`, an EE `*EXEOM` calculation, and
`QCBENCH_RECORD_DIR` set to an absolute directory, DIRAC evaluates native EXACORR
and paper right sigma on the same deterministic complex response vector. The shared
manifest appends these 22 owned calls and 14 delegated call sites after the ground-state
rows; per-call route and call-site metadata keep every delegation unambiguous.

- Recorded EOM contractions: 36 (22 owned, 14 delegated).
- Recorded-binary error: 6.992894e-18.
- Paper sigma0/sigma1/sigma2 assembly errors: 0.000000e+00, 6.992894e-18, 6.776264e-21.
- Native EXACORR sigma1/sigma2 differences: 2.775558e-17, 6.856205e-17.
- Fresh software route passed: `True`.
- Overall passed (reference and software route): `True`.

The main verifier uses the shared `dirac_recording(method="eom")` runner to create a
fresh real DIRAC run and recording in a temporary directory. It validates every recorded
call and the native sigma output before the runner removes the temporary run; no
pre-existing manifest is accepted.

From the qcbench checkout, run the single two-stage verification command, then regenerate
this document:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_eom_ccsd_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam PYTHONPATH=/path/to/pyscf python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
