# X2CAMF-CCSD(T) complex binary contraction corpus

## Scope and provenance

11 binaries implement the perturbative-triples (T) correction of the
CD-based X2CAMF-CCSD(T) route of Zhang et al., DOI `10.1021/acs.jctc.3c01236`,
Eqs. (13)-(14): the four Cholesky chains of t(c)'s `sum_P (L_be L_ci - L_bi
L_ce)` term, the `sum_m t_mi^bc <jk||ma>` term with its Cholesky-reconstructed
`<jk||ma>` integral, the disconnected `t_i^a <bc||jk>` kernel with its
`<bc||jk>` reconstruction, and the Eq. (13) energy contraction.  This corpus
contains only the (T) part; the CCSD amplitudes and residuals are the sibling
`../cd_x2camf_ccsd_corpus/`, and the AO-to-MO Cholesky transform case table is
shared from `../cd_ri_ao2mo_corpus/cases.csv`.  The paper source is
https://doi.org/10.1021/acs.jctc.3c01236 (published article) and
https://arxiv.org/abs/2309.08934 (LaTeX source and supplementary files). The bare
binary, not an optimized schedule, is the benchmark unit.

## Eq. (13)-(14) as implemented: derived readings and deviations

The verifier's route is validated element-by-element against PySCF's
`gccsd_t` kernel (Watts-Gauss-Bartlett, JCP 98, 8718 (1993)) on the complex
synthetic fixture (1.2e-19) and against the (T) correction printed by DIRAC's
RELCCSD on the X2C+AMFI fixture (2.2e-13).  Relative to the paper's printed
Eqs. (13)-(14), the implemented route applies three derived readings,
documented here per the `rccsd_t` misprint precedent:

1. **Denominator count.**  Eq. (14) prints t(c) and t(d) with a leading
   `D_ijk^abc` each, and Eq. (13) multiplies by `D_ijk^abc` again - three
   denominator applications as printed.  The standard (T) (and the DIRAC and
   PySCF references) applies the denominator exactly once: the verifier
   divides the antisymmetrized connected array by `f_ii+f_jj+f_kk-f_aa-f_bb-
   f_cc` and contracts against the undivided combination.
2. **The `<jk||ma>` term.**  Eq. (14) prints `+ sum_m P(i/jk)P(a/bc) t_mi^bc
   <jk||ma>`.  In the validated assembly the term enters the connected RHS as
   `- sum_m t_im^bc conj(<jk||ma>)`, i.e. the bra-side vertex `<ma||jk>` with a
   minus.  The corpus keeps the integral rows as the printed `<jk||ma>`
   symbol (`T.integral.jkma_*`) and records the conjugation and sign on the
   `T.connected.occupied` row (`coefficient` -1, conjugation in `transform`).
3. **The antisymmetrization shorthand.**  The printed `1/36 sum_ijkabc` with
   `P(p/qr) = 1 - p~(pq) - p~(pr)` applied densely does not reproduce the
   standard (T) (checked on the synthetic fixture: order-of-magnitude
   deviation).  The implemented antisymmetrization is the Watts-Gauss-Bartlett
   form: a positive cyclic ijk sum on the connected array, the
   `(abc)+(cab)-(bac)` combination over `a>b>c` virtual roots, and an overall
   1/2 - the spin-orbital equivalent the printed closed-shell-style shorthand
   points at.

## Indices

- `i,j,k,l,m,n`: occupied complex spinors, extent `o`.
- `a,b,c,d,e,f`: virtual complex spinors, extent `v`.
- `P,Q`: Cholesky vectors, extent `naux` (a Cholesky rank, not a fitted
  auxiliary basis).

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `nso = 352` follows from the 176
spherical functions; this corpus has no AO-labelled row and does not identify
`nso` with twice the separate 185-function Cartesian Cholesky space. Bra-side
conjugations are transforms outside the binary (`T.connected.occupied` and the
Eq. (13) energy contraction). All tensors are `c64`. Stage vocabulary:
`connected`, `disconnected`, `integral` (MO-basis Cholesky integral
reconstructions), `energy`.

## Scaling and ordering

MACs are products of distinct extents, including every output and summed
index.  Sorting uses total degree, occupied exponent, auxiliary exponent, and
AO exponent (zero throughout).  The exact `macs` expression is authoritative;
no timing results are asserted.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `T.connected.cd_direct_outer` | connected | Z2023(14)<br>*direct and exchange halves of the printed sum_P (L_be L_ci - L_bi L_ce) chain* | `jkabP,Pci->ijkabc` | — | `o^3*v^3*naux` | `4544000` | +1 |
| 2 | `T.connected.cd_exchange_outer` | connected | Z2023(14)<br>*direct and exchange halves of the printed sum_P (L_be L_ci - L_bi L_ce) chain* | `jkacP,Pbi->ijkabc` | — | `o^3*v^3*naux` | `4544000` | -1 |
| 3 | `T.connected.occupied` | connected | Z2023(14) | `imbc,jkma->ijkabc` | — | `o^4*v^3` | `256000` | -1 |
| 4 | `T.connected.cd_direct_inner` | connected | Z2023(14)<br>*direct and exchange halves of the printed sum_P (L_be L_ci - L_bi L_ce) chain* | `jkae,Pbe->jkabP` | — | `o^2*v^3*naux` | `1136000` | +1 |
| 5 | `T.connected.cd_exchange_inner` | connected | Z2023(14)<br>*direct and exchange halves of the printed sum_P (L_be L_ci - L_bi L_ce) chain* | `jkae,Pce->jkacP` | — | `o^2*v^3*naux` | `1136000` | +1 |
| 6 | `T.disconnected.t1_ovov` | disconnected | Z2023(14) | `ia,bcjk->ijkabc` | — | `o^3*v^3` | `64000` | +1 |
| 7 | `T.energy.w_v` | energy | Z2023(13) | `ijkabc,ijkabc->` | — | `o^3*v^3` | `64000` | +1/36 |
| 8 | `T.integral.bcjk_direct` | integral | Z2023(5,14)<br>*MO-basis Cholesky reconstruction of the <bc||jk> / <jk||ma> integrals of Eq. (14) via the Eq. (5) CD identity* | `Pbj,Pck->bcjk` | — | `o^2*v^2*naux` | `113600` | +1 |
| 9 | `T.integral.bcjk_exchange` | integral | Z2023(5,14)<br>*MO-basis Cholesky reconstruction of the <bc||jk> / <jk||ma> integrals of Eq. (14) via the Eq. (5) CD identity* | `Pbk,Pcj->bcjk` | — | `o^2*v^2*naux` | `113600` | -1 |
| 10 | `T.integral.jkma_direct` | integral | Z2023(5,14)<br>*MO-basis Cholesky reconstruction of the <bc||jk> / <jk||ma> integrals of Eq. (14) via the Eq. (5) CD identity* | `Pjm,Pka->jkma` | — | `o^3*v*naux` | `45440` | +1 |
| 11 | `T.integral.jkma_exchange` | integral | Z2023(5,14)<br>*MO-basis Cholesky reconstruction of the <bc||jk> / <jk||ma> integrals of Eq. (14) via the Eq. (5) CD identity* | `Pja,Pkm->jkma` | — | `o^3*v*naux` | `45440` | -1 |

## Numerical verification

The synthetic check transforms a real-AO Cholesky tensor by a general complex
unitary spinor basis; the CD route and the full-integral twin route are
compared element by element on the triples arrays, and both energies are
compared with PySCF's `gccsd_t` kernel on the same (random, non-converged)
amplitudes.  The DIRAC arm converges general-spinor CCSD on the FCIDUMP
fixture and evaluates the full-integral route; the target is the (T)
correction printed by RELCCSD (fourth-order plus fifth-order (T)).

- Connected triples array, CD vs full: 8.337790e-18.
- Disconnected triples array, CD vs full: 0.000000e+00.
- (T) energy, CD route vs full route: 7.203267e-20 hartree.
- (T) energy, CD route vs PySCF gccsd_t: 5.463198e-20 hartree.
- (T) energy, full route vs PySCF gccsd_t: 4.065758e-20 hartree.
- DIRAC MP2 correlation-energy error: 2.025261e-13 hartree.
- DIRAC CCSD correlation-energy error: 7.450883e-12 hartree.
- DIRAC (T) correction error: 2.235100e-13 hartree (target -1.624195751049e-05, route -1.624195728698e-05).
- DIRAC active source spinors (1-based): [1, 2, 3, 4, 5, 15, 16, 17, 18, 19, 6, 20, 7, 21].
- Reference passed: `True`.
- Software route passed: `True`.
- Passed: `True` (requires both reference and software-route acceptance).

The DIRAC run is `_common/dirac_reference_v4/x2camf_h2o.x2camf_h2o` (`.X2C`,
AMFI included by default; ten occupied and four virtual spinors).  The DIRAC
comparison uses the full-integral twin because the FCIDUMP fixture supplies no
AO Cholesky vectors; the CD-vs-full equivalence is carried by the synthetic
arm.

## Native DIRAC generator

The main verifier uses the shared `dirac_route_runner.dirac_recording(method='ccsd_t')`
context to execute a fresh, compact DIRAC run and validate its manifest before the
temporary run directory is removed; it never accepts a pre-existing recording. The
opt-in EXACORR route shares `src/exacorr/qcbench_x2camf.F90` with the CCSD sibling.
With `.MOINT_SCHEME` set to `43`, perturbative triples requested, and the runner's
fresh absolute `QCBENCH_RECORD_DIR`, DIRAC writes the 49 CCSD calls followed by these
11 triples calls in one manifest. Native `t3_energy` supplies the same-amplitude
fourth-order plus fifth-order `(T)` reference for the paper route.

- Recorded contractions: 11 (one full call per corpus case).
- Recorded-binary error: 7.453890e-20.
- Whole-route assembly and energy-operand errors: 0.000000e+00, 4.336809e-19.
- Native EXACORR `(T)` error: 1.694066e-20 hartree (paper -1.624195734349e-05, native -1.624195734349e-05).
- Native route passed: `True`.

From the qcbench checkout, run the single verification command to execute both the
independent baseline and a fresh native DIRAC recording, then regenerate this document:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_ccsd_t_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam PYTHONPATH=/path/to/pyscf python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
