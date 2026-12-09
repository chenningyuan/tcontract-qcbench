# Periodic k-point spin-restricted non-RI CCSD binary contraction corpus

## Scope and provenance

40 complex binary cases implement closed-shell, spin-restricted periodic
CCSD with direct full two-electron integrals. This is a **non-RI corpus**: no
density-fitting or resolution-of-the-identity auxiliary tensors are used. The
reference is a restricted HF determinant with complex Bloch spatial orbitals,
not a spin-orbital or spin-unrestricted formulation. IP/EA, EOM, Lambda, response,
and spin-orbital CCSD terms are outside this corpus.

The sole literature source is **HPTB2004**: So Hirata, Rafal Podeszwa, Motoi
Tobita, and Rodney J. Bartlett, *Coupled-cluster singles and doubles for extended
systems*, J. Chem. Phys. 120, 2581–2592 (2004), DOI `10.1063/1.1637577`.
The published article is linked at https://doi.org/10.1063/1.1637577. The paper explicitly
uses a restricted HF determinant for an infinitely extended one-dimensional
periodic closed-shell system (Sec. II.A), spatial Bloch orbitals, and direct
integrals. Every `source` field refers to this paper and its equation numbers.

## Equation map

- **Eq. (23):** biorthogonal two-electron integrals, `w=2v-v_exchange`.
- **Eq. (32):** CCSD correlation energy, including the direct and exchange terms.
- **Eq. (35):** T1 amplitude equation and its conditional T1–T1 insertions.
- **Eq. (36):** T2 amplitude equation and the unpermuted virtual ladder.
- **Eqs. (37)–(39):** F (`kappa`) intermediates.
- **Eqs. (40)–(41):** L (`lambda`) intermediates.
- **Eqs. (42)–(45):** W (`chi`) intermediates.

Three combinations are kept as one binary contraction each, because the
paper's own algebra defines them as a single vertex:

- **Eq. (23) `w = 2v - v_exchange`.** The direct and exchange pieces of the
  energy, `L_ki`, and the native T1 v-term are one contraction with the
  combined `w` vertex (`energy.w`, `lki.w`, `t1.w`).
- **`tau = t2 + t1t1`** (the combination used in Eqs. (32), (37), (38), (42)).
  The `t2` and `t1t1` pieces of `F_ki`, `F_ac`, and `W_klij` are one
  contraction with the `tau` vertex (`fki.tau`, `fac.tau`, `woooo.tau`).
- **Eq. (36) `2 chi - chi`.** The T2 term is printed already grouped, so it is
  one contraction (`t2.wvoov_wvovo`).

Two further pairs are collected because the second printed term is exactly a
transpose of the first: `woooo.t1` (the `(k<->l, i<->j)` transpose) and
`wvvvv.t1` (the `(a<->b, c<->d)` transpose). The expanded equations are
recorded in `also_equations`, so the coverage check also validates the expanded
pieces in the fork's `paper_kccsd_rhf.py` route (the tau rows' two pieces share
one equation string, so their alias repeats it). Note that the complex periodic ERIs retain only
`v^{ij}_{ab} = v^{ji}_{ba}`; the paper explicitly drops the fourfold
permutation symmetry, so `W_akci` is **not** the `i<->c` transpose of
`W_akic` and the t2 `chi_ic`/`chi_ci` terms are not interchangeable.

The `source` column identifies the mathematical equation. `paper_term` records
the printed term, while `equation` and `coefficient` describe the executable
binary lowering. Index relabeling, conjugation, pair swaps, and the triangular
`transpose(1,0,3,2)` storage of W_oooo and W_vvvv are external transforms, not
claims that the paper prints identical einsum strings. The unpermuted virtual
ladder in Eq. (36) is intentional: it must not receive an extra `P(ia,jb)`.

The CSV retains `ao` and `naux` exponent columns for schema compatibility;
both are zero. Extent relation (spatial family, spec §3): `ao = o + v` per
unit cell — no row carries `ao`/`naux` letters, so the relation exists only
for extent resolution. Under spec §3 Rule 2A, contracted (`K`) and
operand-reusing (`M`/`N`) crystal-momentum axes enter the binary with labels
`r, s, t` and domain `nk` (trailing `nk_exponent` column), while conserved
pp/ph channel momenta (`Q`/`q`), outer uncoupled momenta, and pure-batch (`B`)
loops (`lki.fock_t1`, `lac.fock_t1`, `t1.fock_t1t1`, `t1.fvv`, `t1.foo`) remain
call metadata. ERIs and T2 use the paper's `K^-1` scaling; T1 and Fock terms
use `K^0`. Energy coefficients contain the final `1/Nk`, while other
coefficients follow the paper's printed intermediate and residual equations.

## Scaling and ordering

MACs are products of distinct extents in one binary (including `nk` factors
where Rule 2A folds momentum indices into the contraction). Remaining outer
momentum multiplicities and normalization factors do not add tensor extents.
Cases are sorted by degree, occupied exponent, auxiliary exponent, and AO
exponent. Exact `macs` expressions are authoritative; no timing benchmark was
run.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `t2.vvvv` | T2 | HPTB2004(36) | `rsabcd,tsijcd->trijab` | — | `o^2*v^4*nk^3` | `2592` | +1 |
| 2 | `t2.wvoov_exchange` | T2 | HPTB2004(36) | `rsakic,stkjbc->rtijab` | — | `o^3*v^3*nk^3` | `1728` | -1 |
| 3 | `t2.wvoov_wvovo` | T2 | HPTB2004(36) | `rsakic,stkjcb->rtijab` | — | `o^3*v^3*nk^3` | `1728` | +1 |
| 4 | `t2.wvovo_exchange` | T2 | HPTB2004(36) | `rsbkci,stkjac->rtijab` | — | `o^3*v^3*nk^3` | `1728` | -1 |
| 5 | `wvoov.exchange` | intermediate | HPTB2004(44) | `rsklcd,stilad->trakic` | — | `o^3*v^3*nk^3` | `1728` | +1/2 |
| 6 | `wvoov.tau` | intermediate | HPTB2004(44) | `rsklcd,stliad->trakic` | — | `o^3*v^3*nk^3` | `1728` | -1/2 |
| 7 | `wvovo.tau` | intermediate | HPTB2004(45) | `rslkcd,stliad->trakci` | — | `o^3*v^3*nk^3` | `1728` | -1/2 |
| 8 | `t2.oooo` | T2 | HPTB2004(36) | `rsklij,rtklab->stijab` | — | `o^4*v^2*nk^3` | `1152` | +1/2 |
| 9 | `woooo.tau` | intermediate | HPTB2004(42) | `rtklcd,stijcd->rsklij` | — | `o^4*v^2*nk^3` | `1152` | +1 |
| 10 | `wvvvv.t1` | intermediate | HPTB2004(43) | `rsakcd,kb->rsabcd` | — | `o*v^4*nk^2` | `648` | -1 |
| 11 | `energy.w` | energy | HPTB2004(32) | `rstijab,rstijab->` | — | `o^2*v^2*nk^3` | `288` | +1/Nk |
| 12 | `fac.tau` | intermediate | HPTB2004(38) | `rsklcd,rsklad->ac` | — | `o^2*v^3*nk^2` | `432` | -1 |
| 13 | `t1.svovv` | T1 | HPTB2004(35) | `rsakcd,rsikcd->ia` | — | `o^2*v^3*nk^2` | `432` | +1 |
| 14 | `t2.lvv` | T2 | HPTB2004(36) | `ac,rsijcb->rsijab` | — | `o^2*v^3*nk^2` | `432` | +1 |
| 15 | `t2.virtual` | T2 | HPTB2004(36) | `rsabic,jc->rsijab` | — | `o^2*v^3*nk^2` | `432` | +1 |
| 16 | `t2.virtual_dress` | T2 | HPTB2004(36) | `rskbic,ka->rsabic` | — | `o^2*v^3*nk^2` | `432` | -1 |
| 17 | `wvoov.t1_virtual` | intermediate | HPTB2004(44) | `rsakdc,id->rsakic` | — | `o^2*v^3*nk^2` | `432` | +1 |
| 18 | `wvovo.t1_virtual` | intermediate | HPTB2004(45) | `rsakcd,id->rsakci` | — | `o^2*v^3*nk^2` | `432` | +1 |
| 19 | `fki.tau` | intermediate | HPTB2004(37) | `rsklcd,rsilcd->ki` | — | `o^3*v^2*nk^2` | `288` | +1 |
| 20 | `t1.sooov` | T1 | HPTB2004(35) | `rsklic,rsklac->ia` | — | `o^3*v^2*nk^2` | `288` | -1 |
| 21 | `t2.loo` | T2 | HPTB2004(36) | `ki,rskjab->rsijab` | — | `o^3*v^2*nk^2` | `288` | -1 |
| 22 | `t2.occupied` | T2 | HPTB2004(36) | `rsakij,kb->rsijab` | — | `o^3*v^2*nk^2` | `288` | -1 |
| 23 | `t2.occupied_dress` | T2 | HPTB2004(36) | `rsakic,jc->rsakij` | — | `o^3*v^2*nk^2` | `288` | +1 |
| 24 | `wvoov.t1_occupied` | intermediate | HPTB2004(44) | `rslkic,la->rsakic` | — | `o^3*v^2*nk^2` | `288` | -1 |
| 25 | `wvovo.t1_occupied` | intermediate | HPTB2004(45) | `rsklic,la->rsakci` | — | `o^3*v^2*nk^2` | `288` | -1 |
| 26 | `woooo.t1` | intermediate | HPTB2004(42) | `rsklic,jc->rsklij` | — | `o^4*v*nk^2` | `192` | +1 |
| 27 | `lac.vovv` | intermediate | HPTB2004(41) | `rsakcd,skd->rac` | — | `o*v^3*nk^2` | `216` | +1 |
| 28 | `fkc.t1` | intermediate | HPTB2004(39) | `rsklcd,sld->rkc` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 29 | `t1.fov_theta` | T1 | HPTB2004(35) | `rkc,srkica->sia` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 30 | `t1.outer_so` | intermediate | HPTB2004(35) | `rka,slc->rsklac` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 31 | `t1.outer_sv` | intermediate | HPTB2004(35) | `ric,skd->rsikcd` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 32 | `t1.w` | T1 | HPTB2004(35) | `rsakic,skc->ria` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 33 | `tau.t1_outer` | intermediate | HPTB2004(32,35,36,42,44,45) | `ria,sjb->rsijab` | — | `o^2*v^2*nk^2` | `144` | +1 |
| 34 | `lki.w` | intermediate | HPTB2004(40) | `rsklic,slc->rki` | — | `o^3*v*nk^2` | `96` | +1 |
| 35 | `t1.fock_t1t1` | T1 | HPTB2004(35) | `kc,ikac->ia` | — | `o^2*v^2` | `36` | -2 |
| 36 | `energy.t1_fov` | energy | HPTB2004(32) | `ria,ria->` | — | `o*v*nk` | `12` | +2/Nk |
| 37 | `lac.fock_t1` | intermediate | HPTB2004(41) | `kc,ka->ac` | — | `o*v^2` | `18` | -1 |
| 38 | `t1.fvv` | T1 | HPTB2004(35) | `ac,ic->ia` | — | `o*v^2` | `18` | +1 |
| 39 | `lki.fock_t1` | intermediate | HPTB2004(40) | `kc,ic->ki` | — | `o^2*v` | `12` | +1 |
| 40 | `t1.foo` | T1 | HPTB2004(35) | `ki,ka->ia` | — | `o^2*v` | `12` | -1 |

## Numerical verification

Run the independent native-reference checks and the fresh software-route
recording from this directory with one command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The verifier uses deterministic, momentum-conserving complex closed-shell
full-integral tensors with `o=2` occupied and `v=3` virtual spatial orbitals per
k point. The opt-in `pyscf.pbc.cc.paper_kccsd_rhf` route on the
`qcbench-pyscf-routes` fork is compared with native PySCF 2.14.0
`kccsd_rhf.update_amps` at `Nk=1`, `Nk=2`, and `Nk=3` (non-self-inverse cyclic
momentum group), including off-diagonal momentum blocks. It also compares the
real correlation energy with `kccsd_rhf.energy`. A newly created two-k-point
recording captures and reloads all 77 contractions
covering all 40 cases.

- Unit-weight T1/T2 update errors: 3.686287e-18, 7.757919e-18.
- Unit-weight real-energy error: 5.421011e-20 hartree.
- Two-k-point T1/T2 update errors: 3.197133e-18, 5.204170e-18.
- Two-k-point real-energy error: 0.000000e+00 hartree.
- Three-k-point T1/T2 update errors: 2.909220e-18, 2.602085e-18.
- Three-k-point real-energy error: 1.626303e-19 hartree.
- Reloaded recorded-binary error: 2.731599e-20.
- Dimensions (`o`, `v`, `naux`, `Nk`): 2, 3, 0, 2.
- Native reference passed: `True` (energy criteria use the real part).
- Fresh software-route recording passed: `True`.
- Passed: `True` (requires both stages).

`build_corpus.py` requires both verification stages and the recording contract,
then validates every case, executable binary call, CSV equation, coefficient,
and expanded alias in the fork's `pyscf/pbc/cc/paper_kccsd_rhf.py`. The main
verifier reloads the fresh manifest and every saved array, checking exact
per-case call counts, equations and aliases, per-cell shapes, complex dtype,
CSV coefficients, and numerical outputs.
