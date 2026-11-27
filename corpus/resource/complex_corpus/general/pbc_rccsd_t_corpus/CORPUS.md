# Periodic k-point spin-restricted CCSD(T) binary contraction corpus

## Scope and provenance

4 complex binaries implement the perturbative-triples (T) correction of
periodic closed-shell spin-restricted coupled cluster, transcribed from
**YB2024**: Hong-Zhou Ye and Timothy C. Berkelbach, *Periodic Local
Coupled-Cluster Theory for Insulators and Metals*, J. Chem. Theory Comput.
**20**, 8948-8959 (2024), DOI `10.1021/acs.jctc.4c00936`, arXiv
`2407.11258`.  The published article is linked at
https://doi.org/10.1021/acs.jctc.4c00936; the supplement with Eqs. (S1)-(S3)
is available through https://arxiv.org/abs/2407.11258.  The four rows are the canonical
limit of the paper's LNO formulation (full orbital domains, where the
LNO-CCSD(T) correlation energy converges to the canonical CCSD(T) result):
the two connected terms and the disconnected term of the W/V intermediates of
Eq. (S2), and the Eq. (16) energy contraction.  The W/V form follows Nagy and
Kallay, J. Chem. Phys. 146, 214106 (2017), cited by the paper.  This corpus
contains only the (T) part; the periodic CCSD amplitudes are the sibling
`../pbc_rccsd_corpus/` (Hirata et al. 2004). These four rows are complete for
canonical restricted-HF KRCCSD(T), where `fov=0`. Native PySCF's additional
non-HF `fov*t2` disconnected contraction is outside this corpus; the fork route
rejects `max|fov| > 1e-06` rather than silently omitting it.

Term tokens follow the cross-corpus (T) vocabulary of the real
`rccsd_t_corpus` (`T.connected.*`, `T.disconnected`, `T.energy.*`).

## Two-particle integrals: convention

The two-electron integrals are the periodic (Bloch) MO integrals in
**chemists notation, direct**: `(p k_p q k_q | r k_r s k_s)`, with momentum
conservation `k_p + k_r = k_q + k_s` (mod reciprocal lattice); this is
Eq. (23) of McClain, Sun, Chan and Berkelbach, J. Chem. Phys. 147, 164106
(2017), and it is exactly how the reference implementation stores its
blocks (`pyscf/pbc/cc/kccsd_rhf.py`):

```
BLOCK[K1,K2,K3][i1,i2,i3,i4] = (i1@K1 i2@K2 | i3@K3 i4@K4),
K4 = kconserv[K1,K3,K2]
```

so the block axes are `(p, r, q, s)` of the integral and no antisymmetrization
is stored.  The antisymmetrization of Eq. (S2) is applied **at the use site**
(`.conj()` plus a transpose), exactly as `P^abc_ijk` requires; the printed
`V_pqrs` subscripts therefore sit on block axes `(1,3,2,4)`.

## Eq. (S1)-(S3), (16): derived readings

- **Denominator.**  Eq. (S1) divides both W and V by `sqrt(-D)` in the
  paper's local (fragment) formulation. Their product is equivalent to the
  canonical signed-D `pw/rw` contraction used by native PySCF. The executable
  route uses the latter form, `A=pw+0.5*pv`, `B=-conj(rw)`, coefficient `-1/3`,
  which gives native `+1/3 pw.rw*`; this avoids separate square-root-scaled
  intermediates and supports native k-sector symmetry weights.
- **Permutation.**  `P^abc_ijk` (Eq. S3) is the six *simultaneous*
  permutations.  At `Nk > 1` the k-labels must move with the orbital labels;
  the reference achieves this by re-evaluating `W` in the permuted k-sector,
  and the verifier checks the printed binaries against those sectors.
- **Complex conjugation** of the V-side operand is a transform outside the
  binary (`dtype` is `c64`).

## Indices

- `i,j,k,l,m,n`: occupied spatial Bloch orbitals, extent `o`.
- `a,b,c,d,e,f`: virtual spatial Bloch orbitals, extent `v`.
- No auxiliary or AO letters occur (direct integrals, non-RI).

The CSV retains `ao` and `naux` exponent columns for family compatibility;
both are zero.  Extent relation (spatial family, spec §3): `ao = o + v` per
unit cell - no row carries `ao`/`naux` letters, so the relation exists only
for extent resolution.  Momentum tuples are call metadata, not tensor
indices.  Stage vocabulary: `connected`, `disconnected`, `energy`.

## Scaling and ordering

MACs are products of distinct per-cell spatial-orbital extents; momentum
multiplicities and normalization factors do not add tensor extents.  Cases
are sorted by degree, occupied exponent, auxiliary exponent, and AO
exponent.  Exact `macs` expressions are authoritative; no timing benchmark
was run.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `T.connected.virtual` | connected | YB2024(S2)<br>*virtual-side term of Eq. (S2); the summed virtual d carries the momentum of the t2 block* | `bdai,kcjd->ijkabc` | — | `o^3*v^4` | `648` | +1 |
| 2 | `T.connected.occupied` | connected | YB2024(S2)<br>*occupied-side term of Eq. (S2)* | `ckjl,ialb->ijkabc` | — | `o^4*v^3` | `432` | -1 |
| 3 | `T.disconnected` | disconnected | YB2024(S2)<br>*disconnected term of Eq. (S2)* | `aibj,kc->ijkabc` | — | `o^3*v^3` | `216` | +1/2 |
| 4 | `T.energy.pw_rw` | energy | YB2024(16,S1) | `ijkabc,ijkabc->` | — | `o^3*v^3` | `216` | -1/3 |

## Numerical verification

Four arms, all against PySCF 2.14.0 `kccsd_t_rhf_slow` (an independent
module, never used to select the binaries):

- Synthetic complex fixture, Gamma mesh (Hermitian, momentum-conserving,
  `o=2`, `v=3`): Eq. (16) route
  error 0.000000e+00 hartree.
- Synthetic real fixture, Gamma mesh: error 0.000000e+00 hartree.
- Physical He2/gth-dzv Gamma-point cell, converged KRCCSD amplitudes:
  route -9.631294551e-06 vs reference -9.631294591e-06,
  error 4.012886e-14 hartree.
- Physical He2/gth-dzv on a **2-point mesh**, converged KRCCSD amplitudes
  (`nk=2`, 32 momentum-conserving k-sextuples):
  - Eq. (16) energy: route -7.680726365e-06 vs reference
    -7.680726286e-06, error 7.939750e-14 hartree;
  - direct native W/V errors over all sextuples: W 0.000000e+00,
    V 0.000000e+00;
  - recorded contractions: 544, covering all four cases;
    reloaded-binary error 4.235165e-22.
- Passed: `True`.

`build_corpus.py` checks exact binary-call coverage in the fork's
`pyscf/pbc/cc/paper_kccsd_t_rhf.py`. The verifier uses native-equivalent
per-sector operands and the signed-D `pw/rw` energy lowering; no dense
supercell contraction or cross-block relabeling is used.

## Reproduce (Slurm)

```
sbatch --wait --job-name=pbc_rccsd_t --partition=pyscf --mem=8G --cpus-per-task=1   --wrap="env PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1   OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py"

sbatch --wait --job-name=pbc_rccsd_t_build --partition=pyscf --mem=4G --cpus-per-task=1   --wrap="env PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1   /home/smalloperator/miniconda3/envs/py310/bin/python build_corpus.py"
```

`--mem` is required: partition `pyscf` sets `DefMemPerCPU=1024`, so a
submission without `--mem` is granted one gigabyte per allocated CPU and the
verifier is killed by the OOM reaper (`slurmstepd: Detected 1 oom_kill
event`), which looks like a verification failure but is a memory limit.
