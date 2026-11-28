# Periodic Gaussian-based G0W0 binary contraction corpus

## Scope and provenance

Five complex binary cases cover the Gaussian density-fitting,
analytic-continuation G0W0 route of Zhu and Chan, DOI
`10.1021/acs.jctc.0c00704`: Eq. (24) polarizability,
Eqs. (22)/(25)/(27) screened correlation self-energy, and Eq. (26) exchange
self-energy.  The Eq. (23) AO-to-MO setup is covered by the shared six-row
`o/v` corpus `../cd_ri_ao2mo_corpus/cases.csv`; the opt-in fork route realizes
all six setup binaries but does not re-count them here.  The full text is
https://doi.org/10.1021/acs.jctc.0c00704.  Finite-size corrections, frequency-grid generation,
Pade continuation, the QP nonlinear solve, and matrix inversion are not binary
contraction cases.

Every logical multi-tensor product is lowered to named two-input intermediates.
There is no N-ary row, q-aware fused kernel, local fitting prescription, or
machine-specific blocking. The screened inverse is supplied to `screened.left`
as Wc; inversion itself is outside the contraction layer. The `sigma.contract`
output is transposed into the native W buffer before `sigma.green`, preserving
both the CSV equation and the native orbital ordering.

## Indices and conventions

- `i,j`: occupied crystalline MOs, extent `o`.
- `a,b`: virtual crystalline MOs, extent `v`.
- `m,n,p,q`: general crystalline MOs; `nmo = o+v = nao` per k point in
  this route, so they ride the `ao` extent as in `../cd_ri_ao2mo_corpus`.
- `u,v`: crystalline AOs, extent `ao`.
- `P,Q`: auxiliary indices, extent `naux`.

Extent relation (spatial family, spec §3): `ao = o + v = nmo` per k point —
both the crystalline AOs (`u,v`) and the general MOs (`m,n,p,q`) ride `ao`
at the same full-MO extent (verified at o=4, v=22, naux=98).

Momentum tuples are selected outside each binary: the response uses `(k,k-q)`;
self-energy uses `(k,k-q)` and transfer `q`. Frequency points are call
multiplicities, not tensor indices. All operands are `c64`.

The paper Eq. (24) prefactor is `2/Nk`. PySCF 2.14's `get_rho_response` uses
`4/Nk`; validation therefore compares `2*Pi_paper` with that routine. The paper
route applies the same explicit factor of two before its dielectric inversion,
so the screened self-energy also matches native KRGWAC.

## Scaling and ordering

MACs are products of distinct per-cell index extents. Momentum and frequency
counts are not folded into tensor extents. Cases are sorted by degree, then
occupied exponent, then auxiliary exponent. The exact `macs` column is used for
concrete extents; no benchmark timings were run.

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `screened.left` | self_energy | ZC2021(22,25,27) | `Pnm,PQ->Qnm` | — | `ao^2*naux^2` | `6492304` | +1 |
| 2 | `sigma.contract` | self_energy | ZC2021(22,25,27) | `mnQ,nQl->mnl` | — | `ao^3*naux` | `1722448` | +1 |
| 3 | `response.polarizability` | response | ZC2021(24) | `Pia,Qai->PQ` | — | `o*v*naux^2` | `845152` | +2/Nk |
| 4 | `sigma.exchange` | self_energy | ZC2021(26) | `Pip,Piq->pq` | — | `ao^2*o*naux` | `264992` | -1/Nk |
| 5 | `sigma.green` | self_energy | ZC2021(27) | `mnl,m->nl` | — | `ao^3` | `17576` | -1/(pi*Nk) |

## Numerical verification

Run the single verification command from this directory:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

Diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points is evaluated through the
opt-in `pyscf.pbc.gw.paper_krgw_ac` route on the `qcbench-pyscf-routes` fork and
compared with native PySCF 2.14.0 KRGWAC. Both use full complex self-energies,
the same GDF tensors, and no finite-size correction. A fresh temporary recording
of the whole paper kernel saves and replays all 808
contractions, covering all five GW plus six shared AO-to-MO case types.

- MO-factor error (shared Eq. 23 setup): 1.752106e-14.
- Polarizability error after the documented `4/Nk` code normalization: 2.775561e-16.
- Exchange self-energy error: 1.201005e-15.
- Maximum imaginary-grid correlation self-energy error: 1.989178e-16.
- Quasiparticle-energy error: 6.409673e-11.
- Reloaded recorded-binary error: 1.110223e-16.
- Grid count and frequency count: 2, 12.
- Reference passed: `True`; software route passed: `True`.
- Final passed: `True`.

Every recorded call is checked against `cases.csv` (or the shared route case
table for AO-to-MO), including its equation, coefficient, indices, shapes,
`complex128` dtype, exact call multiplicity, and reloaded numerical output.
`build_corpus.py` requires both acceptance stages and this recording contract,
and checks exact binary-call coverage in the fork's
`pyscf/pbc/gw/paper_krgw_ac.py`. The comparison exercises actual KRGWAC kernels
and complex off-Gamma tensors, not local equation transcriptions, monkeypatches,
or synthetic imports.
