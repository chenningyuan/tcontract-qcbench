#!/usr/bin/env python3
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, literal_equations, reference_dims


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed']
    reference = reference_dims(v)
    # nmo = nao per k point in this route, so general MOs ride the ao extent
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                **{x: 'ao' for x in 'uvmnpq'},
                'P': 'naux', 'Q': 'naux'}, extents=('ao', 'o', 'v', 'naux'), reference=reference)
    c.add('response.polarizability', 'response', 'ZC2021(24)',
          'Pi_PQ(q,iw) = 2/Nk sum_k,ia v_P^ia(k,k-q) v_Q^ai(k-q,k) D_ia(iw)',
          'Pia,Qai->PQ', coefficient='+2/Nk',
          transform='A=v_ia * D_ia; B=v_ai.conj(); D_ia=(ei-ea)/(iw^2+(ei-ea)^2)')
    c.add('screened.left', 'self_energy', 'ZC2021(22,25,27)',
          'X_P^{mn_prime} = sum_Q (I-Pi)_PQ^{-1} v_Q^{mn_prime}; same binary for Wc=(I-Pi)^-1-I',
          'Pnm,PQ->Qnm', transform='A=v_nm.conj()')
    c.add('sigma.contract', 'self_energy', 'ZC2021(22,25,27)',
          'W_mnl = sum_Q X_Q^{mn} v_Q^{ln}; G0 subsequently contracts m',
          'mnQ,nQl->mnl', overrides={'l': 'ao'})
    c.add('sigma.green', 'self_energy', 'ZC2021(27)',
          'Sigma_c_nl = -sum_m W_mnl G0_m/(pi*Nk)',
          'mnl,m->nl', coefficient='-1/(pi*Nk)', overrides={'l': 'ao'})
    c.add('sigma.exchange', 'self_energy', 'ZC2021(26)',
          'Sigma_x_nn_prime(k) = -Nk^-1 sum_q,iP v_P(q)^ni v_P(-q)^in_prime',
          'Pip,Piq->pq', coefficient='-1/Nk', transform='A=v_ip.conj(); B=v_iq')
    equations = literal_equations(BASE / 'verify_paper_route.py',
                                  functions=('paper_route', 'paper_self_energy'))
    equations += ['mnQ,nQl->mnl', 'mnl,m->nl']
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed']
    text = f'''# Periodic Gaussian-based G0W0 binary contraction corpus

## Scope and provenance

Five complex binary cases cover the Gaussian density-fitting,
analytic-continuation G0W0 route of Zhu and Chan, DOI
`10.1021/acs.jctc.0c00704`: Eq. (24) polarizability,
Eqs. (22)/(25)/(27) screened correlation self-energy, and Eq. (26) exchange
self-energy.  The Eq. (23) AO-to-MO setup is covered by the shared six-row
`o/v` corpus `../cd_ri_ao2mo_corpus/cases.csv`; the GW verifier assembles its
general-MO form internally, so the two general-MO binaries are not re-counted
here.  The full text
is `../../out/complex_paper_survey/2007.03148.pdf`.  Finite-size corrections,
frequency-grid generation, Pade continuation, the QP nonlinear solve, and
matrix inversion are not binary contraction cases.

Every logical multi-tensor product is lowered to named two-input intermediates.
There is no N-ary row, q-aware fused kernel, local fitting prescription, or
machine-specific blocking. Matrix inverses are supplied to `screened.left` as
inputs W and Wc; inversion itself is outside the contraction layer.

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
`4/Nk`; validation therefore compares `2*Pi_paper` with that routine and uses
`2*Pi_paper` in the screened self-energy reference. The normalization conversion
is recorded explicitly and does not change the CSV coefficient.

## Scaling and ordering

MACs are products of distinct per-cell index extents. Momentum and frequency
counts are not folded into tensor extents. Cases are sorted by degree, then
occupied exponent, then auxiliary exponent. The exact `macs` column is used for
concrete extents; no benchmark timings were run.

{c.markdown_table()}

## Numerical verification

Diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points is compared with PySCF
2.14.0 KRGWAC using the same GDF tensors and no finite-size correction.

- MO-factor error (shared Eq. 23 setup): {v['df_factor_maxdiff']:.6e}.
- Polarizability error after the documented `4/Nk` code normalization: {v['response_maxdiff']:.6e}.
- Exchange self-energy error: {v['sigma_exchange_maxdiff']:.6e}.
- Maximum imaginary-grid correlation self-energy error: {v['sigma_correlation_maxdiff']:.6e}.
- Grid count and frequency count: {v['nk']}, {v['nw']}.
- Passed: `{v['passed']}`.

`build_corpus.py` checks exact literal-einsum coverage. The comparison exercises
actual KRGWAC routines and complex off-Gamma tensors, not only synthetic imports.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic GW cases')


if __name__ == '__main__':
    main()
