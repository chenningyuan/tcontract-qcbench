#!/usr/bin/env python3
import json
import sys
from pathlib import Path

from pyscf.pbc.df import paper_jk

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims
from verify_paper_route import expected_execution_counts, expected_saved_counts

CASE_METADATA = [
    ('density.occupied', 'iteration', 'YB2026(82)',
     'D_mu_nu(k) = 2 sum_i C_mu_i(k) C_nu_i(k)^*',
     'A=C_occ(k); B=C_occ(k).conj(); closed-shell real occupation 2'),
    ('coulomb.aux_density', 'iteration', 'YB2026(69-74,85a)',
     'rho_P = Nk^-1 sum_k,mu,nu v_mu_nu^P(k,k) D_mu_nu(k)',
     'A=GDF(k,k) stacked over k (label r, extent nk); B=D(k) stacked over k'),
    ('coulomb.matrix', 'iteration', 'YB2026(69-74,85b)',
     'J_mu_nu(k) = sum_P rho_P v_mu_nu^P(k,k)',
     'A=rho_P; B=GDF(k,k) stacked over k (label r, extent nk)'),
    ('exchange.matrix', 'iteration', 'YB2026(69-74,86b)',
     'K_mu_nu(k2) = 2 Nk^-1 sum_k1,iP v_i_mu^P(k1,k2)^* v_i_nu^P(k1,k2)',
     'A=v_occ(k1,k2).conj() stacked over k1 (label r, extent nk); B=v_occ(k1,k2); do not replace this by plain B_occ*B_occ'),
    ('energy.hcore', 'energy', 'YB2026(84)',
     'E_h = sum_k,mu,nu D_mu_nu(k) h_nu_mu(k)', ''),
    ('energy.coulomb', 'energy', 'YB2026(84)',
     'E_J = (1/2) sum_k,mu,nu D_mu_nu(k) J_nu_mu(k)', ''),
    ('energy.exchange', 'energy', 'YB2026(84); retained corpus convention',
     'E_K = -(1/2) sum_k,mu,nu D_mu_nu(k) K_nu_mu(k)'
     ' [coefficient -1/(2Nk) is a retained corpus convention, not printed in'
     ' Ye-Berkelbach Eq. 84]', ''),
]


def load_validation():
    v = json.loads((BASE / 'validation.json').read_text())
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') is True
    assert v['passed'] == (v['reference_passed'] and v['software_route_passed'])
    nkpts = v['dimensions']['nk']
    assert v['recorded_n_contractions'] > 0
    assert v['recorded_n_calls_per_case'] == expected_execution_counts(nkpts)
    assert v['recorded_n_contractions'] == sum(v['recorded_n_calls_per_case'].values())
    assert v['recorded_saved_calls'] > 0
    assert v['recorded_saved_n_calls_per_case'] == expected_saved_counts(nkpts)
    assert v['recorded_saved_calls'] == sum(v['recorded_saved_n_calls_per_case'].values())
    assert sorted(v['recorded_cases']) == sorted(paper_jk.CASES)
    assert v['recorded_binary_maxdiff'] < 1e-12
    assert not v['recorded_truncated']
    assert not v['recording_errors']
    return v


def build():
    v = load_validation()
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'ao' for x in 'uv'},
                'P': 'naux', 'Q': 'naux', 'r': 'nk'},
               extents=('ao', 'o', 'v', 'naux', 'nk'), reference=reference)
    route_cases = {case_id: case for case_id, case in paper_jk.CASES.items()
                   if case.corpus == paper_jk.PBC_CORPUS}
    assert set(route_cases) == {entry[0] for entry in CASE_METADATA}
    for case_id, stage, source, paper_term, transform in CASE_METADATA:
        case = route_cases[case_id]
        c.add(case_id, stage, source, paper_term, case.equation,
              coefficient=case.corpus_coefficient or case.coefficient,
              transform=transform)
    assert_exact_coverage(c.cases, [case.equation for case in route_cases.values()])
    assert v['case_count'] == len(c.cases)
    assert sorted(v['recorded_corpus_cases']) == sorted(case['case_id'] for case in c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = load_validation()
    text = f'''# Periodic Gaussian-density-fitting Hartree–Fock binary corpus

## Scope and provenance

Seven complex binary cases cover the closed-shell direct-k-space GDF-HF density,
Coulomb, exchange, and electronic-energy route. Source and route provenance are
Hong-Zhou Ye and Timothy C. Berkelbach, *Wavefunction-based periodic quantum
chemistry* (2026), arXiv `2607.28554`. Density follows Eq. (82), electronic
energy Eq. (84), Coulomb J Eqs. (85a)–(85b), and exchange K Eq. (86b). The
Eq. (86a) occupied transform is shared from `../cd_ri_ao2mo_corpus/cases.csv`
and is not re-counted here. The DF factorization and integral setup are
Eqs. (69)–(74). The validated 22-page tutorial is linked at
https://arxiv.org/abs/2607.28554.

Equation (84) supplies energy-route provenance, not a new normalization. The
`energy.exchange` coefficient `-1/(2Nk)` is a retained corpus convention and is
not printed as that term's coefficient in the tutorial. The software route uses
the printed `-1/(4Nk)` and stores the corpus value as an explicit override. All
seven binary equations and their CSV coefficients, including `exchange.matrix`
`+2/Nk`, are unchanged.

No real-space blocking, local-RI prescription, lattice truncation, quaternion
arithmetic, time-reversal reduction, or explicit GEMM mapping is part of the
corpus. Coulomb-metric factorization, AO integral generation, the SCF
eigensolver, and XC quadrature are outside scope. The exchange-correlation
potential of DFT is not a binary contraction; hybrid DFT reuses K with its
functional coefficient.

## Indices, k points, and complex conventions

- `i,j`: occupied crystalline MOs per unit cell, extent `o`.
- `u,v`: crystalline Gaussian AOs per unit cell, extent `ao`.
- `P,Q`: periodic auxiliary indices, extent `naux`.
- `r`: crystal-momentum index entering contracted (`K`) or operand-reusing (`M`/`N`) contractions under spec §3 Rule 2A, extent `nk`.

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at ao=26, o=4, v=22, nk=2); `naux` is a fitted auxiliary basis over the
crystalline AO products.
- Under spec §3 Rule 2A, momentum indices that are contracted (`coulomb.aux_density`,
  `exchange.matrix`, `energy.*`) or provide `Nk`-fold operand reuse (`coulomb.matrix`)
  enter the binary with label `r` and domain `nk`, while pure-batch momentum loops
  (`density.occupied` and shared `ao2mo.occupied`) and outer `k2` in `exchange.matrix`
  remain call metadata. `Nk` in a coefficient is the Brillouin-zone average prefactor.

`GDF[ki,kj,P,u,v]` is the complex three-center factor loaded from
`sr_loop((k_i,k_j), compact=False)`. Its pair-momentum convention must be
preserved. In particular, exchange uses the shared occupied transform
`GDF(k1,k2) @ C_occ(k1).conj()`, then `2*occ.conj()*occ`. Coulomb contracts the same stored tensor with the
untransposed density. These conventions are not interchangeable with naïve
molecular real-orbital products. All tensors are promoted to `c64`.

The energy comparison uses software-route and native GDF J/K built from the same
converged density. The native electronic energy uses the closed-shell Fock
combination `J-K/2`. The default converged SCF total also includes an
exchange-divergence/finite-size treatment; that separate correction is not
hidden in any corpus contraction.

## Scaling and ordering

MACs are the product of all distinct AO/MO/auxiliary/momentum extents in one binary
(including `nk` where Rule 2A folds a momentum index into the contraction).
Remaining outer momentum loops and spin occupations are call multiplicities rather
than tensor dimensions. The sequence is total degree descending, then occupied
exponent ascending, then auxiliary exponent descending. Use the exact `macs`
column for ordering at concrete extents. No timing measurement was made.

{c.markdown_table()}

## Numerical verification

The reference is diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points with the
Weigend auxiliary basis. It has nonzero imaginary MO and DF entries. PySCF
{v['pyscf']} supplies the independently converged KRHF density and native
`GDF.get_jk` matrices. The verifier opts into `pyscf.pbc.df.paper_jk` with
`jk_route = 'paper'` and creates a fresh recording in a new empty temporary
directory on every run.

- Maximum complex MO-imaginary magnitude: {v['max_abs_imag_mo_coeff']:.6e}.
- Density error: {v['density_maxdiff']:.6e}.
- Coulomb J error: {v['coulomb_maxdiff']:.6e}.
- Exchange K error: {v['exchange_maxdiff']:.6e}.
- Electronic-energy error: {v['electronic_energy_absdiff']:.6e} hartree.
- Total-energy error: {v['total_energy_absdiff']:.6e} hartree.
- Two-electron-energy error: {v['two_electron_energy_absdiff']:.6e} hartree.
- Executed contractions: {v['recorded_n_contractions']}; saved calls: {v['recorded_saved_calls']}.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Reference passed: `{v['reference_passed']}`; software route passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}`.

From the repository root, run the complete native-reference and fresh-recording
verification with a checkout of the `qcbench-pyscf-routes` fork:

```bash
PYTHONPATH=/path/to/qcbench-pyscf-routes python3 \
  corpus/resource/complex_corpus/ri_cd/pbc_r_ri_gdf_hf_corpus/verify_paper_route.py
```

Every saved call is checked against `cases.csv` and the actual
`pyscf.pbc.df.paper_jk.CASES` table for case coverage, equation, operand shapes,
complex dtype, route and corpus coefficients, momentum tuple, and call count.
Saved operands are replayed through `numpy.tensordot`, independently of the
route's `numpy.einsum` execution. The shared `ao2mo.occupied` calls are checked
as part of the route but are not added to this corpus's seven CSV rows.

`build_corpus.py` requires both acceptance stages, exact recording counts,
complete case coverage, and a numerical recording check before writing the CSV
or this document. Case equations and coefficients come from the fork's actual
route case table. The metric-whitened DF factors are inputs, so their
construction is deliberately not an unverified extra case.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic GDF-HF cases')


if __name__ == '__main__':
    main()
