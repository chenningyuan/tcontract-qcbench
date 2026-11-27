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
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'ao' for x in 'uv'},
                'P': 'naux', 'Q': 'naux'}, reference=reference)
    c.add('density.occupied', 'iteration', 'YB2026(82)',
          'D_mu_nu(k) = 2 sum_i C_mu_i(k) C_nu_i(k)^*',
          'ui,vi->uv', coefficient='+2',
          transform='A=C_occ(k); B=C_occ(k).conj(); closed-shell real occupation 2')
    c.add('coulomb.aux_density', 'iteration', 'YB2026(69-74,85a)',
          'rho_P = Nk^-1 sum_k,mu,nu v_mu_nu^P(kp,k) D_mu_nu(k)',
          'Puv,vu->P', coefficient='+1/Nk',
          transform='A=GDF(kp,k); B=D(k); kp is fixed by momentum conservation')
    c.add('coulomb.matrix', 'iteration', 'YB2026(69-74,85b)',
          'J_mu_nu(k) = sum_P rho_P v_mu_nu^P(k,k)', 'P,Puv->uv')
    c.add('exchange.matrix', 'iteration', 'YB2026(69-74,86b)',
          'K_mu_nu(k2) = 2 Nk^-1 sum_k1,iP v_i_mu^P(k1,k2)^* v_i_nu^P(k1,k2)',
          'Piu,Piv->uv', coefficient='+2/Nk',
          transform='A=v_occ.conj(); B=v_occ; do not replace this by plain B_occ*B_occ')
    c.add('energy.hcore', 'energy', 'YB2026(84)',
          'E_h = sum_k,mu,nu D_mu_nu(k) h_nu_mu(k)', 'uv,vu->',
          coefficient='+1/Nk')
    c.add('energy.coulomb', 'energy', 'YB2026(84)',
          'E_J = (1/2) sum_k,mu,nu D_mu_nu(k) J_nu_mu(k)', 'uv,vu->',
          coefficient='+1/(2Nk)')
    c.add('energy.exchange', 'energy', 'YB2026(84); retained corpus convention',
          'E_K = -(1/2) sum_k,mu,nu D_mu_nu(k) K_nu_mu(k)'
          ' [coefficient -1/(2Nk) is a retained corpus convention, not printed in'
          ' Ye-Berkelbach Eq. 84]', 'uv,vu->', coefficient='-1/(2Nk)')
    equations = literal_equations(BASE / 'verify_paper_route.py', functions=('paper_route',))
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed']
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
not printed as that term's coefficient in the tutorial. All seven binary
equations and their coefficients, including `exchange.matrix` `+2/Nk`, are
unchanged.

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

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at ao=26, o=4, v=22); `naux` is a fitted auxiliary basis over the
crystalline AO products.
- Every case is evaluated at one allowed momentum tuple. `Nk` in a coefficient
  is an average over k points, not an extra tensor extent. Pair indices
  `(k1,k2)` and transfer `q=k1-k2` are call metadata.

`GDF[ki,kj,P,u,v]` is the complex three-center factor loaded from
`sr_loop((k_i,k_j), compact=False)`. Its pair-momentum convention must be
preserved. In particular, exchange uses the shared occupied transform
`GDF(k1,k2) @ C_occ(k1).conj()`, then `2*occ.conj()*occ`. Coulomb contracts the same stored tensor with the
untransposed density. These conventions are not interchangeable with naïve
molecular real-orbital products. All tensors are promoted to `c64`.

The energy comparison uses the same explicitly constructed GDF J/K. The default
converged SCF total also includes an exchange-divergence/finite-size treatment;
that separate correction is not hidden in any corpus contraction.

## Scaling and ordering

MACs are the product of all distinct AO/MO/auxiliary extents in one binary.
Momentum, spin occupation, and frequency counts are call multiplicities rather
than tensor dimensions. The sequence is total degree descending, then occupied
exponent ascending, then auxiliary exponent descending. Use the exact `macs`
column for ordering at concrete extents. No timing measurement was made.

{c.markdown_table()}

## Numerical verification

The reference is diamond/GTH-DZVP/GTH-PADE at two off-Gamma k points with the
Weigend auxiliary basis. It has nonzero imaginary MO and DF entries. PySCF
2.14.0 supplies the independently converged KRHF density and `GDF.get_jk`
matrices.

- Maximum complex MO-imaginary magnitude: {v['max_abs_imag_mo_coeff']:.6e}.
- Coulomb J error: {v['coulomb_maxdiff']:.6e}.
- Exchange K error: {v['exchange_maxdiff']:.6e}.
- Electronic-energy error: {v['electronic_energy_absdiff']:.6e} hartree.
- Total-energy error: {v['total_energy_absdiff']:.6e} hartree.
- Passed: `{v['passed']}`.

`build_corpus.py` requires exact literal-einsum coverage between the CSV and
`paper_route` in `verify_paper_route.py`. The metric-whitened DF factors are
inputs, so their construction is deliberately not an unverified extra case.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic GDF-HF cases')


if __name__ == '__main__':
    main()
