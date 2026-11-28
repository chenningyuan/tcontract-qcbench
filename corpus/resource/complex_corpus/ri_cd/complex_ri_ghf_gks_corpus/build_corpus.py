#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.df import paper_jk

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_jk.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            equations.append(paper_jk.CASES[node.args[1].value].equation)
    return equations


def require_validation(v, cases):
    expected = sorted(case['case_id'] for case in cases)
    assert v['reference_passed']
    assert v['software_route_passed']
    assert v['passed'] == (v['reference_passed'] and v['software_route_passed'])
    assert v['case_count'] == len(cases)
    assert v['recorded_cases'] == expected
    assert v['recorded_n_contractions'] == len(cases)
    assert v['recorded_n_calls_per_case'] == {case_id: 1 for case_id in expected}
    assert v['recorded_binary_maxdiff'] < 1e-9
    assert not v['recording_errors']


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'ao' for x in 'uv'},
                'P': 'naux', 'Q': 'naux'}, reference=reference)
    spinor_ao = {'u': 'nso', 'v': 'nso'}
    c.add('density.occupied', 'iteration', 'AWVK2008(3-6,21,29-30)',
          'D_uv = sum_i C_ui C_vi^*', 'ui,vi->uv', overrides=spinor_ao,
          transform='A=complex generalized-spinor coefficients; B=coefficients.conj()')
    c.add('coulomb.aux_density', 'fock', 'AWVK2008(11-12,22);Sec.IIB1',
          'rho_Q = sum_uv (uv|Q) Re(D^aa_uv + D^bb_uv)', 'uvQ,uv->Q',
          transform='A=real AO three-center integrals; B=real total diagonal density')
    c.add('coulomb.metric', 'fock', 'AWVK2008(22);Sec.IIB1',
          'w_P = sum_Q V^-1_PQ rho_Q', 'PQ,Q->P',
          transform='A=V^-1 formed as setup; B=auxiliary density')
    c.add('coulomb.matrix', 'fock', 'AWVK2008(11-12,22);Sec.IIB1',
          'J_uv = sum_P (uv|P) w_P', 'uvP,P->uv',
          transform='A=real AO three-center integrals; B=V^-1 rho; replicate J on the two spin diagonals')
    c.add('exchange.occupied_transform', 'fock', 'AWVK2008(15,29-32);Fig.1',
          'B_iuP = sum_v (uv|P) C_vi', 'uvP,vi->iuP', overrides=spinor_ao,
          transform='A=real AO three-center integrals embedded spin-diagonally on the spinor-AO basis; B=complex occupied spinors without conjugation')
    c.add('exchange.metric', 'fock', 'AWVK2008(31-32);Fig.1',
          'B~_iuQ = sum_P B_iuP V^-1/2_PQ', 'iuP,PQ->iuQ',
          overrides={'u': 'nso'},
          transform='A=occupied three-center transform; B=V^-1/2 formed as setup')
    c.add('exchange.matrix', 'fock', 'AWVK2008(13-15,29-32);Fig.1',
          'K_uv = sum_iP B~_iuP B~_ivP^*', 'iuP,ivP->uv', overrides=spinor_ao,
          transform='A=whitened occupied factors; B=factors.conj(); Fig.1 real/imaginary assembly lowered to one complex einsum; positive K is subtracted in F')
    c.add('energy.trace', 'energy', 'AWVK2008(11,13,19);derived',
          'E = (1/2) Re Tr[(h + F) D]', 'uv,uv->', coefficient='+1/2',
          overrides=spinor_ao,
          transform='A=h+F with F=h+J-K; B=D.conj(); return real part; pure-HF factorization derived from Eqs.11/13/19, not verbatim')
    assert_exact_coverage(c.cases, route_equations())
    require_validation(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v, c.cases)
    text = f'''# Armbruster two-component RI-JK binary contraction corpus

## Scope and provenance

Eight complex binary cases implement the two-component RI-JK route of
Armbruster–Weigend–van Wüllen–Klopper, *Self-consistent treatment of spin–orbit
interactions with efficient Hartree–Fock and density functional methods*, PCCP
10, 1748–1756 (2008), DOI `10.1039/b717719d`. The validated nine-page paper is
linked at https://doi.org/10.1039/b717719d and is the corpus's only source. Eqs. (3)–(6)
define the spinor and particle density, Eqs. (11)–(15) define J/K, Eq. (19)
gives the total-energy decomposition, Eq. (22) and Sec. II B 1 give RI-J, and
Eqs. (29)–(32) with Fig. 1 give RI-K.

The route is pure HF: `F=h+J-K`, with positive K formed by `exchange.matrix` and
subtracted during Fock assembly. DFT XC quadrature, spin–orbit operator
construction, generalized diagonalization, and SCF convergence are outside scope.
Computation of `V^-1` and `V^-1/2` is setup, not a binary case. Their printed
applications are respectively `coulomb.metric` and `exchange.metric`.

## Indices, spin blocks, and complex conventions

- `i,j`: occupied generalized spinors, extent `o`.
- `u,v` in the Coulomb rows (`coulomb.aux_density`, `coulomb.matrix`): real
  spatial AO indices, extent `ao` — the three-center integrals and Coulomb
  metric are real and spatial.
- `u,v` in the density, exchange, and energy rows (`density.occupied`,
  `exchange.*`, `energy.trace`): spinor-AO indices, extent `nso`. The same
  letters carry different bases in different rows; each row's
  `index_domains` is the only authority.
- `P,Q`: real fitting functions, extent `naux` (fitted auxiliary basis,
  spatial product space).

Extent relation (spinor family, spec §3): `nso = 2*ao` and the spinor MO
space obeys `o + v = nso`; this corpus's rows carry only the occupied
spinors `o`, so `v = nso - o` is declared but unused. The affine domain
`nso` counts as `ao` to the first power in `degree` and the exponent
columns, and `macs` keeps the `nso` name; the factor of two in basis size
is carried by the declared domain, never by silently doubling `ao`.

The three-center integrals and Coulomb metric are real. Coefficients and the
full generalized-spinor density are complex. J contracts only
`Re(D_aa+D_bb)` on the spatial rows and is replicated on the alpha/alpha and
beta/beta spin diagonals. K retains all four complex spin blocks. Fig. 1's
real/imaginary operation counts are not additional contraction cases.

Fig. 1 assembles `Re(K)=Re(B1)Re(B2)+Im(B1)Im(B2)` and
`Im(K)=Im(B1)Re(B2)-Re(B1)Im(B2)`. These are exactly the complex binary
`iuP,ivP->uv` with the second occupied factor conjugated; no separate real and
imaginary contraction cases are introduced.

`energy.trace` is the pure-HF `1/2 Re Tr[(h+F)D]` factorization derived from
Eqs. (11), (13), and (19), not a verbatim printed equation. With the required
bare index form `uv,uv->`, its second operand is `D.conj()`, which implements
the matrix trace for Hermitian D; a transposed conjugate would be a different
contraction for general complex spin blocks.

## Scaling and ordering

MACs are products of all distinct indices in each bare binary, with `nso`
kept by name (e.g. `nso^2*o*naux` for `exchange.matrix`; formally
`ao^2*o*naux` in `degree`/exponents). Fixed spin multiplicities, metric
setup, AO integral generation, and Fock assembly are not
cases. The ordering is descending degree, then occupied exponent and case id as
provided by the shared corpus builder.

{c.markdown_table()}

## Numerical verification

Run the complete verification from this directory with the single command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The fixture is water/STO-3G with a 14-by-10 complex generalized-spinor
coefficient matrix, real AO `int3c2e` integrals, and cc-pVDZ-JKFIT.
Reference dimensions: `ao={v['dimensions']['ao']}`,
`nso={v['dimensions']['nso']}`, `o={v['dimensions']['o']}`,
`naux={v['dimensions']['naux']}`. The opt-in `pyscf.df.paper_jk` route on the
`qcbench-pyscf-routes` fork produces all route intermediates. Default PySCF
{v['pyscf']} supplies independent density-fitted GHF J/K and energy references.
Metric weights and whitened occupied factors are additionally checked against
linear solves, while the remaining new intermediates have independent direct
reference contractions. The spin-off-diagonal density and exchange blocks are
checked to be nonzero.

The same command records the opt-in route in a fresh temporary directory and
reloads every saved operand and output. `cases.csv` determines the expected
case coverage, equations, coefficients, and shapes; the recording also checks
dtypes and per-case call counts. Recomputed outputs must match every recorded
output. No pre-existing recording is accepted.

- Density error: {v['density_maxdiff']:.6e}.
- Coulomb auxiliary-density error: {v['coulomb_aux_density_maxdiff']:.6e}.
- Coulomb metric-weight error: {v['coulomb_metric_maxdiff']:.6e}.
- Coulomb matrix error: {v['coulomb_matrix_maxdiff']:.6e}.
- Exchange occupied-transform error: {v['exchange_occupied_transform_maxdiff']:.6e}.
- Exchange metric-factor error: {v['exchange_metric_maxdiff']:.6e}.
- Exchange matrix error: {v['exchange_matrix_maxdiff']:.6e}.
- Exchange aa/ab/ba/bb errors: {v['exchange_aa_maxdiff']:.6e},
  {v['exchange_ab_maxdiff']:.6e}, {v['exchange_ba_maxdiff']:.6e},
  {v['exchange_bb_maxdiff']:.6e}.
- Fock Hermiticity error: {v['fock_hermiticity_maxdiff']:.6e}.
- Spinor overlap error: {v['spinor_overlap_maxdiff']:.6e}.
- Energy error: {v['energy_absdiff']:.6e} hartree.
- Imaginary energy component before taking Re: {v['energy_imag_abs']:.6e} hartree.
- Maximum exchange ab magnitude: {v['exchange_ab_maxabs']:.6e}.
- Recorded contractions: {v['recorded_n_contractions']} across {v['case_count']} cases.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Independent reference checks passed: `{v['reference_passed']}`.
- Software route and recording checks passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}` (requires both reference and software acceptance).

All error checks use a `1e-9` threshold. `build_corpus.py` requires both
verification stages, the fresh-recording contract, and exact binary-call
coverage between the eight CSV cases and `paper_route` plus `energy_elec` in the
fork's `pyscf/df/paper_jk.py`. The independent energy call receives the
reference PySCF DF J/K matrices, and no direct-four-center terms remain in the
corpus.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} Armbruster two-component RI-JK cases')


if __name__ == '__main__':
    main()
