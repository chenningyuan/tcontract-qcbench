#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.scf import paper_somf_cpscf

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_somf_cpscf.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            equations.append(paper_somf_cpscf.CASES[node.args[1].value].equation)
    return equations


def require_validation(v, cases=None):
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') is True
    n_recorded = v.get('recorded_n_contractions')
    assert type(n_recorded) is int and n_recorded > 0
    assert 0 <= v.get('recorded_binary_maxdiff') < 1e-9
    counts = v.get('recorded_n_calls_per_case')
    assert isinstance(counts, dict) and counts
    assert all(type(count) is int and count > 0 for count in counts.values())
    assert sum(counts.values()) == n_recorded
    recorded_cases = v.get('recorded_cases')
    assert isinstance(recorded_cases, list)
    assert sorted(recorded_cases) == sorted(counts)
    if cases is not None:
        expected_counts = {
            row['case_id']: len(v['laplace_points']) if row['stage'] == 'cpscf' else 3
            for row in cases
        }
        assert v['case_count'] == len(cases)
        assert counts == expected_counts
        assert sorted(recorded_cases) == sorted(expected_counts)


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v)
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                **{x: 'ao' for x in 'uvrskl'}}, extents=('ao', 'o', 'v'), reference=reference)
    c.add('somf.coulomb', 'somf', 'GVO2019(9)',
          'J^SOMF,q_uv = -alpha^2*gprime/4 sum_rs P_rs G^q_uvrs',
          'uvrs,rs->uv', coefficient='-1/4',
          transform='A=two-electron SOC integral G^q from GVO Eq. (11), supplied by PySCF int2e_p1vxp1; B=ground-state density; times the paper constants alpha^2*gprime (spec §7 normalization, printed prefactor in paper_term)')
    c.add('somf.exchange.first', 'somf', 'GVO2019(10)',
          'K1^SOMF,q_uv = 3*alpha^2*gprime/8 sum_rs P_rs G^q_urvs',
          'urvs,rs->uv', coefficient='+3/8',
          transform='A=two-electron SOC integral G^q from GVO Eq. (11); B=ground-state density; times alpha^2*gprime')
    c.add('somf.exchange.second', 'somf', 'GVO2019(10)',
          'K2^SOMF,q_uv = 3*alpha^2*gprime/8 sum_rs P_rs G^q_svur',
          'svur,rs->uv', coefficient='+3/8',
          transform='A=two-electron SOC integral G^q with GVO Eq. 10 index order; B=ground-state density; times alpha^2*gprime')
    c.add('cpscf.exchange_response', 'cpscf', 'GVO2019(23)',
          'K^sigma,[Bp]_uv = a_x sum_rs (ur|vs) (P^ov+P^vo)_sr',
          'urvs,sr->uv', coefficient='+1',
          transform='A=ordinary real-AO ERI, GVO Eq. (22); B=full ov+vo complex perturbed density; K enters -h+K in GVO Eq. 18; scaled by the exact-exchange weight a_x (a call parameter, not a fixed scalar)')
    c.add('cpscf.laplace_left', 'cpscf', 'GVO2019(18)',
          'T_uk = sum_l Q^tau_ul R^Bp_lk', 'ul,lk->uk',
          transform='A=virtual pseudo-density at one Laplace point; B=-h^Bp+K^[Bp]')
    c.add('cpscf.laplace_right', 'cpscf', 'GVO2019(18)',
          'P^Bp,tau_uv = sum_k T_uk P^tau_kv', 'uk,kv->uv',
          transform='A=named intermediate T=QR; B=occupied pseudo-density; Laplace weight and tau sum are outside')
    c.add('cpscf.pseudo_density_occupied', 'cpscf', 'GVO2019(19)',
          'P^tau_uv = sum_i C_ui^* exp((eps_i-eps_F)tau) C_vi',
          'ui,vi->uv', transform='A=coefficients.conj(); B=coefficients times occupied exponential weights')
    c.add('cpscf.pseudo_density_virtual', 'cpscf', 'GVO2019(20)',
          'Q^tau_uv = sum_a C_ua^* exp(-(eps_a-eps_F)tau) C_va',
          'ua,va->uv', transform='A=coefficients.conj(); B=coefficients times virtual exponential weights')
    c.add('somf.coulomb_property_trace', 'somf', 'GVO2019(26)',
          'g^SOMF-J_pq = -alpha*gprime/(4*S) sum_uv P^spin,Bp_uv J^SOMF,q_uv',
          'uv,uv->', coefficient='-1/4',
          transform='A=perturbed spin density; B=named SOMF-J intermediate from GVO Eq. 9; take the physical real part; times the paper constants alpha*gprime/S')
    assert_exact_coverage(c.cases, route_equations())
    require_validation(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v, c.cases)
    if v['properties_available']:
        properties_report = ("- PySCF-properties SOMF J/K error: "
                             f"{v['properties_somf_jk_maxdiff']:.6e}.")
    else:
        properties_report = '- PySCF-properties reference: unavailable.'
    text = f'''# SOMF/CPSCF complex binary contraction corpus

## Scope and provenance

{len(c.cases)} cases implement the density contractions of the SOMF/CPSCF
g-tensor route: the four two-electron SOMF and CPSCF density contractions, the
two Laplace products, the two pseudo-densities, and the SOMF-J property trace.
The two four-index tensors those contractions consume -- the ordinary ERI and
the two-electron SOC integral -- are taken directly from PySCF (`int2e`,
`int2e_p1vxp1`), the same quantities GVO's equations assume. No auxiliary-index
route, factorization, or integral reconstruction is part of this corpus, and no
optimized or density-first schedule is invented.

The method equations and physical coefficients are from Glasbrenner, Vogler, and
Ochsenfeld, *Linear and sublinear scaling computation of the electronic g-tensor
at the density functional theory level*, J. Chem. Phys. 150, 024104 (2019), DOI
`10.1063/1.5066266`, Eqs. (9), (10), (18)--(20), (23), and (26). The validated
16-page published article is linked at https://doi.org/10.1063/1.5066266;
it is the only paper this corpus cites.

## Two-electron tensors

GVO define the two-electron SOC integral in Eqs. (11)--(12) and obtain it by
partial integration as second derivatives of standard electron repulsion
integrals (their Ref. 52, King--Furlani). This corpus does not factorize or
reconstruct either tensor: `int2e_p1vxp1` supplies `G^q_uvrs` and `int2e`
supplies `(uv|rs)` for Eq. (22), so the density contractions are the benchmark
binaries and the integral representation is exactly the paper's.

## GVO contractions and coefficients

The original GVO Eqs. (9), (10), and (23) density contractions consume the
SOC and ordinary ERI tensors. Both SOMF exchange terms and all physical
prefactors are unchanged: `alpha` is the fine-structure constant,
`gprime=g_e-2`, `S` is electron spin, and `a_x` is the exact-exchange fraction.
Eq. (23) defines positive exchange entering `-h^Bp+K^[Bp]` in Eq. (18). The
ordinary Coulomb response vanishes for the imaginary magnetic-field skew-density
response. The two Laplace products, two pseudo-densities, and SOMF-J property
trace are retained verbatim. Eq. (26) remains factorized through the named
SOMF-J matrix, and Eq. (18) through `T=Q(-h+K)` at each Laplace point.

The corpus excludes one-electron SOC setup, GIAO-derivative Eqs. (27) and (34),
XC-kernel quadrature, the iterative response solver, screening, sparse-matrix
schedules, and complete g-tensor assembly. Conjugation, transpose, and Laplace
weights are operand/assembly transforms, not extra binary contractions.

## Indices and scaling

- `i,j`: occupied molecular orbitals, extent `o` — spatial MOs as verified
  (the fixture is a spin-free RHF reference; the SOMF/CPSCF route is written
  in spinor formalism, but the MO extents this corpus counts are the spatial
  orbital counts).
- `a,b`: virtual molecular orbitals, extent `v`.
- `u,v,r,s,k,l`: real AOs/GIAOs, extent `ao`.
- The SOC Cartesian output `q` and Laplace point `tau` label separate
  evaluations, not einsum indices.

Extent relation (spatial family, spec §3): `ao = o + v`, verified at
ao=7, o=5, v=2 (water/STO-3G).

All numerical operands are promoted to `c64`, retaining the complex response.
The four density contractions cost `ao^4`; both Laplace steps cost `ao^3`;
pseudo-densities cost `ao^2*o` and `ao^2*v`; the property trace costs `ao^2`.
The ordering is descending formal degree with deterministic ties and prescribes
no packed-pair, blocking, or GEMM schedule.

Per spec §7, the paper's physics-constant prefactors are normalized: the
`coefficient` column keeps the signed-rational skeleton (`-1/4`, `+3/8`), the
paper's printed prefactor stays in `paper_term`, and the folded constants
(`alpha^2*gprime`, `alpha*gprime/S`, the exchange weight `a_x`) are recorded
in each row's `transform`. The verifier applies the paper constants
numerically, so the normalization changes no arithmetic.

{c.markdown_table()}

## Numerical verification

Water/STO-3G is used with one numerical thread. The opt-in
`pyscf.scf.paper_somf_cpscf` route on the `qcbench-pyscf-routes` fork evaluates
three SOC components and two Laplace points ({v['recorded_n_contractions']} contractions). Independent
tensordot expressions check every SOMF density contraction and the property
trace. PySCF `get_k` checks the CPSCF exchange and its prefactor with a complex
skew-transpose response; the complex Coulomb response remains zero. Matrix
products independently check both complex pseudo-densities and the Laplace
route. `properties.gtensor.uhf.get_jk` provides a second SOMF reference when
available.

Run both independent-reference and software-route recording verification with:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The command creates a new temporary all-call recording on every run; no existing
recording is accepted. Each saved call is checked against `cases.csv` for case
coverage, equation, operand and output shapes, `complex128` dtypes, coefficient,
MAC count, and numerical output. The component/Laplace schedule, per-case call
counts, and total contraction count are also checked. The temporary recording is
removed after validation.

- SOMF Coulomb error: {v['somf_coulomb_maxdiff']:.6e}.
- SOMF exchange first/second errors: {v['somf_exchange_first_maxdiff']:.6e} / {v['somf_exchange_second_maxdiff']:.6e}.
- SOMF exchange-sum error: {v['somf_exchange_maxdiff']:.6e}.
- SOMF property-trace error: {v['somf_property_absdiff']:.6e}.
- CPSCF exchange-response error: {v['cpscf_exchange_maxdiff']:.6e}.
- Maximum skew-response Coulomb element: {v['cpscf_coulomb_maxabs']:.6e}.
- Skew-response exchange norm: {v['cpscf_exchange_norm']:.6e}.
- Two-electron SOC integral norm: {v['soc_integral_norm']:.6e}.
- Occupied/virtual pseudo-density errors: {v['pseudo_density_occupied_maxdiff']:.6e} / {v['pseudo_density_virtual_maxdiff']:.6e}.
- Laplace-response error: {v['laplace_response_maxdiff']:.6e}.
{properties_report}
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Independent reference passed: `{v['reference_passed']}`.
- Fresh software-route recording passed: `{v['software_route_passed']}`.
- Recorded contractions: {v['recorded_n_contractions']} across {v['case_count']} cases.
- Passed: `{v['passed']}` (requires both reference and software-route acceptance).

`build_corpus.py` checks exact binary-call coverage of the GVO density
contractions in the fork's `pyscf/scf/paper_somf_cpscf.py` and requires both
verification stages plus the complete recording contract. This is a verified
transcription of the direct SOMF/CPSCF density-contraction route, not a claim
of a complete g-tensor calculation.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} SOMF/CPSCF cases')


if __name__ == '__main__':
    main()
