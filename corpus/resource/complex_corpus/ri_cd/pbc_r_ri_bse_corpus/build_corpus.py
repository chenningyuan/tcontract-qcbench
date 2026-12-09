#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.pbc.gw import paper_krbse

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_krbse.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            case = paper_krbse.CASES[node.args[1].value]
            if case.corpus == paper_krbse.CORPUS:
                equations.append(case.equation)
    return equations


def require_validation(v, cases=None):
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') is True
    recorded_n = v.get('recorded_n_contractions')
    assert isinstance(recorded_n, int) and recorded_n > 0
    recorded_error = v.get('recorded_binary_maxdiff')
    assert isinstance(recorded_error, (int, float)) and 0 <= recorded_error < 1e-9
    counts = v.get('recorded_n_calls_per_case')
    assert isinstance(counts, dict) and counts
    assert all(isinstance(count, int) and count > 0 for count in counts.values())
    assert sum(counts.values()) == recorded_n
    shared = v.get('recorded_shared_ao2mo_cases')
    expected_shared = {case_id for case_id, case in paper_krbse.CASES.items()
                       if case.corpus == paper_krbse.AO2MO_CORPUS}
    assert isinstance(shared, list) and len(shared) == len(set(shared))
    assert set(shared) == expected_shared
    if cases is not None:
        assert v.get('case_count') == len(cases)
        assert sorted(v.get('recorded_cases', [])) == sorted(case['case_id'] for case in cases)
        assert set(counts) == set(v['recorded_cases']) | set(shared)


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v)
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                'P': 'naux', 'Q': 'naux', 'R': 'naux',
                'r': 'nk', 's': 'nk'},
               extents=('ao', 'o', 'v', 'naux', 'nk'), reference=reference)
    c.add('response.static', 'response', 'Z2025(44)',
          'chi0_PQ(q) = sum_k,ia C_ia^P(k+q,k) C_ai^Q(k,k+q)/(eps_i(k+q)-eps_a(k))',
          'rPia,rQai->PQ', coefficient='+1/Nk')
    c.add('screened.left', 'screening', 'Z2025(39-40)',
          'T_PR = sum_Q eps_inv_PQ Vhalf_QR; Vhalf is identity in the whitened basis',
          'PQ,QR->PR')
    c.add('screened.right', 'screening', 'Z2025(39-40)',
          'W_PR = sum_Q T_PQ Vhalf_QR; second product of the same metric form',
          'PQ,QR->PR')
    c.add('bse.coulomb', 'kernel', 'Z2025(45)',
          '<i k1 a k1|V|j k2 b k2> = sum_PQ C_ia^P*(k1,k1) V_PQ(0) C_jb^Q(k2,k2)',
          'rPia,sPjb->riasjb', coefficient='+1',
          transform='A=C_ia^*(k1,k1) stacked over k1 (label r, extent nk); B=C_jb(k2,k2) stacked over k2 (label s, extent nk); V(0)=I in the GDF-whitened basis; times the spin-channel factor alpha^(S/T) (alpha_s=2 singlet, alpha_t=0 triplet; spec §7 normalization, the factor is a channel selector, not a fixed scalar)')
    # Eq. (46) is C_ij^P* W_PQ C_ab^Q.  Contract the occupied side first:
    #   Y_Q^{ij}(k1,q) = sum_P C_ij^P*(k1,k1+q) W_PQ(q)  (nk*o^2*naux^2 per q)
    #   K^{ijab}(k1,k2) = sum_Q Y_Q^{ij}(k1,k2) C_ab^Q(k1,k2)  (o^2*v^2*naux per pair)
    # The opposite order builds X_P^{ab} = sum_Q W_PQ C_ab^Q first, which costs
    # v^2*naux^2 per pair for the intermediate and is (v/o)^2 times larger.
    c.add('bse.screened_left', 'kernel', 'Z2025(46)',
          'Y_Q^{ij}(k1,k2) = sum_P C_ij^{P*}(k1,k2) W_PQ(k2-k1)',
          'rPij,PQ->rQij')
    c.add('bse.screened', 'kernel', 'Z2025(46)',
          '<i k1 j k2|W|a k1 b k2> = sum_Q Y_Q^{ij}(k1,k2) C_ab^Q(k1,k2)',
          'Qij,Qab->ijab', coefficient='-1')
    c.add('bse.sigma', 'response', 'Z2025(19,23)',
          'sigma_ia(k1) = sum_jb,k2 A_iajb(k1,k2) X_jb(k2)',
          'riasjb,sjb->ria')
    assert_exact_coverage(c.cases, route_equations())
    require_validation(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    require_validation(v, c.cases)
    dim = v['dimensions']
    common = dim['o']**2 * dim['v']**2 * dim['naux']
    occ = dim['o']**2 * dim['naux']**2
    alt = dim['v']**2 * dim['naux']**2
    ratio = (alt + common) / (occ + common)
    text = f'''# Periodic GW-BSE binary contraction corpus

## Scope and provenance

{len(c.cases)} complex binary cases implement the static RI-BSE route of Zhou et al.,
*All-Electron BSE@GW Method with Numeric Atom-Centered Orbitals for Extended
Periodic Systems*, DOI `10.1021/acs.jctc.4c01245`: static response (Eq. 44),
screened interaction (Eqs. 39–40), bare Coulomb and screened kernels
(Eqs. 45–46), and the TDA response (Eqs. 19/23).  The Eq. (43) AO-to-MO setup
is shared from `../cd_ri_ao2mo_corpus/cases.csv` and is not re-counted here.
Full text: https://doi.org/10.1021/acs.jctc.4c01245.

## Spin-adaptation evidence

The `r` marker comes from the paper's method equations, not from its closed-shell
examples. Immediately after Eq. (17) on PDF page 8, Zhou et al. state that "the
spin degree of freedom has been integrated out" and define `alpha_s = 2` for
singlet excitations and `alpha_t = 0` for triplet excitations. The same
`alpha_S/T` factor multiplies the bare-Coulomb kernel in Eqs. (19)–(20) and in
the periodic Eq. (23). That factor is recorded in the `bse.coulomb` row's
`transform` (spec §7 normalization: a channel selector is not a fixed scalar,
so the `coefficient` is `+1`); the screened-kernel coefficient remains `-1`,
as in Eq. (23).

The numerical verifier uses `alpha = 1` as a spatial-kernel unit test. It does
not validate singlet/triplet spin-channel energies or spin splitting, so no such
validation is claimed here.

This is a separate repository from periodic GW. Static screened W is an input to
the BSE kernel after the response/screening stage. The QP energies and optical
velocity matrix elements are outside this contraction corpus.

## Indices and conventions

- `i,j`: occupied crystalline MOs, extent `o`.
- `a,b`: virtual crystalline MOs, extent `v`.
- `P,Q,R`: auxiliary indices, extent `naux`.
- `r,s`: crystal-momentum indices entering contracted (`K`) or operand-reusing (`M`/`N`) contractions under spec §3 Rule 2A, extent `nk`.

Extent relation (spatial family, spec §3): `ao = o + v` per unit cell
(verified at o=4, v=22, naux=98, nk=2; no row carries `ao` letters); `naux` is
the GDF auxiliary dimension.

The Eq. (43) AO-to-MO setup is the shared six-row `o/v` corpus
`../cd_ri_ao2mo_corpus`; its binaries are not repeated here.

Auxiliary-basis tensors are PySCF GDF (`cderi`) factors, so the route is in the
Coulomb-whitened basis: `V(0) = I` and `V^{{1/2}} = I`. Eq. (45) is therefore
the two-factor `rPia,sPjb->riasjb` contraction, and Eq. (39) reduces to
`W = (I - chi0)^{{-1}}`; the two `screened.*` rows are the corresponding
identity-metric stages, retained as explicit `naux^3` shape cases.

Under spec §3 Rule 2A, momentum axes that are contracted (`response.static`,
`bse.sigma`) or give `Nk`-fold operand reuse (`bse.coulomb`, `bse.screened_left`)
enter the binary with labels `r,s` and domain `nk`, while momentum transfer `q`
and pure-batch pairs `(k1,k2)` in `screened.*` / `bse.screened` remain call
metadata. All tensors are `c64`. Conjugation is explicit in the
`transform` field where applicable; no time-reversal or real-arithmetic
compression is used. Matrix inverses and the TDA eigensolver are outside the
binary layer.

## Scaling and ordering

MACs are products of distinct extents in one binary (including `nk` where
Rule 2A folds momentum indices into the contraction). `Nk` in `coefficient` is
the Brillouin-zone average prefactor. Cases are ordered by degree, occupied
exponent, and auxiliary exponent. Use `macs` for concrete extent sorting. No
benchmark timings were run.

Eq. (46), `C_ij^P* W_PQ C_ab^Q`, is a three-tensor product, so its binary
lowering has an associativity choice. The corpus contracts the occupied side
first, `Y_Q^{{ij}} = sum_P C_ij^{{P*}} W_PQ`, then
`K^{{ijab}} = sum_Q Y_Q^{{ij}} C_ab^Q`. The intermediate stage costs
`o^2*naux^2`. Contracting `W_PQ C_ab^Q` first would cost `v^2*naux^2` for the
same intermediate role, i.e. `(v/o)^2` times more, with the same final
`o^2*v^2*naux` step. At the validation extents this occupied-first route is
{ratio:.1f}x cheaper end to end ({occ:.0f} vs {alt:.0f} MACs, excluding the
common final step).

{c.markdown_table()}

## Numerical verification

The diamond/GTH-DZVP/GTH-PADE reference has two off-Gamma k points and is
evaluated through the opt-in `pyscf.pbc.gw.paper_krbse` route on the
`qcbench-pyscf-routes` fork. Independent RI constructions and a second TDA
response/eigensolve provide the references. Run both verification stages from
this directory with:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

Every run creates a fresh temporary recording around response, screening, kernel
construction, and TDA sigma. All {v['recorded_n_contractions']} calls are saved,
reloaded, and checked for case coverage, equation, index extents, shapes,
complex128 dtype, coefficients, call counts, and numerical outputs across all
seven BSE plus six shared AO-to-MO case types. No pre-existing recording is read.

- MO-factor error (shared Eq. 43 setup): {v['df_factor_maxdiff']:.6e}.
- Static response error: {v['response_maxdiff']:.6e}.
- Coulomb kernel error: {v['coulomb_kernel_maxdiff']:.6e}.
- Screened kernel error: {v['screened_kernel_maxdiff']:.6e}.
- TDA sigma error: {v['sigma_maxdiff']:.6e}.
- TDA lowest-three-eigenvalue error: {v['eigenvalue_maxdiff']:.6e} hartree.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Independent reference stage passed: `{v['reference_passed']}`.
- Fresh software-route recording stage passed: `{v['software_route_passed']}`.
- Final passed (requires both stages): `{v['passed']}`.

`build_corpus.py` requires both stages and the complete recording contract, and
checks exact binary-call coverage in the fork's
`pyscf/pbc/gw/paper_krbse.py`. PySCF 2.14 has no native periodic-BSE driver and
no FHI-aims executable was available; verification therefore does not claim
package-level agreement with either program.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic BSE cases')


if __name__ == '__main__':
    main()
