#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.pbc.cc import paper_kccsd_rhf

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, reference_dims


def validate_route(cases):
    tree = ast.parse(Path(paper_kccsd_rhf.__file__).read_text())
    called = set()
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            case_id = node.args[1].value
            case = paper_kccsd_rhf.CASES[case_id]
            called.add(case_id)
            equation = next((kw.value.value for kw in node.keywords
                             if kw.arg == 'equation' and isinstance(kw.value, ast.Constant)),
                            case.equation)
            assert equation == case.equation or equation in case.aliases
    assert called == set(paper_kccsd_rhf.CASES)
    for row in cases:
        case = paper_kccsd_rhf.CASES[row['case_id']]
        assert row['equation'] == case.equation
        assert row['coefficient'] == case.coefficient
        aliases = [x for x in row.get('also_equations', '').split('|') if '->' in x]
        assert aliases == list(case.aliases), (row['case_id'], aliases, case.aliases)


def validated_metrics():
    v = json.loads((BASE / 'validation.json').read_text())
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') == (v['reference_passed'] and v['software_route_passed'])
    assert v['passed']
    n_recorded = v['recorded_n_contractions']
    counts = v['recorded_n_calls_per_case']
    assert isinstance(n_recorded, int) and n_recorded > 0
    assert all(isinstance(count, int) and count > 0 for count in counts.values())
    assert sum(counts.values()) == n_recorded
    assert set(counts) == set(v['recorded_cases'])
    assert len(v['recorded_cases']) == v['case_count']
    assert 0 <= v['recorded_binary_maxdiff'] < 1e-8
    return v


def build():
    v = validated_metrics()
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ijklmn'}, **{x: 'v' for x in 'abcdef'},
                **{x: 'nk' for x in 'rst'}},
               extents=('ao', 'o', 'v', 'naux', 'nk'), reference=reference)

    def add(case_id, stage, source, paper_term, equation, coefficient='+1',
            transform='', aliases=''):
        c.add(case_id, stage, source, paper_term, equation,
              coefficient=coefficient, transform=transform, aliases=aliases)

    add('tau.t1_outer', 'intermediate', 'HPTB2004(32,35,36,42,44,45)',
        'Shared T1 outer product used in energy, tau, and T1/T2 dressing',
        'ria,sjb->rsijab',
        transform='Subtract/swap as required; tau=t2+t1t1 is used by F/W_oooo, '
                  'T2+2*outer by W_voov/W_vovo',
        )
    c.cases[-1]['also_equations'] = 'ria,sjb->rsijab|ria,sjb->rsijab|ria,sjb->rsijab|ria,sjb->rsijab'

    default_transform = 'Binary lowering of the cited closed-shell intermediate'
    for case_id, source, paper_term, eq, coeff, transform, aliases in [
        ('fki.tau', 'HPTB2004(37)',
         'Fki += w_kl^cd (t_il^cd + t_i^c t_l^d)', 'rsklcd,rsilcd->ki', '+1',
         'tau = t2 + t1t1; the printed t2 and t1t1 pieces are one contraction',
         'rsklcd,rsilcd->ki'),
        ('fac.tau', 'HPTB2004(38)',
         'Fac -= w_kl^cd (t_kl^ad + t_k^a t_l^d)', 'rsklcd,rsklad->ac', '-1',
         'tau = t2 + t1t1; the printed t2 and t1t1 pieces are one contraction',
         'rsklcd,rsklad->ac'),
        ('fkc.t1', 'HPTB2004(39)', 'Fkc += w_kl^cd t_l^d', 'rsklcd,sld->rkc', '+1', '', ''),
        ('lki.fock_t1', 'HPTB2004(40)', 'Lki += f_kc t_i^c', 'kc,ic->ki', '+1', '', ''),
        ('lki.w', 'HPTB2004(40)', 'Lki += w_lk^ci t_l^c  (w = 2v - v_exchange)',
         'rsklic,slc->rki', '+1',
         'Eq. (23) w vertex; the printed direct and exchange pieces are one contraction',
         'rslkic,slc->rki'),
        ('lac.fock_t1', 'HPTB2004(41)', 'Lac -= f_kc t_k^a', 'kc,ka->ac', '-1', '', ''),
        ('lac.vovv', 'HPTB2004(41)', 'Lac += w_ka^dc t_k^d', 'rsakcd,skd->rac', '+1', '', ''),
        ('woooo.t1', 'HPTB2004(42)', 'W_klij += v_lk^ci t_j^c + v_kl^cj t_i^c',
         'rsklic,jc->rsklij', '+1',
         'the second printed term is the (k<->l, i<->j) transpose of this result',
         'rslkjc,ic->rsklij'),
        ('woooo.tau', 'HPTB2004(42)', 'W_klij += v_kl^cd (t_ij^cd + t_i^c t_j^d)',
         'rtklcd,stijcd->rsklij', '+1',
         'tau = t2 + t1t1; the printed t2 and t1t1 pieces are one contraction',
         'rtklcd,stijcd->rsklij'),
        ('wvvvv.t1', 'HPTB2004(43)', 'W_abcd -= v_ka^dc t_k^b + v_kb^cd t_k^a',
         'rsakcd,kb->rsabcd', '-1',
         'the second printed term is the (a<->b, c<->d) transpose of this result',
         'rsbkdc,ka->rsabcd'),
        ('wvoov.t1_virtual', 'HPTB2004(44)', 'W_akic += v_ak^dc t_i^d', 'rsakdc,id->rsakic', '+1', '', ''),
        ('wvoov.t1_occupied', 'HPTB2004(44)', 'W_akic -= v_lk^ic t_l^a', 'rslkic,la->rsakic', '-1', '', ''),
        ('wvoov.tau', 'HPTB2004(44)', 'W_akic -= (1/2) v_kl^cd tau_li^ad', 'rsklcd,stliad->trakic', '-1/2', '', ''),
        ('wvoov.exchange', 'HPTB2004(44)', 'W_akic += (1/2) w_kl^cd t_il^ad', 'rsklcd,stilad->trakic', '+1/2', '', ''),
        ('wvovo.t1_virtual', 'HPTB2004(45)', 'W_akci += v_ak^cd t_i^d', 'rsakcd,id->rsakci', '+1', '', ''),
        ('wvovo.t1_occupied', 'HPTB2004(45)', 'W_akci -= v_lk^ci t_l^a', 'rsklic,la->rsakci', '-1', '', ''),
        ('wvovo.tau', 'HPTB2004(45)', 'W_akci -= (1/2) v_lk^cd tau_li^ad', 'rslkcd,stliad->trakci', '-1/2', '', ''),
    ]:
        add(case_id, 'intermediate', source, paper_term, eq, coeff,
            transform or default_transform, aliases=aliases)

    for case_id, paper_term, eq, coeff, transform, aliases in [
        ('t2.vvvv', 'T2: W_abcd (t_ij^cd + t_i^c t_j^d)', 'rsabcd,tsijcd->trijab', '+1', 'No P(ia,jb) permutation for the virtual ladder', ''),
        ('t2.virtual_dress', 'T2: -v_kb^ic t_k^a t_i^c', 'rskbic,ka->rsabic', '-1', 'Conjugate and transpose the v_vovv block before contraction', ''),
        ('t2.occupied_dress', 'T2: +v_ak^ic t_j^c', 'rsakic,jc->rsakij', '+1', 'Conjugate and transpose the ooov block before contraction', ''),
        ('t2.lvv', 'T2: +L_ac t_ij^cb', 'ac,rsijcb->rsijab', '+1', 'Apply P(ia,jb); subtract virtual orbital energies from Lac', ''),
        ('t2.loo', 'T2: -L_ki t_kj^ab', 'ki,rskjab->rsijab', '-1', 'Apply P(ia,jb); subtract occupied orbital energies from Lki', ''),
        ('t2.virtual', 'T2: +virtual_abic t_j^c', 'rsabic,jc->rsijab', '+1', 'Apply P(ia,jb)', ''),
        ('t2.occupied', 'T2: -occupied_akij t_k^b', 'rsakij,kb->rsijab', '-1', 'Apply P(ia,jb)', ''),
        ('t2.wvoov_exchange', 'T2: -W_akic t_kj^bc', 'rsakic,stkjbc->rtijab', '-1', 'Apply P(ia,jb)', ''),
        ('t2.wvovo_exchange', 'T2: -W_bkci t_kj^ac', 'rsbkci,stkjac->rtijab', '-1', 'Apply P(ia,jb)', ''),
        ('t2.oooo', 'T2: +(1/2) W_klij (t_kl^ab + t_k^a t_l^b)', 'rsklij,rtklab->stijab', '+1/2', 'Apply P(ia,jb) and triangular W_oooo storage permutation', ''),
        ('t2.wvoov_wvovo', 'T2: +P (2 W_akic - W_akci) t_kj^cb', 'rsakic,stkjcb->rtijab', '+1',
         'Combined vertex V = 2 W_akic - W_akci(i<->c); the printed pair is one '
         'contraction. Apply P(ia,jb)', 'rsakci,stkjcb->rtijab'),
    ]:
        add(case_id, 'T2', 'HPTB2004(36)', paper_term, eq, coeff, transform,
            aliases=aliases)

    add('energy.w', 'energy', 'HPTB2004(32)',
        'E_T2: +(1/Nk) sum_ijab tau_ij^ab w_ij^ab  (w = 2v - v_exchange)',
        'rstijab,rstijab->', '+1/Nk',
        'Combined Eq. (23) w vertex; the printed direct and exchange pieces are '
        'one contraction', aliases='rstijab,rstijba->')
    add('energy.t1_fov', 'energy', 'HPTB2004(32)',
        'E_T1: +(2/Nk) sum_ia f_ia t_i^a', 'ria,ria->', '+2/Nk')

    add('t1.outer_sv', 'intermediate', 'HPTB2004(35)',
        'Conditional T1 outer product used by S_vovv', 'ric,skd->rsikcd', '+1',
        'Insert only when ki=kc and kk=kd')
    add('t1.outer_so', 'intermediate', 'HPTB2004(35)',
        'Conditional T1 outer product used by S_ooov', 'rka,slc->rsklac', '+1',
        'Insert only when kk=ka and kl=kc')

    for case_id, paper_term, eq, coeff, transform, aliases in [
        ('t1.fock_t1t1', 'T1: -2 f_kc t_i^c t_k^a', 'kc,ikac->ia', '-2', 'Binary outer-product lowering of the three-operand reference contraction', ''),
        ('t1.fvv', 'T1: +F_ac t_i^c', 'ac,ic->ia', '+1', 'Subtract virtual orbital energies from Fac', ''),
        ('t1.foo', 'T1: -F_ki t_k^a', 'ki,ka->ia', '-1', 'Subtract occupied orbital energies from Fki', ''),
        ('t1.fov_theta', 'T1: +F_kc (2t_ki^ca-t_ik^ca+t_i^c t_k^a)', 'rkc,srkica->sia', '+1', 'Use theta=2*t2-swap+outer with the native conditional outer insertion', ''),
        ('t1.w', 'T1: +w_ak^ic t_k^c  (w = 2v - v_exchange)', 'rsakic,skc->ria', '+1',
         'Combined Eq. (23) w vertex; the printed direct and exchange pieces are '
         'one contraction', 'rskaic,skc->ria'),
        ('t1.svovv', 'T1: +S_ak^cd (t_ik^cd+t_i^c t_k^d)', 'rsakcd,rsikcd->ia', '+1', 'S=2*v_vovv-v_vovv.swap; conditional T1 outer insertion', ''),
        ('t1.sooov', 'T1: -S_kl^ic (t_kl^ac+t_k^a t_l^c)', 'rsklic,rsklac->ia', '-1', 'S=2*v_ooov-v_ooov.pair_swap; conditional T1 outer insertion', ''),
    ]:
        add(case_id, 'T1', 'HPTB2004(35)', paper_term, eq, coeff, transform,
            aliases=aliases)

    validate_route(c.cases)
    assert all(case['source'].startswith('HPTB2004(') for case in c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = validated_metrics()
    assert v['case_count'] == len(c.cases)
    assert set(v['recorded_cases']) == {case['case_id'] for case in c.cases}
    text = f'''# Periodic k-point spin-restricted non-RI CCSD binary contraction corpus

## Scope and provenance

{len(c.cases)} complex binary cases implement closed-shell, spin-restricted periodic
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
`v^{{ij}}_{{ab}} = v^{{ji}}_{{ba}}`; the paper explicitly drops the fourfold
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

{c.markdown_table()}

## Numerical verification

Run the independent native-reference checks and the fresh software-route
recording from this directory with one command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The verifier uses deterministic, momentum-conserving complex closed-shell
full-integral tensors with `o=2` occupied and `v=3` virtual spatial orbitals per
k point. The opt-in `pyscf.pbc.cc.paper_kccsd_rhf` route on the
`qcbench-pyscf-routes` fork is compared with native PySCF {v['pyscf']}
`kccsd_rhf.update_amps` at `Nk=1`, `Nk=2`, and `Nk=3` (non-self-inverse cyclic
momentum group), including off-diagonal momentum blocks. It also compares the
real correlation energy with `kccsd_rhf.energy`. A newly created two-k-point
recording captures and reloads all {v['recorded_n_contractions']} contractions
covering all {v['case_count']} cases.

- Unit-weight T1/T2 update errors: {v['unit_weight_t1_update_maxdiff']:.6e}, {v['unit_weight_t2_update_maxdiff']:.6e}.
- Unit-weight real-energy error: {v['unit_weight_ccsd_energy_real_absdiff']:.6e} hartree.
- Two-k-point T1/T2 update errors: {v['kpoint_t1_update_maxdiff']:.6e}, {v['kpoint_t2_update_maxdiff']:.6e}.
- Two-k-point real-energy error: {v['kpoint_ccsd_energy_real_absdiff']:.6e} hartree.
- Three-k-point T1/T2 update errors: {v['kpoint3_t1_update_maxdiff']:.6e}, {v['kpoint3_t2_update_maxdiff']:.6e}.
- Three-k-point real-energy error: {v['kpoint3_ccsd_energy_real_absdiff']:.6e} hartree.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Dimensions (`o`, `v`, `naux`, `Nk`): {v['dimensions']['o']}, {v['dimensions']['v']}, {v['dimensions']['naux']}, {v['dimensions']['nk']}.
- Native reference passed: `{v['reference_passed']}` (energy criteria use the real part).
- Fresh software-route recording passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}` (requires both stages).

`build_corpus.py` requires both verification stages and the recording contract,
then validates every case, executable binary call, CSV equation, coefficient,
and expanded alias in the fork's `pyscf/pbc/cc/paper_kccsd_rhf.py`. The main
verifier reloads the fresh manifest and every saved array, checking exact
per-case call counts, equations and aliases, per-cell shapes, complex dtype,
CSV coefficients, and numerical outputs.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic spin-restricted non-RI CCSD cases')


if __name__ == '__main__':
    main()
