#!/usr/bin/env python3
import ast
import json
import sys
from pathlib import Path

from pyscf.pbc.cc import paper_kccsd_t_rhf

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common')
              if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_kccsd_t_rhf.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            equations.append(paper_kccsd_t_rhf.CASES[node.args[1].value].equation)
    return equations


def validate_acceptance(v, cases):
    case_ids = {case['case_id'] for case in cases}
    assert v.get('reference_passed') is True
    assert v.get('software_route_passed') is True
    assert v.get('passed') is True
    assert v['case_count'] == len(cases)
    assert v['recorded_cases'] == sorted(case_ids)
    counts = v['recorded_n_calls_per_case']
    assert set(counts) == case_ids
    assert all(isinstance(count, int) and count > 0 for count in counts.values())
    assert v['recorded_n_contractions'] == sum(counts.values())
    assert 0 <= v['recorded_binary_maxdiff'] < 1e-8


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ijklmn'}, **{x: 'v' for x in 'abcdef'}},
               extents=('ao', 'o', 'v', 'naux'), reference=reference)
    antisym = ('Apply the P^abc_ijk permutation of Eq. (S3); each operand '
               'carries crystal momenta with conservation; the paper '
               'sqrt(-D) W/V scaling is evaluated through the equivalent '
               'signed-D pw/rw energy contraction')
    c.add('T.connected.virtual', 'connected', 'YB2024(S2)',
          'sum_d V_bdai t_kcjd', 'bdai,kcjd->ijkabc', coefficient='+1',
          transform=antisym + '; V_pqrs read as the interleaved '
                               'antisymmetrized ERI <pr||qs>; t2 reordered '
                               'to the (occupied, virtual, occupied, '
                               'virtual) subscript layout',
          source_detail='virtual-side term of Eq. (S2); the summed virtual '
                        'd carries the momentum of the t2 block')
    c.add('T.connected.occupied', 'connected', 'YB2024(S2)',
          'sum_l V_ckjl t_ialb', 'ckjl,ialb->ijkabc', coefficient='-1',
          transform=antisym + '; same V reading; the occupied summation '
                               'index l carries the t2 block momentum',
          source_detail='occupied-side term of Eq. (S2)')
    c.add('T.disconnected', 'disconnected', 'YB2024(S2)',
          'V_aibj t_kc', 'aibj,kc->ijkabc', coefficient='+1/2',
          transform=antisym + '; contributes only from momentum-conserving '
                               'single excitations (kk = kc at general meshes)',
          source_detail='disconnected term of Eq. (S2)')
    c.add('T.energy.pw_rw', 'energy', 'YB2024(16,S1)',
          'E_(T) = -(1/3) sum (4w + w^bca + w^cab)(v^abc - v^cba)',
          'ijkabc,ijkabc->', coefficient='-1/3',
          transform='Executable native-equivalent lowering: A = pw + 0.5*pv, '
                    'B = -conj(rw), both transposed from native abcijk to '
                    'ijkabc; coefficient -1/3 gives native +1/3 pw.rw*. '
                    'rw uses signed D and the six permuted W sectors; '
                    'per-cell 1/Nk normalization')
    assert_exact_coverage(c.cases, route_equations())
    assert all(case['source'].startswith('YB2024(') for case in c.cases)
    validate_acceptance(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    validate_acceptance(v, c.cases)
    text = f'''# Periodic k-point spin-restricted CCSD(T) binary contraction corpus

## Scope and provenance

{len(c.cases)} complex binaries implement the perturbative-triples (T) correction of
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
rejects `max|fov| > {paper_kccsd_t_rhf.FOV_TOL:g}` rather than silently omitting it.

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

{c.markdown_table()}

## Numerical verification

Four arms, all against PySCF {v['pyscf']} `kccsd_t_rhf_slow` (an independent
module, never used to select the binaries):

- Synthetic complex fixture, Gamma mesh (Hermitian, momentum-conserving,
  `o={v['dimensions']['o']}`, `v={v['dimensions']['v']}`): Eq. (16) route
  error {v['synthetic_complex_absdiff']:.6e} hartree.
- Synthetic real fixture, Gamma mesh: error {v['synthetic_real_absdiff']:.6e} hartree.
- Physical He2/gth-dzv Gamma-point cell, converged KRCCSD amplitudes:
  route {v['physical_gamma_route'][0]:+.9e} vs reference {v['physical_gamma_kccsd_t']:+.9e},
  error {v['physical_gamma_absdiff']:.6e} hartree.
- Physical He2/gth-dzv on a **2-point mesh**, converged KRCCSD amplitudes
  (`nk=2`, {v['multi_k_sectors']} momentum-conserving k-sextuples):
  - Eq. (16) energy: route {v['multi_k_route'][0]:+.9e} vs reference
    {v['multi_k_kccsd_t']:+.9e}, error {v['multi_k_energy_absdiff']:.6e} hartree;
  - direct native W/V errors over all sextuples: W {v['multi_k_term_maxdiff']['w']:.6e},
    V {v['multi_k_term_maxdiff']['v']:.6e};
  - fresh recording from the opt-in `cc.ccsd_t` route:
    {v['recorded_n_contractions']} contractions, covering every call of all four cases;
    reloaded-binary error {v['recorded_binary_maxdiff']:.6e}. Each call is checked against
    `cases.csv` for case identity, equation, coefficient, shapes, complex dtype, and output.
- Reference passed: `{v['reference_passed']}`.
- Software route and recording passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}` (requires both stages).

`build_corpus.py` checks exact binary-call coverage in the fork's
`pyscf/pbc/cc/paper_kccsd_t_rhf.py` and requires both verification stages plus
complete, numerically valid recording metrics. The verifier uses native-equivalent
per-sector operands and the signed-D `pw/rw` energy lowering; no dense
supercell contraction or cross-block relabeling is used.

## Reproduce

Run the single verification command from this directory:

```
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

It executes the native-reference and opt-in software-route stages and creates a
fresh temporary recording on every run. After it passes, regenerate the corpus
table and this document with:

```
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python build_corpus.py
```
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} periodic spin-restricted CCSD(T) cases')


if __name__ == '__main__':
    main()
