#!/usr/bin/env python3
import ast
import json
import math
import sys
from pathlib import Path

from pyscf.pbc.df import paper_ao2mo

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, reference_dims


def route_equations():
    tree = ast.parse(Path(paper_ao2mo.__file__).read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'binary' and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)):
            equations.append(paper_ao2mo.CASES[node.args[1].value].equation)
    return equations


def require_verification(v, cases):
    reference_passed = v.get('reference_passed') is True
    software_route_passed = v.get('software_route_passed') is True
    assert reference_passed, 'native reference verification has not passed'
    assert software_route_passed, 'software-route recording verification has not passed'
    assert v.get('passed') is True
    assert v['passed'] == (reference_passed and software_route_passed)
    assert v.get('case_count') == len(cases)
    assert sorted(v.get('recorded_cases', [])) == sorted(case['case_id'] for case in cases)
    assert v.get('recorded_n_contractions') == len(cases)
    counts = v.get('recorded_n_calls_per_case', {})
    assert set(counts) == set(paper_ao2mo.CASES)
    assert all(count == 1 for count in counts.values())
    assert sum(counts.values()) == v['recorded_n_contractions']
    assert not v.get('recording_errors')
    assert math.isfinite(v['df_factor_maxdiff']) and v['df_factor_maxdiff'] < 1e-9
    assert (math.isfinite(v['recorded_binary_maxdiff'])
            and v['recorded_binary_maxdiff'] < 1e-9)


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
                **{x: 'ao' for x in 'mn'}, 'P': 'naux'},
               extents=('ao', 'o', 'v', 'naux'), reference=reference)
    # Eq. (43): C~^P_{p q} = sum_{m,n} C^P_{m n} c^*_{m p} c_{n q},
    # m,n AO; p,q in {i,j} or {a,b}.  The two bra stages are shared by the
    # oo/ov and vo/vv ket blocks.  This is the single canonical occurrence
    # of the complex-orbital AO->MO setup in the PBC benchmark.
    c.add('df.mo_occ_left', 'setup', 'Z2025(43)',
          'X^P_{i n}(k1,k2) = sum_m C^P_{m n}(k1,k2) c^*_{m i}(k1)',
          'Pmn,mi->Pin', transform='A=GDF(k1,k2); B=C_occ(k1).conj()')
    c.add('df.mo_vir_left', 'setup', 'Z2025(43)',
          'X^P_{a n}(k1,k2) = sum_m C^P_{m n}(k1,k2) c^*_{m a}(k1)',
          'Pmn,ma->Pan', transform='A=GDF(k1,k2); B=C_virt(k1).conj()')
    c.add('df.mo_oo_right', 'setup', 'Z2025(43)',
          'C~^P_{i j}(k1,k2) = sum_n X^P_{i n}(k1,k2) c_{n j}(k2)',
          'Pin,nj->Pij', transform='B=C_occ(k2)')
    c.add('df.mo_ov_right', 'setup', 'Z2025(42,44)',
          'C~^P_{i b}(k1,k2) = sum_n X^P_{i n}(k1,k2) c_{n b}(k2)',
          'Pin,nb->Pib', transform='B=C_virt(k2)')
    c.add('df.mo_vo_right', 'setup', 'Z2025(42,44)',
          'C~^P_{a i}(k1,k2) = sum_n X^P_{a n}(k1,k2) c_{n i}(k2)',
          'Pan,ni->Pai', transform='B=C_occ(k2)')
    c.add('df.mo_vv_right', 'setup', 'Z2025(43)',
          'C~^P_{a b}(k1,k2) = sum_n X^P_{a n}(k1,k2) c_{n b}(k2)',
          'Pan,nb->Pab', transform='B=C_virt(k2)')
    assert_exact_coverage(c.cases, route_equations())
    require_verification(v, c.cases)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    text = f'''# Shared complex-orbital AO-to-MO setup corpus

## Scope

Six complex binaries are the canonical realization of the AO-to-MO transform
for the complex-orbital RI/CD benchmark.  They appear here once and are **not**
repeated in the method corpora:

- `pbc_r_ri_bse_corpus`
- `pbc_r_ri_gw_corpus`
- `pbc_r_ri_gdf_hf_corpus`
- `cd_x2camf_ccsd_corpus`

`redundant/pbc_r_ri_mp2_corpus` was also a consumer until its retirement
from benchmark scope (2026-11-15); its Eq. (16) citation below stands as
provenance. `cd_x2camf_eom_ccsd_corpus` also uses this transform internally (its
`make_synthetic` builds the same `chol`), but its `ao.*` rows are a different
four-index AO virtual-ladder contraction and are not this setup. Method-specific
physical verification remains separate; the canonical case table and benchmark
data generation are centralized in the standalone PBC
`pyscf.pbc.df.paper_ao2mo` route. `real_corpus` is intentionally out of scope:
it is the real-orbital benchmark and a given tensor contraction has a different
benchmark role there.

## Provenance

Zhou et al., *All-Electron BSE@GW Method with Numeric Atom-Centered Orbitals
for Extended Periodic Systems*, DOI `10.1021/acs.jctc.4c01245`, Eq. (43).
`m,n` are AO; `i,j` occupied; `a,b` virtual; `P` auxiliary.  The off-diagonal
ov/vo blocks are the Eq. (42)/(44) blocks needed by the BSE response; the
oo/vv blocks are the printed Eq. (43) cases.

Extent relation (spatial family, spec §3): `ao = o + v = nmo` per k point —
the full-MO route (the spec §3 "general MOs ride `ao`" precedent, with
`../pbc_r_ri_gw_corpus` the general-MO consumer); `naux` is the GDF
auxiliary dimension over AO products.

The same AO-to-MO transform appears as BBY2022 Eq. (16) (RI-MP2), ZC2021
Eq. (23) (G0W0, general-MO form), YB2026 Eq. (86a) (GDF-HF, occupied half only),
and Z2023 Eqs. (5)-(6) (CD/x2camf CCSD, general-MO form).  The six-row `o/v` staging
above is the canonical complex-orbital realization; the method corpora cite
their own equation and do not re-list the binaries.

## Staging

The two bra stages (`df.mo_occ_left`, `df.mo_vir_left`) are shared by the
oo/ov and vo/vv ket blocks.  The six binaries together cost
`ao^2*g*naux + ao*g^2*naux` with `g = o + v`, the same as one generic MO
transform, but every row keeps the paper's occupied/virtual character.

## Scaling and ordering

MACs are products of distinct per-cell extents.  Cases are ordered by degree,
occupied exponent, and auxiliary exponent.  Use `macs` for concrete extent
sorting.  No benchmark timings were run.

{c.markdown_table()}

## Verification

Run the combined native-reference and fresh-recording verification from this
directory with the single command:

```bash
PYTHONPATH=/home/smalloperator/work/ten4all_bench_job/work_space/pyscf /home/smalloperator/miniconda3/envs/py310/bin/python verify_paper_route.py
```

The command checks every ordered k-point pair against independent native PySCF
`_ao2mo` (`df_factor_maxdiff` = {v['df_factor_maxdiff']:.6e}) and executes the
opt-in `pyscf.pbc.df.paper_ao2mo` route in a new temporary recording directory.
Using `cases.csv` as the expected case table, it validates every fresh call's
case, equation, operand and output shapes, complex dtype, coefficient, and call
count, then reloads all arrays and recomputes every binary. No pre-existing
recording is read.

- Reference stage passed: `{v['reference_passed']}`.
- Software-route stage passed: `{v['software_route_passed']}`.
- Fresh contractions recorded: {v['recorded_n_contractions']} across all {v['case_count']} cases.
- Reloaded recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Overall passed: `{v['passed']}` (requires both stages).

GW and BSE delegate their shared setup to the same implementation. X2C/spinor
and method-specific integral construction remain outside this shared binary
generator's scope.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} shared AO-to-MO cases')


if __name__ == '__main__':
    main()
