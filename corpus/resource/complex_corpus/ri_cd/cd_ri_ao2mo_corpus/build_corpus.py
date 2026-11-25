#!/usr/bin/env python3
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, reference_dims


def build():
    v = json.loads((BASE.parent / 'pbc_r_ri_bse_corpus' / 'validation.json').read_text())
    assert v['passed']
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
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE.parent / 'pbc_r_ri_bse_corpus' / 'validation.json').read_text())
    assert v['passed']
    (BASE / 'validation.json').write_text(json.dumps({
        'passed': v['passed'],
        'checked_by': 'pbc_r_ri_bse_corpus/verify_paper_route.py',
        'dimensions': v['dimensions'],
        'dimensions_source': ('the BSE verifier system; ao = nmo = o+v per k '
                              'point (extent-relation family: spatial)'),
        'df_factor_maxdiff': v['df_factor_maxdiff'],
        'scope': 'shared Eq. (43)/Z2023(5,6) AO-to-MO setup; no separate numerical verifier',
    }, indent=2) + '\n')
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
four-index AO virtual-ladder contraction and are not this setup.  Each method's
verifier still computes the transform internally; only the benchmark case table
is centralized.  `real_corpus` is intentionally out of scope: it is the
real-orbital benchmark and a given tensor contraction has a different benchmark
role there.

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

The transform is checked in
`../pbc_r_ri_bse_corpus/verify_paper_route.py` against PySCF `_ao2mo`
(`df_factor_maxdiff` = {v['df_factor_maxdiff']:.6e}).  This corpus is a case
table; it has no separate numerical verifier.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} shared AO-to-MO cases')


if __name__ == '__main__':
    main()
