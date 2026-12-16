#!/usr/bin/env python3
import json
import sys
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common') if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, literal_equations, reference_dims


# Full-dedup policy: these 14 response-route contractions are the same two-operand
# binary as a row owned by ../cd_x2camf_ccsd_corpus, so they are delegated there
# instead of being re-listed here.  build() asserts that the verifier's literal einsum
# list equals this corpus's own rows plus this table, so the delegation cannot drift.
DELEGATED = [
    # EOM call site, equation, coefficient, owner row id
    ('ao.ladder', 'uvsr,ijsr->ijuv', '+1', 'ao.ladder'),
    ('ao.eri_direct', 'Pus,Pvr->uvsr', '+1', 'ao.eri_direct'),
    ('ao.eri_exchange', 'Pur,Pvs->uvsr', '-1', 'ao.eri_exchange'),
    ('ao.virtual_transform_e', 'ijef,se->ijsf', '+1', 'ao.virtual_transform_e'),
    ('ao.virtual_transform_f', 'ijsf,rf->ijsr', '+1', 'ao.virtual_transform_f'),
    ('ao.project_a', 'ijuv,ua->ijva', '+1/2', 't2.ao_project_a'),
    ('ao.project_b', 'ijva,vb->ijab', '+1', 't2.ao_project_b'),
    ('ao.virtual_for_correction', 'ijuv,ua->ijva', '+1', 't2.ao_project_a'),
    ('sigma0.singles', 'ia,ia->', '+1', 'energy.t1_fov'),
    ('sigma0.doubles', 'ijab,ijab->', '+1/4', 'energy.tau_oovv'),
    ('sigma1.fov', 'imae,me->ia', '+1', 't1.fov'),
    ('sigma1.fvv', 'ie,ae->ia', '+1', 't1.fvv'),
    ('sigma1.foo', 'ma,mi->ia', '-1', 't1.foo'),
    ('sigma2.woooo', 'mnab,mnij->ijab', '+1/2', 't2.oooo'),
]


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    assert v.get('reference_passed', False)
    assert v.get('software_route_passed', False)
    assert v.get('dirac_route_eom_passed', False)
    assert v.get('passed', False)
    assert v['recorded_n_contractions'] == v['dirac_route_eom_n_contractions']
    assert v['recorded_binary_maxdiff'] == v['dirac_route_eom_binary_maxdiff']
    assert 0 <= v['recorded_binary_maxdiff'] < 1e-10
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ijklmn'}, **{x: 'v' for x in 'abcdef'},
                **{x: 'ao' for x in 'uvrs'}, 'P': 'naux', 'Q': 'naux'},
               extents=('ao', 'o', 'v', 'naux'), reference=reference)

    # Provenance, row by row.  E2013: Eq. (23) = r0, (24) = sigma1, (25) = sigma2,
    # Table III = I(6), I(7), T(1)-T(4).  Z2023 prints the same contractions in its
    # Hbar-block / tau-dressed form for the rows listed here; the rest exist only in
    # the E2013 factorization.
    z2023_same = {
        'sigma1.wovvo': 'Z2023(15)', 'sigma1.i6': 'Z2023(15)',
        'sigma2.fvv': 'Z2023(16)', 'sigma2.foo': 'Z2023(16)',
        'sigma2.wovvo': 'Z2023(16)', 'sigma2.wovoo': 'Z2023(16)',
        'i7.t1_oovv': 'Z2023(15)',
    }
    ao_source = {
        'ao.occupied_for_correction': 'Z2023(16)', 'ao.t1_correction': 'Z2023(16)',
        'quartic.response_oovv': 'Z2023(16)', 'quartic.tau': 'Z2023(16)',
    }

    def response_source(case_id):
        if case_id.startswith('sigma1.'):
            base = 'E2013(24)'
        elif case_id.startswith('sigma2.'):
            base = 'E2013(25)'
        else:                       # i6.*, i7.*, response.*
            base = 'E2013(TableIII)'
        return f'{base};{z2023_same[case_id]}' if case_id in z2023_same else base

    for case_id, eq, coeff in [
        ('i6.t1_oovv', 'id,klcd->klic', '-1'), ('i7.t1_oovv', 'la,klcd->kacd', '-1'),
        ('response.t1', 'kc,jkic->ij', '+1'), ('response.t2', 'kc,kabc->ab', '+1'),
        ('response.t3', 'jkab,ikab->ij', '+1/2'), ('response.t4', 'ijbc,ijac->ab', '+1/2'),
        ('sigma1.wovvo', 'maei,me->ia', '+1'),
        ('sigma1.i6', 'jkib,jkab->ia', '-1/2'), ('sigma1.i7', 'jabc,ijbc->ia', '-1/2'),
        ('sigma2.wovoo', 'mbij,ma->ijab', '-1'), ('sigma2.i3', 'jcab,ic->ijab', '-1'),
        ('sigma2.t1', 'il,jlab->ijab', '+1'), ('sigma2.t2', 'ad,ijbd->ijab', '+1'),
        ('sigma2.foo', 'mjab,mi->ijab', '-1'), ('sigma2.fvv', 'ijac,bc->ijab', '+1'),
        ('sigma2.wovvo', 'mbej,imae->ijab', '+1'),
        ('sigma2.t3', 'il,jlab->ijab', '+1'), ('sigma2.t4', 'ad,ijbd->ijab', '+1'),
    ]:
        c.add(case_id, 'response', response_source(case_id), case_id, eq,
              coefficient=coeff,
              transform='P_ij/P_ab permutations are applied outside the binary')
    for case_id, eq, coeff in [
        ('ao.occupied_for_correction', 'ijva,vm->ijam', '+1'),
        ('ao.t1_correction', 'mb,ijam->ijab', '-1/2'),
        ('quartic.response_oovv', 'ijef,mnef->ijmn', '+1'),
        ('quartic.tau', 'mnab,ijmn->ijab', '+1/4'),
    ]:
        c.add(case_id, 'ao_response', ao_source[case_id], case_id, eq,
              coefficient=coeff,
              transform='AO-to-MO coefficient conjugation and P_ab are external transforms')
    equations = literal_equations(COMMON / 'x2camf_eom_paper.py',
                                  functions=('eom_intermediates', 'sigma_without_ladder',
                                             'paper_sigma_cd'))
    equations += literal_equations(COMMON / 'x2camf_paper.py', functions=('ao_ladder',))
    expected = Counter(case['equation'] for case in c.cases)
    for case in c.cases:
        for alias in case.get('also_equations', '').split('|'):
            if '->' in alias:
                expected[alias] += 1
    for _, eq, _, _ in DELEGATED:
        expected[eq] += 1
    actual = Counter(equations)
    if expected != actual:
        raise AssertionError((actual - expected, expected - actual))
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed'] and v['reference_passed'] and v['software_route_passed']
    assert v['recorded_n_contractions'] == len(c.cases) + len(DELEGATED)
    assert v['recorded_n_contractions'] == v['dirac_route_eom_n_contractions']
    assert v['recorded_binary_maxdiff'] == v['dirac_route_eom_binary_maxdiff']
    assert 0 <= v['recorded_binary_maxdiff'] < 1e-10
    delegated_table = '\n'.join(
        f'| `{case_id}` | `{eq}` | {coef} | `{owner}` |'
        for case_id, eq, coef, owner in DELEGATED)
    text = f'''# X2CAMF-EOM-CCSD complex binary contraction corpus

## Scope and provenance

{len(c.cases)} binaries implement the EOM-specific part of a complete right
EOM-EE-CCSD sigma application with the AO virtual-ladder route of Zhang et al.,
DOI `10.1021/acs.jctc.3c01236`, Eqs. (15)–(17).  The AO virtual ladder and the other
contractions this theory shares verbatim with the ground-state equations are not
re-listed here: they are delegated row by row to
`../cd_x2camf_ccsd_corpus/cases.csv` under "Delegated binaries" below, so no
contraction is a row in both corpora.  The verifier still evaluates the complete sigma,
and the build asserts that its literal einsum list equals this corpus's rows plus that
delegation table.  The 3-index CD AO-to-MO transform used by `make_synthetic` is the
shared `../cd_ri_ao2mo_corpus/cases.csv`.  Canonical response intermediates use the
equivalent equations of Epifanovsky et al., DOI `10.1063/1.4820484`, Eqs. (23)–(25) and
Table III.  Each row's `source` states which paper prints it: rows tagged only `E2013`
(the I(6)/T(1)–T(4) factorisation) have no Z2023 printing — Z2023 writes the sigma terms
with H̄ blocks — while rows tagged with both appear in Z2023 Eqs. (15)–(16).
Ground-state CCSD and (T) contractions are in separate repositories.  Ground-state
Fock/W/I3/tau tensors are named inputs; no N-ary product, blocked GEMM, or spin-packed
C-kernel schedule is prescribed.

## Indices and scaling

- `i,j,k,l,m,n`: occupied complex spinors (`o`).
- `a,b,c,d,e,f`: virtual complex spinors (`v`).
- `u,v,r,s`: scalar AOs (`ao`); `P,Q`: Cholesky indices (`naux`).

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `ao` is instead the 185-function
Cartesian integral space of the Cholesky vectors, while `nso = 352` follows
from the 176 spherical functions: `o + v = 352`, independently of
`2*ao = 370`. The delegated AO rows use the ground-state owner's same scalar
Cartesian `ao` convention. Here and everywhere, `naux` is a Cholesky rank, not
a fitted auxiliary basis.

MACs include every distinct output and summed extent. The ordering is descending degree,
occupied exponent, auxiliary exponent, and AO exponent. Exact `macs` values are
authoritative. Permutations and coefficient conjugation are external transforms.

{c.markdown_table()}

## Delegated binaries (owned by the ground-state corpus)

The 14 contractions below are invoked by this route but are the same two-operand binary
as a row of `../cd_x2camf_ccsd_corpus/cases.csv`; they are listed here for assembly
only and are **not** rows of this corpus.  A harness must resolve them from the owner
corpus.

| EOM call site | equation | coeff | owner row |
|---|---|---|---|
{delegated_table}

Notes on the two entries whose coefficient differs from the owner:

- `ao.eri_exchange` is the same `Σ_P L^P(μρ) L^P(νσ)` binary at −1; the owner stores
  it at +1 and subtracts it in its `transform`.
- `ao.virtual_for_correction` is the second call site of `ijuv,ua->ijva` at +1; the
  owner holds the +1/2 call (`t2.ao_project_a`).

The `sigma0`, `sigma1.fov/fvv/foo` and `sigma2.woooo` entries contract the response
vector where the owner contracts the amplitude; the binary itself is identical, which is
why it is delegated rather than duplicated.

Ground-state Fock/W/I3/tau construction stays out of this corpus: it is the other
corpus's subject, and here those tensors are named inputs.

## Numerical verification

- Synthetic CD/AO versus full sigma2 error: {v['synthetic_cd_full_sigma2_maxdiff']:.6e}.
- Synthetic PySCF sigma1/sigma2 errors: {v['synthetic_pyscf_sigma1_maxdiff']:.6e}, {v['synthetic_pyscf_sigma2_maxdiff']:.6e}.
- DIRAC CCSD correlation-energy error: {v['dirac_ccsd_absdiff']:.6e} hartree.
- DIRAC EOM-EE first-three-root maximum error: {v['dirac_eom_maxdiff']:.6e} hartree.
- DIRAC roots: {v['dirac_eom_first3']}.
- Independent reference passed: `{v['reference_passed']}`.

The DIRAC spectrum is checked against `_common/dirac_reference_v4/x2camf_h2o.x2camf_h2o`.
The reference eigenvalues are obtained by dense diagonalization of a matrix built from
actual general-spinor EOM sigma calls, avoiding Davidson root-tracking tolerance.

## Native DIRAC generator

With `.MOINT_SCHEME` set to `43`, an EE `*EXEOM` calculation, and
`QCBENCH_RECORD_DIR` set to an absolute directory, DIRAC evaluates native EXACORR
and paper right sigma on the same deterministic complex response vector. The shared
manifest appends these 22 owned calls and 14 delegated call sites after the ground-state
rows; per-call route and call-site metadata keep every delegation unambiguous.

- Recorded EOM contractions: {v['recorded_n_contractions']} ({v['dirac_route_eom_owned_cases']} owned, {v['dirac_route_eom_delegated_calls']} delegated).
- Recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Paper sigma0/sigma1/sigma2 assembly errors: {v['dirac_route_eom_paper_sigma0_absdiff']:.6e}, {v['dirac_route_eom_paper_sigma1_maxdiff']:.6e}, {v['dirac_route_eom_paper_sigma2_maxdiff']:.6e}.
- Native EXACORR sigma1/sigma2 differences: {v['dirac_route_eom_native_sigma1_maxdiff']:.6e}, {v['dirac_route_eom_native_sigma2_maxdiff']:.6e}.
- Fresh software route passed: `{v['software_route_passed']}`.
- Overall passed (reference and software route): `{v['passed']}`.

The main verifier uses the shared `dirac_recording(method="eom")` runner to create a
fresh real DIRAC run and recording in a temporary directory. It validates every recorded
call and the native sigma output before the runner removes the temporary run; no
pre-existing manifest is accepted.

From the qcbench checkout, run the single two-stage verification command, then regenerate
this document:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_eom_ccsd_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam \
PYTHONPATH=/path/to/pyscf \
python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} X2CAMF-EOM-CCSD cases')


if __name__ == '__main__':
    main()
