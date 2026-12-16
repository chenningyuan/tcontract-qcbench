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
    reference_passed = v.get('reference_passed', False)
    software_route_passed = v.get('software_route_passed', False)
    assert reference_passed
    assert software_route_passed
    assert v['passed'] == (reference_passed and software_route_passed)
    assert v.get('dirac_route_passed', False)
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ijklmn'}, **{x: 'v' for x in 'abcdef'},
                **{x: 'ao' for x in 'uv'}, 'P': 'naux', 'Q': 'naux'},
               extents=('ao', 'o', 'v', 'naux'), reference=reference)
    c.add('tau.outer', 'intermediate', 'Z2023(Table2)', 't_i^a t_j^b', 'ia,jb->ijab',
          aliases='ia,jb->ijab')
    for case_id, eq, coeff in [
        ('fmi.fme', 'me,ie->mi', '-1/2'), ('fmi.t1_ooov', 'ne,mnie->mi', '+1'),
        ('fmi.tau_oovv', 'inef,mnef->mi', '+1/2'),
        ('fae.fme', 'me,ma->ae', '-1/2'), ('fae.tau_oovv', 'mnaf,mnef->ae', '-1/2'),
        ('fae.cd_inner_v', 'mf,Pmf->fP', '+1'), ('fae.cd_outer_v', 'fP,Pae->ae', '+1'),
        ('fae.cd_inner_o', 'mf,Paf->amP', '+1'), ('fae.cd_outer_o', 'amP,Pme->ae', '-1'),
        ('fme.t1_oovv', 'nf,mnef->me', '+1'),
        ('wmnij.t1', 'je,mnie->mnij', '+1'), ('wmnij.tau', 'ijef,mnef->mnij', '+1/2'),
        ('wmbej.t1_oo', 'nb,mnej->mbej', '-1'),
        ('wmbej.cd_inner_b', 'jf,Pbf->jbP', '+1'), ('wmbej.cd_outer_b', 'jbP,Pme->mbej', '+1'),
        ('wmbej.cd_inner_m', 'jf,Pmf->jmP', '+1'), ('wmbej.cd_outer_m', 'jmP,Pbe->mbej', '-1'),
    ]:
        c.add(case_id, 'intermediate', 'Z2023(Table2)', case_id, eq, coefficient=coeff)
    c.add('wmbej.tau', 'intermediate', 'Z2023(Table2)',
          'W_mbej = ... - sum_nf (1/2 t_jn^fb + t_j^f t_n^b) <mn||ef>',
          'jnfb,mnef->mbej', coefficient='-1',
          transform='Combined amplitude vertex A = 1/2 t2 + t1t1; the paper '
                    'prints the pair grouped',
          aliases='jnfb,mnef->mbej')
    for case_id, eq, coeff in [
        ('t1.fvv', 'ie,ae->ia', '+1'), ('t1.foo', 'ma,mi->ia', '-1'),
        ('t1.fov', 'imae,me->ia', '+1'), ('t1.ovov', 'nf,naif->ia', '-1'),
        ('t1.cd_inner', 'imef,Pme->ifP', '+1'), ('t1.cd_outer', 'ifP,Paf->ia', '-1'),
        ('t1.ooov', 'mnae,nmei->ia', '-1/2'),
        ('t2.fvv', 'be,ijae->ijab', '+1'), ('t2.fvv_dress', 'mb,me->be', '-1/2'),
        ('t2.foo', 'mj,imab->ijab', '-1'), ('t2.foo_dress', 'je,me->mj', '+1/2'),
        ('t2.oooo', 'mnab,mnij->ijab', '+1/2'),
        ('t2.ring_t2', 'imae,mbej->ijab', '+1'),
        ('t2.ring_t1t1_outer', 'ie,ma->imae', '+1'),
        ('t2.ring_t1t1', 'imae,mbje->iajb', '+1'),
        ('t2.tprime_inner', 'ie,Pae->iaP', '+1'), ('t2.tprime', 'iaP,Pbj->iajb', '+1'),
        ('t2.last_bare', 'ma,ijmb->ijab', '-1'),
        ('t2.ao_last', 'ma,ijmb->ijba', '-1'),
        ('t2.ao_occ', 'ijuv,um->ijvm', '+1/2'), ('t2.ao_mb', 'ijvm,vb->ijmb', '+1'),
        ('t2.ao_project_a', 'ijuv,ua->ijva', '+1/2'), ('t2.ao_project_b', 'ijva,vb->ijab', '+1'),
    ]:
        src = 'Z2023(7)' if case_id.startswith('t1.') else 'Z2023(8)'
        c.add(case_id, 'amplitude', src, case_id, eq, coefficient=coeff,
              transform='Apply the P_ij/P_ab permutations and conjugations shown in the verifier')
    for case_id, eq, src, paper in [
        ('ao.virtual_transform_e', 'ijef,se->ijsf', 'Z2023(9)',
         'Σ_e C_{σe} τ^{ef}_{ij}  (τ̃ step of Eq. (9))'),
        ('ao.virtual_transform_f', 'ijsf,rf->ijsr', 'Z2023(9)',
         'Σ_f C_{ρf} τ_AO[i,j,σ,f]  (τ̃ step of Eq. (9))'),
        ('ao.eri_direct', 'Pus,Pvr->uvsr', 'Z2023(5)',
         '(μσ|νρ) ≈ Σ_P L^P_{μσ} L^P_{νρ}'),
        ('ao.eri_exchange', 'Pur,Pvs->uvsr', 'Z2023(5)',
         '(μρ|νσ) ≈ Σ_P L^P_{μρ} L^P_{νσ}  (⟨μν||σρ⟩ = direct − exchange)'),
        ('ao.ladder', 'uvsr,ijsr->ijuv', 'Z2023(9)',
         'τ̃^{μν}_{ij} = Σ_{σρ} ⟨μν||σρ⟩ Σ_ef C_{σe} C_{ρf} τ^{ef}_{ij}  (ladder step)'),
    ]:
        # The AO pair (s,r) is contracted against the (ao, v) coefficient block,
        # so s,r are AO labels here, not general spinors.
        c.add(case_id, 'ao_intermediate', src, paper, eq,
              overrides={'r': 'ao', 's': 'ao'})
    c.add('energy.t1_fov', 'energy', 'Z2023(12)', 'sum_ia t_i^a f_ia', 'ia,ia->')
    c.add('energy.tau_oovv', 'energy', 'Z2023(12)', '(1/4)sum_ijab tau_ij^ab <ij||ab>',
          'ijab,ijab->', coefficient='+1/4')
    equations = literal_equations(COMMON / 'x2camf_paper.py',
                                  functions=('make_synthetic', 'intermediates',
                                             'ao_ladder', 'paper_residual', 'paper_energy'))
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed'] == (v['reference_passed'] and v['software_route_passed'])
    assert v['passed']
    assert v['recorded_n_contractions'] == len(c.cases)
    assert v['recorded_n_contractions'] == v['dirac_route_n_contractions']
    assert v['recorded_binary_maxdiff'] == v['dirac_route_binary_maxdiff']
    assert 0.0 <= v['recorded_binary_maxdiff'] < 1e-10
    text = f'''# X2CAMF-CCSD complex binary contraction corpus

## Scope and provenance

{len(c.cases)} binaries implement the CD/AO X2CAMF-CCSD equations of Zhang et al.,
DOI `10.1021/acs.jctc.3c01236`, Eqs. (5)–(12) and Table 2.  The Eq. (5)–(6) setup (the CD of the AO two-electron integrals and the
AO-to-MO transform) is not a CCSD amplitude/intermediate binary and is not
counted here; the AO-to-MO case table is shared from
`../cd_ri_ao2mo_corpus/cases.csv`.  The paper
source is https://doi.org/10.1021/acs.jctc.3c01236 (published article) and
https://arxiv.org/abs/2309.08934 (LaTeX source and supplementary files). The bare
binary, not an optimized integral transformation or GEMM schedule, is the benchmark
unit.

The printed `1/2*tau*<mn||ef>` in W_mnij is intentional. It belongs to the paper's
bare-ladder plus AO-correction route and differs from the conventional dressed-Wvvvv
route. Replacing it by `1/4` without adding the missing quartic ladder term is wrong.

The W_mbej amplitude pieces `1/2 t_jn^fb<mn||ef>` and `t_j^f t_n^b<mn||ef>` are
printed as one parenthesized sum in Table 2, so they are one contraction
(`wmbej.tau`); the expanded equation is recorded in `also_equations`. The o^3v^3
block therefore has three contractions, not four.

The AO-ladder binaries and their projection rows are also invoked by the right EOM-EE
sigma of `../cd_x2camf_eom_ccsd_corpus/`, because both call the same
`_common/x2camf_paper.py:ao_ladder`. The EOM corpus delegates those rows to this file
instead of re-listing them, so this file is their single owner.

## Indices

- `i,j,k,l,m,n`: occupied complex spinors, extent `o`.
- `a,b,c,d,e,f`: virtual complex spinors, extent `v`.
- `u,v,r,s`: scalar AOs, extent `ao` in the AO rows (`ao.*`, `t2.ao_*`); each
  row's `index_domains` is authoritative.
- `P,Q`: Cholesky vectors, extent `naux`.

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `ao` is instead the 185-function
Cartesian integral space of the Cholesky vectors, while `nso = 352` follows
from the 176 spherical functions: `o + v = 352`, independently of
`2*ao = 370`. Here and everywhere, `naux` is a Cholesky rank, not a fitted
auxiliary basis.

MO coefficients are AO by general-spinor matrices. Bra transformations conjugate the
coefficient; the AO amplitude transformations do not conjugate the virtual coefficients.
All tensors are `c64`. Permutations and conjugations are transforms outside the binary.

The native DIRAC route represents the two spinor components by stacking their
coefficients on a spinor-AO axis and embedding the scalar-AO Cholesky tensor in the
two equal diagonal blocks. This is the tensor form of the native α–α plus β–β MO
transform; adding α+β into one scalar-AO coefficient matrix introduces cross terms,
while separate scalar-AO ladders omit independent component pairs. Consequently the
native recording's packed spinor-AO axis has extent `2*ao`: 42 in the compact native
check and 370 at the benchmark reference. This axis is recorder-storage metadata, not
the corpus's scalar Cartesian `ao` domain or its spinor `nso`; corpus AO-labelled rows
continue to use the scalar extent 185 at the benchmark reference.

## Scaling and ordering

MACs are products of distinct extents, including every output and summed index. Sorting
uses total degree, occupied exponent, auxiliary exponent, and AO exponent. The exact
`macs` expression is authoritative; no timing results are asserted.

{c.markdown_table()}

## Numerical verification

The synthetic check transforms a real-AO Cholesky tensor by a general complex unitary
spinor basis and compares the full CD/AO residual and energy with general-spinor PySCF.

- T1/T2 residual errors: {v['synthetic_t1_residual_maxdiff']:.6e}, {v['synthetic_t2_residual_maxdiff']:.6e}.
- CCSD energy real-part error: {v['synthetic_energy_real_absdiff']:.6e} hartree.
- DIRAC reconstructed electronic-SCF error: {v['dirac_scf_electronic_absdiff']:.6e} hartree.
- DIRAC X2C+AMFI CCSD correlation-energy error: {v['dirac_ccsd_correlation_absdiff']:.6e} hartree.
- DIRAC active source spinors (1-based): {v['dirac_source_indices_1based']}.
- Independent reference passed: `{v['reference_passed']}`.

The DIRAC run is `_common/dirac_reference/x2camf_h2o.out`; it uses `.X2C`, which includes
AMFI by default. The active set contains ten occupied spinors and four virtual spinors,
reordered from Kramers-partner blocks rather than taking the first fourteen file indices.

The opt-in native DIRAC scheme 43 independently verifies the recorded paper route on a
compact H2O/STO-3G X2C+AMFI system:

- Recorded contractions: {v['recorded_n_contractions']} (one full call per corpus case).
- Recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- AO-to-MO Cholesky and AO virtual-projection errors: {v['dirac_route_ao_to_mo_cholesky_maxdiff']:.6e}, {v['dirac_route_ao_virtual_projection_maxdiff']:.6e}.
- Native T1/T2 residual errors: {v['dirac_route_t1_residual_maxdiff']:.6e}, {v['dirac_route_t2_residual_maxdiff']:.6e}.
- Native dimensions: {v['dirac_route_dimensions']}.
- Software route passed: `{v['software_route_passed']}` (native manifest checks: `{v['dirac_route_passed']}`).
- Overall passed: `{v['passed']}` (requires both independent reference and software route).

The generator is implemented in `src/exacorr/qcbench_x2camf.F90` on the DIRAC fork's
`qcbench-dirac-routes` branch. Set `.MOINT_SCHEME` to `43` in `**EXACC` and set
`QCBENCH_RECORD_DIR` to an absolute output directory to record a calculation:

```bash
QCBENCH_RECORD_DIR=/absolute/path/to/recorded pam --inp=input.inp --mol=geometry.xyz
```

Leaving `QCBENCH_RECORD_DIR` unset runs the paper route without writing corpus files.
Native CCSD continues to use TALSH; paper binaries are evaluated through TAPP.

From the qcbench checkout, run the independent reference checks and a fresh opt-in
native DIRAC recording with one verification command, then regenerate this document.
The runner creates a fresh temporary DIRAC calculation and removes it after native
manifest verification:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_ccsd_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam \
PYTHONPATH=/path/to/pyscf \
python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} X2CAMF-CCSD cases')


if __name__ == '__main__':
    main()
