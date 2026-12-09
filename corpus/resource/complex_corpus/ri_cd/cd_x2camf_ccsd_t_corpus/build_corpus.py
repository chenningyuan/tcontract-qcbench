#!/usr/bin/env python3
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMMON = next(p for p in (BASE.parent / '_common', BASE.parent.parent / '_common')
              if p.is_dir())
sys.path.insert(0, str(COMMON))
from binary_case import Corpus, assert_exact_coverage, literal_equations, reference_dims


def require_acceptance(v):
    reference_passed = v.get('reference_passed') is True
    software_route_passed = v.get('software_route_passed') is True
    assert reference_passed and software_route_passed
    assert v.get('passed') == (reference_passed and software_route_passed)
    assert v.get('dirac_route_triples_passed') is True
    assert v.get('recorded_n_contractions') == v.get('dirac_route_triples_n_contractions')
    binary_maxdiff = v.get('recorded_binary_maxdiff')
    assert binary_maxdiff == v.get('dirac_route_triples_binary_maxdiff')
    assert isinstance(binary_maxdiff, (int, float)) and 0 <= binary_maxdiff < 1e-10


def build():
    v = json.loads((BASE / 'validation.json').read_text())
    require_acceptance(v)
    reference = reference_dims(v)
    c = Corpus({**{x: 'o' for x in 'ijklmn'}, **{x: 'v' for x in 'abcdef'},
                'P': 'naux', 'Q': 'naux'}, extents=('o', 'v', 'naux'),
               reference=reference)
    antisym = ('P(i/jk)P(a/bc) antisymmetrization, the orbital-energy '
               'denominators, and the a>b>c root reduction of Eq. (13) are '
               'applied outside the binary')
    for case_id, eq, coeff in [
        ('T.connected.cd_direct_outer', 'jkabP,Pci->ijkabc', '+1'),
        ('T.connected.cd_exchange_outer', 'jkacP,Pbi->ijkabc', '-1'),
        ('T.connected.cd_direct_inner', 'jkae,Pbe->jkabP', '+1'),
        ('T.connected.cd_exchange_inner', 'jkae,Pce->jkacP', '+1'),
    ]:
        c.add(case_id, 'connected', 'Z2023(14)', case_id, eq,
              coefficient=coeff, transform=antisym,
              aliases=('jkae,bcei->ijkabc'
                       if case_id == 'T.connected.cd_direct_outer' else ''),
              source_detail='direct and exchange halves of the printed '
                            'sum_P (L_be L_ci - L_bi L_ce) chain')
    c.add('T.connected.occupied', 'connected', 'Z2023(14)',
          'sum_m t_mi^bc <jk||ma>', 'imbc,jkma->ijkabc', coefficient='-1',
          transform=antisym + '; operand B is the complex conjugate of the '
                               '<jk||ma> array built by the integral rows '
                               '(<ma||jk> = <jk||ma>* by the pair-exchange '
                               'Hermitian symmetry), and the term enters the '
                               'connected RHS with the minus recorded in '
                               'coefficient (CORPUS.md deviations)',
          aliases='imbc,majk->ijkabc')
    c.add('T.disconnected.t1_ovov', 'disconnected', 'Z2023(14)',
          't_i^a <bc||jk>', 'ia,bcjk->ijkabc', coefficient='+1',
          transform=antisym, aliases='ia,bcjk->ijkabc')
    c.add('T.energy.w_v', 'energy', 'Z2023(13)',
          'E_(T) = 1/36 sum t(c) D (t(c)+t(d))', 'ijkabc,ijkabc->',
          coefficient='+1/36',
          transform='A is the antisymmetrized connected array t(c): cyclic '
                    'ijk sum, the (abc)+(cab)-(bac) combination over a>b>c '
                    'virtual roots (Watts-Gauss-Bartlett), divided by the '
                    'orbital-energy denominator; B is the same root '
                    'combination of t(c)+t(d), conjugated; overall 1/2 '
                    '(CORPUS.md deviations)')
    for case_id, eq, coeff in [
        ('T.integral.bcjk_direct', 'Pbj,Pck->bcjk', '+1'),
        ('T.integral.bcjk_exchange', 'Pbk,Pcj->bcjk', '-1'),
        ('T.integral.jkma_direct', 'Pjm,Pka->jkma', '+1'),
        ('T.integral.jkma_exchange', 'Pja,Pkm->jkma', '-1'),
    ]:
        c.add(case_id, 'integral', 'Z2023(5,14)', case_id, eq,
              coefficient=coeff, transform=antisym,
              source_detail='MO-basis Cholesky reconstruction of the '
                            '<bc||jk> / <jk||ma> integrals of Eq. (14) via '
                            'the Eq. (5) CD identity')
    equations = literal_equations(BASE / 'verify_paper_route.py',
                                  functions=('paper_route', 'paper_route_full',
                                             'triples_energy'))
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    require_acceptance(v)
    assert v['recorded_n_contractions'] == len(c.cases)
    text = f'''# X2CAMF-CCSD(T) complex binary contraction corpus

## Scope and provenance

{len(c.cases)} binaries implement the perturbative-triples (T) correction of the
CD-based X2CAMF-CCSD(T) route of Zhang et al., DOI `10.1021/acs.jctc.3c01236`,
Eqs. (13)-(14): the four Cholesky chains of t(c)'s `sum_P (L_be L_ci - L_bi
L_ce)` term, the `sum_m t_mi^bc <jk||ma>` term with its Cholesky-reconstructed
`<jk||ma>` integral, the disconnected `t_i^a <bc||jk>` kernel with its
`<bc||jk>` reconstruction, and the Eq. (13) energy contraction.  This corpus
contains only the (T) part; the CCSD amplitudes and residuals are the sibling
`../cd_x2camf_ccsd_corpus/`, and the AO-to-MO Cholesky transform case table is
shared from `../cd_ri_ao2mo_corpus/cases.csv`.  The paper source is
https://doi.org/10.1021/acs.jctc.3c01236 (published article) and
https://arxiv.org/abs/2309.08934 (LaTeX source and supplementary files). The bare
binary, not an optimized schedule, is the benchmark unit.

## Eq. (13)-(14) as implemented: derived readings and deviations

The verifier's route is validated element-by-element against PySCF's
`gccsd_t` kernel (Watts-Gauss-Bartlett, JCP 98, 8718 (1993)) on the complex
synthetic fixture (1.2e-19) and against the (T) correction printed by DIRAC's
RELCCSD on the X2C+AMFI fixture (2.2e-13).  Relative to the paper's printed
Eqs. (13)-(14), the implemented route applies three derived readings,
documented here per the `rccsd_t` misprint precedent:

1. **Denominator count.**  Eq. (14) prints t(c) and t(d) with a leading
   `D_ijk^abc` each, and Eq. (13) multiplies by `D_ijk^abc` again - three
   denominator applications as printed.  The standard (T) (and the DIRAC and
   PySCF references) applies the denominator exactly once: the verifier
   divides the antisymmetrized connected array by `f_ii+f_jj+f_kk-f_aa-f_bb-
   f_cc` and contracts against the undivided combination.
2. **The `<jk||ma>` term.**  Eq. (14) prints `+ sum_m P(i/jk)P(a/bc) t_mi^bc
   <jk||ma>`.  In the validated assembly the term enters the connected RHS as
   `- sum_m t_im^bc conj(<jk||ma>)`, i.e. the bra-side vertex `<ma||jk>` with a
   minus.  The corpus keeps the integral rows as the printed `<jk||ma>`
   symbol (`T.integral.jkma_*`) and records the conjugation and sign on the
   `T.connected.occupied` row (`coefficient` -1, conjugation in `transform`).
3. **The antisymmetrization shorthand.**  The printed `1/36 sum_ijkabc` with
   `P(p/qr) = 1 - p~(pq) - p~(pr)` applied densely does not reproduce the
   standard (T) (checked on the synthetic fixture: order-of-magnitude
   deviation).  The implemented antisymmetrization is the Watts-Gauss-Bartlett
   form: a positive cyclic ijk sum on the connected array, the
   `(abc)+(cab)-(bac)` combination over `a>b>c` virtual roots, and an overall
   1/2 - the spin-orbital equivalent the printed closed-shell-style shorthand
   points at.

## Indices

- `i,j,k,l,m,n`: occupied complex spinors, extent `o`.
- `a,b,c,d,e,f`: virtual complex spinors, extent `v`.
- `P,Q`: Cholesky vectors, extent `naux` (a Cholesky rank, not a fitted
  auxiliary basis).

Extent relation (spinor family, spec §3): `o + v = nso` — the occupied and
virtual spinors span the spinor space. The synthetic fixture has no spherical
projection and builds exactly `nmo = nso = 2*nao` (`_common/x2camf_paper.py`),
so its `validation.json` dimensions satisfy `o + v = 2*ao` and record spinor
counts. At the DIRAC benchmark reference, `nso = 352` follows from the 176
spherical functions; this corpus has no AO-labelled row and does not identify
`nso` with twice the separate 185-function Cartesian Cholesky space. Bra-side
conjugations are transforms outside the binary (`T.connected.occupied` and the
Eq. (13) energy contraction). All tensors are `c64`. Stage vocabulary:
`connected`, `disconnected`, `integral` (MO-basis Cholesky integral
reconstructions), `energy`.

## Scaling and ordering

MACs are products of distinct extents, including every output and summed
index.  Sorting uses total degree, occupied exponent, auxiliary exponent, and
AO exponent (zero throughout).  The exact `macs` expression is authoritative;
no timing results are asserted.

{c.markdown_table()}

## Numerical verification

The synthetic check transforms a real-AO Cholesky tensor by a general complex
unitary spinor basis; the CD route and the full-integral twin route are
compared element by element on the triples arrays, and both energies are
compared with PySCF's `gccsd_t` kernel on the same (random, non-converged)
amplitudes.  The DIRAC arm converges general-spinor CCSD on the FCIDUMP
fixture and evaluates the full-integral route; the target is the (T)
correction printed by RELCCSD (fourth-order plus fifth-order (T)).

- Connected triples array, CD vs full: {v['synthetic_connected_maxdiff']:.6e}.
- Disconnected triples array, CD vs full: {v['synthetic_disconnected_maxdiff']:.6e}.
- (T) energy, CD route vs full route: {v['synthetic_cd_full_absdiff']:.6e} hartree.
- (T) energy, CD route vs PySCF gccsd_t: {v['synthetic_cd_pyscf_absdiff']:.6e} hartree.
- (T) energy, full route vs PySCF gccsd_t: {v['synthetic_full_pyscf_absdiff']:.6e} hartree.
- DIRAC MP2 correlation-energy error: {v['dirac_mp2_absdiff']:.6e} hartree.
- DIRAC CCSD correlation-energy error: {v['dirac_ccsd_absdiff']:.6e} hartree.
- DIRAC (T) correction error: {v['dirac_triples_absdiff']:.6e} hartree (target {v['dirac_triples_target']:.12e}, route {v['dirac_triples_route'][0]:.12e}).
- DIRAC active source spinors (1-based): {v['dirac_source_indices_1based']}.
- Reference passed: `{v['reference_passed']}`.
- Software route passed: `{v['software_route_passed']}`.
- Passed: `{v['passed']}` (requires both reference and software-route acceptance).

The DIRAC run is `_common/dirac_reference_v4/x2camf_h2o.x2camf_h2o` (`.X2C`,
AMFI included by default; ten occupied and four virtual spinors).  The DIRAC
comparison uses the full-integral twin because the FCIDUMP fixture supplies no
AO Cholesky vectors; the CD-vs-full equivalence is carried by the synthetic
arm.

## Native DIRAC generator

The main verifier uses the shared `dirac_route_runner.dirac_recording(method='ccsd_t')`
context to execute a fresh, compact DIRAC run and validate its manifest before the
temporary run directory is removed; it never accepts a pre-existing recording. The
opt-in EXACORR route shares `src/exacorr/qcbench_x2camf.F90` with the CCSD sibling.
With `.MOINT_SCHEME` set to `43`, perturbative triples requested, and the runner's
fresh absolute `QCBENCH_RECORD_DIR`, DIRAC writes the 49 CCSD calls followed by these
11 triples calls in one manifest. Native `t3_energy` supplies the same-amplitude
fourth-order plus fifth-order `(T)` reference for the paper route.

- Recorded contractions: {v['recorded_n_contractions']} (one full call per corpus case).
- Recorded-binary error: {v['recorded_binary_maxdiff']:.6e}.
- Whole-route assembly and energy-operand errors: {v['dirac_route_triples_assembly_maxdiff']:.6e}, {v['dirac_route_triples_energy_operand_maxdiff']:.6e}.
- Native EXACORR `(T)` error: {v['dirac_route_triples_native_absdiff']:.6e} hartree (paper {v['dirac_route_triples_route'][0]:.12e}, native {v['dirac_route_triples_native'][0]:.12e}).
- Native route passed: `{v['dirac_route_triples_passed']}`.

From the qcbench checkout, run the single verification command to execute both the
independent baseline and a fresh native DIRAC recording, then regenerate this document:

```bash
CORPUS=corpus/resource/complex_corpus/ri_cd/cd_x2camf_ccsd_t_corpus
DIRAC_PAM=/path/to/dirac/build_qcbench/pam PYTHONPATH=/path/to/pyscf \
python3 "$CORPUS/verify_paper_route.py"
python3 "$CORPUS/build_corpus.py"
```
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} X2CAMF-CCSD(T) cases')


if __name__ == '__main__':
    main()
