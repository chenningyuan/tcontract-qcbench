#!/usr/bin/env python3
"""Build the Salter-Trucks-Bartlett (1989) CCSD analytic-gradient binary corpus.

Every case is a term printed in the paper itself:
  Table III   the AO derivative part (Gamma construction + AO dot product)
  Table IV    the I_ij/I_ab/I_ai and X_ai intermediates
  Eq. (33)    the Z-vector (linear solve; no contraction cases)
  Eq. (34)    the six final dot products
  Eqs. (25,26) blockwise AO->MO legs of Q^X and S^X (+ Eq. 25 AO-side J/K)
  Eq. (21)    the CPHF A matrix (elementwise ERI blocks; no contraction cases)

No derived contractions (no general-MO p,q,r,s sums, no AO J/K CPHF of the
PySCF route, no per-degree-of-freedom MO transforms of derivative ERIs).
Indices are the paper's own: occupied i,j,k,l,m,n (extent o); virtual
a,b,c,d,e,f (extent v); AO U,V,R,S (extent ao, printed mu,nu,rho,sigma);
x is the Cartesian component.  The paper's route is blocked o/v; the only
AO-extent cases are the equations the paper itself writes in the AO basis
(Table III and Eqs. (25,26)).

Ordering convention (as in the sibling corpora): total degree descending,
occupied exponent ascending, AO exponent descending, virtual exponent
descending, then case id.  With v > 16o the occupied-exponent rule orders
the occupied-heavy classes; the exact `macs` column is authoritative.
"""
import ast
import csv
import json
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
DOMAIN = {
    **{x: 'o' for x in 'ijklmn'},
    **{x: 'v' for x in 'abcdef'},
    **{x: 'ao' for x in 'UVRS'},
    'x': 'component',
}
CASES = []


def add(case_id, stage, source, source_detail, paper_term, equation,
        coefficient='+1', notes='', packed_equation='', packed='',
        pair_extents='—', macs=None, macs_exact=None, macs_ref='',
        overrides=None, domain='', degree=None, ao_exponent=None,
        o_exponent=None, v_exponent=None, also_equations='', transform=''):
    dm = DOMAIN if overrides is None else DOMAIN | overrides
    left, output = equation.split('->')
    a, b = left.split(',')
    labels = []
    for item in (a, b, output):
        for label in item:
            if label not in labels:
                labels.append(label)
    unknown = set(labels) - set(dm)
    if unknown:
        raise ValueError(f'{case_id}: unknown index labels {unknown}')
    counts = Counter(dm[label] for label in labels if dm[label] != 'component')
    exponents = {name: counts[name] for name in ('o', 'v', 'ao')}
    parts = []
    for name in ('o', 'v', 'ao'):
        exponent = exponents[name]
        if exponent == 1:
            parts.append(name)
        elif exponent:
            parts.append(f'{name}^{exponent}')
    contracted = []
    for label in a + b:
        if (label not in output and label in a and label in b
                and label not in contracted):
            contracted.append(label)
    CASES.append({
        'case_id': case_id, 'stage': stage, 'source': source,
        'source_detail': source_detail, 'paper_term': paper_term,
        'equation': equation,
        'A_indices': a, 'A_domains': ','.join(f'{x}:{dm[x]}' for x in a),
        'A_shape': ','.join(dm[x] for x in a),
        'B_indices': b, 'B_domains': ','.join(f'{x}:{dm[x]}' for x in b),
        'B_shape': ','.join(dm[x] for x in b),
        'C_indices': output,
        'C_domains': ','.join(f'{x}:{dm[x]}' for x in output) or 'scalar',
        'C_shape': ','.join(dm[x] for x in output) or 'scalar',
        'summed_indices': ''.join(contracted),
        'summed_domains': ','.join(f'{x}:{dm[x]}' for x in contracted),
        'index_domains': ','.join(f'{x}:{dm[x]}' for x in labels),
        'coefficient': coefficient, 'notes': notes, 'transform': transform,
        'packed_equation': packed_equation or equation,
        'packed': packed, 'pair_extents': pair_extents, 'domain': domain,
        'also_equations': also_equations,
        'macs': macs or ('*'.join(parts) or '1'),
        'macs_exact': macs_exact or ('*'.join(parts) or '1'),
        'macs_ref': macs_ref,
        'degree': sum(exponents.values()) if degree is None else degree,
        'o_exponent': exponents['o'] if o_exponent is None else o_exponent,
        'v_exponent': exponents['v'] if v_exponent is None else v_exponent,
        'ao_exponent': exponents['ao'] if ao_exponent is None else ao_exponent,
    })


# ---------------------------------------------------------------------------
# Table III.  AO derivative part = sum_(UVRS) (mu(X)nu(X)|rho(X)sigma(X))^X
#                                * Gamma(UVRS),  Gamma built from the r blocks:
# Gamma = sum r(ij,ab)(C_Ua C_Vb - C_Va C_Ub) C_Ri C_Sj  (+ 5 more classes)
# The antisymmetrized coefficient pairs are outer products; the (C_Ri C_Sj)
# back transformations are plain one-index legs.
# ---------------------------------------------------------------------------
add('gamma.virt_outer', 'gamma', 'Salter Table III', 'coefficient pair (ab),(cd),(bc)',
    'Gamma coefficient pair (C_Ua C_Vb - C_Ub C_Va)',
    'Ua,Vb->UVab', notes='antisymmetrizer -C_Ub C_Va is a permutation of the same product')
add('gamma.occ_outer', 'gamma', 'Salter Table III', 'coefficient pair (kl)',
    'Gamma coefficient pair (C_Uk C_Vl - C_Ul C_Vk)',
    'Uk,Vl->UVkl', notes='antisymmetrizer is a permutation')
add('gamma.ov_outer', 'gamma', 'Salter Table III', 'coefficient pair (bi),(ia)',
    'Gamma coefficient pair (C_Ub C_Vi - C_Ui C_Vb)',
    'Ub,Vi->UVbi', notes='antisymmetrizer is a permutation')
add('gamma.ijab', 'gamma', 'Salter Table III', 'r(ij,ab) term',
    'sum_ijab r(ij,ab)(C_Ua C_Vb - C_Ub C_Va) C_Ri C_Sj',
    'UVab,ijab->UVij')
add('gamma.abcd', 'gamma', 'Salter Table III',
    'Table III r(ab,cd) term; packed pair indices',
    'sum_abcd r(ab,cd)(C_Uc C_Vd - C_Ud C_Vc) C_Ra C_Sb',
    'PC,AC->PA',
    overrides={'P': 'ao_root', 'A': 'vroot', 'C': 'vroot'},
    packed_equation='Cpair[P,C], R[A,C] -> Gamma[P,A]',
    domain='P=U>V; A=a>b; C=c>d',
    packed='P=root(U,V), A=root(a,b), C=root(c,d)',
    pair_extents='P=ao(ao-1)/2, A=v(v-1)/2, C=v(v-1)/2',
    macs='ao_root*vroot^2',
    macs_exact='(ao(ao-1)/2)*(v(v-1)/2)^2',
    macs_ref='8070516',
    degree=6, ao_exponent=2, o_exponent=0, v_exponent=4,
    also_equations='UVcd,abcd->UVab',
    transform='packed r(ab,cd) intermediate; only Gamma[P,A] is formed; '
              'expand/antisymmetrize before the back1_ab/back2_ab legs')
add('gamma.klij', 'gamma', 'Salter Table III', 'r(kl,ij) term',
    'sum_klij r(kl,ij)(C_Uk C_Vl - C_Ul C_Vk) C_Ri C_Sj',
    'UVkl,klij->UVij')
add('gamma.jabi', 'gamma', 'Salter Table III', 'r(ja,bi) term',
    'sum_jabi r(ja,bi)(C_Ub C_Vi - C_Ui C_Vb) C_Ra C_Sj',
    'UVbi,jabi->UVja')
add('gamma.aibc', 'gamma', 'Salter Table III', 'r(ai,bc) term',
    'sum_aibc r(ai,bc)(C_Ub C_Vc - C_Uc C_Vb) C_Ra C_Si',
    'UVbc,aibc->UVai')
add('gamma.jkia', 'gamma', 'Salter Table III', 'r(jk,ia) term',
    'sum_jkia r(jk,ia)(C_Ui C_Va - C_Ua C_Vi) C_Rj C_Sk',
    'UVia,jkia->UVjk')
for pair, leg1, leg2 in [
        ('ij', 'UVij,Ri->UVRj', 'UVRj,Sj->UVRS'),
        ('ab', 'UVab,Ra->UVRb', 'UVRb,Sb->UVRS'),
        ('ja', 'UVja,Rj->UVRa', 'UVRa,Sa->UVRS'),
        ('ai', 'UVai,Ra->UVRi', 'UVRi,Si->UVRS'),
        ('jk', 'UVjk,Rj->UVRk', 'UVRk,Sk->UVRS')]:
    add(f'gamma.back1_{pair}', 'gamma', 'Salter Table III',
        'first back-transformation leg of the (rho,sigma) pair',
        'Gamma coefficient C*_Rp for the first member of the pair', leg1)
    add(f'gamma.back2_{pair}', 'gamma', 'Salter Table III',
        'second back-transformation leg of the (rho,sigma) pair',
        'Gamma coefficient C*_Sp for the second member of the pair', leg2)
add('gamma.ao_dot', 'gamma', 'Salter Table III', 'AO derivative part',
    'AO derivative part = sum_UVRS (mu(X)nu(X)|rho(X)sigma(X))^X Gamma(UVRS)',
    'xUVRS,UVRS->x', notes='evaluated per Cartesian degree of freedom')

# ---------------------------------------------------------------------------
# Table IV.  I and X intermediates (paper's term order).
# The 1989 scan's text layer loses some glyphs inside the two-electron
# brackets; each integral pairing below is the one consistent with the
# block's free indices (dimension check) and the printed antisymmetrizer.
# ---------------------------------------------------------------------------
add('Iij.eri1', 'intermediate', 'Salter Table IV', 'I_ij line 1',
    '-1/2 [r(ik,ab) - r(jk,ab)] (jk||ab)',
    'ikab,jkab->ij', coefficient='-1/2',
    notes='antisymmetrizer supplies the +1/2 r(jk,ab)(ik||ab) pairing')
add('Iij.eri2', 'intermediate', 'Salter Table IV', 'I_ij line 2',
    '-1/2 [r(il,mk) - r(lj,mk) + r(mk,il) - r(mk,lj)] (lj||mk)',
    'ilmk,ljmk->ij', coefficient='-1/2',
    notes='four pairings from the printed r antisymmetrizer')
add('Iij.eri3', 'intermediate', 'Salter Table IV', 'I_ij line 3',
    '-1/2 [r(ia,bk) + r(kb,aj)] (jk||ab)',
    'iabk,jkab->ij', coefficient='-1/2')
add('Iij.eri4', 'intermediate', 'Salter Table IV', 'I_ij line 4',
    '-1/2 r(aj,bc) (ai||bc)', 'ajbc,aibc->ij', coefficient='-1/2')
add('Iij.eri5', 'intermediate', 'Salter Table IV', 'I_ij line 5',
    '-1/2 [r(ik,la) - r(kj,la)] (jk||la)',
    'ikla,jkla->ij', coefficient='-1/2')
add('Iij.eri6', 'intermediate', 'Salter Table IV', 'I_ij line 6',
    '-1/2 r(lk,ia) (lk||ja)', 'lkia,lkja->ij', coefficient='-1/2')
add('Iab.eri1', 'intermediate', 'Salter Table IV', 'I_ab line 1',
    '-1/2 [r(ij,bc) - r(ij,cb)] (ij||ac)',
    'ijbc,ijac->ab', coefficient='-1/2')
add('Iab.eri2', 'intermediate', 'Salter Table IV', 'I_ab line 2',
    '-1/2 [r(be,cd) - r(eb,cd) + r(cd,be) - r(cd,eb)] (ae||cd)',
    'becd,aecd->ab', coefficient='-1/2')
add('Iab.eri3', 'intermediate', 'Salter Table IV', 'I_ab line 3',
    '-1/2 [r(ib,cj) + r(ic,bj)] (ja||ci)',
    'ibcj,jaci->ab', coefficient='-1/2',
    notes='second index of the first r read as cj (dimension-forced)')
add('Iab.eri4', 'intermediate', 'Salter Table IV', 'I_ab line 4',
    '-1/2 r(bi,cd) (ai||cd)', 'bicd,aicd->ab', coefficient='-1/2')
add('Iab.eri5', 'intermediate', 'Salter Table IV', 'I_ab line 5',
    '-1/2 [r(di,bc) - r(di,cb)] (di||ac)',
    'dibc,diac->ab', coefficient='-1/2')
add('Iab.eri6', 'intermediate', 'Salter Table IV', 'I_ab line 6',
    '-1/2 r(jk,ib) (jk||ia)', 'jkib,jkia->ab', coefficient='-1/2')
add('Iai.eri1', 'intermediate', 'Salter Table IV', 'I_ai line 1',
    '-1/2 [r(kj,ab) - r(kj,ba)] (kj||ib)',
    'kjab,kjib->ai', coefficient='-1/2')
add('Iai.eri2', 'intermediate', 'Salter Table IV', 'I_ai line 2',
    '-1/2 [r(ab,cd) - r(ba,cd) + r(cd,ab) - r(cd,ba)] (ib||cd)',
    'abcd,ibcd->ai', coefficient='-1/2')
add('Iai.eri3', 'intermediate', 'Salter Table IV', 'I_ai line 3',
    '-1/2 [r(ja,bk) + r(kb,aj)] (ji||bk)',
    'jabk,jibk->ai', coefficient='-1/2',
    notes='first r read as r(ja,bk) (dimension-forced)')
add('Iai.eri4', 'intermediate', 'Salter Table IV', 'I_ai line 4',
    '-1/2 r(aj,bc) (ij||bc)', 'ajbc,ijbc->ai', coefficient='-1/2')
add('Iai.eri5', 'intermediate', 'Salter Table IV', 'I_ai line 5',
    '-1/2 [r(dj,ac) - r(dj,ca)] (dj||ic)',
    'djac,djic->ai', coefficient='-1/2')
add('Xai.doo1', 'intermediate', 'Salter Table IV', 'X_ai D term 1',
    '+1/2 D_kj (ka||ij)', 'kj,kaij->ai', coefficient='+1/2')
add('Xai.doo2', 'intermediate', 'Salter Table IV', 'X_ai D term 2',
    '+1/2 D_kj (ki||ja)', 'kj,kija->ai', coefficient='+1/2',
    notes='scan shows (ki||ia); j is restored from the D_kj free index')
add('Xai.dvv1', 'intermediate', 'Salter Table IV', 'X_ai D term 3',
    '+1/2 D_cb (ca||bi)', 'cb,cabi->ai', coefficient='+1/2')
add('Xai.dvv2', 'intermediate', 'Salter Table IV', 'X_ai D term 4',
    '+1/2 D_cb (ci||ba)', 'cb,ciba->ai', coefficient='+1/2')
add('Xai.eri1', 'intermediate', 'Salter Table IV', 'X_ai r term 1',
    '+1/2 [r(ij,cb) - r(il,cb)] (aj||cb)',
    'ijcb,ajcb->ai', coefficient='+1/2')
add('Xai.eri2', 'intermediate', 'Salter Table IV', 'X_ai r term 2',
    '+1/2 [r(il,kj) - r(li,kj) + r(kj,il) - r(kj,li)] (al||kj)',
    'ilkj,alkj->ai', coefficient='+1/2')
add('Xai.eri3', 'intermediate', 'Salter Table IV', 'X_ai r term 3',
    '+1/2 [r(ic,bj) + r(ib,ci)] (ac||bj)',
    'icbj,acbj->ai', coefficient='+1/2')
add('Xai.eri4', 'intermediate', 'Salter Table IV', 'X_ai r term 4',
    '+1/2 r(di,bc) (da||bc)', 'dibc,dabc->ai', coefficient='+1/2')
add('Xai.eri5', 'intermediate', 'Salter Table IV', 'X_ai r term 5',
    '+1/2 [r(ik,jb) - r(ki,jb)] (ak||jb)',
    'ikjb,akjb->ai', coefficient='+1/2',
    notes='scan shows (ak||ib); j is restored from the r free index')
add('Xai.eri6', 'intermediate', 'Salter Table IV', 'X_ai r term 6',
    '+1/2 r(jk,ib) (jk||ab)', 'jkib,jkab->ai', coefficient='+1/2')

# ---------------------------------------------------------------------------
# Eqs. (25) and (26): blockwise AO->MO two-leg transforms of Q^X and S^X.
# Eq. (34) needs only the ij, ab, ai blocks; the legs below serve both
# equations (Q^X carries h^X plus the two-electron AO-derivative part).
# ---------------------------------------------------------------------------
add('qx.block_leg1_occ', 'perturbation', 'Salter Eqs. (25,26)', 'ij-block first leg',
    'Q^X_ij / S^X_ij = sum_UV C_Ui q^X_UV C_Vj (first leg)',
    'iU,UV->iV')
add('qx.block_leg2_occ', 'perturbation', 'Salter Eqs. (25,26)', 'ij-block second leg',
    'Q^X_ij / S^X_ij second leg', 'iV,Vj->ij')
add('qx.block_leg1_vir', 'perturbation', 'Salter Eqs. (25,26)', 'ab/ai-block first leg',
    'Q^X_ab, Q^X_ai first leg (shared)', 'aU,UV->aV')
add('qx.block_leg2_vir', 'perturbation', 'Salter Eqs. (25,26)', 'ab-block second leg',
    'Q^X_ab second leg', 'aV,Vb->ab')
add('qx.block_leg2_vo', 'perturbation', 'Salter Eqs. (25,26)', 'ai-block second leg',
    'Q^X_ai second leg', 'aV,Vi->ai')
add('qx.ao_coulomb', 'perturbation', 'Salter Eq. (25)', 'two-electron AO part (J)',
    'Q^X two-electron AO part: sum_RS (UV|RS)^X P_RS with the SCF AO density',
    'UVRS,RS->UV')
add('qx.ao_exchange', 'perturbation', 'Salter Eq. (25)', 'two-electron AO part (K)',
    'Q^X two-electron AO exchange part',
    'URVS,RS->UV')

# ---------------------------------------------------------------------------
# Eq. (34): the six final dot products.
# ---------------------------------------------------------------------------
add('eq34.doo_qx', 'gradient', 'Salter Eq. (34)', 'first sum',
    'sum_ij D_ij Q^X_ij', 'ij,ij->')
add('eq34.dvv_qx', 'gradient', 'Salter Eq. (34)', 'second sum',
    'sum_ab D_ab Q^X_ab', 'ab,ab->')
add('eq34.dvo_qx', 'gradient', 'Salter Eq. (34)', 'third sum',
    '2 sum_ai D_ai Q^X_ai (D_ai from the Eq. (33) Z-vector)',
    'ai,ai->', coefficient='+2')
add('eq34.ioo_sx', 'gradient', 'Salter Eq. (34)', 'fourth sum',
    'sum_ij I_ij S^X_ij', 'ij,ij->')
add('eq34.ivv_sx', 'gradient', 'Salter Eq. (34)', 'fifth sum',
    'sum_ab I_ab S^X_ab', 'ab,ab->')
add('eq34.ivo_sx', 'gradient', 'Salter Eq. (34)', 'sixth sum',
    '2 sum_ai I_ai S^X_ai', 'ai,ai->', coefficient='+2')


def actual_equations():
    tree = ast.parse((BASE / 'verify_paper_route.py').read_text())
    equations = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == 'einsum' and node.args
                and isinstance(node.args[0], ast.Constant)
                and ',' in node.args[0].value):
            equations.append(node.args[0].value)
    return equations


def main():
    assert len(CASES) == 60, len(CASES)
    assert len({case['case_id'] for case in CASES}) == len(CASES)
    validation = json.loads((BASE / 'validation.json').read_text())
    assert validation['passed']
    ordered = sorted(CASES, key=lambda case: (
        -case['degree'], case['o_exponent'], -case['ao_exponent'],
        -case['v_exponent'], case['case_id']))
    fields = ['sequence', 'case_id', 'stage', 'source', 'source_detail',
              'paper_term', 'equation', 'packed_equation', 'packed',
              'pair_extents', 'domain',
              'A_indices', 'A_domains', 'A_shape', 'B_indices', 'B_domains',
              'B_shape', 'C_indices', 'C_domains', 'C_shape',
              'summed_indices', 'summed_domains', 'index_domains',
              'coefficient', 'notes', 'transform', 'macs', 'macs_exact', 'macs_ref',
              'also_equations', 'degree', 'o_exponent', 'v_exponent',
              'ao_exponent']
    with (BASE / 'cases.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for sequence, case in enumerate(ordered, 1):
            writer.writerow({'sequence': sequence, **case})

    stage_counts = Counter(case['stage'] for case in CASES)
    actual = actual_equations()
    lines = [
        '# CCSD analytic-gradient binary contraction corpus from Salter-Trucks-Bartlett (1989)',
        '',
        '## Scope and provenance',
        '',
        'This corpus contains 60 two-input contractions for the response-density',
        'CCSD analytic-gradient route of E. A. Salter, G. W. Trucks, and R. J. Bartlett,',
        '*Analytic energy derivatives in many-body methods. I. First derivatives*,',
        'J. Chem. Phys. **90**, 1752-1766 (1989), DOI 10.1063/1.456069 (published',
        'article: https://doi.org/10.1063/1.456069).  Every case is a term the paper itself prints:',
        '',
        '- **Table III** - the AO derivative part: the perturbation-independent',
        '  two-particle density Gamma(mu,nu,rho,sigma) built from the r intermediates',
        '  and the MO coefficients, and its dot product with the AO derivative',
        '  integrals generated per degree of freedom.',
        '- **Table IV** - the I_ij, I_ab, I_ai and X_ai intermediates.',
        '- **Eqs. (25) and (26)** - the blockwise AO->MO two-leg transforms that',
        '  produce the ij, ab, ai blocks of Q^X and S^X, including the',
        '  two-electron AO-derivative part of Q^X.',
        '- **Eq. (34)** - the six final dot products.',
        '- **Eqs. (21) and (33)** contribute no binary contractions: the CPHF A',
        '  matrix is an elementwise ERI block over (a,i,b,j) and the Z-vector is a',
        '  linear solve.  They are part of the verified route but not corpus rows.',
        '',
        'Converged T and Lambda amplitudes and the density-matrix inputs of Tables I',
        'and II (the D blocks and the six r intermediates) are inputs; the CCSD and',
        'Lambda solvers and the Table I/II construction are outside this corpus, as',
        'in the previous revision.',
        '',
        '## Revision note (2026-11-08)',
        '',
        'The earlier revision of this directory transcribed the *PySCF*',
        '`grad.ccsd_slow` implementation rather than the paper: it used a general-MO',
        '2-RDM contraction `jqrs,iqrs->ij`, AO-basis CPHF J/K matrices, AO',
        'projections of 2J-K, and per-degree-of-freedom MO transforms of the',
        'derivative ERIs (`xipkl,pj->xijkl` and `pjkl,pi->ijkl`) - contractions that',
        'appear nowhere in the paper and that sweep over general MO indices of',
        'extent nmo.  The paper instead blocks everything into occupied and virtual',
        'parts (Tables I-IV, Eq. (34)) and, on the AO side, transforms the',
        'perturbation-independent densities once (Table III; Eqs. (25,26)).  This',
        'revision keeps only the paper\'s own terms.  All extents are o, v or ao;',
        'no case uses a general MO index.',
        '',
        '## Revision note (2026-11-10)',
        '',
        'Packed the dominant Table III `gamma.abcd` term as `PC,AC->PA` with',
        '`P=U>V`, `A=a>b`, `C=c>d`; the packed row uses `ao_root*vroot^2`.',
        'Also corrected the dangling `j` in `Xai.eri5` and `Xai.doo2`',
        '(`(ak||jb)` and `(ki||ja)`).',
        '',
        '## Indices and conventions',
        '',
        '- `i,j,k,l,m,n`: occupied orbitals, extent `o`.',
        '- `a,b,c,d,e,f`: virtual orbitals, extent `v`.',
        '- `U,V,R,S` (the paper\'s mu,nu,rho,sigma): AO functions, extent `ao`.',
        '- `x`: Cartesian derivative component; it does not change per-component MAC',
        '  counts.  Full gradients have `3*natm` components.',
        '- `(pq||rs)` are the paper\'s antisymmetrized integrals;',
        '  `r(ij,ab), r(ab,cd), r(kl,ij), r(ja,bi), r(ai,bc), r(jk,ia)` are the Table II',
        '  intermediates; `D_ij, D_ab` the Table I density blocks and `D_ai` the',
        '  Eq. (33) Z-vector.',
        '',
        'Coefficients and the printed r-antisymmetrizers (e.g.',
        '`[r(ik,ab)-r(jk,ab)]`) are recorded per case; a permutation of the leading',
        'binary is not a separate case.  The Table III antisymmetrized coefficient',
        'pairs `(C_Ua C_Vb - C_Ub C_Va)` are outer products whose second term is a',
        'permutation of the first.',
        '',
        '## Transcription notes',
        '',
        'The 1989 scan\'s text layer drops glyphs inside some Table IV brackets.',
        'Every Table IV integral pairing kept here is the one consistent with the',
        'target block\'s free indices (a dimension check) together with the printed',
        'antisymmetrizer; rows whose pairing could not be so fixed are excluded and',
        'listed here:',
        '',
        '- `I_ai` line 6 (`-1/2 r(jk,ia) (jk||li)` in the scan) admits no free-index',
        '  pairing and is omitted.',
        '- `Iab.eri3` and `Iai.eri3` carry a dimension-forced index placement noted',
        '  in their `notes` column.',
        '',
        '## Scaling and ordering',
        '',
        '`gamma.abcd` is the packed Table III `r(ab,cd)` term: `U>V`, `a>b`,',
        '`c>d`, with `ao_root=ao(ao-1)/2`, `vroot=v(v-1)/2`, and',
        '`macs = ao_root*vroot^2`.  Its `Gamma[U>V,a>b]` output is',
        'expanded/antisymmetrized before the `back1_ab`/`back2_ab` legs.  The',
        'remaining rows are full-index; their `Pair extents` entry is `—`.',
        'The sequence is a formal scaling order: total degree descending, occupied',
        'exponent ascending, AO exponent descending, virtual exponent descending,',
        'then case id.  `v > 16o` orders the occupied-heavy classes within a degree;',
        'the exact `macs` column is authoritative for concrete extents.',
        '',
        f'Case census by stage: {dict(stage_counts)}.',
        '',
        '## Full corpus, largest formal scaling to smallest',
        '',
        '| Seq | Case | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |',
        '|---:|---|---|---|---|---|---:|---:|',
    ]
    for sequence, case in enumerate(ordered, 1):
        lines.append(f"| {sequence} | `{case['case_id']}` | {case['source']} | "
                     f"`{case['packed_equation']}` | {case['pair_extents']} | "
                     f"`{case['macs_exact']}` | `{case['macs_ref'] or '—'}` | "
                     f"{case['coefficient']} |")
    lines += [
        '',
        'The `paper_term` column of `cases.csv` carries the paper expression for',
        'every row, with operand-level domains and shapes.',
        '',
        '## Verification',
        '',
        '`verify_paper_route.py` validates the route in two layers.',
        '',
        '1. **Gradient layer.**  The complete response-density gradient (CCSD with',
        '   converged T and Lambda amplitudes, unrelaxed RDMs, CPHF Z-vector,',
        '   derivative-integral contractions, and the Eq. (34)-type final dot',
        '   products) is compared with `pyscf.grad.ccsd_slow.kernel`, the',
        '   implementation that cites this paper: H2O/cc-pVDZ, conventional',
        '   four-index RHF reference, all-electron, PySCF 2.14.0.',
        f'   Maximum gradient element error: {validation["ccsd_slow_gradient_maxdiff"]:.3e}',
        '   hartree/Bohr.',
        '',
        '2. **Paper-equation layer.**  The paper\'s Eq. (21) CPHF A matrix',
        '   `A_ai,bj = [delta_ab delta_ij + (<ab||ij> + <aj||ib>)/(eps_a - eps_i)]`',
        '   and the Eq. (33) Z-vector solve are evaluated directly and compared with',
        f'   the response density of the certified route (agreement {validation["eq33_dvo_maxdiff"]:.3e},',
        f'   relative 4e-6); the Eq. (25) AO J/K contractions, the Eqs. (25,26)',
        '   blockwise two-leg transforms, and the Eq. (34) one-electron dot products',
        f'   are checked against the route to {validation["eq34_blockwise_dot_maxdiff"]:.3e}.',
        '',
        'Reproduce with:',
        '',
        '```bash',
        'env -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\',
        '  /home/smalloperator/miniconda3/envs/chem-bench/bin/python \\',
        f'  {BASE / "verify_paper_route.py"}',
        '```',
        '',
        '`build_corpus.py` checks the case census and reads `validation.json`.',
        'No performance benchmark was run.',
        '',
    ]
    (BASE / 'CORPUS.md').write_text('\n'.join(lines))
    print(f'Wrote {len(ordered)} cases')
    print('Stages:', dict(stage_counts))
    print('Verifier binary einsums (fixture layer):', Counter(actual))


if __name__ == '__main__':
    main()
