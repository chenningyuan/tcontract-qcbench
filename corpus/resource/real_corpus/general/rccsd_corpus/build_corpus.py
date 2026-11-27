#!/usr/bin/env python3
"""Build the SJS-1988 closed-shell RCCSD binary contraction corpus."""
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE.parent / '_common'))
from binary_case import Corpus, assert_exact_coverage, literal_equations


def build():
    validation = json.loads((BASE / 'validation.json').read_text())
    c = Corpus({**{x: 'o' for x in 'ijklmnuv'},
                **{x: 'v' for x in 'abcdefgxy'}},
               reference=validation['dimensions'])

    # --- Eq. (24): tau -----------------------------------------------------
    c.add('tau.outer', 'tau', 'SJS1988 Eq. (24)',
          'tau_ij^ab = t_ij^ab + t_i^a t_j^b', 'ia,jb->ijab',
          source_detail='definition of tau')

    # --- Table I: h intermediates -----------------------------------------
    c.add('h_oo.tau_direct', 'h', 'SJS1988 Table I',
          'h_u^i = f_u^i + 2 v_ab^ij tau_uj^ab - v_ba^ij tau_uj^ab',
          'abij,ujab->ui', coefficient='+2',
          source_detail='definition of h_u^i')
    c.add('h_oo.tau_exchange', 'h', 'SJS1988 Table I',
          '- v_ba^ij tau_uj^ab', 'abij,ujab->ui', coefficient='-1',
          source_detail='definition of h_u^i',
          transform='the second operand is v_ba^ij, obtained by transposing the first two bra indices')
    c.add('h_vv.tau_direct', 'h', 'SJS1988 Table I',
          'h_a^beta = f_a^beta - 2 v_ab^ij tau_ij^beta b',
          'abij,ijxb->ax', coefficient='-2',
          source_detail='definition of h_a^beta')
    c.add('h_vv.tau_exchange', 'h', 'SJS1988 Table I',
          '+ v_ab^ji tau_ij^beta b', 'abij,ijxb->ax', coefficient='+1',
          source_detail='definition of h_a^beta',
          transform='the second operand is v_ab^ji, obtained by transposing the two virtual indices')
    c.add('h_vo.t1_direct', 'h', 'SJS1988 Table I',
          'h_a^i = f_a^i + 2 v_ab^ij t_j^b', 'abij,jb->ai',
          coefficient='+2', source_detail='definition of h_a^i')
    c.add('h_vo.t1_exchange', 'h', 'SJS1988 Table I',
          '- v_ba^ij t_j^b', 'abij,jb->ai', coefficient='-1',
          source_detail='definition of h_a^i',
          transform='the second operand is v_ba^ij, obtained by transposing the first two bra indices')

    # --- Table II: a_uv^ij ------------------------------------------------
    c.add('a.vov_t1', 'a', 'SJS1988 Table II',
          'a_uv^ij = ... + v_ua^ij t_v^a', 'uaij,va->uvij',
          source_detail='definition of a_uv^ij')
    c.add('a.ovv_t1', 'a', 'SJS1988 Table II',
          'a_uv^ij = ... + v_av^ij t_u^a', 'avij,ua->uvij',
          source_detail='definition of a_uv^ij')
    c.add('a.vvoo_tau', 'a', 'SJS1988 Table II',
          'a_uv^ij = ... + v_ab^ij tau_uv^ab', 'abij,uvab->uvij',
          source_detail='definition of a_uv^ij')

    # --- Table II: b_ab^beta gamma ----------------------------------------
    c.add('b.vvvo_t1', 'b', 'SJS1988 Table II',
          'b_ab^beta gamma = ... - v_ab^beta i t_i^gamma',
          'abxi,iy->abxy', coefficient='-1',
          source_detail='definition of b_ab^beta gamma')
    c.add('b.vvov_t1', 'b', 'SJS1988 Table II',
          'b_ab^beta gamma = ... - v_ab^i gamma t_i^beta',
          'abiy,ix->abxy', coefficient='-1',
          source_detail='definition of b_ab^beta gamma')

    # --- Table II: g_u^i and g_a^beta -------------------------------------
    c.add('g_oo.fock_t1', 'g', 'SJS1988 Table II',
          'g_u^i = h_u^i + f_a^i t_u^a + ...', 'ai,ua->ui',
          source_detail='definition of g_u^i')
    c.add('g_oo.eri_direct', 'g', 'SJS1988 Table II',
          'g_u^i = ... + 2 v_ua^ij t_j^a', 'uaij,ja->ui',
          coefficient='+2', source_detail='definition of g_u^i')
    c.add('g_oo.eri_exchange', 'g', 'SJS1988 Table II',
          'g_u^i = ... - v_ua^ji t_j^a', 'uaji,ja->ui',
          coefficient='-1', source_detail='definition of g_u^i')
    c.add('g_vv.fock_t1', 'g', 'SJS1988 Table II',
          'g_a^beta = h_a^beta - f_a^i t_i^beta + ...', 'ai,ix->ax',
          coefficient='-1', source_detail='definition of g_a^beta')
    c.add('g_vv.eri_direct', 'g', 'SJS1988 Table II',
          'g_a^beta = ... + 2 v_ab^beta i t_i^b', 'abxi,ib->ax',
          coefficient='+2', source_detail='definition of g_a^beta')
    c.add('g_vv.eri_exchange', 'g', 'SJS1988 Table II',
          'g_a^beta = ... - v_ba^beta i t_i^b', 'baxi,ib->ax',
          coefficient='-1', source_detail='definition of g_a^beta')

    # --- Table II: j_ua^beta i --------------------------------------------
    c.add('j.ovoo_t1', 'j', 'SJS1988 Table II',
          'j_ua^beta i = ... - v_ua^ji t_j^beta', 'uaji,jx->uaxi',
          coefficient='-1', source_detail='definition of j_ua^beta i')
    c.add('j.vvvo_t1', 'j', 'SJS1988 Table II',
          'j_ua^beta i = ... + v_ba^beta i t_u^b', 'baxi,ub->uaxi',
          source_detail='definition of j_ua^beta i')
    c.add('k.ovoo_t1', 'k', 'SJS1988 Table II',
          'k_ua^i beta = ... - v_ua^ij t_j^beta', 'uaij,jx->uaix',
          coefficient='-1', source_detail='definition of k_ua^i beta')
    c.add('k.vvov_t1', 'k', 'SJS1988 Table II',
          'k_ua^i beta = ... + v_ba^i beta t_u^b', 'baix,ub->uaix',
          source_detail='definition of k_ua^i beta')

    c.add('k.construction', 'k', 'SJS1988 Table II',
          'k_ua^i beta = ... - v_ba^ij T_uj^b beta', 'baij,ujbx->uaix',
          coefficient='-1', source_detail='definition of k_ua^i beta, o3v3 construction',
          transform='one o3v3 k construction; k is also used by the two k products')

    # The o3v3 j/k pieces are one parenthesized (2j-k) formation.  The four
    # expanded pieces are aliases, not separate corpus rows.
    c.add('jk.summed', 'jk', 'SJS1988 Table II',
          '(2j-k)_ua^beta i = ... + (2v_ab^ij - v_ba^ij) '
          '(t_uj^beta b - 1/2 t_uj^b beta - t_u^b t_j^beta)',
          'abij,ujxb->uaxi', source_detail='definitions of j and k, grouped (2j-k)',
          transform='parenthesized sums formed first: V=2v_ab-v_ba, '
                    'M=t2^beta b - 1/2 t2^b beta - t1t1; one o3v3 contraction. '
                    'The four expanded j/k pieces are aliases, not separate cases.',
          aliases='abij,ujbx->uaxi|abij,ujxb->uaxi')

    # --- Table I: t1 residual ---------------------------------------------
    c.add('t1.fov_quadratic_transform', 't1', 'SJS1988 Table I',
          '-2 (f_i^alpha t_u^alpha) t_i^beta', 'ia,ua->iu',
          source_detail='Table I, line 1, term 2')
    c.add('t1.fov_quadratic_contract', 't1', 'SJS1988 Table I',
          '-2 (f_i^alpha t_u^alpha) t_i^beta', 'iu,ib->ub',
          coefficient='-2', source_detail='Table I, line 1, term 2')
    c.add('t1.hvv', 't1', 'SJS1988 Table I',
          '+ h_a^beta t_u^alpha', 'ax,ua->ux',
          source_detail='Table I, line 1, term 3')
    c.add('t1.hoo', 't1', 'SJS1988 Table I',
          '- h_u^i t_i^beta', 'ui,ix->ux', coefficient='-1',
          source_detail='Table I, line 1, term 4')
    c.add('t1.hvo_u2', 't1', 'SJS1988 Table I',
          '+ h_a^i (2 t_iu^alpha beta - t_ui^alpha beta + t_u^alpha t_i^beta)',
          'ai,iuax->ux', source_detail='Table I, line 1, term 5')
    c.add('t1.ovov_direct', 't1', 'SJS1988 Table I',
          '+ 2 v_au^i beta t_i^alpha', 'auix,ia->ux', coefficient='+2',
          source_detail='Table I, line 2, term 1')
    c.add('t1.ovov_exchange', 't1', 'SJS1988 Table I',
          '- v_ua^i beta t_i^alpha', 'uaix,ia->ux', coefficient='-1',
          source_detail='Table I, line 2, term 1')
    c.add('t1.ovvv_direct', 't1', 'SJS1988 Table I',
          '+ 2 v_ab^i beta tau_iu^ab', 'abix,iuab->ux', coefficient='+2',
          source_detail='Table I, line 2, term 2')
    c.add('t1.ovvv_exchange', 't1', 'SJS1988 Table I',
          '- v_ba^i beta tau_iu^ab', 'baix,iuab->ux', coefficient='-1',
          source_detail='Table I, line 2, term 2')
    c.add('t1.ooov_direct', 't1', 'SJS1988 Table I',
          '- 2 v_au^ij tau_ij^alpha beta', 'auij,ijax->ux',
          coefficient='-2', source_detail='Table I, line 2, term 3')
    c.add('t1.ooov_exchange', 't1', 'SJS1988 Table I',
          '+ v_ua^ij tau_ij^alpha beta', 'uaij,ijax->ux',
          source_detail='Table I, line 2, term 3')

    # --- Table II: t2 residual --------------------------------------------
    c.add('t2.oooo', 't2', 'SJS1988 Table II',
          '+ a_uv^ij tau_ij^beta gamma', 'uvij,ijxy->uvxy',
          source_detail='Table II, line 1, term 2')
    c.add('t2.gvv_t2', 't2', 'SJS1988 Table II',
          '+ g_a^beta t_uv^alpha gamma', 'ax,uvay->uvxy',
          source_detail='Table II, line 2, term 1')
    c.add('t2.goo_t2', 't2', 'SJS1988 Table II',
          '- g_u^i t_iv^beta gamma', 'ui,ivxy->uvxy', coefficient='-1',
          source_detail='Table II, line 2, term 2')
    c.add('t2.vovv_t1', 't2', 'SJS1988 Table II',
          '+ (v_ua^beta gamma) t_v^alpha', 'uaxy,va->uvxy',
          source_detail='Table II, line 2, term 3a')
    c.add('t2.vovv_t1t1_step1', 't2', 'SJS1988 Table II',
          '- (v_ua^i gamma t_i^beta) t_v^alpha, first step',
          'uaiy,ix->uaxy', source_detail='Table II, line 2, term 3b')
    c.add('t2.vovv_t1t1_step2', 't2', 'SJS1988 Table II',
          '- (v_ua^i gamma t_i^beta) t_v^alpha, second step',
          'uaxy,va->uvxy', coefficient='-1',
          source_detail='Table II, line 2, term 3b')
    c.add('t2.oovo_t1', 't2', 'SJS1988 Table II',
          '- (v_uv^beta i) t_i^gamma', 'uvxi,iy->uvxy',
          coefficient='-1', source_detail='Table II, line 2, term 4a')
    c.add('t2.ovvo_t1t1_step1', 't2', 'SJS1988 Table II',
          '- (v_ua^beta i t_v^alpha) t_i^gamma, first step',
          'uaxi,va->uvxi', source_detail='Table II, line 2, term 4b')
    c.add('t2.ovvo_t1t1_step2', 't2', 'SJS1988 Table II',
          '- (v_ua^beta i t_v^alpha) t_i^gamma, second step',
          'uvxi,iy->uvxy', coefficient='-1',
          source_detail='Table II, line 2, term 4b')
    c.add('t2.ring_jk', 't2', 'SJS1988 Table II',
          '+ 1/2 (2 j_ua^beta i - k_ua^i beta)(2 t_iv^alpha gamma - t_iv^gamma alpha)',
          'uaxi,ivay->uvxy', coefficient='+1/2',
          source_detail='Table II, line 3, term 1')
    c.add('t2.ring_k', 't2', 'SJS1988 Table II',
          '- 1/2 k_ua^i beta t_iv^gamma alpha '
          '- k_ua^i gamma t_iv^beta alpha', 'uaix,ivya->uvxy',
          coefficient='-1/2', source_detail='Table II, line 3, terms 2-3',
          transform='the second k product is the x<->y transpose of this '
                    'result (relative coefficient 2); one o3v3 contraction',
          aliases='uaiy,ivxa->uvxy')

    # --- Eq. (23): energy --------------------------------------------------
    c.add('energy.correlation', 'energy', 'SJS1988 Eq. (23)',
          '(2 v_ab^ij - v_ba^ij) tau_ij^ab', 'abij,ijab->',
          source_detail='correlation energy',
          transform='the ERI vertex is the antisymmetrized 2 v - v combination')
    c.add('energy.fock_t1', 'energy', 'SJS1988 Eq. (23)',
          '2 f_a^i t_i^a', 'ia,ia->', coefficient='+2',
          source_detail='Fock term')

    # --- Eqs. (27)-(33): optimized b*tau = S + A --------------------------
    c.add('b_tau.S', 'optimized', 'SJS1988 Eq. (30)',
          'S[R,Q] = sum_P bS[P,Q] tauS[R,P]; '
          'P=sym(a,b), Q=root(x,y), R=root(u,v)',
          'PQ,RP->RQ', source_detail='Eqs. (27)-(29), (31); packed pair indices',
          coefficient='+1', domain='P=a>=b; Q=x>y; R=u>v',
          packed='P=sym(a,b), Q=root(x,y), R=root(u,v)',
          packed_equation='bS[P,Q], tauS[R,P] -> S[R,Q]',
          transform='packed binary GEMM; only the root block is formed, then Eq. (31) expands S to the full tensor',
          aliases='abxy,uvab->uvxy',
          overrides={'P': 'vsym', 'Q': 'vroot', 'R': 'oroot'})
    c.add('b_tau.A', 'optimized', 'SJS1988 Eq. (32)',
          'A[R,Q] = sum_P bA[P,Q] tauA[R,P]; '
          'P=root(a,b), Q=root(x,y), R=root(u,v)',
          'PQ,RP->RQ', source_detail='Eqs. (27)-(29), (33); packed pair indices',
          coefficient='+1', domain='P=a>b; Q=x>y; R=u>v',
          packed='P=root(a,b), Q=root(x,y), R=root(u,v)',
          packed_equation='bA[P,Q], tauA[R,P] -> A[R,Q]',
          transform='packed binary GEMM; only the root block is formed, then Eq. (33) expands A to the full tensor',
          overrides={'P': 'vroot', 'Q': 'vroot', 'R': 'oroot'})

    equations = literal_equations(
        BASE / 'verify_paper_route.py',
        functions=('sjs_intermediates', 'sjs_literal'))
    assert_exact_coverage(
        c.cases, equations,
        extra_equations=('PQ,RP->RQ', 'PQ,RP->RQ'))
    c.write_csv(BASE / 'cases.csv')
    return c


def main():
    c = build()
    v = json.loads((BASE / 'validation.json').read_text())
    assert v['passed']
    text = f'''# Closed-shell RCCSD binary contraction corpus from Scuseria-Janssen-Schaefer (1988)

## Scope and provenance

This corpus transcribes the closed-shell CCSD energy and T1/T2 update of
G. E. Scuseria, C. L. Janssen, and H. F. Schaefer III,
*An efficient reformulation of the closed-shell coupled cluster single and double
excitation (CCSD) equations*, J. Chem. Phys. **89**, 7382-7387 (1988), DOI
`10.1063/1.455269`. The published article is linked at https://doi.org/10.1063/1.455269.

The paper has exactly **Table I** (t1 equation and its h intermediates) and
**Table II** (t2 equation and its a, b, g, j, k intermediates), plus Table III
(CISD, not used here) and Table IV (timings, not used here). There is no
"Table II-a", "Table II-b", etc. The `source` column therefore names only
`SJS1988 Table I`, `SJS1988 Table II`, or the relevant equation number; the
specific line or intermediate is in `source_detail`.

## Revision note (2026-11-09)

The earlier revision of this directory used invented source tags
(`TableII-a`, `TableII-b`, `TableII-j`, ...) and a PySCF
`W_voov`/`W_vovo` route, not the paper's route. This revision:

- names only `Table I`, `Table II`, and the equation numbers;
- transcribes the paper's `a`, `b`, `g`, `j`, `k` intermediates;
- adds the optimized `b tau = S + A` step of Eqs. (27)-(33) as packed
  pair-index binary GEMMs, with exact triangular shapes and the
  root-determined `u>v, beta>gamma, a>b` domains;
- records the subtle `j` index order: the `T` term has superscript
  `b beta`, while the following `t2` term has superscript `beta b` (the two
  are not the same tensor);
- removes the dense `t2.b_tau` reference row; only the packed `b_tau.S` /
  `b_tau.A` rows remain for that term, with the dense literal
  `abxy,uvab->uvxy` recorded in `also_equations` on `b_tau.S`;
- replaces the expanded j pieces with the parenthesized `(2j-k)` formation
  `jk.summed` (the j pieces are aliases), keeps the k construction as the
  separate `k.construction` row, and merges the two k products into one
  `t2.ring_k` contraction (the second is the `x<->y` transpose).

The transcription uses the paper's convention

```
v_pq^rs = <pq|rs> = (pr|qs),
```

so `v_ab^ij = (a i|b j)`; the code stores the ordinary chemists' ERI `(pq|rs)`
and obtains `v` by `v = (pq|rs).transpose(0,2,1,3)`. The full four-index MO
tensor is used; there is no auxiliary basis, RI/DF metric, or Cholesky factor.

## Indices and conventions

- `i,j,k,l,m,n`: occupied spatial orbitals, extent `o`.
- `u,v`: external occupied indices of the amplitude equations, extent `o`.
- `a,b,c,d,e,f,g`: virtual spatial orbitals, extent `v`.
- `x,y`: external virtual indices (the paper's `beta,gamma`), extent `v`.
- `tau_ij^ab = t_ij^ab + t_i^a t_j^b` (Eq. 24);
  `T_ij^ab = 1/2 t_ij^ab + t_i^a t_j^b` (Eq. 25).
- the permutation operator `P` of Eq. (26) acts as
  `P A = A_uv^beta gamma + A_vu^gamma beta`.

Superscripts are written in the order they appear in the paper: `beta` and
`gamma` are the external virtuals (the code's `x,y`), while a following Latin
letter is a dummy virtual. In particular the paper's `j` intermediate has
`T_uj` with superscript `b beta` but `t_uj` with superscript `beta b`; the two
orderings are not interchangeable.

The `macs` column is the factorized extent product using the packed-domain
shorthand (`vsym*vroot*oroot`, `vroot^2*oroot`, ...). `pair_extents` prints the
explicit per-index formulas and `macs_exact` their product:
`oroot = o(o-1)/2`, `osym = o(o+1)/2`, `vroot = v(v-1)/2`,
`vsym = v(v+1)/2`. `macs_ref` is the exact integer at `o=5, v=19`.

## What was derived

### Table I: t1 equation

```
f_u^beta
- 2 f_i^alpha t_i^beta t_u^alpha
+ h_a^beta t_u^alpha
- h_u^i t_i^beta
+ h_a^i (2 t_iu^alpha beta - t_ui^alpha beta + t_u^alpha t_i^beta)
+ (2 v_au^i beta - v_ua^i beta) t_i^alpha
+ (2 v_ab^i beta - v_ba^i beta) tau_iu^ab
- (2 v_au^ij - v_ua^ij) tau_ij^alpha beta = 0
```

with

```
h_u^i    = f_u^i    + (2 v_ab^ij - v_ba^ij) tau_uj^ab
h_a^beta = f_a^beta - (2 v_ab^ij - v_ab^ji) tau_ij^beta b
h_a^i    = f_a^i    + (2 v_ab^ij - v_ba^ij) t_j^b
```

### Table II: t2 equation

```
v_uv^beta gamma
+ a_uv^ij tau_ij^beta gamma
+ b_ab^beta gamma tau_uv^ab
+ P_uv^beta gamma {{
    g_a^beta t_uv^alpha gamma
    - g_u^i t_iv^beta gamma
    + (v_ua^beta gamma - v_ua^i gamma t_i^beta) t_v^alpha
    - (v_uv^beta i + v_ua^beta i t_v^alpha) t_i^gamma
    + 1/2 (2 j_ua^beta i - k_ua^i beta)(2 t_iv^alpha gamma - t_iv^gamma alpha)
    - 1/2 k_ua^i beta t_iv^gamma alpha
    - k_ua^i gamma t_iv^beta alpha
}} = 0
```

with

```
a_uv^ij = v_uv^ij + v_ua^ij t_v^a + v_av^ij t_u^a + v_ab^ij tau_uv^ab
b_ab^beta gamma = v_ab^beta gamma - v_ab^beta i t_i^gamma - v_ab^i gamma t_i^beta
g_u^i = h_u^i + f_a^i t_u^a + (2 v_ua^ij - v_ua^ji) t_j^a
g_a^beta = h_a^beta - f_a^i t_i^beta + (2 v_ab^beta i - v_ba^beta i) t_i^b
j_ua^beta i = v_ua^beta i - v_ua^ji t_j^beta + v_ba^beta i t_u^b
              - v_ab^ij T_uj^b beta + 1/2 (2 v_ab^ij - v_ba^ij) t_uj^beta b
k_ua^i beta = v_ua^i beta - v_ua^ij t_j^beta + v_ba^i beta t_u^b
              - v_ba^ij T_uj^b beta
```

### Parenthesized (2j-k) formation

The four o^3v^3 pieces in the j/k definitions are not independent. The
parenthesized same-index sums are formed first:

```
(2j-k)_o3v3 = (2v_ab^ij - v_ba^ij)
              [ t_uj^beta b - 1/2 t_uj^b beta - t_u^b t_j^beta ]
```

The bracket `M = t2^beta b - 1/2 t2^b beta - t1t1` and the ERI vertex
`V = 2v_ab - v_ba` are summed intermediates. The `jk.summed` row is the one
contraction `V M -> (2j-k)`; the expanded j pieces are aliases on that row.
The k construction is a separate `o^3v^3` row (`k.construction`). The two k
products are one contraction (`t2.ring_k`): the second product is the `x<->y`
transpose of the first result, so no second `o^3v^3` is needed. Thus:
`jk.summed` + `k.construction` + `t2.ring_jk` + `t2.ring_k` = four `o^3v^3`,
matching the paper's `4 o^3 v^3`.

### The optimized n^6 step (Eqs. 27-33)

The paper's most demanding term is `b_ab^beta gamma tau_uv^ab`, formally
`o^2 v^4`. Its dense literal form is `abxy,uvab->uvxy`, recorded in
`also_equations` on `b_tau.S`. The paper
does **not** implement it that way. It defines

```
b_ab^beta gamma(+-) = 1/2 (b_ab^beta gamma +- b_ba^beta gamma)      (27)
tau_uv^ab(+-)       = 1/2 (tau_uv^ab +- tau_vu^ab)                  (28)
```

and uses

```
b tau = (b+ + b-)(tau+ + tau-) = b+ tau+ + b- tau-,
b_ab^beta gamma tau_uv^ab = S_uv^beta gamma + A_uv^beta gamma,       (29)

S_uv^beta gamma = 2 sum_{{a>b}} b_ab^beta gamma(+) tau_uv^ab(+)
                  + sum_a b_aa^beta gamma(+) tau_uv^aa(+)            (30)
A_uv^beta gamma = 2 sum_{{a>b}} b_ab^beta gamma(-) tau_uv^ab(-).     (32)
```

`S` is symmetric and `A` is skew under either pair swap:

```
S_uv^beta gamma = S_vu^beta gamma = S_uv^gamma beta = S_vu^gamma beta  (31)
A_uv^beta gamma = -A_vu^beta gamma = -A_uv^gamma beta = A_vu^gamma beta (33)
```

The cross terms in `(b+ + b-)(tau+ + tau-)` vanish because `b+` is symmetric
and `b-` antisymmetric in `a,b` (and likewise for `tau`), so Eq. (29) is exact.
Eq. (29) itself is an elementwise sum, not a contraction; its two binary
contractions are the `b_tau.S` and `b_tau.A` rows below, and the assembly is
recorded in their `source_detail` / `transform` metadata.

### Packed pair-index form of S and A

The S/A contractions are not written on the full four-index tensors. They are
packed binary GEMMs:

```
oroot = o(o-1)/2   (u>v)
osym  = o(o+1)/2   (u>=v)
vroot = v(v-1)/2   (x>y or a>b)
vsym  = v(v+1)/2   (a>=b)

S: bS[P,Q], tauS[R,P] -> S[R,Q]
   P = sym(a,b)    extent v(v+1)/2
   Q = root(x,y)   extent v(v-1)/2
   R = root(u,v)   extent o(o-1)/2

A: bA[P,Q], tauA[R,P] -> A[R,Q]
   P = root(a,b)   extent v(v-1)/2
   Q = root(x,y)   extent v(v-1)/2
   R = root(u,v)   extent o(o-1)/2
```

The weights of Eq. (30) (`w=2` for `a>b`, `w=1` for `a=b`, with `sqrt(w)`
folded into both `bS` and `tauS`) and the factor 2 of Eq. (32) (a `sqrt(2)`
factor in both `bA` and `tauA`) make these plain GEMMs on triangular indices.
At `o=5, v=19`:

```
S: 10 x 190 x 171 = 324900 MACs
A: 10 x 171 x 171 = 292410 MACs
full b tau: 25 x 19^4 = 3258025 MACs
```

The dense literal `abxy,uvab->uvxy` is recorded in `also_equations` on
`b_tau.S`; the packed rows are the corpus rows.

The implementation consequence is the **root-determined step**:

- `S` and `A` are evaluated only for `u>v`, `beta>gamma`, and `a>b`, and are
  stored on the packed pair indices above. Asymptotically each is
  `1/8 o^2 v^4`; together the `b tau` term costs `1/4 o^2 v^4` instead of
  `o^2 v^4`. The packed shapes give the exact integer count at each `(o,v)`.
  Diagonal external pairs (`u=v` or `beta=gamma`) are `O(n^5)` edge cases and
  are filled directly with the same formulas; they do not affect the leading
  `n^6` count.
- The full `S` and `A` tensors are reconstructed from the root values with the
  symmetries (31) and (33), then Eq. (29) gives the full `b tau`.
- More generally, the paper states that terms outside the permutation operator
  need only be evaluated for the compound root `u beta > v gamma`; the rest of
  the t2 residual follows from
  `R2_uv^beta gamma = R2_vu^gamma beta`. The verifier checks this root
  assembly as well.
- The paper's final count is `1/4 o^2 v^4 + 4 o^3 v^3 + 10 o^4 v^2` FPO per
  iteration (the `1/2 o^2 v^4` printed before the S/A reduction becomes `1/4`).
  The dense literal form is recorded on `b_tau.S`; the two
  `b_tau.S` / `b_tau.A` rows are the actual optimized step.
- The `jk.summed` row is the parenthesized `(2j-k)` formation; the k
  construction is the separate `k.construction` row; the two k products are
  one `t2.ring_k` contraction because the second is the `x<->y` transpose of
  the first. With `t2.ring_jk`, this gives the paper's `4 o^3 v^3`.
- The paper also remarks that the `a tau` and `v tau` terms can be reduced by
  a factor of 2 "in a similar way", but it does not print the corresponding
  S/A formulas. This corpus implements the explicitly derived Eq. (29) step
  and keeps `t2.oooo` / `a.vvoo_tau` as the literal `a tau` contractions; the
  further `a tau` half-reduction is left as an explicit open refinement rather
  than being invented.

## Corpus

Three terms are ternary in the paper's printed form: the
`f_i^alpha t_i^beta t_u^alpha` term in Table I and the two `v t t` terms
inside the `P` bracket of Table II. They are lowered through the one-body
intermediates `fov_t1`, `vovv_t1`, and `ovvo_t1`; the `*_step1` / `*_step2`
rows are the two binary contractions of each, and their product is exactly the
paper term. The corpus therefore remains strictly binary without changing the
equations.

The `Bare binary` column shows the readable packed equation for the packed
rows; `cases.csv` keeps both that (`packed_equation`) and the single-letter
executable `equation` (`PQ,RP->RQ`) with the `index_domains` mapping. The
`Pair extents` and `Exact MACs` columns spell out the `+1`/`-1` choice for
each pair index; `Ref. MACs` is the exact integer count at `o=5, v=19`.

{c.markdown_table()}

## Numerical verification

`verify_paper_route.py` evaluates the literal Table I/II route and the
optimized Eqs. (27)-(33) route on H2O/cc-pVDZ with conventional four-index
RHF MO ERIs. PySCF {v['pyscf']} `rintermediates` is the independent reference;
PySCF certifies the transcription but does not select contractions.

- Literal SJS vs PySCF: T1 {v['literal_vs_pyscf_t1']:.3e},
  T2 {v['literal_vs_pyscf_t2']:.3e},
  energy {v['literal_vs_pyscf_energy']:.3e} hartree.
- Optimized S/A vs literal: T2 {v['optimized_vs_literal_t2']:.3e}.
- Root-assembled vs literal: T2 {v['root_vs_literal_t2']:.3e}.
- `b tau` S/A vs direct: {v['b_tau_sa_vs_direct']:.3e}.
- Grouped `(2j-k)` vs the expanded j/k pieces: {v['grouped_jk_vs_literal']:.3e}.
- Second k product vs the `x<->y` transpose of the first: {v['ring_k_transpose']:.3e}.
- Packed S vs full root block: {v['packed_S_vs_full_root']:.3e}.
- Packed A vs full root block: {v['packed_A_vs_full_root']:.3e}.
- Packed S+A vs direct `b tau` root: {v['packed_btau_vs_direct_root']:.3e}.
- Converged energy error: {v['converged_energy_absdiff']:.3e} hartree.
- Converged residual T1/T2 norms:
  {v['converged_residual_t1_maxdiff']:.3e} /
  {v['converged_residual_t2_maxdiff']:.3e}.
- Passed: `{v['passed']}`.

`build_corpus.py` checks exact literal-einsum coverage between `cases.csv` and
the verified `sjs_intermediates` / `sjs_literal` functions; the two packed
rows are declared separately as Eqs. (30) and (32). No benchmark timing was run.
'''
    (BASE / 'CORPUS.md').write_text(text)
    print(f'Wrote {len(c.cases)} SJS-1988 cases')


if __name__ == '__main__':
    main()
