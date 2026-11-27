# Closed-shell RCCSD binary contraction corpus from Scuseria-Janssen-Schaefer (1988)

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
+ P_uv^beta gamma {
    g_a^beta t_uv^alpha gamma
    - g_u^i t_iv^beta gamma
    + (v_ua^beta gamma - v_ua^i gamma t_i^beta) t_v^alpha
    - (v_uv^beta i + v_ua^beta i t_v^alpha) t_i^gamma
    + 1/2 (2 j_ua^beta i - k_ua^i beta)(2 t_iv^alpha gamma - t_iv^gamma alpha)
    - 1/2 k_ua^i beta t_iv^gamma alpha
    - k_ua^i gamma t_iv^beta alpha
} = 0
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

S_uv^beta gamma = 2 sum_{a>b} b_ab^beta gamma(+) tau_uv^ab(+)
                  + sum_a b_aa^beta gamma(+) tau_uv^aa(+)            (30)
A_uv^beta gamma = 2 sum_{a>b} b_ab^beta gamma(-) tau_uv^ab(-).     (32)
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

| Seq | Case | Stage | Source | Bare binary | Pair extents | Exact MACs | Ref. MACs | Coeff. |
|---:|---|---|---|---|---|---|---:|---:|
| 1 | `b_tau.A` | optimized | SJS1988 Eq. (32)<br>*Eqs. (27)-(29), (33); packed pair indices* | `bA[P,Q], tauA[R,P] -> A[R,Q]` | P=v(v-1)/2, Q=v(v-1)/2, R=o(o-1)/2 | `(v(v-1)/2)^2*(o(o-1)/2)` | `292410` | +1 |
| 2 | `b_tau.S` | optimized | SJS1988 Eq. (30)<br>*Eqs. (27)-(29), (31); packed pair indices* | `bS[P,Q], tauS[R,P] -> S[R,Q]` | P=v(v+1)/2, Q=v(v-1)/2, R=o(o-1)/2 | `(v(v+1)/2)*(v(v-1)/2)*(o(o-1)/2)` | `324900` | +1 |
| 3 | `jk.summed` | jk | SJS1988 Table II<br>*definitions of j and k, grouped (2j-k)* | `abij,ujxb->uaxi` | — | `o^3*v^3` | `857375` | +1 |
| 4 | `k.construction` | k | SJS1988 Table II<br>*definition of k_ua^i beta, o3v3 construction* | `baij,ujbx->uaix` | — | `o^3*v^3` | `857375` | -1 |
| 5 | `t2.ring_jk` | t2 | SJS1988 Table II<br>*Table II, line 3, term 1* | `uaxi,ivay->uvxy` | — | `o^3*v^3` | `857375` | +1/2 |
| 6 | `t2.ring_k` | t2 | SJS1988 Table II<br>*Table II, line 3, terms 2-3* | `uaix,ivya->uvxy` | — | `o^3*v^3` | `857375` | -1/2 |
| 7 | `a.vvoo_tau` | a | SJS1988 Table II<br>*definition of a_uv^ij* | `abij,uvab->uvij` | — | `o^4*v^2` | `225625` | +1 |
| 8 | `t2.oooo` | t2 | SJS1988 Table II<br>*Table II, line 1, term 2* | `uvij,ijxy->uvxy` | — | `o^4*v^2` | `225625` | +1 |
| 9 | `b.vvov_t1` | b | SJS1988 Table II<br>*definition of b_ab^beta gamma* | `abiy,ix->abxy` | — | `o*v^4` | `651605` | -1 |
| 10 | `b.vvvo_t1` | b | SJS1988 Table II<br>*definition of b_ab^beta gamma* | `abxi,iy->abxy` | — | `o*v^4` | `651605` | -1 |
| 11 | `h_vv.tau_direct` | h | SJS1988 Table I<br>*definition of h_a^beta* | `abij,ijxb->ax` | — | `o^2*v^3` | `171475` | -2 |
| 12 | `h_vv.tau_exchange` | h | SJS1988 Table I<br>*definition of h_a^beta* | `abij,ijxb->ax` | — | `o^2*v^3` | `171475` | +1 |
| 13 | `j.vvvo_t1` | j | SJS1988 Table II<br>*definition of j_ua^beta i* | `baxi,ub->uaxi` | — | `o^2*v^3` | `171475` | +1 |
| 14 | `k.vvov_t1` | k | SJS1988 Table II<br>*definition of k_ua^i beta* | `baix,ub->uaix` | — | `o^2*v^3` | `171475` | +1 |
| 15 | `t1.ovvv_direct` | t1 | SJS1988 Table I<br>*Table I, line 2, term 2* | `abix,iuab->ux` | — | `o^2*v^3` | `171475` | +2 |
| 16 | `t1.ovvv_exchange` | t1 | SJS1988 Table I<br>*Table I, line 2, term 2* | `baix,iuab->ux` | — | `o^2*v^3` | `171475` | -1 |
| 17 | `t2.gvv_t2` | t2 | SJS1988 Table II<br>*Table II, line 2, term 1* | `ax,uvay->uvxy` | — | `o^2*v^3` | `171475` | +1 |
| 18 | `t2.vovv_t1` | t2 | SJS1988 Table II<br>*Table II, line 2, term 3a* | `uaxy,va->uvxy` | — | `o^2*v^3` | `171475` | +1 |
| 19 | `t2.vovv_t1t1_step1` | t2 | SJS1988 Table II<br>*Table II, line 2, term 3b* | `uaiy,ix->uaxy` | — | `o^2*v^3` | `171475` | +1 |
| 20 | `t2.vovv_t1t1_step2` | t2 | SJS1988 Table II<br>*Table II, line 2, term 3b* | `uaxy,va->uvxy` | — | `o^2*v^3` | `171475` | -1 |
| 21 | `h_oo.tau_direct` | h | SJS1988 Table I<br>*definition of h_u^i* | `abij,ujab->ui` | — | `o^3*v^2` | `45125` | +2 |
| 22 | `h_oo.tau_exchange` | h | SJS1988 Table I<br>*definition of h_u^i* | `abij,ujab->ui` | — | `o^3*v^2` | `45125` | -1 |
| 23 | `j.ovoo_t1` | j | SJS1988 Table II<br>*definition of j_ua^beta i* | `uaji,jx->uaxi` | — | `o^3*v^2` | `45125` | -1 |
| 24 | `k.ovoo_t1` | k | SJS1988 Table II<br>*definition of k_ua^i beta* | `uaij,jx->uaix` | — | `o^3*v^2` | `45125` | -1 |
| 25 | `t1.ooov_direct` | t1 | SJS1988 Table I<br>*Table I, line 2, term 3* | `auij,ijax->ux` | — | `o^3*v^2` | `45125` | -2 |
| 26 | `t1.ooov_exchange` | t1 | SJS1988 Table I<br>*Table I, line 2, term 3* | `uaij,ijax->ux` | — | `o^3*v^2` | `45125` | +1 |
| 27 | `t2.goo_t2` | t2 | SJS1988 Table II<br>*Table II, line 2, term 2* | `ui,ivxy->uvxy` | — | `o^3*v^2` | `45125` | -1 |
| 28 | `t2.oovo_t1` | t2 | SJS1988 Table II<br>*Table II, line 2, term 4a* | `uvxi,iy->uvxy` | — | `o^3*v^2` | `45125` | -1 |
| 29 | `t2.ovvo_t1t1_step1` | t2 | SJS1988 Table II<br>*Table II, line 2, term 4b* | `uaxi,va->uvxi` | — | `o^3*v^2` | `45125` | +1 |
| 30 | `t2.ovvo_t1t1_step2` | t2 | SJS1988 Table II<br>*Table II, line 2, term 4b* | `uvxi,iy->uvxy` | — | `o^3*v^2` | `45125` | -1 |
| 31 | `a.ovv_t1` | a | SJS1988 Table II<br>*definition of a_uv^ij* | `avij,ua->uvij` | — | `o^4*v` | `11875` | +1 |
| 32 | `a.vov_t1` | a | SJS1988 Table II<br>*definition of a_uv^ij* | `uaij,va->uvij` | — | `o^4*v` | `11875` | +1 |
| 33 | `g_vv.eri_direct` | g | SJS1988 Table II<br>*definition of g_a^beta* | `abxi,ib->ax` | — | `o*v^3` | `34295` | +2 |
| 34 | `g_vv.eri_exchange` | g | SJS1988 Table II<br>*definition of g_a^beta* | `baxi,ib->ax` | — | `o*v^3` | `34295` | -1 |
| 35 | `energy.correlation` | energy | SJS1988 Eq. (23)<br>*correlation energy* | `abij,ijab->` | — | `o^2*v^2` | `9025` | +1 |
| 36 | `h_vo.t1_direct` | h | SJS1988 Table I<br>*definition of h_a^i* | `abij,jb->ai` | — | `o^2*v^2` | `9025` | +2 |
| 37 | `h_vo.t1_exchange` | h | SJS1988 Table I<br>*definition of h_a^i* | `abij,jb->ai` | — | `o^2*v^2` | `9025` | -1 |
| 38 | `t1.hvo_u2` | t1 | SJS1988 Table I<br>*Table I, line 1, term 5* | `ai,iuax->ux` | — | `o^2*v^2` | `9025` | +1 |
| 39 | `t1.ovov_direct` | t1 | SJS1988 Table I<br>*Table I, line 2, term 1* | `auix,ia->ux` | — | `o^2*v^2` | `9025` | +2 |
| 40 | `t1.ovov_exchange` | t1 | SJS1988 Table I<br>*Table I, line 2, term 1* | `uaix,ia->ux` | — | `o^2*v^2` | `9025` | -1 |
| 41 | `tau.outer` | tau | SJS1988 Eq. (24)<br>*definition of tau* | `ia,jb->ijab` | — | `o^2*v^2` | `9025` | +1 |
| 42 | `g_oo.eri_direct` | g | SJS1988 Table II<br>*definition of g_u^i* | `uaij,ja->ui` | — | `o^3*v` | `2375` | +2 |
| 43 | `g_oo.eri_exchange` | g | SJS1988 Table II<br>*definition of g_u^i* | `uaji,ja->ui` | — | `o^3*v` | `2375` | -1 |
| 44 | `g_vv.fock_t1` | g | SJS1988 Table II<br>*definition of g_a^beta* | `ai,ix->ax` | — | `o*v^2` | `1805` | -1 |
| 45 | `t1.hvv` | t1 | SJS1988 Table I<br>*Table I, line 1, term 3* | `ax,ua->ux` | — | `o*v^2` | `1805` | +1 |
| 46 | `g_oo.fock_t1` | g | SJS1988 Table II<br>*definition of g_u^i* | `ai,ua->ui` | — | `o^2*v` | `475` | +1 |
| 47 | `t1.fov_quadratic_contract` | t1 | SJS1988 Table I<br>*Table I, line 1, term 2* | `iu,ib->ub` | — | `o^2*v` | `475` | -2 |
| 48 | `t1.fov_quadratic_transform` | t1 | SJS1988 Table I<br>*Table I, line 1, term 2* | `ia,ua->iu` | — | `o^2*v` | `475` | +1 |
| 49 | `t1.hoo` | t1 | SJS1988 Table I<br>*Table I, line 1, term 4* | `ui,ix->ux` | — | `o^2*v` | `475` | -1 |
| 50 | `energy.fock_t1` | energy | SJS1988 Eq. (23)<br>*Fock term* | `ia,ia->` | — | `o*v` | `95` | +2 |

## Numerical verification

`verify_paper_route.py` evaluates the literal Table I/II route and the
optimized Eqs. (27)-(33) route on H2O/cc-pVDZ with conventional four-index
RHF MO ERIs. PySCF 2.14.0 `rintermediates` is the independent reference;
PySCF certifies the transcription but does not select contractions.

- Literal SJS vs PySCF: T1 3.248e-16,
  T2 1.305e-15,
  energy 4.337e-17 hartree.
- Optimized S/A vs literal: T2 6.488e-16.
- Root-assembled vs literal: T2 6.592e-16.
- `b tau` S/A vs direct: 6.484e-16.
- Grouped `(2j-k)` vs the expanded j/k pieces: 9.107e-18.
- Second k product vs the `x<->y` transpose of the first: 0.000e+00.
- Packed S vs full root block: 6.939e-18.
- Packed A vs full root block: 5.204e-18.
- Packed S+A vs direct `b tau` root: 4.163e-17.
- Converged energy error: 8.327e-17 hartree.
- Converged residual T1/T2 norms:
  8.677e-08 /
  9.460e-10.
- Passed: `True`.

`build_corpus.py` checks exact literal-einsum coverage between `cases.csv` and
the verified `sjs_intermediates` / `sjs_literal` functions; the two packed
rows are declared separately as Eqs. (30) and (32). No benchmark timing was run.
