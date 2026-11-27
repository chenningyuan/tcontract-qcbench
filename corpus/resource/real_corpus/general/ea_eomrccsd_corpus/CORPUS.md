# Conventional non-DF EOM-EA-CCSD binary contraction corpus

## Scope and provenance

This corpus contains 13 binary contractions for the closed-shell right
EOM-EA-CCSD sigma1/sigma2 application. The direct source is the non-DF paper:

M. Nooijen and R. J. Bartlett, *Equation of motion coupled cluster method for
electron attachment*, J. Chem. Phys. 102, 3629-3647 (1995), DOI
[10.1063/1.468592](https://doi.org/10.1063/1.468592), Eqs. (37)-(38).
The DOI link is the canonical source; no local PDF is required.

Eqs. (37)-(38) are the closed-shell spatial-orbital right-hand sigma equations.
The intermediates `U` and `W` are the one- and two-body matrix elements of the
similarity-transformed Hamiltonian (Eqs. 26 and 35 of the paper); they are
inputs to this corpus, not rebuilt here. All retained contractions use
conventional four-index ERIs. No auxiliary index, RI/DF metric, or CD factor is
used.

The earlier 11-case set was the RI/DF Epifanovsky et al. (2013) Eq. (39) route.
That is a different, spin-orbital equation set and is not the source of this
non-DF corpus. The present derivation has 13 contractions, spatial indices
(`o=5`, `v=19` at the test geometry), and the direct/exchange coefficients
`2` and `-1` printed in Eqs. (37)-(38).

## Indices and tensor conventions

- `i,j,k,l,m,n`: occupied spatial orbitals, extent `o=5` at the test geometry.
- `a,b,c,d`: virtual spatial orbitals, extent `v=19`.
- `r^a` and `r_j^ab`: 1-particle and 1-hole-2-particle right amplitudes;
  `r_j^ab` is symmetric in `a,b`.
- `U_ac` is the virtual-virtual block, `U_l^d` the occupied-virtual block,
  `U_bd` the virtual-virtual block, and `U_lj` the occupied-occupied block.
  The paper prints `U_ld` in Eq. (37); the second index is the virtual index
  `d` of `s_l^ad`, so this is the occupied-virtual block `U_l^d` (PySCF `Fov`).
- `W_alcd`, `W_abcj`, `W_lbdj`, `W_alcj`, `W_bljc`, `W_abcd`, `W_klcd` are
  effective two-body matrix elements.
- Parenthesized direct/exchange combinations are summed before contraction:

  ```
  A_alcd = 2 W_alcd - W_aldc
  A_lbdj = 2 W_lbdj - W_bldj
  A_klcd = 2 W_klcd - W_kldc
  B_lad  = 2 r_l^ad - r_l^da
  ```

  Each parenthesized group is one binary contraction, not separate direct and
  exchange rows.
- `T3_k = sum_lcd (2 W_klcd - W_kldc) r_l^cd`.

## Derivation

Nooijen-Bartlett Eq. (37), closed-shell spatial sigma1:

```
(H S)^a = sum_c U_ac s^c
        + sum_{l,d} U_l^d (2 s_l^ad - s_l^da)
        + sum_{c,d,l} s_l^cd (2 W_alcd - W_aldc)
```

Nooijen-Bartlett Eq. (38), closed-shell spatial sigma2:

```
(H S)_j^ab = sum_c W_abcj s^c
           + sum_c U_ac s_j^cb
           + sum_d U_bd s_j^ad
           - sum_l U_lj s_l^ab
           + sum_{l,d} (2 W_lbdj - W_bldj) s_l^ad
           - sum_{c,l} W_alcj s_l^cb
           - sum_{c,l} W_bljc s_l^ca
           + sum_{c,d} W_abcd s_j^cd
           - sum_k [sum_{l,c,d} (2 W_klcd - W_kldc) s_l^cd] t_kj^ab
```

The 13 binaries are the three Eq. (37) terms, the nine Eq. (38) terms, and
the split of the last Eq. (38) bracket into the `T3.response` intermediate and
its `sigma2.t3` contraction.

## Scaling and ordering

MACs are the product of the distinct spatial index extents in each bare binary.
The largest case is `sigma2.w_abcd` at `o*v^4`; the three `o^2*v^3` W terms
follow. EOM-EA is O(N^5), not O(N^6). No auxiliary index occurs in any retained
case.

Stage census: 1 response case, 3 sigma1 cases, and 9 sigma2 cases.

## Full corpus, largest formal scaling to smallest

| Seq | Case | Source | Equation | MACs | Coeff. | Paper term |
|---:|---|---|---|---|---:|---|
| 1 | `sigma2.w_abcd` | NB1995(38) | `abcd,jcd->jab` | `o*v^4` | +1 | `+ sum_cd W_abcd s_j^cd` |
| 2 | `sigma2.w_alcj` | NB1995(38) | `lajc,lcb->jab` | `o^2*v^3` | -1 | `- sum_cl W_alcj s_l^cb` |
| 3 | `sigma2.w_bljc` | NB1995(38) | `lbcj,lca->jab` | `o^2*v^3` | -1 | `- sum_cl W_bljc s_l^ca` |
| 4 | `sigma2.w_lbdj` | NB1995(38) | `lbdj,lad->jab` | `o^2*v^3` | +1 | `+ sum_ld (2 W_lbdj - W_bldj) s_l^ad` |
| 5 | `sigma1.w_alcd` | NB1995(37) | `alcd,lcd->a` | `o*v^3` | +1 | `+ sum_cdl (2 W_alcd - W_aldc) s_l^cd` |
| 6 | `sigma2.u_ac` | NB1995(38) | `ac,jcb->jab` | `o*v^3` | +1 | `+ sum_c U_ac s_j^cb` |
| 7 | `sigma2.u_bd` | NB1995(38) | `bd,jad->jab` | `o*v^3` | +1 | `+ sum_d U_bd s_j^ad` |
| 8 | `sigma2.w_abcj` | NB1995(38) | `abcj,c->jab` | `o*v^3` | +1 | `+ sum_c W_abcj s^c` |
| 9 | `T3.response` | NB1995(38) | `klcd,lcd->k` | `o^2*v^2` | +1 | `T3_k = sum_lcd (2 W_klcd - W_kldc) s_l^cd` |
| 10 | `sigma2.t3` | NB1995(38) | `k,kjab->jab` | `o^2*v^2` | -1 | `- sum_k T3_k t_kj^ab` |
| 11 | `sigma2.u_lj` | NB1995(38) | `lj,lab->jab` | `o^2*v^2` | -1 | `- sum_l U_lj s_l^ab` |
| 12 | `sigma1.u_ld` | NB1995(37) | `ld,lad->a` | `o*v^2` | +1 | `+ sum_ld U_l^d (2 s_l^ad - s_l^da)` |
| 13 | `sigma1.u_ac` | NB1995(37) | `ac,c->a` | `v^2` | +1 | `+ sum_c U_ac s^c` |

Per-operand domains, shapes, summed indices, coefficients, transformations, and
exact MAC exponents are in `cases.csv`.

## Verification

The verifier uses H2O/cc-pVDZ with **conventional four-index ERIs**:
`scf.RHF` -> `ccsd.RCCSD` -> `cc.ao2mo()` -> `eom_rccsd.EOMEA`. It constructs
the paper's Eq. (37)-(38) sigma contractions from the same spatial `imds` and
compares them with PySCF's `EOMEA.matvec` on deterministic symmetric response
amplitudes. No DF integrals, RI factors, or auxiliary indices are used.

- Full sigma1/sigma2 errors: `5.551e-17` / `4.441e-16`.
- 1-particle-only sigma1/sigma2 errors: `0.000e+00` / `0.000e+00`.
- 1-hole-2-particle-only sigma1/sigma2 errors: `0.000e+00` / `4.441e-16`.
- Passed: `True`.

`validation.json` records `retained_binary_ri_required: false` and
`verification_fixture_uses_df: false`. `build_corpus.py` checks exact two-input
coverage against the 13 `paper_sigma` einsums. No performance benchmark was run.
