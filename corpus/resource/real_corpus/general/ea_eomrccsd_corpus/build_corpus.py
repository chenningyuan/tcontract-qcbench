#!/usr/bin/env python3
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE.parent / '_common'))
from binary_case import Corpus, assert_exact_coverage, literal_equations


def build():
    c = Corpus({**{x: 'o' for x in 'ijklmn'},
                **{x: 'v' for x in 'abcdef'}})

    # --- Nooijen-Bartlett Eq. (37): sigma1 --------------------------------
    c.add('sigma1.u_ac', 'sigma1', 'NB1995(37)',
          '+ sum_c U_ac s^c', 'ac,c->a',
          transform='A = U_ac (PySCF Lvv)')
    c.add('sigma1.u_ld', 'sigma1', 'NB1995(37)',
          '+ sum_ld U_l^d (2 s_l^ad - s_l^da)', 'ld,lad->a',
          transform='A = U_l^d (Fov); B = 2 r2[l,a,d] - r2[l,d,a]')
    c.add('sigma1.w_alcd', 'sigma1', 'NB1995(37)',
          '+ sum_cdl (2 W_alcd - W_aldc) s_l^cd', 'alcd,lcd->a',
          transform='A = 2 Wvovv[a,l,c,d] - Wvovv[a,l,d,c]')

    # --- Nooijen-Bartlett Eq. (38): sigma2 --------------------------------
    c.add('sigma2.w_abcj', 'sigma2', 'NB1995(38)',
          '+ sum_c W_abcj s^c', 'abcj,c->jab',
          transform='A = Wvvvo[a,b,c,j]')
    c.add('sigma2.u_ac', 'sigma2', 'NB1995(38)',
          '+ sum_c U_ac s_j^cb', 'ac,jcb->jab',
          transform='A = U_ac (Lvv)')
    c.add('sigma2.u_bd', 'sigma2', 'NB1995(38)',
          '+ sum_d U_bd s_j^ad', 'bd,jad->jab',
          transform='A = U_bd (Lvv)')
    c.add('sigma2.u_lj', 'sigma2', 'NB1995(38)',
          '- sum_l U_lj s_l^ab', 'lj,lab->jab', coefficient='-1',
          transform='A = U_lj (Loo)')
    c.add('sigma2.w_lbdj', 'sigma2', 'NB1995(38)',
          '+ sum_ld (2 W_lbdj - W_bldj) s_l^ad', 'lbdj,lad->jab',
          transform='A = 2 Wovvo[l,b,d,j] - '
                    'Wovov.transpose(0,1,3,2)[l,b,d,j]')
    c.add('sigma2.w_alcj', 'sigma2', 'NB1995(38)',
          '- sum_cl W_alcj s_l^cb', 'lajc,lcb->jab', coefficient='-1',
          transform='A = Wovov[l,a,j,c]')
    c.add('sigma2.w_bljc', 'sigma2', 'NB1995(38)',
          '- sum_cl W_bljc s_l^ca', 'lbcj,lca->jab', coefficient='-1',
          transform='A = Wovvo[l,b,c,j]')
    c.add('sigma2.w_abcd', 'sigma2', 'NB1995(38)',
          '+ sum_cd W_abcd s_j^cd', 'abcd,jcd->jab',
          transform='A = Wvvvv[a,b,c,d]')

    # --- T3 response intermediate and its sigma2 contraction --------------
    c.add('T3.response', 'response', 'NB1995(38)',
          'T3_k = sum_lcd (2 W_klcd - W_kldc) s_l^cd', 'klcd,lcd->k',
          transform='A = 2 Woovv[k,l,c,d] - Woovv[k,l,d,c]')
    c.add('sigma2.t3', 'sigma2', 'NB1995(38)',
          '- sum_k T3_k t_kj^ab', 'k,kjab->jab', coefficient='-1',
          transform='A = T3_k; B = t_kj^ab')

    equations = literal_equations(BASE / 'verify_paper_route.py',
                                  functions=('paper_sigma',))
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c, equations


if __name__ == '__main__':
    corpus, equations = build()
    print(f'Wrote {len(corpus.cases)} non-DF EOM-EA cases '
          f'covering {len(equations)} calls')
