#!/usr/bin/env python3
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE.parent / '_common'))
from binary_case import Corpus, assert_exact_coverage, literal_equations


def build():
    c = Corpus({**{x: 'o' for x in 'ij'},
                **{x: 'v' for x in 'ab'},
                'P': 'naux'})

    c.add('J.fit', 'J', 'Neese2002(Eq.23)',
          'g_P = sum_jb (P|jb) Q_jb',
          'Pjb,jb->P',
          transform='RI-J fit vector for the occupied-virtual response matrix Q_jb')
    c.add('J.matrix', 'J', 'Neese2002(Eq.24)',
          'J_ia[Q] = C_J sum_P (P|ia) d_P',
          'Pia,P->ia',
          transform='RI-J response matrix; d_P solves V d = g (Eq. 20); '
                    'the linear solve and C_J are outside the binary')
    c.add('K.aux', 'K', 'Neese2002(Eq.30)',
          'X_P^ja = sum_b Q_jb (~P|ab)',
          'Pab,jb->Pja',
          transform="RI-K exchange intermediate; (~P|ab) = sum_{P'} "
                    "(P'|ab) V^{-1/2}_{P'P} (Eq. 26), treated as an input")
    c.add('K.matrix', 'K', 'Neese2002(Eq.31)',
          'K_ia[Q] = -C_X sum_jP X_P^ja (ij|~P)',
          'Pja,Pij->ia', coefficient='-1',
          transform='RI-K response matrix; C_X is external; the -1 is the '
                    'printed exchange sign of Eq. 31')

    equations = literal_equations(BASE / 'response_common.py')
    assert len(equations) == len(set(equations)) == 4
    assert len(c.cases) == 4
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


if __name__ == '__main__':
    corpus = build()
    print(f'Wrote {len(corpus.cases)} MO RI-J/K response binaries')
