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
    c.add('I6.t1_oovv', 'response', 'PieniazekThesis2008(TableC2-I6)',
          'I6_klic = <kl||ic> - sum_d t_i^d <kl||cd>',
          'id,klcd->klic', coefficient='-1')
    c.add('T4.response', 'response', 'PieniazekThesis2008(TableC3-T4);sign-corrected',
          'T4_a = +(1/2) sum_klb r_kl^b <kl||ab> '
          '(thesis prints -1/2; see source note)',
          'klab,klb->a', coefficient='+1/2',
          transform='Table C.3 prints a leading minus; the standard EOM-IP-CCSD '
                    'and PySCF ipccsd_matvec use +1/2 with this index order. '
                    'The corpus uses the validated +1/2 (see CORPUS.md).')

    c.add('sigma1.foo', 'sigma1', 'PieniazekThesis2008(TableC1)',
          'sigma_i -sum_j F_ij r_j', 'ij,j->i', coefficient='-1',
          transform='F_ij is the Table C.2 intermediate; F2_ij=Foo_ji in the PySCF fixture')
    c.add('sigma1.fov', 'sigma1', 'PieniazekThesis2008(TableC1)',
          'sigma_i +sum_jb F_jb r_ij^b', 'jb,ijb->i')
    c.add('sigma1.i6', 'sigma1', 'PieniazekThesis2008(TableC1)',
          'sigma_i +(1/2) sum_jkb I6_kjib r_jk^b',
          'kjib,jkb->i', coefficient='+1/2')
    c.add('sigma2.i2', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a +sum_k r_k I2_ijka', 'ijka,k->ija', coefficient='+1',
          transform='I2_ijka is the Table C.2 intermediate; I2_ijka = -W_kaij in the PySCF fixture')
    c.add('sigma2.foo', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a +P_ij sum_k r_jk^a F_ik', 'jka,ik->ija',
          transform='P_ij(x)=x_ij-x_ji; F_ik is the Table C.2 intermediate; '
                    'F2_ik=Foo_ki in the PySCF fixture; paper R2 hole order is '
                    'reversed relative to PySCF')
    c.add('sigma2.fvv', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a +sum_b r_ij^b F_ab', 'ijb,ab->ija')
    c.add('sigma2.wovvo', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a -P_ij sum_kb r_ik^b I1_jbka', 'jbka,ikb->ija',
          coefficient='-1',
          transform='P_ij(x)=x_ij-x_ji; I1_jbka is the Table C.2 intermediate; '
                    'I1_jbka = -W_kabj in the PySCF fixture')
    c.add('sigma2.woooo', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a +sum_kl I4_ijkl r_kl^a',
          'ijkl,kla->ija', coefficient='+1',
          transform='I4_ijkl is the Table C.2 intermediate; I4_ijkl = (1/2) W_klij in the PySCF fixture')
    c.add('sigma2.t4', 'sigma2', 'PieniazekThesis2008(TableC1)',
          'sigma_ij^a +sum_b T4_b t_ij^ab', 'ijab,b->ija')

    equations = literal_equations(BASE / 'verify_paper_route.py',
                                  functions=('eom_intermediates', 'paper_sigma'))
    assert len(equations) == len(set(equations)) == 11
    assert len(c.cases) == 11
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c, equations


if __name__ == '__main__':
    corpus, equations = build()
    print(f'Wrote {len(corpus.cases)} EOM-IP cases covering {len(equations)} calls')
