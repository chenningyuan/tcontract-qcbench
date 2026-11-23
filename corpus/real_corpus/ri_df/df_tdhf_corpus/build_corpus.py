#!/usr/bin/env python3
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE.parent / '_common'))
from binary_case import Corpus, assert_exact_coverage, literal_equations


def build():
    c = Corpus({
        **{x: 'o' for x in 'ij'}, **{x: 'v' for x in 'ab'},
        **{x: 'ao' for x in 'uvrs'}, 'P': 'naux', 'Q': 'naux',
    })
    c.add('response.half_transform', 'response', 'MK(T1.1a,2b)',
          'c~_sigma_j = sum_b C_sigma_b c^b_j (trial-vector half transform)',
          'vb,jb->vj')
    c.add('response.density.ao', 'response', 'MK(T1.1a)',
          'D_mu_nu = sum_j C_mu_j c~_nu_j', 'uj,vj->uv')
    c.add('response.coulomb.aux', 'response', 'MK(T1.1a)',
          'X_Q = sum_mu_nu I_mu_nu^Q D_mu_nu', 'uvQ,uv->Q')
    c.add('response.coulomb.metric', 'response', 'MK(T1.1b)',
          'Y_P = sum_Q V^{-1}_PQ X_Q', 'PQ,Q->P')
    c.add('response.coulomb.matrix', 'response', 'MK(T1.1c)',
          'Z_lambda_sigma = sum_P I_lambda_sigma^P Y_P', 'P,rsP->rs')
    c.add('response.exchange.occupied_half', 'response', 'MK(T1.2a)',
          'I_i_nu^P = sum_mu C_mu_i I_mu_nu^P', 'ui,uvP->ivP')
    c.add('response.exchange.occupied_pair', 'response', 'MK(T1.2a)',
          'I_ij^P = sum_nu C_nu_j I_i_nu^P', 'vj,ivP->ijP')
    c.add('response.exchange.metric', 'response', 'MK(T1.2a)',
          'X_ij^Q = sum_P V^{-1}_PQ I_ij^P', 'PQ,ijQ->ijP')
    c.add('response.exchange.transform', 'response', 'MK(T1.2b)',
          'Y_lambda_j^Q = sum_sigma I_lambda_sigma^Q c~_sigma_j', 'rsQ,sj->rjQ')
    c.add('response.exchange.matrix', 'response', 'MK(T1.2c);TDHF note',
          'W_lambda_i = sum_Qj X_ij^Q Y_lambda_j^Q (A: X with C_nu_j, Y with c~; '
          'B: X with c~, Y with occupied pair)', 'ijQ,rjQ->ri')
    c.add('response.output.occupied', 'response', 'MK(T1.2d)',
          'Z~_lambda_i = sum_sigma C_sigma_i Z_lambda_sigma', 'si,rs->ri')
    c.add('response.output.virtual', 'response', 'MK(T1.2d)',
          'sigma_ia = sum_lambda C_lambda_a M_lambda_i; M = 2 Z~ - alpha_X W',
          'ra,ri->ia')
    c.add('response.fock.virtual', 'response', 'MK(T1.3a)',
          'sigma_ia += sum_b f_ab c^b_i', 'ab,ib->ia')
    c.add('response.fock.occupied', 'response', 'MK(T1.3b)',
          'sigma_ia -= sum_j f_ij c^a_j', 'ij,ja->ia', coefficient='-1')
    c.add('response.exchange.b_trial_pair', 'rpa_b', 'MK(TDHF note;T1.2a with c~)',
          'U_ij^P = sum_nu I_i_nu^P c~_nu_j (C_nu_j interchanged by c~)',
          'ivP,vj->ijP')
    equations = literal_equations(BASE / 'response_common.py')
    assert_exact_coverage(c.cases, equations)
    c.write_csv(BASE / 'cases.csv')
    return c


if __name__ == '__main__':
    corpus = build()
    print(f'Wrote {len(corpus.cases)} TDHF/CIS response binaries')
