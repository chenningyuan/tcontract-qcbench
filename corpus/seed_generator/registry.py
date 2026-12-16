#!/usr/bin/env python3
"""Curated tensor registry of the 70 selected ZQCBench rows.

Every operand of every selected c64 row is named here as a tensor with one
scope table and one provenance.  The table is `measured_reference` when an
exact-reference recording holds that very array (as an operand, a recorded
output, or a side-file input), and `declared` otherwise, with the basis it was
declared from, the relation, the limitation and a confidence.  build_manifest.py
turns this file into zqcbench_seed_manifest.json and checks its claims against
the recordings: the sources of one tensor must be equal array for array, and a
row's recorded operands must equal the tensors (or the stated view of them)
the registry assigns to them.  A wrong claim therefore stops the build.

Sources
    R(recording, role[, view])   a PySCF recording in the seed-probe index
                                 (data/rows.jsonl); role A, B or C
    D(case, call, role)          a file of the DIRAC reference recording, by
                                 manifest call number; role A, B or C
    POOL(system, case, role)     all call sites of one binary in a recording at
                                 other extents, pooled (declared scopes only)

A view says how a recorded array or a row operand is obtained from the
canonical tensor without generating anything: 'conj', or ('T', axes) for a
transpose.  Tensor ids end in "@site" for k-point and call-site tensors; a row
operand names a site tensor by a template with "{site}".

A periodic CCSD and (T) row -- Rule 2A, a call made over momentum axes that no
recording at other extents has -- says instead how one of its calls is made
from its tensors (`realization`, REALIZATIONS below); two of them only state it
and are never generated (`plan_only`).  verify_call_realizations.py checks
every realization against the route and writes the record.

One row is one equation and one executable binary call.  A recording may hold
several parallel call sites of the same equation; the canonical site is the
lexicographically smallest recorded tag (`canonical_site`, below), and the
other sites stay named as `retired_sites` provenance: never active
`recording.sites`, tensors, anchor files or generation work.  `row()` applies
the rule, and build_manifest.py refuses a registry row that still names more
than one active site rather than choosing one silently.

The registry was fixed from the route sources (what each einsum consumes),
not from labels: the paper modules under corpus/resource/.../_common, and the
PySCF fork's paper_jk.py, paper_kccsd_rhf.py and paper_kccsd_t_rhf.py.
"""

import collections
import re

# Evidence under the seed-probe root, by name: build_manifest.py records the
# SHA-256 of each in the manifest.
EVIDENCE = {
    'rows': 'data/rows.jsonl',
    'dirac_manifest': 'hpc2/dirac-ref-v2z-14250998/manifest.json',
    'dirac_scope': 'hpc2/ref-v2z-14250998_scope-14406272/scope.json',
    'chol_layout': 'hpc2/choltail-14412056/chol_tail.json',
}
# The reference system each recording runs on.
RECORDING_SYSTEM = {
    'gdfhf@diamond333': 'periodic', 'ao2mo@diamond333': 'periodic',
    'bse@diamond333': 'periodic', 'gw@diamond333': 'periodic',
    'ghf_ri@c2h3br': 'ghf',
    'kccsd@diamond221': 'other_extents', 'ghf_ri@h2o': 'other_extents',
    'ghf_ri@hbr': 'other_extents',
}
OTHER_EXTENTS = {
    'kccsd@diamond221': dict(system='diamond 2x2x1 STO-3G', nk=4, o=6, v=4, ao=10,
                             note='pre-Rule-2A per-k-pair recording of the same binaries'),
    'ghf_ri@h2o': dict(system='H2O two-component RI', ao=24,
                       note='the same binary on a smaller molecule'),
    'ghf_ri@hbr': dict(system='HBr two-component RI', ao=32,
                       note='the same binary on a smaller molecule'),
}
DIRAC_RECORDING = 'dirac-ref-v2z-14250998'      # c2h3br, Dyall.v2z, o=50 v=302 naux=897


def R(recording, role, view=None):
    return dict(kind='recording', recording=recording, role=role, view=view)


def D(case, call, role):
    return dict(kind='dirac', stem='%s__%06d__%s' % (case, call, role))


def POOL(system, case, role):
    return dict(kind='pool', system=system, case=case, role=role)


TENSORS = collections.OrderedDict()


def M(tid, labels, domains, sources, note, **extra):
    """A tensor measured at the reference extents: all sources are one array."""
    assert tid not in TENSORS, tid
    TENSORS[tid] = dict(kind='measured', labels=labels, domains=domains, sources=sources,
                        note=note, **extra)


def O(tid, labels, domains, pooled, note, per_site=False):      # noqa: E743 (O for "other")
    """A tensor known only from recordings at other extents, pooled: declared."""
    assert tid not in TENSORS, tid
    TENSORS[tid] = dict(kind='other_extents', labels=labels, domains=domains, pooled=pooled,
                        note=note, per_site=per_site)


def X(tid, labels, domains, basis, relation, limitation, confidence, note,
      structure=None, adjust=None, per_site=False):
    """A tensor with no recording of its own: declared from `basis` tensors.

    Modulus and zeros come from basis[0]; `structure` (if given) is the tensor
    whose exactly_real flag and im_frac are used instead.  Confidence is one of
    high, medium, low: how closely the basis is the same physical quantity.
    """
    assert tid not in TENSORS, tid
    assert confidence in ('high', 'medium', 'low'), confidence
    TENSORS[tid] = dict(kind='declared', labels=labels, domains=domains, basis=list(basis),
                        relation=relation, limitation=limitation, confidence=confidence,
                        note=note, structure=structure, adjust=adjust or {},
                        per_site=per_site)


# ---------------------------------------------------------------- periodic ----
G, A, B, W = 'gdfhf@diamond333.', 'ao2mo@diamond333.', 'bse@diamond333.', 'gw@diamond333.'
CONJ = 'conj'

M('periodic:p3c', 'Pmn', 'P:naux,m:ao,n:ao',
  [R(A + '001', 'A'), R(A + '002', 'A'), R(G + '006', 'A')],
  '3-center 2-electron integrals (P|mu nu) at the recorded q point')
M('periodic:p3c2k', 'rPuv', 'r:nk,P:naux,u:ao,v:ao', [R(G + '003', 'A'), R(G + '004', 'B')],
  '3-center 2-electron integrals with one k-point resolved')
M('periodic:c_occ@k0', 'mi', 'm:ao,i:o', [R(G + '001', 'A'), R(G + '006', 'B', CONJ)],
  'occupied MO coefficients at k-point 0')
M('periodic:c_occ@k1', 'mi', 'm:ao,i:o',
  [R(G + '002', 'A'), R(A + '003', 'B'), R(A + '005', 'B')],
  'occupied MO coefficients at k-point 1')
M('periodic:c_vir@k0', 'ma', 'm:ao,a:v', [R(A + '002', 'B')],
  'virtual MO coefficients at k-point 0')
M('periodic:c_vir@k1', 'ma', 'm:ao,a:v', [R(A + '004', 'B'), R(A + '006', 'B')],
  'virtual MO coefficients at k-point 1')
M('periodic:density@k0', 'uv', 'u:ao,v:ao', [R(G + '001', 'C')], 'density matrix at k-point 0')
M('periodic:density@k1', 'uv', 'u:ao,v:ao', [R(G + '002', 'C')], 'density matrix at k-point 1')
M('periodic:density_r', 'ruv', 'r:nk,u:ao,v:ao',
  [R(G + '008', 'A'), R(G + '009', 'A'), R(G + '010', 'A')],
  'density matrix with the k-point axis, at the iteration of the energy binaries')
M('periodic:density_r@aux_density', 'rvu', 'r:nk,v:ao,u:ao', [R(G + '003', 'B')],
  'the density matrix at the iteration of the aux-density binary: the same quantity as '
  'density_r at another SCF iteration, not bitwise equal, hence its own tensor')
M('periodic:aux_density', 'P', 'P:naux', [R(G + '003', 'C')], 'auxiliary-basis density')
M('periodic:coulomb_weights', 'P', 'P:naux', [R(G + '004', 'A')],
  'auxiliary-basis density times the '
  'metric inverse; a different SCF iteration from aux_density, hence a separate tensor')
M('periodic:j_matrix', 'ruv', 'r:nk,u:ao,v:ao', [R(G + '004', 'C'), R(G + '009', 'B')],
  'Coulomb matrix')
# exchange.matrix's k1 site and screened.left's k1 site are retired: their
# tensors (p_iu@k1, k_matrix@k1, epsilon_inv@k1) are not declared here, and
# their recordings stay in the seed-probe index as retired_sites provenance.
M('periodic:p_iu@k0', 'rPiu', 'r:nk,P:naux,i:o,u:ao', [R(G + '005', 'A')], 'occupied block of the '
  'MO 3-center integrals at k-point 0')
M('periodic:k_matrix@k0', 'uv', 'u:ao,v:ao', [R(G + '005', 'C')], 'exchange matrix at k-point 0')
M('periodic:p_in', 'Pin', 'P:naux,i:o,n:ao',
  [R(A + '001', 'C'), R(A + '003', 'A'), R(A + '004', 'A')],
  '3-center integrals transformed on one occupied index')
M('periodic:p_an', 'Pan', 'P:naux,a:v,n:ao',
  [R(A + '002', 'C'), R(A + '005', 'A'), R(A + '006', 'A')],
  '3-center integrals transformed on one virtual index')
M('periodic:p_ai', 'Pai', 'P:naux,a:v,i:o', [R(A + '005', 'C')], '3-center integrals transformed '
  'on one virtual and one occupied index')
M('periodic:mo3c_vv', 'Qab', 'Q:naux,a:v,b:v', [R(A + '006', 'C'), R(B + '010', 'B')],
  '3-center integrals transformed on two virtual indices')
# response.static's call002 site is retired: its three tensors are not declared.
M('periodic:mo3c_ov@call001', 'rPia', 'r:nk,P:naux,i:o,a:v', [R(B + '001', 'A'), R(B + '007', 'B')],
  'MO 3-center integrals, occupied-virtual block, at q = 0')
M('periodic:mo3c_vo@call001', 'rQai', 'r:nk,Q:naux,a:v,i:o', [R(B + '001', 'B')],
  'the transposed occupied-virtual block with orbital-energy weights, q of call 1')
M('periodic:polarizability@call001', 'PQ', 'P:naux,Q:naux', [R(B + '001', 'C')], 'static response '
  '(polarizability) of call 1')
M('periodic:epsilon_inv@k0', 'PQ', 'P:naux,Q:naux',
  [R(B + '003', 'A'), R(B + '003', 'C'), R(B + '004', 'A'), R(B + '004', 'C'), R(B + '008', 'B')],
  'inverse dielectric screening (I - chi)^-1 at k-point 0')
M('periodic:identity_metric', 'QR', 'Q:naux,R:naux',
  [R(B + '003', 'B'), R(B + '004', 'B'), R(B + '005', 'B'), R(B + '006', 'B')],
  'the identity standing in for the Coulomb metric of the screened contraction')
M('periodic:bse_coulomb_c', 'riasjb', 'r:nk,i:o,a:v,s:nk,j:o,b:v', [R(B + '007', 'C')],
  'BSE Coulomb kernel')
M('periodic:bse_a_matrix', 'riasjb', 'r:nk,i:o,a:v,s:nk,j:o,b:v', [R(B + '011', 'A')],
  'BSE A matrix (Coulomb + screened kernel + omega diagonal)')
M('periodic:bse_response_x', 'sjb', 's:nk,j:o,b:v', [R(B + '011', 'B')], 'BSE response vector')
M('periodic:bse_sigma_c', 'ria', 'r:nk,i:o,a:v', [R(B + '011', 'C')], 'BSE sigma, the A matrix '
  'times the response vector')
M('periodic:bse_oo_factor@k0-1', 'Qij', 'Q:naux,i:o,j:o', [R(B + '010', 'A')],
  'occupied-occupied factor of the screened BSE kernel (conjugated), at k-point pair 0-1')
M('periodic:bse_screened_c@k0-1', 'ijab', 'i:o,j:o,a:v,b:v', [R(B + '010', 'C')],
  'screened BSE kernel at k-point pair 0-1')
M('periodic:gw_pnm', 'rPnm', 'r:nk,P:naux,n:ao,m:ao', [R(W + '003', 'A')],
  '3-center integrals transformed to the full MO range')
M('periodic:gw_w', 'PQ', 'P:naux,Q:naux', [R(W + '003', 'B')], 'screened Coulomb interaction W')
M('periodic:gw_r_qnm@call001', 'rQnm', 'r:nk,Q:naux,n:ao,m:ao', [R(W + '003', 'C')],
  'W-transformed 3-center integrals of the recorded call')
M('periodic:gw_sigma_a@sigma.contract', 'mnQ', 'm:ao,n:ao,Q:naux', [R(W + '004', 'A')],
  'self-energy contraction, first operand, of the recorded call')
M('periodic:gw_sigma_b@sigma.contract', 'nQl', 'n:ao,Q:naux,l:ao', [R(W + '004', 'B')],
  'self-energy contraction, second operand, of the recorded call')
M('periodic:gw_mnl@sigma.contract', 'mnl', 'm:ao,n:ao,l:ao', [R(W + '004', 'C')], 'self-energy in '
  'the AO basis at the recorded sigma.contract call')
M('periodic:gw_mnl@sigma.green', 'mnl', 'm:ao,n:ao,l:ao', [R(W + '005', 'A')], 'the same '
  'quantity at the recorded sigma.green call: another call, not bitwise equal, hence its own '
  'tensor')
M('periodic:gw_m', 'm', 'm:ao', [R(W + '005', 'B')], 'exactly real vector of the recorded call')
M('periodic:gw_green_nl@call001', 'nl', 'n:ao,l:ao', [R(W + '005', 'C')], 'Green function '
  'of the recorded call')

# ------------------------------------------------------- periodic CCSD/(T) ----
# No reference-extents recording exists.  The 2x2x1 STO-3G recording holds every
# selected CCSD binary, per k-point pair; the (T) binaries were never recorded.
# Under Rule 2A these are the parents a call reads: each carries every momentum
# axis the route indexes its quantity by (r, s, t; domain nk) before its block
# axes, and the table of the blocks that were recorded, carried over the
# momentum axes.  What one call takes from its parent -- a slice at the call's
# channel, a sector gathered through kconserv, or the whole array -- is the
# row's realization (REALIZATIONS, below); verify_call_realizations.py checks
# every one against the route, call by call.
K = 'kccsd@diamond221'
O('periodic:ccsd.t1', 'ria', 'r:nk,i:o,a:v',
  [POOL(K, 'wvvvv.t1', 'B'), POOL(K, 't2.occupied', 'B'), POOL(K, 'wvovo.t1_virtual', 'B')],
  'T1 amplitude over the mesh: block (i, a) at k-point r')
O('periodic:ccsd.t2', 'rstijab', 'r:nk,s:nk,t:nk,i:o,j:o,a:v,b:v',
  [POOL(K, 't2.wvoov_exchange', 'B')],
  'T2 amplitude over the mesh: block (i, j, a, b) at (ki, kj, ka) = (r, s, t)')
O('periodic:ccsd.tau', 'rstijab', 'r:nk,s:nk,t:nk,i:o,j:o,a:v,b:v',
  [POOL(K, 't2.vvvv', 'B'), POOL(K, 'energy.w', 'A'), POOL(K, 't1.svovv', 'B')],
  'tau = T2 with T1[ki] (x) T1[kj] added where ka = ki, at (r, s, t) = (ki, kj, ka)')
O('periodic:ccsd.tau_term', 'srijab', 's:nk,r:nk,i:o,j:o,a:v,b:v', [POOL(K, 't1.fov_theta', 'B')],
  'theta[s, r] of the singles residual: 2 T2[ki = r, kj = s, ka = r] - T2[ki = s, kj = r, ka = r] '
  'with i and j exchanged, plus T1[s] (x) T1[s] with a and b exchanged where s = r; the axes '
  'are in the order of the equation, s first')
O('periodic:ccsd.vertex', 'rstijab', 'r:nk,s:nk,t:nk,i:o,j:o,a:v,b:v', [POOL(K, 'energy.w', 'B')],
  'the energy vertex 2 (ij|ab) - (ij|ba), kb = ki - ka + kj, built by the route from the oovv '
  'integrals, at (r, s, t) = (ki, kj, ka)')
O('periodic:ccsd.vertex_vovv', 'rsakcd', 'r:nk,s:nk,a:v,k:o,c:v,d:v', [POOL(K, 'lac.vovv', 'A')],
  'the vovv vertex of the L_vv intermediate, 2 (ka kk|cd) - (ka kk|dc) with c and d exchanged, '
  'built by the route from the vovv integrals, at (r, s) = (ka, kk)')
O('periodic:ccsd.w_vvvv', 'rstabcd', 'r:nk,s:nk,t:nk,a:v,b:v,c:v,d:v', [POOL(K, 't2.vvvv', 'A')],
  'W_vvvv: (r, s, t) = (ka, kb, kc)')
O('periodic:ccsd.w_voov', 'rstakic', 'r:nk,s:nk,t:nk,a:v,k:o,i:o,c:v',
  [POOL(K, 't2.wvoov_exchange', 'A')], 'W_voov: (r, s, t) = (ka, kk, ki)')
O('periodic:ccsd.s_vovv', 'rstakcd', 'r:nk,s:nk,t:nk,a:v,k:o,c:v,d:v', [POOL(K, 't1.svovv', 'A')],
  'the S_vovv-type intermediate of the singles residual: 2 (ka ki|cd) - (ka ki|dc) with c and d '
  'exchanged, the second block at kd = ka - kj + ki, formed for each ka; (r, s, t) = (ka, ki, kj)')
O('periodic:ccsd.occupied', 'rstakij', 'r:nk,s:nk,t:nk,a:v,k:o,i:o,j:o',
  [POOL(K, 't2.occupied', 'A')],
  'the dressed occupied intermediate of the doubles residual, the conjugate ooov block '
  '[kj, ki, kk] as (c, i, l, k) plus the outputs of t2.occupied_dress: (r, s, t) = (ki, kj, ka)')
O('periodic:ccsd.l_vv', 'rac', 'r:nk,a:v,c:v', [POOL(K, 't2.lvv', 'A')],
  'L_vv over the mesh, its diagonal lower by the virtual orbital energies as update_amps leaves '
  'it: block (a, c) at k-point r')
O('periodic:ccsd.f_ov', 'rkc', 'r:nk,k:o,c:v', [POOL(K, 't1.fov_theta', 'A')],
  'the F_ov intermediate of the route, the fock ov block plus the output of fkc.t1: block (k, c) '
  'at k-point r')
O('periodic:ccsd.eris_vovv', 'rstakcd', 'r:nk,s:nk,t:nk,a:v,k:o,c:v,d:v',
  [POOL(K, 'wvvvv.t1', 'A'), POOL(K, 'wvovo.t1_virtual', 'A')],
  '(ia||bc)-type two-electron integrals: (r, s, t) = (ka, kk, kc)')
O('periodic:ccsd.eris_ooov', 'klic', 'k:o,l:o,i:o,c:v', [POOL(K, 'woooo.t1', 'A')],
  '(ij||ka)-type two-electron integrals', per_site=True)
O('periodic:ccsd.eris_oovv', 'klcd', 'k:o,l:o,c:v,d:v', [POOL(K, 'wvoov.tau', 'A')],
  '(ij||ab)-type two-electron integrals', per_site=True)
for tid, first, labels, domains, note in (
        ('periodic:cct.eris_vovv', 'periodic:ccsd.eris_vovv', 'rstakcd',
         'r:nk,s:nk,t:nk,a:v,k:o,c:v,d:v',
         '(ia||bc)-type integrals of the connected virtual term, as the route holds the block '
         '(a, k, c, d) at (r, s, t) = (kf, ki, kb); the operand is the conjugated block'),
        ('periodic:cct.eris_ooov', 'periodic:ccsd.eris_ooov', 'rstklic',
         'r:nk,s:nk,t:nk,k:o,l:o,i:o,c:v',
         '(ij||ka)-type integrals of the connected occupied term, as the route holds the block '
         '(k, l, i, c) at (r, s, t) = (kj, ki, km); the operand is the conjugated block'),
        ('periodic:cct.eris_oovv', 'periodic:ccsd.eris_oovv', 'rstklcd',
         'r:nk,s:nk,t:nk,k:o,l:o,c:v,d:v',
         '(ij||ab)-type integrals of the disconnected term, as the route holds the block '
         '(k, l, c, d) at (r, s, t) = (ki, kj, ka); the operand is the conjugated block')):
    X(tid, labels, domains, [first],
      'the integral class this operand contracts, as recorded at other extents',
      'the periodic (T) route has no recording at any extent; conjugation and the '
      'transpose are views outside the binary and do not change the table', 'high', note)

# ------------------------------------------------------------- GHF (c2h3br) ----
H = 'ghf_ri@c2h3br.'
M('ghf:c_occ', 'ui', 'u:nso,i:o', [R(H + '001', 'A'), R(H + '005', 'B')],
  'occupied spinor coefficients; exactly real in this recording')
M('ghf:density', 'uv', 'u:nso,v:nso', [R(H + '001', 'C')], 'generalized-spinor density matrix')
M('ghf:p3c_ao', 'uvQ', 'u:ao,v:ao,Q:naux', [R(H + '002', 'A'), R(H + '004', 'A')],
  '3-center 2-electron integrals in the scalar AO basis')
M('ghf:particle_density', 'uv', 'u:ao,v:ao', [R(H + '002', 'B')], 'particle density, the real '
  'sum of the diagonal spinor blocks of the density matrix')
M('ghf:aux_density', 'Q', 'Q:naux', [R(H + '002', 'C'), R(H + '003', 'B')],
  'auxiliary-basis density')
M('ghf:v_inv', 'PQ', 'P:naux,Q:naux', [R(H + '003', 'A')], 'inverse Coulomb metric')
M('ghf:coulomb_weights', 'P', 'P:naux', [R(H + '003', 'C'), R(H + '004', 'B')],
  'auxiliary-basis density times the metric inverse')
M('ghf:j_ao', 'uv', 'u:ao,v:ao', [R(H + '004', 'C')], 'Coulomb matrix in the scalar AO basis')
M('ghf:p3c_spinor', 'uvP', 'u:nso,v:nso,P:naux', [R(H + '005', 'A')],
  'the scalar 3-center integrals embedded in the two equal diagonal spinor blocks')
M('ghf:occupied_transform', 'iuP', 'i:o,u:nso,P:naux', [R(H + '005', 'C'), R(H + '006', 'A')],
  '3-center integrals transformed on one occupied spinor; exactly real in this recording')
M('ghf:v_half_inv', 'PQ', 'P:naux,Q:naux', [R(H + '006', 'B')], 'inverse square root of the '
  'Coulomb metric')
M('ghf:exchange_factors', 'iuQ', 'i:o,u:nso,Q:naux', [R(H + '006', 'C'), R(H + '007', 'A')],
  'the exchange factors, transformed on one occupied spinor')
M('ghf:k_matrix', 'uv', 'u:nso,v:nso', [R(H + '007', 'C')], 'exchange matrix')
X('ghf:h_plus_fock', 'uv', 'u:nso,v:nso', ['ghf:k_matrix'],
  'twice the core Hamiltonian plus the exchange matrix: only the exchange matrix is recorded '
  'at the reference extents, so its table carries the operand',
  'the core Hamiltonian and the Coulomb matrix of the reference system are not recorded; '
  'the scale and the imaginary fraction of the true operand are not known', 'low',
  '2 hcore + V_K, the first operand of energy.trace')

# ------------------------------------------------------------ X2CAMF (DIRAC) ---
DIR = 'cd_x2camf_ccsd_corpus'
M('x2camf:t1', 'ia', 'i:o,a:v',
  [D('t2.ring_t1t1_outer', 33, 'A'), D('t2.ring_t1t1_outer', 33, 'B'), D('fae.cd_inner_v', 5, 'A'),
   D('t2.tprime_inner', 35, 'A')], 'T1 amplitude; exactly real')
M('x2camf:t2', 'ijab', 'i:o,j:o,a:v,b:v', [D('t1.cd_inner', 24, 'A'), D('t2.foo', 30, 'B')],
  'T2 amplitude; exactly real')
M('x2camf:tau', 'ijab', 'i:o,j:o,a:v,b:v', [D('t2.oooo', 31, 'A'), D('wmnij.tau', 13, 'A')],
  'tau = T2 + T1 T1 - T1 T1 (swapped); exactly real')
M('x2camf:tau_energy', 'ijab', 'i:o,j:o,a:v,b:v', [D('energy.tau_oovv', 39, 'A')],
  'tau as the energy evaluation holds it: the same statistics as x2camf:tau but a different '
  'file, and the recordings cannot say whether the difference is a storage layout or the '
  'iteration; so it is its own tensor')
M('x2camf:t1t1_outer', 'imae', 'i:o,m:o,a:v,e:v', [D('t2.ring_t1t1_outer', 33, 'C')],
  'outer product of T1 with itself')
M('x2camf:eris_oovv', 'ijab', 'i:o,j:o,a:v,b:v', [D('energy.tau_oovv', 39, 'B')],
  'antisymmetrized two-electron integrals <ij||ab>; exactly real')
M('x2camf:eris_ooov', 'mnie', 'm:o,n:o,i:o,e:v', [D('fmi.t1_ooov', 3, 'B')],
  '<mn||ie>; exactly real')
M('x2camf:eris_ovov', 'naif', 'n:o,a:v,i:o,f:v', [D('t1.ovov', 23, 'B')], '<na||if>; exactly real')
M('x2camf:eris_oooo', 'ijkl', 'i:o,j:o,k:o,l:o', [D('input_oooo', 0, 'A')],
  '<ij||kl>; exactly real '
  '(side-file input)')
M('x2camf:l_pov', 'Pme', 'P:naux,m:o,e:v', [D('t1.cd_inner', 24, 'B')], 'MO Cholesky vectors, '
  'occupied-virtual block')
M('x2camf:l_pvv', 'Pbe', 'P:naux,b:v,e:v', [D('wmbej.cd_outer_m', 19, 'B')], 'MO Cholesky vectors, '
  'virtual-virtual block')
M('x2camf:l_pvo', 'Pci', 'P:naux,c:v,i:o', [D('t2.tprime', 36, 'B')],
  'the occupied-virtual Cholesky '
  'block with its last two axes swapped')
M('x2camf:y_ifp', 'ifP', 'i:o,f:v,P:naux', [D('t1.cd_inner', 24, 'C'), D('t1.cd_outer', 25, 'A')],
  'sum_e T2[imef] L_P[me]')
M('x2camf:y_jbp', 'jbP', 'j:o,b:v,P:naux', [D('t2.tprime_inner', 35, 'C')], 'sum_e T1[je] L_P[be]')
M('x2camf:y_fp', 'fP', 'f:v,P:naux', [D('fae.cd_inner_v', 5, 'C')], 'sum_m T1[mf] L_P[mf]')
M('x2camf:y_jmp', 'jmP', 'j:o,m:o,P:naux', [D('wmbej.cd_outer_m', 19, 'A')], 'sum_f T1[jf] L_P[mf]')
M('x2camf:y_amp', 'amP', 'a:v,m:o,P:naux', [D('fae.cd_outer_o', 10, 'A')], 'sum_f T1[mf] L_P[af]')
M('x2camf:foo_dressed', 'mj', 'm:o,j:o', [D('t2.foo', 30, 'A')], 'dressed Fock matrix f_ij + '
  '1/2 sum_je T1[je] f_me; exactly real')
M('x2camf:chol_ao_packed', 'Pus', None, [D('input_chol_ao', 0, 'A')],
  'AO Cholesky vectors as the native route stores them: packed spinor-AO axis with the scalar '
  'vectors in the two diagonal blocks (side-file input)', side_file=True)
X('x2camf:l_ao', 'Pus', 'P:naux,u:ao,s:ao', ['x2camf:chol_ao_packed'],
  'the scalar-AO diagonal block of the packed side file: its nonzero elements are the packed '
  "file's, so quantiles, maximum and imaginary fraction carry over; the zero fraction is the "
  "block's own and rms grows by sqrt(2)",
  'the block structure was verified on the reference file (off-diagonal blocks exactly zero, '
  'diagonal blocks equal); the corpus AO extent 185 is this scalar block', 'high',
  'AO Cholesky vectors L_P[mu nu] in the scalar Cartesian AO space', adjust={'scalar_block': True})
M('x2camf:coefficients', 'es', None, [D('input_coefficients', 0, 'A')],
  'MO coefficient matrix over all spinors in the packed spinor-AO basis (side-file input)',
  side_file=True)
X('x2camf:cv', 'vb', 'v:ao,b:v', ['x2camf:coefficients'],
  'the virtual columns of the coefficient matrix in the scalar AO basis; the side file holds all '
  'spinors in the packed spinor-AO basis',
  'the virtual block and the scalar-AO view are not separated in the side file; the table is '
  "the whole matrix's", 'medium', 'C[virtual spinor, AO], not conjugated by the AO transforms')
M('x2camf:out.wmnij_tau', 'mnij', 'm:o,n:o,i:o,j:o', [D('wmnij.tau', 13, 'C')],
  'sum_ef tau[ijef] <mn||ef>, the quartic ladder term of W_mnij')
M('x2camf:out.t2_fvv_dress', 'be', 'b:v,e:v', [D('t2.fvv_dress', 27, 'C')], 'dressed F_vv '
  'correction 1/2 sum_m T1[mb] f_me; exactly real')
M('x2camf:out.fae_cd_outer_v', 'ae', 'a:v,e:v', [D('fae.cd_outer_v', 9, 'C')], 'a Cholesky term '
  'of the dressed Fock matrix F_ae; exactly real')
M('x2camf:out.fae_cd_outer_o', 'ae', 'a:v,e:v', [D('fae.cd_outer_o', 10, 'C')], 'a Cholesky term '
  'of the dressed Fock matrix F_ae; exactly real')
M('x2camf:out.wmbej_cd_outer_m', 'mbej', 'm:o,b:v,e:v,j:o', [D('wmbej.cd_outer_m', 19, 'C')],
  'the -sum_jP jmP L_P[be] term of W_mbej; exactly real')
M('x2camf:out.t1_cd_outer', 'ia', 'i:o,a:v', [D('t1.cd_outer', 25, 'C')], 'the -sum_fP ifP L_P[af] '
  'term of the T1 residual; exactly real')
M('x2camf:out.t2_foo', 'ijab', 'i:o,j:o,a:v,b:v', [D('t2.foo', 30, 'C')], 'the foo_dressed . T2 '
  'term of the T2 residual; exactly real')

EOM_NO_VECTOR = ('the EOM right vector is not recorded at the reference extents (the EOM route '
                 'was run only on the water/STO-3G fixture, without recording) and is a normalized '
                 'eigenvector, not a converged amplitude: its scale is not the amplitude scale')
X('x2camf:eom.r1', 'ia', 'i:o,a:v', ['x2camf:t1'],
  'the response singles stand where the T1 amplitude stands in the ground-state equations',
  EOM_NO_VECTOR, 'low', 'EOM-EE right singles vector')
X('x2camf:eom.r2', 'ijab', 'i:o,j:o,a:v,b:v', ['x2camf:t2'],
  'the response doubles stand where the T2 amplitude stands in the ground-state equations',
  EOM_NO_VECTOR, 'low', 'EOM-EE right doubles vector')
X('x2camf:eom.w_mbej', 'maei', 'm:o,a:v,e:v,i:o', ['x2camf:eris_ovov'],
  'W_mbej before its amplitude terms is a two-electron integral with two occupied and two '
  'virtual indices; the recorded <na||if> table carries that class',
  'the amplitude terms of W_mbej are not included: only their Cholesky terms are recorded and '
  'they are small', 'medium', 'EOM W_mbej')
X('x2camf:eom.response_oovv', 'ijmn', 'i:o,j:o,m:o,n:o', ['x2camf:out.wmnij_tau'],
  'the same contraction sum_ef x[ijef] <mn||ef>, recorded with tau in place of the response '
  'doubles', 'the operand of the quartic terms differs from the recorded one by the vector in '
  'the sum, whose scale is not known', 'medium', 'sum_ef r2[ijef] <mn||ef>')
X('x2camf:eom.i7', 'jabc', 'j:o,a:v,b:v,c:v', ['x2camf:eris_ooov'],
  'i7 = <ja||bc> - sum_l T1[la] <jl||bc> is dominated by an integral with one occupied index; '
  'the recorded <mn||ie> is the measured antisymmetrized integral of the same system',
  'index composition differs (three occupied indices in the recorded integral, one in i7), so '
  'the scale of the virtual-heavy integral is not measured', 'low', 'EOM intermediate i7')
X('x2camf:eom.i3', 'jcab', 'j:o,c:v,a:v,b:v', ['x2camf:eris_ooov'],
  'i3 = -Wvvvo is an integral with one occupied index plus amplitude terms; the recorded '
  '<mn||ie> is the measured antisymmetrized integral of the same system',
  'index composition differs (three occupied indices in the recorded integral, one in i3), so '
  'the scale of the virtual-heavy integral is not measured', 'low', 'EOM intermediate i3')
X('x2camf:eom.fvv_dressed', 'bc', 'b:v,c:v', ['x2camf:out.t2_fvv_dress'],
  'the dressed F_vv of the response equations is built like the ground-state dressed Fock '
  'matrix, whose correction term is recorded',
  'the bare diagonal F_vv and the full dressed matrix are not recorded; the recorded term is '
  'the 1/2 sum_m T1[mb] f_me part alone', 'medium', 'dressed F_vv of the EOM intermediates')
X('x2camf:eom.response2', 'ad', 'a:v,d:v', ['x2camf:out.fae_cd_outer_v'],
  'a (v, v) EOM intermediate contracted from a vector and an integral; the recorded Cholesky '
  'term of F_ae is a measured (v, v) array of the same contraction type',
  'the true response2 is a contraction of unrecorded EOM quantities; its scale is not known',
  'low', 'sum_kc r1[kc] i7[kabc]')
X('x2camf:eom.foo_dressed', 'mi', 'm:o,i:o', ['x2camf:foo_dressed'],
  'the dressed F_oo of the response equations is built like the ground-state foo_dressed, '
  'which is recorded', 'the amplitude inside the dressing is the response vector, not T1',
  'high', 'dressed F_oo of the EOM intermediates')
X('x2camf:eom.w_mbij', 'mbij', 'm:o,b:v,i:o,j:o', ['x2camf:eris_ooov'],
  'W_ovoo before its amplitude terms is a two-electron integral with three occupied indices; '
  'the recorded <mn||ie> is the measured antisymmetrized integral of the same system',
  'the amplitude terms of W_ovoo are not recorded', 'medium', 'EOM W_mbij')
X('x2camf:t3.jkma', 'jkma', 'j:o,k:o,m:o,a:v', ['x2camf:eris_ooov'],
  'the <jk||ma> integral rebuilt by the Cholesky products of the (T) route is the recorded '
  '<mn||ie> up to its indices', 'none beyond the Cholesky reconstruction error of the route',
  'high', 'conjugated <jk||ma> integral of the connected occupied triples term')
X('x2camf:t3.bcjk', 'bcjk', 'b:v,c:v,j:o,k:o', ['x2camf:eris_oovv'],
  'the <bc||jk> integral rebuilt by the Cholesky products of the (T) route is the recorded '
  '<ij||ab> up to its indices', 'none beyond the Cholesky reconstruction error of the route',
  'high', '<bc||jk> integral of the disconnected triples term')
X('x2camf:t3.direct_inner', 'jkabP', 'j:o,k:o,a:v,b:v,P:naux', ['x2camf:t2'],
  'sum_e T2[jkae] L_P[be] is an amplitude-like array with one Cholesky index',
  'no tensor of this rank is recorded; the carrier is the amplitude alone', 'low',
  'the inner Cholesky transform of the connected triples term')
X('x2camf:t3.w', 'ijkabc', 'i:o,j:o,k:o,a:v,b:v,c:v', ['x2camf:t2'],
  'an antisymmetrized connected triples array is amplitude-like',
  'no triples array is recorded at any extent; the carrier is the doubles amplitude', 'low',
  'connected triples array w of the (T) energy')
X('x2camf:t3.v', 'ijkabc', 'i:o,j:o,k:o,a:v,b:v,c:v', ['x2camf:t2'],
  'the v = connected + disconnected triples combination is amplitude-like',
  'no triples array is recorded at any extent; the carrier is the doubles amplitude', 'low',
  'triples combination v of the (T) energy')
X('x2camf:ao.g', 'uvsr', 'u:ao,v:ao,s:ao,r:ao', ['x2camf:eris_oooo'],
  'the AO two-electron tensor direct - exchange is ERI-like; the recorded <ij||kl> is the '
  'measured antisymmetrized integral of the same system',
  'AO-basis ERIs of the uncontracted basis are not recorded and reach larger values than MO '
  'integrals (the core functions of Br)', 'low', 'AO-space effective two-electron tensor')
X('x2camf:ao.amp', 'ijsr', 'i:o,j:o,s:ao,r:ao', ['x2camf:t2'],
  'sum_ef tau[ijef] C[se] C[rf] is an amplitude transformed by two coefficient blocks: '
  'amplitude-like in modulus, with the imaginary fraction of the coefficients',
  'no AO-space amplitude is recorded; the modulus is the amplitude alone', 'low',
  'AO-space doubles amplitude', structure='x2camf:coefficients')
X('x2camf:ao.projected', 'ijva', 'i:o,j:o,v:ao,a:v', ['x2camf:t2'],
  '1/2 sum_u ladder[ijuv] C[ua] is an effective integral times an amplitude: amplitude-like in '
  'modulus, with the imaginary fraction of the coefficients',
  'no AO-space amplitude is recorded; the modulus is the amplitude alone', 'low',
  'AO-space amplitude projected on a virtual coefficient block',
  structure='x2camf:coefficients')
X('x2camf:ao.am', 'ijam', 'i:o,j:o,a:v,m:o', ['x2camf:eris_oooo'],
  'sum_v ao_virtual[ijva] co[vm] is an AO-space effective integral transformed back to the MO '
  'basis; the recorded <ij||kl> is the measured antisymmetrized integral of the same system',
  'no AO-space intermediate is recorded; AO-space quantities reach larger values than MO '
  'integrals', 'low', 'AO-space correction of the T1 term')

# --------------------------------------------------------------- other extents --
O('pyscf_spatial:jk.eri', 'uvrs', 'u:ao,v:ao,r:ao,s:ao',
  [POOL('ghf_ri@h2o', 'response.coulomb.matrix', 'A'),
   POOL('ghf_ri@hbr', 'response.coulomb.matrix', 'A')],
  'AO two-electron integrals; exactly real in both recordings', per_site=False)
O('pyscf_spatial:jk.response_density', 'sr', 's:ao,r:ao',
  [POOL('ghf_ri@h2o', 'response.coulomb.matrix', 'B'),
   POOL('ghf_ri@hbr', 'response.coulomb.matrix', 'B')],
  'response density; real in both recordings', per_site=False)

# --------------------------------------------------------------------- rows ----
# operands: role -> (tensor template, view).  sites: the recorded call sites.
# unrecorded: how the other call sites are tagged and which site's tables they take.
ROWS = collections.OrderedDict()


def row(corpus, case, operands, sites=(), unrecorded=None, note='', real=None,
        realization=None, plan_only=None):
    """`real`: role -> (recording, role) where a real operand of an unrecorded binary exists
    as a recorded output; the operand's view applies to it.

    `realization`: how one call of a Rule 2A row is made from its tensors (REALIZATIONS).
    `plan_only`: the same, stated and not executable: the row is never generated.

    `sites`: the recorded call sites.  One row is one call: the canonical site is the
    lexicographically smallest recorded tag; the others are kept as `retired_sites`."""
    canonical, selection, retired = canonical_site(list(sites))
    ROWS[(corpus, case)] = dict(operands=operands,
                                sites=[] if canonical is None else [canonical],
                                retired_sites=retired, selection=selection,
                                unrecorded=unrecorded, note=note, real=real or {},
                                realization=realization, plan_only=plan_only)


def site(tag, recording=None, dirac=None):
    return dict(tag=tag, recording=recording, dirac=dirac)


# One row is one equation and one executable binary call.  A recording may hold
# several parallel call sites of the same equation; the canonical site is the
# lexicographically smallest recorded tag.  The others stay named as retired
# provenance and are never active recording.sites, tensors, anchor files or
# generation work.  `row()` applies the rule; build_manifest.py refuses a
# registry row that still names more than one active site.
SELECTION_LEXICOGRAPHIC = 'lexicographically_smallest_recorded_site_tag'
SELECTION_SOLE = 'sole_recorded_site'
SELECTION_SITE_LESS = 'site_less_holder'
EXTERNAL_UNKNOWN = 'unknown_fixed_representative'
EXTERNAL_RECORDED = 'recorded_site_tag'
EXTERNAL_KPTIJ = 'recorded_kptij'
EXTERNAL_REALIZATION = 'realization_metadata'
EXTERNAL_NOT_APPLICABLE = 'not_applicable'
PERIODIC_SYSTEM = 'periodic'        # build_selection.REFERENCE's name for the k-point systems
RETIREMENT_REASON = ('lexicographically larger than the canonical recorded tag; retired from '
                     'the active call and kept as historical evidence, its raw recording is not '
                     'deleted')


def canonical_site(sites):
    """(canonical site or None, selection, retired sites) of a row's recorded sites."""
    if not sites:
        return None, SELECTION_SITE_LESS, []
    ordered = sorted(sites, key=lambda entry: entry['tag'])
    retired = [dict(tag=entry['tag'], recording=entry.get('recording'),
                    dirac=entry.get('dirac'), reason=RETIREMENT_REASON)
               for entry in ordered[1:]]
    return ordered[0], (SELECTION_LEXICOGRAPHIC if retired else SELECTION_SOLE), retired


def external_momentum(realized, system, tag, kptij, calls):
    """What the canonical call's outer momentum is, taken from what was recorded.

    `realization_metadata` for a Rule 2A row, whose metadata names the call's
    momenta.  `not_applicable` where there is no outer momentum to record: a
    molecular row, a site-less row, or a periodic binary called once over the
    whole array whose recorder kept no k-point index.  `recorded_site_tag`
    where the site's tag carries the k-point indices and the recording's
    `kptij` is the same list (`k0`, `k0-1`).  `recorded_kptij` where the
    recorder kept them and the tag is only a call number (`call001`).
    `unknown_fixed_representative` where the binary is called several times
    and neither keeps them (response.static; the GW screened.left): one fixed
    call among the row's calls, of a momentum nothing records, and no value is
    claimed for it.
    """
    if realized:
        return EXTERNAL_REALIZATION
    if tag is None or system != PERIODIC_SYSTEM:
        return EXTERNAL_NOT_APPLICABLE
    kept = [int(k) for k in (kptij or [])]
    if kept:
        named = [int(x) for x in re.findall(r'\d+', tag)] if tag.startswith('k') else []
        return EXTERNAL_RECORDED if named == kept else EXTERNAL_KPTIJ
    return EXTERNAL_NOT_APPLICABLE if calls == 1 else EXTERNAL_UNKNOWN


def canonical_call(corpus, case, registry_row, system, kptij, calls):
    """The manifest's per-row canonical_call, or ValueError on an inconsistent row.

    `system` is the reference system of the row's corpus, `calls` how often
    the route makes the row's binary, and `kptij` the k-point indices the
    recorded site's recorder kept (None where the site is not a PySCF
    recording); they say what the call's outer momentum is.
    """
    sites, retired = registry_row['sites'], registry_row.get('retired_sites', [])
    if len(sites) > 1:
        raise ValueError('%d active recording sites; one row is one call and the registry must '
                         'name the canonical site only' % len(sites))
    tags = [entry['tag'] for entry in sites] + [entry['tag'] for entry in retired]
    if len(set(tags)) != len(tags):
        raise ValueError('duplicate recorded site tags %r' % tags)
    if tags and (sites[0]['tag'] if sites else None) != min(tags):
        raise ValueError('the active site is not the lexicographically smallest recorded tag %r'
                         % min(tags))
    expected = (SELECTION_LEXICOGRAPHIC if retired else
                SELECTION_SOLE if sites else SELECTION_SITE_LESS)
    if registry_row['selection'] != expected:
        raise ValueError('selection %r does not match %d active and %d retired sites'
                         % (registry_row['selection'], len(sites), len(retired)))
    return dict(site=sites[0]['tag'] if sites else None,
                selection=registry_row['selection'],
                external_momentum=external_momentum(
                    registry_row.get('realization') is not None
                    or registry_row.get('plan_only') is not None,
                    system, sites[0]['tag'] if sites else None, kptij, calls))


# REALIZATIONS: what one call of a periodic CCSD and (T) row takes from its tensors.
# Rule 2A (corpus/cases_csv_format.md, section 3) puts the momentum indices the
# contraction reuses or contracts into the equation (labels r, s, t) and leaves
# the channel and the outer loops to the call.  A call is then made from its
# parents by `read`: for each momentum axis of the parent an index expression
# over the operand's momentum labels, the call's metadata and K(a, b, c), the
# k-point of a - b + c on the mesh as the route's own kconserv gives it (0 is the
# Gamma point); the parent's block axes are named by the operand's other labels,
# in the block's own order, and `conj` says the route hands the conjugated block.
# The metadata is the channel of the call; the row's `calls` (the selection's) is
# how many times the route makes it, and is never an axis of a tensor.
# verify_call_realizations.py runs the routes and checks every recorded call
# against these; build_manifest.py carries them into the manifest.
def K(a, b, c):
    return ['K', a, b, c]


def read(tensor, momenta, axes, conj=False):
    return dict(tensor=tensor, momenta=momenta, axes=axes, conj=conj)


P = 'periodic:ccsd.'
# The metadata of a (T) call is its momentum sextuple; the sector conserves
# momentum, so kc is the sixth k-point: kc = ki + kj + kk - ka - kb.
SIX = ['ki', 'kj', 'kk', 'ka', 'kb', 'kc']
_SUM3 = K(K('ki', '0', 'kj'), '0', 'kk')          # ki + kj + kk
SECTOR = K(K(_SUM3, 'ka', '0'), 'kb', '0')         # minus ka, minus kb


DF = 'pbc_r_ri_gdf_hf_corpus'
row(DF, 'exchange.matrix', {'A': ('periodic:p_iu@{site}', None), 'B':
                            ('periodic:p_iu@{site}', CONJ),
                            'C': ('periodic:k_matrix@{site}', None)},
    [site('k0', G + '005'), site('k1', G + '007')], dict(tag_format='k{r}', scope_from='k0'),
    'A and B are one array and its conjugate')
row(DF, 'coulomb.aux_density', {'A': ('periodic:p3c2k', None), 'B':
                                ('periodic:density_r@aux_density', None),
                                'C': ('periodic:aux_density', None)}, [site('', G + '003')])
row(DF, 'coulomb.matrix', {'A': ('periodic:coulomb_weights', None), 'B': ('periodic:p3c2k', None),
                           'C': ('periodic:j_matrix', None)}, [site('', G + '004')])
row(DF, 'energy.coulomb', {'A': ('periodic:density_r', None), 'B': ('periodic:j_matrix', None),
                           'C': None}, [site('', G + '009')])
AO = 'cd_ri_ao2mo_corpus'
row(AO, 'df.mo_vir_left', {'A': ('periodic:p3c', None), 'B': ('periodic:c_vir@k0', None),
                           'C': ('periodic:p_an', None)}, [site('k0-1', A + '002')],
    dict(tag_format='k{a}-k{b}', scope_from='k0-1'))
row(AO, 'df.mo_vv_right', {'A': ('periodic:p_an', None), 'B': ('periodic:c_vir@k1', None),
                           'C': ('periodic:mo3c_vv', None)}, [site('k0-1', A + '006')],
    dict(tag_format='k{a}-k{b}', scope_from='k0-1'))
row(AO, 'df.mo_occ_left', {'A': ('periodic:p3c', None), 'B': ('periodic:c_occ@k0', CONJ),
                           'C': ('periodic:p_in', None)}, [site('k0-1', A + '001')],
    dict(tag_format='k{a}-k{b}', scope_from='k0-1'))
row(AO, 'df.mo_vo_right', {'A': ('periodic:p_an', None), 'B': ('periodic:c_occ@k1', None),
                           'C': ('periodic:p_ai', None)}, [site('k0-1', A + '005')],
    dict(tag_format='k{a}-k{b}', scope_from='k0-1'))
BSE = 'pbc_r_ri_bse_corpus'
row(BSE, 'response.static', {'A': ('periodic:mo3c_ov@{site}', None),
                             'B': ('periodic:mo3c_vo@{site}', None),
                             'C': ('periodic:polarizability@{site}', None)},
    [site('call001', B + '001'), site('call002', B + '002')],
    dict(tag_format='call{n:03d}', scope_from='call001'),
    'the recorder kept two call sites without their q index; call001 is the canonical site by '
    'tag order and its external q is unknown_fixed_representative (the array is the one '
    'bse.coulomb records, which does not recover the lost q index)')
row(BSE, 'bse.coulomb', {'A': ('periodic:mo3c_ov@call001', CONJ), 'B':
                         ('periodic:mo3c_ov@call001', None),
                         'C': ('periodic:bse_coulomb_c', None)}, [site('', B + '007')],
    note='A and B are one array and its conjugate')
row(BSE, 'bse.sigma', {'A': ('periodic:bse_a_matrix', None), 'B': ('periodic:bse_response_x', None),
                       'C': ('periodic:bse_sigma_c', None)}, [site('', B + '011')])
row(BSE, 'bse.screened', {'A': ('periodic:bse_oo_factor@{site}', None),
                          'B': ('periodic:mo3c_vv', None),
                          'C': ('periodic:bse_screened_c@{site}', None)},
    [site('k0-1', B + '010')], dict(tag_format='k{a}-k{b}', scope_from='k0-1'))
row(BSE, 'screened.left', {'A': ('periodic:epsilon_inv@{site}', None),
                           'B': ('periodic:identity_metric', None),
                           'C': ('periodic:epsilon_inv@{site}', None)},
    [site('k0', B + '003'), site('k1', B + '005')], dict(tag_format='k{r}', scope_from='k0'),
    'the output equals the first operand: the second is the identity')
GW = 'pbc_r_ri_gw_corpus'
row(GW, 'screened.left', {'A': ('periodic:gw_pnm', None), 'B': ('periodic:gw_w', None),
                          'C': ('periodic:gw_r_qnm@{site}', None)}, [site('call001', W + '003')],
    dict(tag_format='call{n}', scope_from='call001'))
row(GW, 'sigma.contract', {'A': ('periodic:gw_sigma_a@sigma.contract', None),
                           'B': ('periodic:gw_sigma_b@sigma.contract', None),
                           'C': ('periodic:gw_mnl@sigma.contract', None)},
    [site('call001', W + '004')],
    dict(tag_format='call{n}', scope_from='call001'))
row(GW, 'sigma.green', {'A': ('periodic:gw_mnl@sigma.green', None), 'B': ('periodic:gw_m', None),
                        'C': ('periodic:gw_green_nl@{site}', None)}, [site('call001', W + '005')],
    dict(tag_format='call{n}', scope_from='call001'))
KC = 'pbc_rccsd_corpus'
ALL = dict(tag_format='call{n}', scope_from=None)
TIER2 = 'tier 2: stated so that the plan covers it, and never generated, allocated or shrunk'
# A plan_only row states its call sites the way a realized row does (`sites`,
# one per call site of the route; `equation` None is the corpus row's own), so
# that verify_call_realizations.py can check the statement against the route's
# calls at small extents.  Nothing plans or generates the row itself.
row(KC, 't2.vvvv', {'A': (P + 'w_vvvv', None), 'B': (P + 'tau', None), 'C': None}, unrecorded=ALL,
    plan_only=dict(metadata=['Q'], reason=TIER2,
                   sites=[dict(equation=None, metadata=['Q'],
                               A=read(P + 'w_vvvv', ['r', K('0', 'r', 'Q'), 's'], 'abcd'),
                               B=read(P + 'tau', ['t', K('0', 't', 'Q'), 's'], 'ijcd'))]))
row(KC, 't2.wvoov_exchange',
    {'A': (P + 'w_voov', None), 'B': (P + 't2', None), 'C': None}, unrecorded=ALL,
    realization=dict(metadata=['q'], loop='one call per k-point q, Nk calls',
                     A=read(P + 'w_voov', ['r', 's', K('r', 'q', '0')], 'akic'),
                     B=read(P + 't2', ['s', 't', K('t', 'q', '0')], 'kjbc')))
row(KC, 'wvvvv.t1', {'A': (P + 'eris_vovv', None), 'B': (P + 't1', None), 'C': None},
    unrecorded=ALL,
    plan_only=dict(metadata=['kb', 'ka'], reason=TIER2, sites=[
        dict(equation=None, metadata=['kb'],
             A=read(P + 'eris_vovv', ['r', 'kb', 's'], 'akcd'), B=read(P + 't1', ['kb'], 'kb')),
        dict(equation='rsbkdc,ka->rsabcd', metadata=['ka'],
             A=read(P + 'eris_vovv', ['r', 'ka', K('ka', 's', 'r')], 'bkdc'),
             B=read(P + 't1', ['ka'], 'ka'))]))
row(KC, 'energy.w', {'A': (P + 'tau', None), 'B': (P + 'vertex', None), 'C': None}, unrecorded=ALL,
    realization=dict(metadata=[], loop='one call over the whole mesh',
                     A=read(P + 'tau', ['r', 's', 't'], 'ijab'),
                     B=read(P + 'vertex', ['r', 's', 't'], 'ijab')),
    note='the two operands are different tensors: tau and the energy vertex the route builds '
         'from the oovv integrals')
row(KC, 't1.svovv', {'A': (P + 's_vovv', None), 'B': (P + 'tau', None), 'C': None}, unrecorded=ALL,
    realization=dict(metadata=['ka'], loop='one call per k-point ka, Nk calls',
                     A=read(P + 's_vovv', ['ka', 'r', 's'], 'akcd'),
                     B=read(P + 'tau', ['ka', 'r', 's'], 'ikcd')))
row(KC, 't2.lvv', {'A': (P + 'l_vv', None), 'B': (P + 't2', None), 'C': None}, unrecorded=ALL,
    realization=dict(metadata=['ka'], loop='one call per k-point ka, Nk calls',
                     A=read(P + 'l_vv', ['ka'], 'ac'),
                     B=read(P + 't2', ['r', 's', 'ka'], 'ijcb')))
row(KC, 'wvovo.t1_virtual', {'A': (P + 'eris_vovv', None), 'B': (P + 't1', None), 'C': None},
    unrecorded=ALL,
    realization=dict(metadata=['ki'], loop='one call per k-point ki, Nk calls',
                     A=read(P + 'eris_vovv', ['r', 's', K('r', 'ki', 's')], 'akcd'),
                     B=read(P + 't1', ['ki'], 'id')))
row(KC, 't2.occupied', {'A': (P + 'occupied', None), 'B': (P + 't1', None), 'C': None},
    unrecorded=ALL,
    realization=dict(metadata=['kb'], loop='one call per k-point kb, Nk calls',
                     A=read(P + 'occupied', ['r', K('s', 'r', 'kb'), 's'], 'akij'),
                     B=read(P + 't1', ['kb'], 'kb')))
row(KC, 'lac.vovv', {'A': (P + 'vertex_vovv', None), 'B': (P + 't1', None), 'C': None},
    unrecorded=ALL,
    realization=dict(metadata=[], loop='one call over the whole mesh',
                     A=read(P + 'vertex_vovv', ['r', 's'], 'akcd'),
                     B=read(P + 't1', ['s'], 'kd')),
    note='A is the vovv vertex of its own class, not the energy vertex')
row(KC, 't1.fov_theta', {'A': (P + 'f_ov', None), 'B': (P + 'tau_term', None), 'C': None},
    unrecorded=ALL,
    realization=dict(metadata=[], loop='one call over the whole mesh',
                     A=read(P + 'f_ov', ['r'], 'kc'),
                     B=read(P + 'tau_term', ['s', 'r'], 'kica')),
    note='A carries the output of fkc.t1, a case the selection does not carry')
row(KC, 'tau.t1_outer', {'A': (P + 't1', None), 'B': (P + 't1', None), 'C': None}, unrecorded=ALL,
    realization=dict(metadata=[], loop='four call sites, each over the whole mesh',
                     A=read(P + 't1', ['r'], 'ia'),
                     B=read(P + 't1', ['s'], 'jb')),
    note='both operands are the T1 array')
KT = 'pbc_rccsd_t_corpus'
LOOP = ("one call per momentum-conserving sextuple; the count is the route's, not Nk**6")
row(KT, 'T.connected.virtual', {'A': ('periodic:cct.eris_vovv', None), 'B': (P + 't2', None),
                                'C': None}, unrecorded=ALL,
    realization=dict(metadata=SIX, loop=LOOP, kc=SECTOR,
                     A=read('periodic:cct.eris_vovv', [K('kk', 'kc', 'kj'), 'ki', 'kb'], 'diba',
                            conj=True),
                     B=read(P + 't2', ['kk', 'kj', 'kc'], 'kjcd')))
row(KT, 'T.connected.occupied', {'A': ('periodic:cct.eris_ooov', None), 'B': (P + 't2', None),
                                 'C': None}, unrecorded=ALL,
    realization=dict(metadata=SIX, loop=LOOP, kc=SECTOR,
                     A=read('periodic:cct.eris_ooov', ['kj', 'ki', K('ki', 'ka', 'kj')], 'jklc',
                            conj=True),
                     B=read(P + 't2', [K('ki', 'ka', 'kj'), 'kk', 'kb'], 'liba')))
row(KT, 'T.disconnected', {'A': ('periodic:cct.eris_oovv', None), 'B': (P + 't1', None),
                           'C': None}, unrecorded=ALL,
    realization=dict(metadata=SIX, loop='one call per conserving sextuple with kk = kc; the '
                              "count is the route's", kc=SECTOR,
                     A=read('periodic:cct.eris_oovv', ['ki', 'kj', 'ka'], 'ijab', conj=True),
                     B=read(P + 't1', ['kk'], 'kc')))
GH = 'complex_ri_ghf_gks_corpus'
row(GH, 'exchange.metric', {'A': ('ghf:occupied_transform', None), 'B': ('ghf:v_half_inv', None),
                            'C': ('ghf:exchange_factors', None)}, [site('', H + '006')])
row(GH, 'exchange.matrix', {'A': ('ghf:exchange_factors', None), 'B':
                            ('ghf:exchange_factors', CONJ),
                            'C': ('ghf:k_matrix', None)}, [site('', H + '007')],
    note='A and B are one array and its conjugate')
row(GH, 'exchange.occupied_transform',
    {'A': ('ghf:p3c_spinor', None), 'B': ('ghf:c_occ', None),
     'C': ('ghf:occupied_transform', None)},
    [site('', H + '005')])
row(GH, 'coulomb.aux_density', {'A': ('ghf:p3c_ao', None), 'B': ('ghf:particle_density', None),
                                'C': ('ghf:aux_density', None)}, [site('', H + '002')])
row(GH, 'coulomb.metric', {'A': ('ghf:v_inv', None), 'B': ('ghf:aux_density', None),
                           'C': ('ghf:coulomb_weights', None)}, [site('', H + '003')])
row(GH, 'energy.trace', {'A': ('ghf:h_plus_fock', None), 'B': ('ghf:density', CONJ), 'C': None},
    note='an anchor by size, but this binary was not recorded at the reference extents: the '
    'density is a recorded output, 2 hcore + V_K is declared',
    real={'B': (H + '001', 'C')})
row('complex_jk_response_corpus', 'response.coulomb.matrix',
    {'A': ('pyscf_spatial:jk.eri', None), 'B': ('pyscf_spatial:jk.response_density', None),
     'C': None},
    note='recorded only on H2O and HBr (other extents), never on the reference system')

# DIRAC ground-state rows: one call each, named by manifest call number.
row(DIR, 't1.cd_inner', {'A': ('x2camf:t2', None), 'B': ('x2camf:l_pov', None),
                         'C': ('x2camf:y_ifp', None)}, [site('', dirac=('t1.cd_inner', 24))])
row(DIR, 'wmbej.cd_outer_m', {'A': ('x2camf:y_jmp', None), 'B': ('x2camf:l_pvv', None),
                              'C': ('x2camf:out.wmbej_cd_outer_m', None)},
    [site('', dirac=('wmbej.cd_outer_m', 19))])
row(DIR, 't2.foo', {'A': ('x2camf:foo_dressed', None), 'B': ('x2camf:t2', None),
                    'C': ('x2camf:out.t2_foo', None)}, [site('', dirac=('t2.foo', 30))])
row(DIR, 'fae.cd_outer_o', {'A': ('x2camf:y_amp', None), 'B': ('x2camf:l_pov', None),
                            'C': ('x2camf:out.fae_cd_outer_o', None)},
    [site('', dirac=('fae.cd_outer_o', 10))])
row(DIR, 't1.cd_outer', {'A': ('x2camf:y_ifp', None), 'B': ('x2camf:l_pvv', None),
                         'C': ('x2camf:out.t1_cd_outer', None)},
    [site('', dirac=('t1.cd_outer', 25))])
row(DIR, 't2.tprime_inner', {'A': ('x2camf:t1', None), 'B': ('x2camf:l_pvv', None),
                             'C': ('x2camf:y_jbp', None)},
    [site('', dirac=('t2.tprime_inner', 35))])
row(DIR, 'energy.tau_oovv', {'A': ('x2camf:tau_energy', None), 'B': ('x2camf:eris_oovv', None),
                             'C': None}, [site('', dirac=('energy.tau_oovv', 39))], None,
    'same equation string for both operands but two different tensors: tau and the <ij||ab> '
    'integral')
row(DIR, 't2.ring_t1t1_outer', {'A': ('x2camf:t1', None), 'B': ('x2camf:t1', None),
                                'C': ('x2camf:t1t1_outer', None)},
    [site('', dirac=('t2.ring_t1t1_outer', 33))], None, 'both operands are the T1 array')
row(DIR, 'fae.cd_inner_v', {'A': ('x2camf:t1', None), 'B': ('x2camf:l_pov', None),
                            'C': ('x2camf:y_fp', None)}, [site('', dirac=('fae.cd_inner_v', 5))])
AOB = 'the AO block was skipped in the reference recording (ao_block_skipped); nothing of it '
'is recorded at the reference extents, and the fixture recording skipped it too'
row(DIR, 'ao.ladder', {'A': ('x2camf:ao.g', None), 'B': ('x2camf:ao.amp', None), 'C': None},
    note=AOB)
row(DIR, 'ao.eri_direct', {'A': ('x2camf:l_ao', None), 'B': ('x2camf:l_ao', None), 'C': None},
    note='both operands are the AO Cholesky tensor; ' + AOB)
row(DIR, 'ao.virtual_transform_e', {'A': ('x2camf:tau', None), 'B': ('x2camf:cv', None), 'C': None},
    note=AOB)
row(DIR, 't2.ao_project_b',
    {'A': ('x2camf:ao.projected', None), 'B': ('x2camf:cv', None), 'C': None},
    note=AOB)
EOM = 'cd_x2camf_eom_ccsd_corpus'
row(EOM, 'sigma2.wovvo',
    {'A': ('x2camf:eom.w_mbej', None), 'B': ('x2camf:eom.r2', None), 'C': None})
row(EOM, 'quartic.response_oovv', {'A': ('x2camf:eom.r2', None), 'B': ('x2camf:eris_oovv', None),
                                   'C': None})
row(EOM, 'quartic.tau', {'A': ('x2camf:tau', None), 'B': ('x2camf:eom.response_oovv', None),
                         'C': None})
row(EOM, 'i7.t1_oovv', {'A': ('x2camf:t1', None), 'B': ('x2camf:eris_oovv', None), 'C': None})
row(EOM, 'response.t4', {'A': ('x2camf:eris_oovv', None), 'B': ('x2camf:eom.r2', None), 'C': None},
    note='two (o,o,v,v) operands of different tensors: the <ij||ab> integral and the response '
    'doubles')
row(EOM, 'sigma1.i7', {'A': ('x2camf:eom.i7', None), 'B': ('x2camf:eom.r2', None), 'C': None})
row(EOM, 'sigma2.fvv', {'A': ('x2camf:eom.r2', None), 'B': ('x2camf:eom.fvv_dressed', None),
                        'C': None})
row(EOM, 'sigma2.i3', {'A': ('x2camf:eom.i3', None), 'B': ('x2camf:eom.r1', None), 'C': None})
row(EOM, 'sigma2.t2', {'A': ('x2camf:eom.response2', None), 'B': ('x2camf:t2', None), 'C': None})
row(EOM, 'ao.t1_correction', {'A': ('x2camf:t1', None), 'B': ('x2camf:ao.am', None), 'C': None})
row(EOM, 'response.t3', {'A': ('x2camf:eris_oovv', None), 'B': ('x2camf:eom.r2', None), 'C': None},
    note='two (o,o,v,v) operands of different tensors: the <ij||ab> integral and the response '
    'doubles')
row(EOM, 'sigma2.foo', {'A': ('x2camf:eom.r2', None), 'B': ('x2camf:eom.foo_dressed', None),
                        'C': None})
row(EOM, 'sigma2.wovoo',
    {'A': ('x2camf:eom.w_mbij', None), 'B': ('x2camf:eom.r1', None), 'C': None})
row(EOM, 'response.t2', {'A': ('x2camf:eom.r1', None), 'B': ('x2camf:eom.i7', None), 'C': None})
row(EOM, 'sigma1.wovvo',
    {'A': ('x2camf:eom.w_mbej', None), 'B': ('x2camf:eom.r1', None), 'C': None})
DIRT = 'cd_x2camf_ccsd_t_corpus'
row(DIRT, 'T.connected.cd_direct_outer', {'A': ('x2camf:t3.direct_inner', None),
                                          'B': ('x2camf:l_pvo', None), 'C': None},
    note='the (T) route has no recording at any extent; the second operand is the transposed '
    'occupied-virtual Cholesky block, recorded as an operand of the ground-state route')
row(DIRT, 'T.connected.occupied', {'A': ('x2camf:t2', None),
                                   'B': ('x2camf:t3.jkma', None), 'C': None})
row(DIRT, 'T.connected.cd_direct_inner', {'A': ('x2camf:t2', None), 'B': ('x2camf:l_pvv', None),
                                          'C': None})
row(DIRT, 'T.disconnected.t1_ovov', {'A': ('x2camf:t1', None), 'B': ('x2camf:t3.bcjk', None),
                                     'C': None})
row(DIRT, 'T.energy.w_v', {'A': ('x2camf:t3.w', None), 'B': ('x2camf:t3.v', None),
                           'C': None},
    note='w and v are different tensors: the antisymmetrized connected array and the '
         'connected-plus-disconnected combination')
