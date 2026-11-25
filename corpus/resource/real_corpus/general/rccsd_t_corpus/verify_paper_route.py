#!/usr/bin/env python3
"""Verify Scuseria (1991), closed-shell CCSD(T), Eqs. (1)--(6).

The four binary contractions are transcribed from the supplied paper.  Eq. (1)
is evaluated with the compound-root correction documented by PySCF:
[ia] >= [jb] >= [kc].  PySCF only supplies numerical reference energies.
"""
import hashlib
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent
TMP = BASE / '.tmp'
TMP.mkdir(exist_ok=True)
os.environ['PYSCF_TMPDIR'] = str(TMP)
os.environ['TMPDIR'] = str(TMP)

import numpy as np
import pyscf
from pyscf import gto, lib, scf
from pyscf.cc import ccsd, ccsd_t, ccsd_t_slow
lib.param.TMPDIR = str(TMP)

PAPER = BASE / 'papers' / 'scuseria1991.pdf'


def permute_ijk_abc(x):
    """The six simultaneous, positive permutations of Eq. (5)."""
    result = x.copy()
    for occupied in ((1, 2, 0), (2, 0, 1), (0, 2, 1),
                     (2, 1, 0), (1, 0, 2)):
        axes = occupied + tuple(index + 3 for index in occupied)
        result += x.transpose(axes)
    return result


def corrected_energy_weights(nocc, nvir):
    """Corrected Eq. (1) compound roots and their multiplicity weights."""
    weights = np.zeros((nocc, nocc, nocc, nvir, nvir, nvir))
    compound = [(i, a) for i in range(nocc) for a in range(nvir)]
    for ia, (i, a) in enumerate(compound):
        for jb in range(ia + 1):
            j, b = compound[jb]
            for kc in range(jb + 1):
                k, c = compound[kc]
                if (i, a) == (k, c):
                    weights[i, j, k, a, b, c] = 1 / 6
                elif (i, a) == (j, b) or (j, b) == (k, c):
                    weights[i, j, k, a, b, c] = 1 / 2
                else:
                    weights[i, j, k, a, b, c] = 1
    return weights


def corrected_root_count(nocc, nvir):
    """Number of compound roots [ia] >= [jb] >= [kc]."""
    n = nocc * nvir
    return n * (n + 1) * (n + 2) // 6


def corrected_root_energy(w, v, rw, denominator, weights, nocc, nvir):
    """Eq. (1) as a dot product over the packed compound roots."""
    A = w + v
    B = rw * denominator * weights
    roots_a = []
    roots_b = []
    ncompound = nocc * nvir
    for p in range(ncompound):
        i, a = divmod(p, nvir)
        for q in range(p + 1):
            j, b = divmod(q, nvir)
            for r in range(q + 1):
                k, c = divmod(r, nvir)
                idx = (i, j, k, a, b, c)
                roots_a.append(A[idx])
                roots_b.append(B[idx])
    return 2.0 * float(np.dot(roots_a, roots_b)), len(roots_a)


def scuseria_1991_triples_energy(t1, t2, mo_energy, e_iabf, e_iajm, e_iajb,
                                  return_intermediates=False):
    """Literal Eqs. (1)--(6), with the corrected Eq. (1) root selection."""
    nocc, nvir = t1.shape

    # Eq. (2): sum_f (ia,bf) t_kj^cf - sum_m (ia,jm) t_mk^bc.
    connected = np.einsum('iabf,kjcf->ijkabc', e_iabf, t2)
    connected -= np.einsum('iajm,mkbc->ijkabc', e_iajm, t2)

    eijk = lib.direct_sum('i,j,k->ijk', mo_energy[:nocc], mo_energy[:nocc],
                          mo_energy[:nocc])
    eabc = lib.direct_sum('a,b,c->abc', mo_energy[nocc:], mo_energy[nocc:],
                          mo_energy[nocc:])
    denominator = eijk[:, :, :, None, None, None] - eabc
    w = permute_ijk_abc(connected) / denominator

    # Eq. (3): V = (1/2) P_ijk^abc (ia,jb) t_k^c / D_ijk^abc.
    disconnected = np.einsum('iajb,kc->ijkabc', e_iajb, t1)
    v = 0.5 * permute_ijk_abc(disconnected) / denominator

    # Eq. (4): R[W], with virtual indices fixed during these permutations.
    rw = 4 * w.copy()
    rw += w.transpose(2, 0, 1, 3, 4, 5)
    rw += w.transpose(1, 2, 0, 3, 4, 5)
    rw -= 2 * w.transpose(2, 1, 0, 3, 4, 5)
    rw -= 2 * w.transpose(0, 2, 1, 3, 4, 5)
    rw -= 2 * w.transpose(1, 0, 2, 3, 4, 5)

    # Corrected Eq. (1): 2 sum_[ia>=jb>=kc] (W+V) R[W] D.
    weights = corrected_energy_weights(nocc, nvir)
    energy = 2 * np.einsum('ijkabc,ijkabc->', w + v,
                           rw * denominator * weights)
    if return_intermediates:
        return energy, dict(w=w, v=v, rw=rw, denominator=denominator,
                            weights=weights)
    return energy


class FullERIS:
    def __init__(self, eris, full_ovvv):
        self.ovoo = np.asarray(eris.ovoo)
        self.ovov = np.asarray(eris.ovov)
        self.ovvv = full_ovvv
        self.fock = np.asarray(eris.fock)
        self.mo_energy = np.asarray(eris.mo_energy)
        self.mo_coeff = np.asarray(eris.mo_coeff)

    def get_ovvv(self, *slices):
        return self.ovvv[slices] if slices else self.ovvv


def main():
    mol = gto.M(atom='O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692',
                basis='cc-pVDZ', symmetry=False, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    assert getattr(mf, 'with_df', None) is None
    cc = ccsd.CCSD(mf)
    cc.max_memory = 4000
    cc.incore_complete = True
    eris = cc.ao2mo()
    eris.fock = np.diag(np.diag(eris.fock))
    nocc = eris.nocc
    nvir = eris.mo_energy.size - nocc
    full_ovvv = lib.unpack_tril(
        np.asarray(eris.ovvv).reshape(nocc * nvir, -1)).reshape(nocc, nvir, nvir, nvir)
    reference_eris = FullERIS(eris, full_ovvv)
    integrals = (full_ovvv, np.asarray(eris.ovoo), np.asarray(eris.ovov))

    rng = np.random.default_rng(20261108)
    t1 = 0.05 * rng.standard_normal((nocc, nvir))
    t2 = 0.05 * rng.standard_normal((nocc, nocc, nvir, nvir))
    t2 = 0.5 * (t2 + t2.transpose(1, 0, 3, 2))
    paper_random, ints_random = scuseria_1991_triples_energy(
        t1, t2, eris.mo_energy, *integrals, return_intermediates=True)
    corrected_random, corrected_roots = corrected_root_energy(
        **ints_random, nocc=nocc, nvir=nvir)
    slow_random = ccsd_t_slow.kernel(cc, reference_eris, t1, t2.copy(), verbose=0)
    fast_random = ccsd_t.kernel(cc, reference_eris, t1, t2.copy(), verbose=0)

    cc.max_cycle = 100
    cc.conv_tol = 1e-12
    cc.conv_tol_normt = 1e-10
    cc.kernel(eris=eris)
    paper_converged, ints_converged = scuseria_1991_triples_energy(
        cc.t1, cc.t2, eris.mo_energy, *integrals, return_intermediates=True)
    corrected_converged, corrected_roots_conv = corrected_root_energy(
        **ints_converged, nocc=nocc, nvir=nvir)
    assert corrected_roots == corrected_root_count(nocc, nvir)
    assert corrected_roots_conv == corrected_root_count(nocc, nvir)
    slow_converged = ccsd_t_slow.kernel(cc, reference_eris, cc.t1.copy(),
                                        cc.t2.copy(), verbose=0)
    fast_converged = ccsd_t.kernel(cc, reference_eris, cc.t1.copy(),
                                   cc.t2.copy(), verbose=0)

    random_errors = {
        'paper_vs_slow_absdiff': abs(float(paper_random - slow_random)),
        'paper_vs_fast_absdiff': abs(float(paper_random - fast_random)),
        'slow_vs_fast_absdiff': abs(float(slow_random - fast_random)),
    }
    converged_errors = {
        'paper_vs_slow_absdiff': abs(float(paper_converged - slow_converged)),
        'paper_vs_fast_absdiff': abs(float(paper_converged - fast_converged)),
        'slow_vs_fast_absdiff': abs(float(slow_converged - fast_converged)),
    }
    result = {
        'pyscf': pyscf.__version__,
        'paper': 'Scuseria, JCP 94, 442 (1991), DOI 10.1063/1.460359',
        'paper_pdf': 'papers/scuseria1991.pdf',
        'paper_pdf_sha256': hashlib.sha256(PAPER.read_bytes()).hexdigest(),
        'paper_route': 'Scuseria1991 Eqs. (1)-(6), closed-shell RHF CCSD(T)',
        'printed_equations': 'Scuseria1991 Eqs. (1)-(6)',
        'eq1_root_order': '[ia] >= [jb] >= [kc], correcting the printed Eq. (1) as documented in PySCF',
        'eq1_printed_diagonal_rule': 'The paper prints a=b or b=c with an additional factor of three',
        'eq1_corrected_root_weights': '1/6 when all compound roots are equal; 1/2 for one repeated compound pair; otherwise 1',
        'system': 'H2O/cc-pVDZ, conventional four-index ERIs, canonical closed-shell RHF',
        'retained_binary_ri_required': False,
        'verification_fixture_uses_df': False,
        'scope': 'Four literal binary contractions from Scuseria Eqs. (1)-(3) plus the packed compound-root Eq. (1) energy reduction; no DF/RI construction',
        'dimensions': {'o': int(nocc), 'v': int(nvir)},
        'random_amplitudes': {
            'paper_et': float(paper_random),
            'pyscf_slow_et': float(slow_random),
            'pyscf_fast_et': float(fast_random),
            **random_errors,
        },
        'converged': {
            'pyscf_ccsd_converged': bool(cc.converged),
            'pyscf_ccsd_iterations': int(cc.cycles),
            'paper_et': float(paper_converged),
            'pyscf_slow_et': float(slow_converged),
            'pyscf_fast_et': float(fast_converged),
            **converged_errors,
            'paper_total_energy': float(cc.e_corr + paper_converged),
            'pyscf_total_energy': float(cc.e_corr + fast_converged),
            'total_energy_absdiff': abs(float(paper_converged - fast_converged)),
        },
        'corrected_root_energy': {
            'root_count': int(corrected_roots),
            'root_count_converged': int(corrected_roots_conv),
            'random_vs_full_absdiff': abs(float(corrected_random - paper_random)),
            'converged_vs_full_absdiff': abs(float(corrected_converged - paper_converged)),
            'root_order': '[ia] >= [jb] >= [kc]',
        },
        'numerical_reference': 'pyscf.cc.ccsd_t_slow and pyscf.cc.ccsd_t; not used to select contractions',
    }
    result['passed'] = (max(random_errors.values()) < 1e-10
                        and max(converged_errors.values()) < 1e-10
                        and result['corrected_root_energy']['random_vs_full_absdiff'] < 1e-10
                        and result['corrected_root_energy']['converged_vs_full_absdiff'] < 1e-10
                        and cc.converged)
    (BASE / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
