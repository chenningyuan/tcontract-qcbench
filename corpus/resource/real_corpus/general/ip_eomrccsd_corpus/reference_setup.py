#!/usr/bin/env python3
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from pyscf.cc import gintermediates

BASE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    'df_rccsd_paper',
    BASE / 'ri_rccsd_paper.py')
_df_rccsd_paper = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_df_rccsd_paper)
df_factors = _df_rccsd_paper.df_factors


def make_reference_eris(cc, eris):
    boo_sp, bov_sp, bvv_sp = df_factors(cc, eris)
    nocc, nvir = cc.nocc, cc.nmo - cc.nocc
    no, nv = 2 * nocc, 2 * nvir
    boo = np.zeros((no, no, boo_sp.shape[2]))
    bov = np.zeros((no, nv, bov_sp.shape[2]))
    bvv = np.zeros((nv, nv, bvv_sp.shape[2]))
    boo[0::2, 0::2] = boo_sp
    boo[1::2, 1::2] = boo_sp
    bov[0::2, 0::2] = bov_sp
    bov[1::2, 1::2] = bov_sp
    bvv[0::2, 0::2] = bvv_sp
    bvv[1::2, 1::2] = bvv_sp

    def anti(x):
        return x - x.transpose(0, 1, 3, 2)

    return SimpleNamespace(
        fock=np.diag(np.repeat(cc._scf.mo_energy, 2)),
        ijab=anti(np.einsum('iaQ,jbQ->ijab', bov, bov)),
        oooo=anti(np.einsum('miQ,njQ->mnij', boo, boo)),
        ooov=(np.einsum('miQ,neQ->mnie', boo, bov)
              - np.einsum('meQ,niQ->mnie', bov, boo)),
        oovv=anti(np.einsum('meQ,nfQ->mnef', bov, bov)),
        ovvv=(np.einsum('maQ,efQ->meaf', bov, bvv)
              - np.einsum('mfQ,eaQ->meaf', bov, bvv)),
        vvvv=anti(np.einsum('aeQ,bfQ->abef', bvv, bvv)),
        ovov=(np.einsum('mnQ,efQ->menf', boo, bvv)
              - np.einsum('mfQ,neQ->menf', bov, bov)))


def paper_intermediates(t1, t2, eris):
    """Build the R-independent EOM-IP intermediates of Table C.2.

    The definitions are transcribed from P. A. Pieniazek,
    *Electronic Structure and Spectroscopy of Radicals in the Gas and
    Condensed Phases*, PhD dissertation, University of Southern California
    (2008), Tables C.2/C.3 (https://iopenshell.usc.edu/people/). The journal
    article Pieniazek, Bradforth and Krylov, JCP 129, 074104 (2008) is
    context only; it does not print these tables.

      F_ia, F_ij, F_ab, I1_iajb, I4_ijkl.

    ``I2`` is the Table C.2 intermediate.  The printed I2 formula has
    index typos in its trailing terms, so the numerically verified identity
    ``I2_ijka = -W_kaij`` is used; its leading term is exactly the printed
    ``-<ij||ka>``.  This identity is checked by the sigma2.i2 route in
    ``verify_paper_route.py``.
    """
    no, nv = t1.shape
    f = eris.fock
    f_ij, f_ia, f_ab = f[:no, :no], f[:no, no:], f[no:, no:]
    oooo, ooov, oovv, ovov, ovvv = (
        eris.oooo, eris.ooov, eris.oovv, eris.ovov, eris.ovvv)

    # F_ia = f_ia + sum_jb t_j^b <ij||ab>
    fia = f_ia + np.einsum('jb,ijab->ia', t1, oovv)
    # F_ij = f_ij + sum_a t_i^a f_ja + sum_ka t_k^a <jk||ia>
    #        + sum_kab t_i^a t_k^b <jk||ab> + (1/2) sum_kbc t_ik^bc <jk||bc>
    fij = (f_ij
           + np.einsum('ia,ja->ij', t1, f_ia)
           + np.einsum('ka,jkia->ij', t1, ooov)
           + np.einsum('ia,kb,jkab->ij', t1, t1, oovv)
           + 0.5 * np.einsum('ikbc,jkbc->ij', t2, oovv))
    # F_ab = f_ab - sum_i t_i^a f_ib - sum_ic t_i^c <ia||bc>
    #        + sum_ijc t_i^c t_j^a <ij||bc> - (1/2) sum_jkc t_jk^ac <jk||bc>
    fab = (f_ab
           - np.einsum('ia,ib->ab', t1, f_ia)
           - np.einsum('ic,iabc->ab', t1, ovvv)
           + np.einsum('ic,ja,ijbc->ab', t1, t1, oovv)
           - 0.5 * np.einsum('jkac,jkbc->ab', t2, oovv))
    # I1_iajb = <ia||jb> - sum_k t_k^b <jk||ia> - sum_c t_i^c <jb||ac>
    #           + sum_kc t_i^c t_k^b <jk||ac> - sum_kc t_ik^bc <jk||ac>
    i1 = (ovov
          - np.einsum('kb,jkia->iajb', t1, ooov)
          - np.einsum('ic,jbac->iajb', t1, ovvv)
          + np.einsum('ic,kb,jkac->iajb', t1, t1, oovv)
          - np.einsum('ikbc,jkac->iajb', t2, oovv))
    # I2_ijka = -W_kaij (Table C.2; see the docstring note)
    i2 = -gintermediates.Wovoo(t1, t2, eris).transpose(2, 3, 0, 1)
    # I4_ijkl = (1/2) <ij||kl> + (1/2) sum_a (t_j^a <kl||ia> - t_i^a <kl||ja>)
    #           + (1/2) sum_ab t_i^a t_j^b <kl||ab>
    #           + (1/4) sum_cd t_ij^cd <kl||cd>
    i4 = (0.5 * oooo
          + 0.5 * (np.einsum('ja,klia->ijkl', t1, ooov)
                   - np.einsum('ia,klja->ijkl', t1, ooov))
          + 0.5 * np.einsum('ia,jb,klab->ijkl', t1, t1, oovv)
          + 0.25 * np.einsum('ijcd,klcd->ijkl', t2, oovv))
    return {'fij': fij, 'fia': fia, 'fab': fab,
            'i1': i1, 'i2': i2, 'i4': i4}


def reference_inputs(t1, t2, eris):
    """Input tensors for the corpus binaries.

    The tensors are the Table C.2 paper intermediates (I2 is realized through
    the verified ``-W_kaij`` identity), not the raw PySCF W tensors.
    Mapping to PySCF's ``gintermediates`` (for the numerical reference only):
      F_ij = Foo_ji, F_ia = Fov, F_ab = Fvv,
      I1_iajb = -W_mbej[j,b,a,i]; the corpus case uses I1_jbka = -W_kabj,
      I2_ijka = -W_kaij,
      I4_ijkl = (1/2) W_klij.
    """
    return {'t1': t1, 't2': t2, **paper_intermediates(t1, t2, eris)}
