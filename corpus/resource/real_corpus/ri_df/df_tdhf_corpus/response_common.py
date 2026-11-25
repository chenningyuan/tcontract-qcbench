#!/usr/bin/env python3
import numpy as np
from pyscf import df, lib
from pyscf.df.grad import rhf as df_rhf_grad


def ao_df_factors(mf):
    """Raw three-center integrals I^P_mu_nu (as uvP) and the Coulomb metric V."""
    mol = mf.mol
    auxmol = mf.with_df.auxmol
    if auxmol is None:
        auxmol = df.addons.make_auxmol(mf.with_df.mol, mf.with_df.auxbasis)
    nao, naux = mol.nao, auxmol.nao
    get_int3c = df_rhf_grad._int3c_wrapper(mol, auxmol, 'int3c2e', 's2ij')
    raw = lib.unpack_tril(get_int3c((0, mol.nbas, 0, mol.nbas, 0, auxmol.nbas)).T)
    assert raw.shape == (naux, nao, nao)
    metric = auxmol.intor('int2c2e', aosym='s1')
    return raw.transpose(1, 2, 0), metric


def half_transform(vector, orbv):
    """MK Table 1 steps 1(a) and 2(b): c~_sigma_j = sum_b C_sigma_b c^b_j."""
    return np.einsum('vb,jb->vj', orbv, vector)


def response_density(half, orbo):
    """MK Table 1 step 1(a): D_mu_nu = sum_j C_mu_j c~_nu_j."""
    return np.einsum('uj,vj->uv', orbo, half)


def response_coulomb(density, raw, vinv):
    """MK Table 1 steps 1(a)-1(c): X_Q, Y_P, Z_lambda_sigma."""
    xq = np.einsum('uvQ,uv->Q', raw, density)
    yp = np.einsum('PQ,Q->P', vinv, xq)
    return np.einsum('P,rsP->rs', yp, raw)


def occupied_half(orbo, raw):
    """MK Table 1 step 2(a), first transform: I_i_nu^P = sum_mu C_mu_i I_mu_nu^P."""
    return np.einsum('ui,uvP->ivP', orbo, raw)


def occupied_pair(s, orbo):
    """MK Table 1 step 2(a), second transform: I_ij^P = sum_nu C_nu_j I_i_nu^P."""
    return np.einsum('vj,ivP->ijP', orbo, s)


def metric_pairs(t, vinv):
    """MK Table 1 step 2(a): X_ij^Q = sum_P V^{-1}_PQ I_ij^P."""
    return np.einsum('PQ,ijQ->ijP', vinv, t)


def response_exchange(half, orbo, raw, vinv):
    """MK Table 1 steps 2(a)-2(c): X_ij^Q, Y_lambda_j^Q, W_lambda_i (A block)."""
    s = occupied_half(orbo, raw)
    t = occupied_pair(s, orbo)
    x = metric_pairs(t, vinv)
    y = np.einsum('rsQ,sj->rjQ', raw, half)
    return exchange_w(x, y)


def exchange_w(x, y):
    """MK Table 1 step 2(c): W_lambda_i = sum_Qj X_ij^Q Y_lambda_j^Q.

    A block: X with C_nu_j, Y with c~. B block (TDHF note): X with c~, Y with
    the plain occupied coefficient."""
    return np.einsum('ijQ,rjQ->ri', x, y)


def b_trial_pair(s, half):
    """MK Table 1 step 2(a) with C_nu_j interchanged by c~_nu_j (TDHF note):
    U_ij^P = sum_nu I_i_nu^P c~_nu_j."""
    return np.einsum('ivP,vj->ijP', s, half)


def rpa_b_exchange(half, orbo, orbv, raw, vinv):
    """B-block exchange sum_jb (ib|ja) c^b_j via the TDHF note: the trial
    vector sits on the X leg (U_ij with c~), the Y leg is the occupied pair."""
    s = occupied_half(orbo, raw)
    u = metric_pairs(b_trial_pair(s, half), vinv)
    return output_virtual(exchange_w(u, s.transpose(1, 0, 2)), orbv)


def output_occupied(z, orbo):
    """MK Table 1 step 2(d): Z~_lambda_i = sum_sigma C_sigma_i Z_lambda_sigma."""
    return np.einsum('si,rs->ri', orbo, z)


def output_virtual(m, orbv):
    """MK Table 1 step 2(d): sigma_ia = sum_lambda C_lambda_a M_lambda_i."""
    return np.einsum('ra,ri->ia', orbv, m)


def fock_terms(vector, eo, ev):
    """MK Table 1 steps 3(a)-3(b), canonical (diagonal) Fock matrices."""
    return (np.einsum('ab,ib->ia', np.diag(ev), vector)
            - np.einsum('ij,ja->ia', np.diag(eo), vector))


def mk_response(vector, orbo, orbv, eo, ev, raw, vinv,
                coulomb_factor=1.0, exchange_factor=1.0, with_fock=True):
    """MK Table 1 A-block sigma vector for one trial vector.

    coulomb_factor: 1 for singlet, 0 for triplet (the printed 2 in step 2(d)
    is always applied). exchange_factor: alpha_X (1 for CIS/TDHF, c_x for
    hybrid TDDFT). with_fock adds steps 3(a)-3(b).
    """
    half = half_transform(vector, orbv)
    density = response_density(half, orbo)
    z = response_coulomb(density, raw, vinv)
    w = response_exchange(half, orbo, raw, vinv)
    m = 2 * coulomb_factor * output_occupied(z, orbo) - exchange_factor * w
    sigma = output_virtual(m, orbv)
    if with_fock:
        sigma = sigma + fock_terms(vector, eo, ev)
    return sigma


def rpa_b_response(vector, orbo, orbv, raw, vinv,
                   coulomb_factor=1.0, exchange_factor=1.0):
    """B-block sigma vector: 2*sum_jb (ia|jb) c^b_j - alpha_X*sum_jb (ib|ja) c^b_j.

    No Fock/diagonal contribution (B has no orbital-energy term).
    """
    half = half_transform(vector, orbv)
    density = response_density(half, orbo)
    z = response_coulomb(density, raw, vinv)
    w = rpa_b_exchange(half, orbo, orbv, raw, vinv)
    m = 2 * coulomb_factor * output_occupied(z, orbo)
    return output_virtual(m, orbv) - exchange_factor * w
