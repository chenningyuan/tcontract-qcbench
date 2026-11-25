#!/usr/bin/env python3
"""MO-basis RI-J/K response kernels J[Q] and K[Q].

The source is Neese and Olbrich, Chem. Phys. Lett. 362, 170 (2002),
Eqs. (23)-(24) and (30)-(31).  The paper's response is the occupied-virtual
block t_I^{jb} with output i,a; the corpus writes the same block for a
general occupied-virtual matrix Q_{jb}.  The Coulomb metric solve and the
V^{-1/2} integral transform are outside the binary corpus; the four
contractions below are the complete J[Q]/K[Q] kernel.
"""
import numpy as np


def ri_j_fit(raw_ia, q):
    """g_P = sum_jb (P|jb) Q_jb   (Neese Eq. 23)."""
    return np.einsum('Pjb,jb->P', raw_ia, q)


def ri_j_matrix(raw_ia, d):
    """J_ia[Q] = C_J sum_P (P|ia) d_P   (Neese Eq. 24)."""
    return np.einsum('Pia,P->ia', raw_ia, d)


def ri_k_aux(raw_tilde_vv, q):
    """X_P^ja = sum_b Q_jb (~P|ab)   (Neese Eq. 30)."""
    return np.einsum('Pab,jb->Pja', raw_tilde_vv, q)


def ri_k_matrix(raw_tilde_oo, x):
    """K_ia[Q] = -C_X sum_jP X_P^ja (ij|~P)   (Neese Eq. 31)."""
    return -np.einsum('Pja,Pij->ia', x, raw_tilde_oo)
