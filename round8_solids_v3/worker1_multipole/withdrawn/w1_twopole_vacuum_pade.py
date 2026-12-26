#!/usr/bin/env python3
"""Positive-energy two-pole Lindhard KEDF with a smooth vacuum clamp.

u_j=(1-div(ell_j^2 grad))^-1 rho, Phi_j=C_TF*integral u_j^(5/3),
T_s=T_vW+2 Phi_1-Phi_2.  The exact UEG/GEA2/GEA4 pole constants are
alpha_1=4/3+sqrt(116/135), alpha_2=alpha_1+delta, a_j=4/alpha_j.
With Q=grad(log rho), S=|Q|^2/(4 k_F^2), beta=1/9 and H=S/(1+S),
ell_j^-2=a_j (k_F^2+beta |Q|^2 H).  The correction is O(S^2)=O(s^4)
about a UEG, hence leaves the complete quadratic Lindhard response and
GEA2/GEA4 invariant.  At large S it caps ell_j by |Q|^-1 in vacuum tails;
ordinary bulk regions remain Fermi-screened.  Zero-density cells decouple.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from verifier.operators import (
    grid3d_div,
    grid3d_grad,
    grid3d_helmholtz_grad_dot,
    grid3d_helmholtz_solve,
    grid3d_integrate,
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

TF_V = (5.0 / 3.0) * TF_C3
C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0

METADATA = {
    "name": "w1_twopole_vacuum_pade",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive-energy exact-GEA4 two-pole Helmholtz KEDF; smooth O(s^4) Pade vacuum-only gradient clamp", 
}


def sympy_expression() -> str:
    return (
        "T_vW+2*C_TF*Integral(u1^(5/3))-C_TF*Integral(u2^(5/3)); "
        "u1=L_helmholtz(ell1)^(-1)*rho; u2=L_helmholtz(ell2)^(-1)*rho; "
        "ell_j^-2=a_j*(kF^2+grad_ln_rho_sq*S/(9*(1+S))); "
        "S=grad_ln_rho_sq/(4*kF^2); alpha1=4/3+sqrt(116/135); "
        "alpha2=alpha1+sqrt(116/135); response_invisible_pade_vacuum_clamp"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _pade(S):
    """H=S/(1+S), H'=dH/dS and B=H+S H', overflow-safe."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    small = S < 1.0
    H = np.empty_like(S)
    Hp = np.empty_like(S)
    if np.any(small):
        den = 1.0 + S[small]
        H[small] = S[small] / den
        Hp[small] = 1.0 / (den * den)
    if np.any(~small):
        inv = 1.0 / S[~small]
        den = 1.0 + inv
        H[~small] = 1.0 / den
        Hp[~small] = inv * inv / (den * den)
    return H, Hp, H + S * Hp


def _screen(rho_p, active, safe, a, q2):
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    H, Hp, B = _pade(S)
    den = a * (kF2 + BETA * q2 * H)
    valid = active & np.isfinite(den) & (den > 0.0)
    ell2 = np.where(valid, 1.0 / den, 0.0)
    return ell2, valid, kF2, S, Hp, B


def _pole3d(rho_p, active, safe, grad_log, a, grid):
    q2 = sum(q * q for q in grad_log)
    ell2, valid, kF2, S, Hp, B = _screen(rho_p, active, safe, a, q2)
    u = grid3d_helmholtz_solve(rho_p, ell2, grid, tol=1.0e-13, maxiter=3000)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(up ** (5.0 / 3.0), grid)
    w = grid3d_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, grid,
                               tol=1.0e-13, maxiter=3000)
    face = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    dden = np.where(valid, a * (2.0 / 3.0) *
                    (kF2 - BETA * q2 * S * Hp) / safe, 0.0)
    direct = face * dden
    coeff = np.where(valid, 2.0 * a * BETA * face * B, 0.0)
    flux_div = grid3d_div(tuple(coeff * q for q in grad_log), grid)
    return energy, np.where(active, w + direct - flux_div / safe, 0.0)


def _pole_radial(rho_p, active, safe, grad_log, a, r):
    q2 = grad_log * grad_log
    ell2, valid, kF2, S, Hp, B = _screen(rho_p, active, safe, a, q2)
    u = radial_helmholtz_solve(rho_p, ell2, r)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(up ** (5.0 / 3.0), r)
    w = radial_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, r)
    face = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    dden = np.where(valid, a * (2.0 / 3.0) *
                    (kF2 - BETA * q2 * S * Hp) / safe, 0.0)
    direct = face * dden
    coeff = np.where(valid, 2.0 * a * BETA * face * B, 0.0)
    flux_adj = radial_grad_adjoint(coeff * grad_log, r)
    return energy, np.where(active, w + direct + flux_adj / safe, 0.0)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    grad_log = grid3d_grad(np.log(safe), grid)
    e1, v1 = _pole3d(rho_p, active, safe, grad_log, A1, grid)
    e2, v2 = _pole3d(rho_p, active, safe, grad_log, A2, grid)
    v_s = v_vw + 2.0 * v1 - v2
    return (float(t_vw + 2.0 * e1 - e2), v_s,
            v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p))


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)
    grad_log = radial_grad(np.log(safe), r)
    e1, v1 = _pole_radial(rho_p, active, safe, grad_log, A1, r)
    e2, v2 = _pole_radial(rho_p, active, safe, grad_log, A2, r)
    v_s = v_vw + 2.0 * v1 - v2
    return (float(t_vw + 2.0 * e1 - e2), v_s,
            v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p))
