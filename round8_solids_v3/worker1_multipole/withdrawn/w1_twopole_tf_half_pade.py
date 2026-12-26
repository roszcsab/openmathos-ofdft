#!/usr/bin/env python3
"""Positive two-pole Lindhard KEDF with a singlet TF/2 lower envelope.

u_j=R_j rho, R_j=(1-div(ell_j^2 grad))^-1.  With Q=grad(log rho),
S=|Q|^2/(4 k_F^2) and beta=1/9, ell_j^-2=a_j(k_F^2+beta |Q|^2 S/(1+S)).
The gradient term is O(s^4) about a UEG and caps vacuum-tail screening.
The bare nonlocal Pauli density is C_TF*rho^(5/3)*z with
z=2(u1/rho)^(5/3)-(u2/rho)^(5/3).  The exact UEG/GEA2/GEA4 pole
constants are alpha1=4/3+sqrt(116/135), alpha2=alpha1+delta, a_j=4/alpha_j.
The energy uses C_TF*rho^(5/3)*Phi(z), where Phi=z for z>=1,
Phi=1/2 for z<=0 and Phi=1/2+z^3-z^4/2 between.  Phi is monotone,
Phi>=max(z,1/2), and matches value, slope and curvature at both joins.
Thus the complete quadratic Lindhard response is unchanged and
T_P>=T_TF/2 pointwise.  The base T_vW is the exact discrete sqrt-rho
functional.  Both resolvent adjoints include lambda_j=dF/du_j.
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

C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0

METADATA = {
    "name": "w1_twopole_tf_half_pade",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive two-pole exact-GEA4 Lindhard KEDF with monotone singlet TF/2 lower envelope and full adjoints",
}


def sympy_expression() -> str:
    return (
        "T_vW=Integral(|grad sqrt(rho)|^2/2); "
        "T_P=C_TF*Integral(rho^(5/3)*Phi(z)); "
        "z=2*(u1/rho)^(5/3)-(u2/rho)^(5/3); u1=R1*rho; u2=R2*rho; "
        "R_j=(1-div(ell_j^2*grad))^-1; ell_j^-2=a_j*(kF^2+grad_ln_rho_sq*S/(9*(1+S))); S=grad_ln_rho_sq/(4*kF^2); "
        "Phi(z)=z for z>=1; Phi=1/2 for z<=0; Phi=1/2+z^3-z^4/2 inside; "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); singlet_TF_floor_pade_vacuum_clamp"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _phi(z):
    zc = np.clip(z, 0.0, 1.0)
    mid = 0.5 + zc**3 - 0.5 * zc**4
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, mid, 0.5))
    pmid = zc * zc * (3.0 - 2.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, pmid, 0.0))
    return phi, phip


def _pade(S):
    """H=S/(1+S), dH/dS and B=H+S H', without large-S overflow."""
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


def _fields(rho_p, active, safe, q2, a1, a2, solve1, solve2, gd1, gd2):
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    H, Hp, B = _pade(S)
    d1 = a1 * (kF2 + BETA * q2 * H)
    d2 = a2 * (kF2 + BETA * q2 * H)
    valid = active & np.isfinite(d2) & (d2 > 0.0)
    ell1 = np.where(valid, 1.0 / d1, 0.0)
    ell2 = np.where(valid, 1.0 / d2, 0.0)
    u1 = solve1(rho_p, ell1)
    u2 = solve2(rho_p, ell2)
    up1 = np.maximum(u1, 0.0)
    up2 = np.maximum(u2, 0.0)
    rho53 = safe ** (5.0 / 3.0)
    z = np.where(active, (2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0)) / rho53, 0.0)
    phi, phip = _phi(z)
    lam1 = (10.0 / 3.0) * phip * up1 ** (2.0 / 3.0)
    lam2 = -(5.0 / 3.0) * phip * up2 ** (2.0 / 3.0)
    w1 = solve1(lam1, ell1)
    w2 = solve2(lam2, ell2)
    h1 = ell1 * ell1 * gd1(w1, u1)
    h2 = ell2 * ell2 * gd2(w2, u2)
    f_rho = (5.0 / 3.0) * safe ** (2.0 / 3.0) * (phi - z * phip)
    d1rho = a1 * (2.0 / 3.0) * (kF2 - BETA * q2 * S * Hp) / safe
    d2rho = a2 * (2.0 / 3.0) * (kF2 - BETA * q2 * S * Hp) / safe
    direct = f_rho + w1 + w2 + np.where(valid, h1 * d1rho + h2 * d2rho, 0.0)
    coeff = np.where(valid, 2.0 * BETA * (a1 * h1 + a2 * h2) * B, 0.0)
    return (np.where(active, rho53 * phi, 0.0), np.where(active, direct, 0.0), coeff)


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
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    grad_log = grid3d_grad(np.log(safe), grid)
    q2 = sum(q * q for q in grad_log)
    ep, vp, coeff = _fields(rho_p, active, safe, q2, A1, A2, solve, solve, gd, gd)
    vp = np.where(active, vp - grid3d_div(tuple(coeff * q for q in grad_log), grid) / safe, 0.0)
    t_s = t_vw + TF_C3 * grid3d_integrate(ep, grid)
    v_s = v_vw + TF_C3 * vp
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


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
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    grad_log = radial_grad(np.log(safe), r)
    ep, vp, coeff = _fields(rho_p, active, safe, grad_log * grad_log, A1, A2, solve, solve, gd, gd)
    vp = np.where(active, vp + radial_grad_adjoint(coeff * grad_log, r) / safe, 0.0)
    t_s = t_vw + TF_C3 * radial_integrate(ep, r)
    v_s = v_vw + TF_C3 * vp
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
