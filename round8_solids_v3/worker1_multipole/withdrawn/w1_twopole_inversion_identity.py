#!/usr/bin/env python3
"""Positive two-pole Lindhard KEDF with a singlet TF/2 lower envelope.

u_j=R_j rho, R_j=(1-div(ell_j^2 grad))^-1, ell_j^-2=a_j k_F^2.
The bare nonlocal Pauli density is C_TF*rho^(5/3)*z with
z=2(u1/rho)^(5/3)-(u2/rho)^(5/3).  The exact UEG/GEA2/GEA4 pole
constants are alpha1=4/3+sqrt(116/135), alpha2=alpha1+delta, a_j=4/alpha_j.
The energy uses C_TF*rho^(5/3)*Phi(z), where Phi=z for z>=1,
Phi=1/2 for z<=0 and Phi=1/2+z^3-z^4/2 between.  Phi is monotone,
Phi>=max(z,1/2), and matches value, slope and curvature at both joins.
Thus the complete quadratic Lindhard response is unchanged and
T_P>=T_TF/2 pointwise.  The base T_vW is the exact discrete sqrt-rho
functional.  Both resolvent adjoints include lambda_j=dF/du_j.
For vacuum inversion q0=1-rho/(R0 rho), define the C^2 smoothstep
nu=10*q0^3-15*q0^4+6*q0^5 inside (0,1), zero below and one above.
The pole lengths are ell_j^2=(1-nu(q0))/(a_j kF^2): bulk regions retain
pure Fermi screening while genuine inverted tails approach the identity.
There is no gradient-flux term; the base-screen adjoint is exact.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from verifier.operators import (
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

METADATA = {
    "name": "w1_twopole_inversion_identity",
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
        "R_j=(1-div(ell_j^2*grad))^-1; ell_j^2=(1-nu(q0))/(a_j*kF^2); "
        "q0=1-rho/(R0*rho); nu=10*q0^3-15*q0^4+6*q0^5 inside (0,1); "
        "Phi(z)=z for z>=1; Phi=1/2 for z<=0; Phi=1/2+z^3-z^4/2 inside; "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); singlet_TF_floor_C2_inversion_identity"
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


def _smoothstep(q):
    qc = np.clip(np.asarray(q, dtype=float), 0.0, 1.0)
    nu = qc**3 * (10.0 - 15.0 * qc + 6.0 * qc * qc)
    nup = 30.0 * qc * qc * (1.0 - qc) ** 2
    return nu, nup


def _fields(rho_p, active, safe, a1, a2, solve1, solve2, gd1, gd2):
    kF2 = C_F * safe ** (2.0 / 3.0)
    d2 = a2 * kF2
    valid = active & np.isfinite(d2) & (d2 > 0.0)
    ellf0 = np.where(valid, 1.0 / (a1 * kF2), 0.0)
    ellf1 = ellf0
    ellf2 = np.where(valid, 1.0 / d2, 0.0)
    u0 = solve1(rho_p, ellf0)
    u0pos = active & (u0 > 0.0)
    u0safe = np.where(u0pos, u0, 1.0)
    q0 = np.where(u0pos, 1.0 - rho_p / u0safe, 0.0)
    nu, nup = _smoothstep(q0)
    remaining = np.clip(1.0 - nu, 0.0, 1.0)
    ell1 = np.where(valid, remaining * ellf1, 0.0)
    ell2 = np.where(valid, remaining * ellf2, 0.0)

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
    g1 = -gd1(w1, u1)
    g2 = -gd2(w2, u2)

    # A_nu multiplies delta(q0) after the ell_j^2=(1-nu)ell_F,j^2 chain.
    A_nu = gd1(w1, u1) * ellf1 + gd2(w2, u2) * ellf2
    x_u0 = A_nu * nup * rho_p / (u0safe * u0safe)
    p0 = solve1(x_u0, ellf0)
    base_direct = (2.0 / 3.0) * gd1(p0, u0) * ellf0 / safe
    f_rho = (5.0 / 3.0) * safe ** (2.0 / 3.0) * (phi - z * phip)
    direct = f_rho + w1 + w2 + p0 + base_direct
    direct = direct - (2.0 / 3.0) * (g1 * ell1 + g2 * ell2) / safe
    direct = direct - np.where(u0pos, A_nu * nup / u0safe, 0.0)
    return np.where(active, rho53 * phi, 0.0), np.where(active, direct, 0.0)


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
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-11, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    ep, vp = _fields(rho_p, active, safe, A1, A2, solve, solve, gd, gd)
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
    ep, vp = _fields(rho_p, active, safe, A1, A2, solve, solve, gd, gd)
    t_s = t_vw + TF_C3 * radial_integrate(ep, r)
    v_s = v_vw + TF_C3 * vp
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
