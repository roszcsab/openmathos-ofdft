#!/usr/bin/env python3
"""Ordered-square rho^(5/6) KEDF with Nyquist floor and singlet envelope.

The bare kernel is K=(1/4)I+(3/2)R_1**2-(3/4)R_2**2, with
ell_j^-2=(4/a_j)k_F**2, a_1=8(8+sqrt(31))/45, and
a_2=16(4+sqrt(31))/45.  Exact UEG/GEA2/GEA4 hold and
K_P/K_TF=1/16+(15/16)(2R_1**2-R_2**2)>=1/16.
With f=rho**(5/6), U=Kf, z=U/f, the energy is C_TF f**2 Phi(z).
Phi=z above one, Phi=3/5 below zero, and Phi=3/5+z**4-3*z**5/5
between.  Phi is C2, monotone, Phi>=max(z,1/2), and matches the bare value and slope at z=1,
with zero curvature there.  Thus T_P>=3*T_TF/5 and the complete quadratic
response is unchanged.  Both squared-resolvent adjoint chains and all
ellipticity sensitivities are included exactly.  The additional bounded correction -(8/9)*Integral(tau_vW*S^2/(1+S^2)^2) is O(epsilon^6) about a UEG and has combined vW flux coefficient at least 0.6630775.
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
P = 5.0 / 6.0
A1 = 8.0 * (8.0 + math.sqrt(31.0)) / 45.0
A2 = 16.0 * (4.0 + math.sqrt(31.0)) / 45.0
D1 = 4.0 / A1
D2 = 4.0 / A2
C0 = 1.0 / 4.0
C1 = 3.0 / 2.0
C2 = -3.0 / 4.0
C_VW = 8.0 / 9.0

METADATA = {
    "name": "w3_pos2sq_floor35_windowed",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Nyquist-stable ordered-square rho^(5/6) KEDF with singlet floor and an elliptic 8/9 partition-window vW regulator",
}


def sympy_expression() -> str:
    return (
        "T_vW=Integral(|grad sqrt(rho)|^2/2); "
        "T_P=C_TF*Integral(f^2*Phi(((1/4)*f+(3/2)*u12-(3/4)*u22)/f)); "
        "f=rho^(5/6); u12=R1^2*f; u22=R2^2*f; "
        "Rj=(1-div(ellj^2*grad))^-1; ellj^-2=(4/aj)*kF^2; "
        "a1=8*(8+sqrt(31))/45; a2=16*(4+sqrt(31))/45; "
        "Phi(z)=z for z>=1; Phi(z)=3/5 for z<=0; Phi=3/5+z^4-3*z^5/5 inside; "
        "Pauli_response=1/16+(15/16)*(2*R1^2-R2^2); floor35_full_squared_adjoints"
    )


def _regulator(s):
    """W=S^2/(1+S^2)^2, S W_S, and J=W+S W_S, overflow safely."""
    s = np.maximum(np.asarray(s, dtype=float), 0.0)
    small = s <= 1.0
    h = np.empty_like(s)
    shp = np.empty_like(s)
    j = np.empty_like(s)
    if np.any(small):
        x = s[small] * s[small]
        den = 1.0 + x
        h[small] = x / (den * den)
        shp[small] = 2.0 * x * (1.0 - x) / (den * den * den)
        j[small] = x * (3.0 - x) / (den * den * den)
    if np.any(~small):
        y = 1.0 / (s[~small] * s[~small])
        den = 1.0 + y
        h[~small] = y / (den * den)
        shp[~small] = 2.0 * y * (y - 1.0) / (den * den * den)
        j[~small] = y * (3.0 * y - 1.0) / (den * den * den)
    return h, shp, j


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _fields(f, ell1, ell2, solve, grad_dot):
    u11 = solve(f, ell1)
    u12 = solve(u11, ell1)
    u21 = solve(f, ell2)
    u22 = solve(u21, ell2)
    U = C0 * f + C1 * u12 + C2 * u22
    positive_f = f > 0.0
    fsafe = np.where(positive_f, f, 1.0)
    z = np.where(positive_f, U / fsafe, 0.0)
    zc = np.clip(z, 0.0, 1.0)
    phi_mid = 0.6 + zc**4 - 0.6 * zc**5
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, phi_mid, 0.6))
    phip_mid = zc**3 * (4.0 - 3.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, phip_mid, 0.0))
    lam = f * phip
    v11 = solve(lam, ell1)
    v12 = solve(v11, ell1)
    v21 = solve(lam, ell2)
    v22 = solve(v21, ell2)
    source = f * (2.0 * phi - z * phip) + C0 * lam + C1 * v12 + C2 * v22
    s1 = C1 * ell1 * ell1 * (
        grad_dot(v11, u12) + grad_dot(v12, u11)
    )
    s2 = C2 * ell2 * ell2 * (
        grad_dot(v21, u22) + grad_dot(v22, u21)
    )
    return f * f * phi, source, s1, s2


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-11, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    kf2 = C_F * safe ** (2.0 / 3.0)
    ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
    ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
    f = rho_p**P
    ed, source, s1, s2 = _fields(f, ell1, ell2, solve, gd)
    t_p = TF_C3 * grid3d_integrate(ed, grid)
    H1 = TF_C3 * s1
    H2 = TF_C3 * s2
    direct = TF_C3 * P * source * f / safe
    direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
    v_p = np.where(active, direct, 0.0)
    g2 = sum(g * g for g in gp)
    s = np.where(active, g2 / (C_F * safe ** (5.0 / 3.0)), 0.0)
    h, shp, j = _regulator(s)
    t_reg = -C_VW * grid3d_integrate(0.5 * g2 * h, grid)
    direct_reg = np.where(active, C_VW * (5.0 / 6.0) * g2 * shp / safe, 0.0)
    flux = tuple(np.where(active, -C_VW * j * g, 0.0) for g in gp)
    v_reg = np.where(active, direct_reg - grid3d_div(flux, grid) / (2.0 * psi_safe), 0.0)
    t_s = t_vw + t_p + t_reg
    v_s = v_vw + v_p + v_reg
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * gp * gp, r)
    v_vw = np.where(active, radial_grad_adjoint(gp, r) / (2.0 * psi_safe), 0.0)
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    kf2 = C_F * safe ** (2.0 / 3.0)
    ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
    ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
    f = rho_p**P
    ed, source, s1, s2 = _fields(f, ell1, ell2, solve, gd)
    t_p = TF_C3 * radial_integrate(ed, r)
    H1 = TF_C3 * s1
    H2 = TF_C3 * s2
    direct = TF_C3 * P * source * f / safe
    direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
    v_p = np.where(active, direct, 0.0)
    g2 = gp * gp
    s = np.where(active, g2 / (C_F * safe ** (5.0 / 3.0)), 0.0)
    h, shp, j = _regulator(s)
    t_reg = -C_VW * radial_integrate(0.5 * g2 * h, r)
    direct_reg = np.where(active, C_VW * (5.0 / 6.0) * g2 * shp / safe, 0.0)
    flux = np.where(active, -C_VW * j * gp, 0.0)
    v_reg = np.where(active, direct_reg + radial_grad_adjoint(flux, r) / (2.0 * psi_safe), 0.0)
    t_s = t_vw + t_p + t_reg
    v_s = v_vw + v_p + v_reg
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
