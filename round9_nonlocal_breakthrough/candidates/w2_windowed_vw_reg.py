#!/usr/bin/env python3
"""Two-pole Lindhard KEDF with a smooth windowed vW regulator.

The nonnegative TF/2-floored two-pole Pauli energy is unchanged.  A bounded
correction -(8/9)*Integral(tau_vW*H*(1-H)), H=S^2/(1+S^2),
uses the natural partition window S^2/(1+S^2)^2.  It acts at intermediate
reduced gradients and switches off smoothly in extreme tails.  It is
O(epsilon^6) about a UEG, preserving the full quadratic Lindhard response
and Nyquist symbol.  With J=H+S*d/dS[H(1-H)]=S^2*(3-S^2)/(1+S^2)^3,
the combined gradient flux coefficient 1-(8/9)*J is at least 0.6630775;
H(1-H)<=1/4 also makes the energy correction bounded by 2/9 of T_vW.
The constant 8/9 is the exact GEA2/single-orbital vW reduction; no
benchmark parameter is introduced.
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
C_VW = 8.0 / 9.0

METADATA = {
    "name": "w2_windowed_vw_reg",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Exact-GEA4 floored two-pole KEDF with an elliptic intermediate-reduced-gradient partition-window vW regulator",
}


def sympy_expression() -> str:
    return (
        "T_vW+C_TF*Integral(rho^(5/3)*Phi(z))-(8/9)*Integral(tau_vW*H(S)); "
        "H(S)=S^2/(1+S^2)^2; S=grad_sqrt_rho_sq/(C_F*rho^(5/3)); "
        "z=2*(u1/rho)^(5/3)-(u2/rho)^(5/3); u_j=R_j*rho; "
        "R_j=(1-div(ell_j^2*grad))^-1; ell_j^-2=a_j*kF^2; "
        "Phi=z for z>=1; Phi=1/2 for z<=0; Phi=1/2+z^3-z^4/2 inside; "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); "
        "partition_window_vw_regulator_flux_min_06630775"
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


def _regulator(s):
    """H=S^2/(1+S^2)^2, S H', and J=H+S H', overflow safely."""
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


def _fields(rho_p, active, safe, solve, grad_dot):
    kf2 = C_F * safe ** (2.0 / 3.0)
    d1 = A1 * kf2
    d2 = A2 * kf2
    valid = active & np.isfinite(d2) & (d2 > 0.0)
    ell1 = np.where(valid, 1.0 / d1, 0.0)
    ell2 = np.where(valid, 1.0 / d2, 0.0)
    u1 = solve(rho_p, ell1)
    u2 = solve(rho_p, ell2)
    up1 = np.maximum(u1, 0.0)
    up2 = np.maximum(u2, 0.0)
    rho53 = safe ** (5.0 / 3.0)
    z = np.where(active, (2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0)) / rho53, 0.0)
    phi, phip = _phi(z)
    lam1 = (10.0 / 3.0) * phip * up1 ** (2.0 / 3.0)
    lam2 = -(5.0 / 3.0) * phip * up2 ** (2.0 / 3.0)
    w1 = solve(lam1, ell1)
    w2 = solve(lam2, ell2)
    h1 = ell1 * ell1 * grad_dot(w1, u1)
    h2 = ell2 * ell2 * grad_dot(w2, u2)
    f_rho = (5.0 / 3.0) * safe ** (2.0 / 3.0) * (phi - z * phip)
    direct = f_rho + w1 + w2 + np.where(valid, (2.0 / 3.0) * (h1 * d1 + h2 * d2) / safe, 0.0)
    return np.where(active, rho53 * phi, 0.0), np.where(active, direct, 0.0)


def _core(rho, grad, integrate, solve, grad_dot, psi_adjoint):
    rho_p, active, safe = _parts(rho)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grad(psi)
    g2 = sum(g * g for g in gp)
    t_vw = integrate(0.5 * g2)
    ep, vp = _fields(rho_p, active, safe, solve, grad_dot)
    t_p = TF_C3 * integrate(ep)

    s = np.where(active, g2 / (C_F * safe ** (5.0 / 3.0)), 0.0)
    h, shp, j = _regulator(s)
    t_reg = -C_VW * integrate(0.5 * g2 * h)
    direct_reg = np.where(active, C_VW * (5.0 / 6.0) * g2 * shp / safe, 0.0)
    flux = tuple(np.where(active, -C_VW * j * g, 0.0) for g in gp)
    v_reg = np.where(active, direct_reg + psi_adjoint(flux) / (2.0 * psi_safe), 0.0)
    v_p = TF_C3 * vp + v_reg
    return float(t_vw + t_p + t_reg), v_p


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-11, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    energy, v_p = _core(
        rho_p,
        lambda f: grid3d_grad(f, grid),
        lambda f: grid3d_integrate(f, grid),
        solve,
        gd,
        lambda flux: -grid3d_div(flux, grid),
    )
    psi = np.sqrt(rho_p)
    active = rho_p > 0.0
    psi_safe = np.where(active, psi, 1.0)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    v_s = v_vw + v_p
    return energy, v_s, v_p, v_s - tf_potential(rho_p)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    active = rho_p > 0.0
    psi_safe = np.where(active, psi, 1.0)
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    energy, v_p = _core(
        rho_p,
        lambda f: (radial_grad(f, r),),
        lambda f: radial_integrate(f, r),
        solve,
        gd,
        lambda flux: radial_grad_adjoint(flux[0], r),
    )
    v_vw = np.where(active, radial_grad_adjoint(radial_grad(psi, r), r) / (2.0 * psi_safe), 0.0)
    v_s = v_vw + v_p
    return energy, v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
