#!/usr/bin/env python3
"""Nyquist-floored exact-GEA4 three-pole nonlocal KEDF.

The Pauli energy is C_TF*rho^(5/3)*Phi(z), with
z=c0+sum_j c_j*(u_j/rho)^(5/3), u_j=R_j*rho and
ell_j^-2=(4/alpha_j)*k_F^2.  The fixed alpha=(4,32,128), c0=1/16,
c=(8743/8370,-733/6480,76/12555) solve exactly
c0+sum(c)=1, sum(c*alpha)=4/3, sum(c*alpha^2)=8/135.
Consequently UEG, GEA2 and GEA4 are exact and the quadratic symbol is
K_s/K_TF=3*eta^2+c0+sum_j c_j/(1+alpha_j*eta^2)^2.
The positive local floor and small third residue raise the even-grid
Nyquist response without a PSD exact-crossover construction.

Phi is the C2 monotone singlet envelope Phi>=max(z,1/2), with Phi=z for
z>=1 and zero curvature at z=1.  Thus T_P>=T_TF/2 and the complete
quadratic response is unchanged.  The exact 8/9 partition-window vW
regulator is O(epsilon^6), so it changes neither GEA4 nor that response.
All weighted sources and ellipticity fluxes use exact discrete adjoints.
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
ALPHAS = (4.0, 32.0, 128.0)
A = tuple(4.0 / alpha for alpha in ALPHAS)
C0 = 1.0 / 16.0
C = (8743.0 / 8370.0, -733.0 / 6480.0, 76.0 / 12555.0)
C_VW = 8.0 / 9.0

METADATA = {
    "name": "synth_nl_b",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Exact-GEA4 rational three-pole nonlocal KEDF with positive 1/16 "
        "Nyquist floor, C2 singlet coercivity and partition-window vW regulator"
    ),
}


def sympy_expression() -> str:
    return (
        "T_vW+C_TF*Integral(rho^(5/3)*Phi(z))-(8/9)*Integral(tau_vW*W(S)); "
        "z=1/16+(8743/8370)*(u1/rho)^(5/3)-(733/6480)*(u2/rho)^(5/3)"
        "+(76/12555)*(u3/rho)^(5/3); u_j=R_j*rho; "
        "R_j=(1-div(ell_j^2*grad))^-1; ell_j^-2=(4/alpha_j)*kF^2; "
        "alpha=(4,32,128); W(S)=S^2/(1+S^2)^2; "
        "S=grad_sqrt_rho_sq/(C_F*rho^(5/3)); "
        "Phi=z for z>=1; Phi=1/2 for z<=0; Phi=1/2+z^3-z^4/2 inside; "
        "exact_UEG_GEA2_GEA4_rational_triplet_nyquist_floor_full_adjoints"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _phi(z):
    """C2 monotone Phi>=max(z,1/2), exact through second order at z=1."""
    zc = np.clip(z, 0.0, 1.0)
    mid = 0.5 + zc**3 - 0.5 * zc**4
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, mid, 0.5))
    pmid = zc * zc * (3.0 - 2.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, pmid, 0.0))
    return phi, phip


def _regulator(s):
    """W=S^2/(1+S^2)^2, S W', and J=W+S W', overflow safely."""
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
    valid = active & np.isfinite(kf2) & (kf2 > 0.0)
    rho53 = safe ** (5.0 / 3.0)
    poles = []
    z = np.full_like(rho_p, C0)
    for apole, cpole in zip(A, C):
        d = apole * kf2
        ell = np.where(valid, 1.0 / d, 0.0)
        u = solve(rho_p, ell)
        up = np.maximum(u, 0.0)
        poles.append((d, ell, u, up, cpole))
        z = z + np.where(active, cpole * up ** (5.0 / 3.0) / rho53, 0.0)
    z = np.where(active, z, 0.0)
    phi, phip = _phi(z)

    # At fixed pole fields, dz/drho=-(5/3)(z-c0)/rho.  The c0
    # correction is essential when the local Nyquist-floor term is present.
    direct = (5.0 / 3.0) * safe ** (2.0 / 3.0) * (phi - (z - C0) * phip)
    for d, ell, u, up, cpole in poles:
        source = cpole * (5.0 / 3.0) * phip * up ** (2.0 / 3.0)
        w = solve(source, ell)
        h = ell * ell * grad_dot(w, u)
        direct += w + np.where(valid, (2.0 / 3.0) * h * d / safe, 0.0)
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
    if rho_p.ndim != 3 or tuple(rho_p.shape) != tuple(grid.get("shape", rho_p.shape)):
        raise ValueError("rho must match the 3D grid")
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
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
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
