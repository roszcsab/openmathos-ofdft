#!/usr/bin/env python3
"""Capped two-pole / minimax-envelope convex nonlocal KEDF.

The UEG quadratic response is the exact-GEA4 two-pole response of the
Round-8 near miss.  Away from that limit, a smooth partition of unity mixes
its positive Pauli energy with the positive minimax-Lindhard envelope.  The
partition weight is O(S^2) about a UEG and both energies are nonnegative.
The two-pole enhancement Phi is capped at 3/2 for z>1 with value, first and
second derivative matching at z=1; it is bounded below by 1/2 everywhere.
No density-, material-, or benchmark-dependent parameter is used.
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
B_REL = 1.6885144143956479
A_REL = math.sqrt((3.0 - B_REL) / 0.9)
F_ETA3 = 0.5 - (2.0 / 3.0) * math.log(2.0)
B_MINIMAX = 1.0 / (10.0 * F_ETA3)
A_MINIMAX = math.sqrt((3.0 - B_MINIMAX) / 0.9)
GAMMA = 3.0 * math.pi**2
BRIDGE_S0 = 5.0 / 2.0

METADATA = {
    "name": "w2_capped_convex",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Nonnegative convex O(S^2) bridge from capped exact-GEA4 two-pole response to the exact minimax-Lindhard envelope",
}


def sympy_expression() -> str:
    return (
        "T_vW+Integral((1-b)*E_twopole+b*tau_TF*F_minimax); "
        "b=(S/S0)^2/(1+(S/S0)^2); S=grad_sqrt_rho_sq/(C_F*rho^(5/3)); S0=5/2; "
        "E_twopole=C_TF*rho^(5/3)*Phi(z); z=2*(u1/rho)^(5/3)-(u2/rho)^(5/3); "
        "u_j=R_j*rho; R_j=(1-div(ell_j^2*grad))^-1; ell_j^-2=a_j*kF^2; "
        "Phi=1/2 for z<=0; Phi=1/2+z^3-z^4/2 for 0<z<1; "
        "Phi=3/2-exp(-2*(z-1)-2*(z-1)^2)/2 for z>=1; "
        "F_minimax=(w*sech(a_minimax*sqrt(S))+(1-w)*sech(a_relative*sqrt(S)))*(1+3*pi^2*S^2)^(-1/8); "
        "w=1/(1+3*pi^2*S^2); alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); "
        "positive_bounded_convex_nonlocal_bridge"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _phi(z):
    """Monotone C2 [1/2,3/2] envelope, identical to the old C2 data at z=1."""
    zc = np.clip(z, 0.0, 1.0)
    mid = 0.5 + zc**3 - 0.5 * zc**4
    pmid = zc * zc * (3.0 - 2.0 * zc)
    x = np.maximum(z - 1.0, 0.0)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        ex = np.exp(-2.0 * x * (1.0 + x))
    high = 1.5 - 0.5 * ex
    phigh = (1.0 + 2.0 * x) * ex
    phi = np.where(z >= 1.0, high, np.where(z > 0.0, mid, 0.5))
    phip = np.where(z >= 1.0, phigh, np.where(z > 0.0, pmid, 0.0))
    return phi, phip


def _sech_derivative(p, a):
    s = np.sqrt(p)
    x = a * s
    xc = np.minimum(x, 700.0)
    emx = np.exp(-xc)
    em2x = emx * emx
    den = 1.0 + em2x
    h = 2.0 * emx / den
    large = x > 1.0e-5
    xs = np.where(large, x, 1.0)
    ratio = np.where(
        large,
        (1.0 - em2x) / (den * xs),
        1.0 - x * x / 3.0 + 2.0 * x**4 / 15.0,
    )
    return h, -0.5 * a * a * ratio * h


def _enhancement(p):
    """Exact-Lindhard minimax/relative envelope and its S derivative."""
    p = np.maximum(np.asarray(p, dtype=float), 0.0)
    hg, dhg = _sech_derivative(p, A_MINIMAX)
    hr, dhr = _sech_derivative(p, A_REL)
    small = p < 1.0e150
    logden = np.empty_like(p)
    if np.any(small):
        logden[small] = np.log1p(GAMMA * p[small] * p[small])
    if np.any(~small):
        logden[~small] = math.log(GAMMA) + 2.0 * np.log(p[~small])
    w = np.exp(-logden)
    dw = np.empty_like(p)
    if np.any(small):
        dw[small] = -2.0 * GAMMA * p[small] * w[small] * w[small]
    if np.any(~small):
        dw[~small] = -2.0 * w[~small] / p[~small]
    h = w * hg + (1.0 - w) * hr
    dh = w * dhg + (1.0 - w) * dhr + dw * (hg - hr)
    g = np.exp(-0.125 * logden)
    ratio = np.empty_like(p)
    if np.any(small):
        ratio[small] = GAMMA * p[small] / (1.0 + GAMMA * p[small] * p[small])
    if np.any(~small):
        ratio[~small] = 1.0 / p[~small]
    f = h * g
    df = g * dh - 0.25 * ratio * f
    return f, df


def _nonlocal_fields(rho_p, active, safe, weight, solve, grad_dot):
    """Weighted two-pole energy and derivative; weight is INSIDE both adjoints."""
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
    lam1 = weight * (10.0 / 3.0) * phip * up1 ** (2.0 / 3.0)
    lam2 = -weight * (5.0 / 3.0) * phip * up2 ** (2.0 / 3.0)
    w1 = solve(lam1, ell1)
    w2 = solve(lam2, ell2)
    h1 = ell1 * ell1 * grad_dot(w1, u1)
    h2 = ell2 * ell2 * grad_dot(w2, u2)
    f_rho = weight * (5.0 / 3.0) * safe ** (2.0 / 3.0) * (phi - z * phip)
    direct = f_rho + w1 + w2 + np.where(valid, (2.0 / 3.0) * (h1 * d1 + h2 * d2) / safe, 0.0)
    energy = np.where(active, TF_C3 * rho53 * phi, 0.0)
    return energy, np.where(active, TF_C3 * direct, 0.0)


def _core(rho, grad, integrate, solve, grad_dot, psi_adjoint):
    rho_p, active, safe = _parts(rho)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grad(psi)
    g2 = sum(g * g for g in gp)
    t_vw = integrate(0.5 * g2)
    rho53 = safe ** (5.0 / 3.0)
    s = np.where(active, g2 / (C_F * rho53), 0.0)
    f, df = _enhancement(s)
    f = np.where(active, f, 0.0)
    df = np.where(active, df, 0.0)

    # The bridge is independent of the envelope's own internal Lindhard bridge.
    small = s < 1.0e150
    scaled2 = (s / BRIDGE_S0) ** 2
    logden = np.empty_like(s)
    if np.any(small):
        logden[small] = np.log1p(GAMMA * scaled2[small])
    if np.any(~small):
        logden[~small] = math.log(GAMMA / BRIDGE_S0**2) + 2.0 * np.log(s[~small])
    keep = np.exp(-logden)
    dkeep = np.empty_like(s)
    if np.any(small):
        dkeep[small] = -2.0 * GAMMA * s[small] * keep[small] * keep[small] / BRIDGE_S0**2
    if np.any(~small):
        dkeep[~small] = -2.0 * keep[~small] / s[~small]
    b = 1.0 - keep
    db = -dkeep

    e_n, v_n = _nonlocal_fields(rho_p, active, safe, keep, solve, grad_dot)
    e_m = np.where(active, TF_C3 * rho53 * f, 0.0)
    difference = e_m - e_n
    energy = t_vw + integrate(keep * e_n + b * e_m)

    direct = v_n + b * tf_potential(rho_p) * (f - s * df)
    direct = direct - np.where(active, (5.0 / 3.0) * difference * db * s / safe, 0.0)
    flux = tuple(
        np.where(active, (0.6 * b * df + 2.0 * difference * db / (C_F * rho53)) * g, 0.0)
        for g in gp
    )
    v_p = np.where(active, direct + psi_adjoint(flux) / (2.0 * psi_safe), 0.0)
    return float(energy), v_p


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-11, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    t_vw, v_p = _core(
        rho_p,
        lambda f: grid3d_grad(f, grid),
        lambda f: grid3d_integrate(f, grid),
        solve,
        gd,
        lambda flux: -grid3d_div(flux, grid),
    )
    # _core returns total energy (including vW); recompute only the standardized vW slot.
    psi = np.sqrt(rho_p)
    gp = grid3d_grad(psi, grid)
    active = rho_p > 0.0
    psi_safe = np.where(active, psi, 1.0)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    v_s = v_vw + v_p
    return float(t_vw), v_s, v_p, v_s - tf_potential(rho_p)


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
    return float(energy), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
