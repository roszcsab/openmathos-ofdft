#!/usr/bin/env python3
"""Positive rho0-free HC/WGC squared-two-pole kernel, GEA2 floor and O(S^2) source envelope.

f=rho**(5/6), R_j=(1-div(ell_j**2 grad))**-1 and
E_P=C_TF*Integral(f*((13/45)*f+(64/45)*R_1**2*f-(32/45)*R_2**2*f)).
Since a_2>a_1, R_1**2>=R_2**2 and E_P>=0.  The UEG Pauli response is
1/9+(8/9)*(2*R_1**2-R_2**2)>=1/9, including the finite-volume Nyquist
symbol.  Exact GEA2/GEA4 fix a_1=3/2+sqrt(131/30)/2 and
a_2=3/2+sqrt(131/30).  No rho0, fitted
constant, custom operator, or orbital solver is used.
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
DELTA = math.sqrt(131.0 / 30.0)
A1 = 3.0 / 2.0 + 0.5 * DELTA
A2 = 3.0 / 2.0 + DELTA
D1 = 4.0 / A1
D2 = 4.0 / A2
C0 = 13.0 / 45.0
C1 = 64.0 / 45.0
C2 = -32.0 / 45.0
TAIL_B = 1.0 / 9.0
GAMMA = 3.0 * math.pi**2

METADATA = {
    "name": "w5_hc_positive_squared_gea2_floor_s4_source",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive HC symmetric local-TF plus ordered squared two-Helmholtz kernel; exact UEG/GEA2/GEA4 and strictly positive all-mode Pauli response",
}


def sympy_expression():
    return (
        "T_vW+C_TF*Integral(f*((13/45)*f+(64/45)*R1^2*f-(32/45)*R2^2*f)); "
        "f=rho^(5/6); Rj=(1-div(ellj^2*grad))^-1; "
        "f=rho^(5/6)*(1+3*pi^2*S^2)^(-1/4); S=grad_ln_rho_sq/(4*kF^2); ellj^-2=(4/aj)*kF^2; "
        "a1=3/2+sqrt(131/30)/2; a2=3/2+sqrt(131/30); "
        "Pauli_response=1/9+(8/9)*(2*R1^2-R2^2); exact_UEG_GEA2_GEA4; positive_ordered_squared_gea2_floor_s4_source"
    )


def _source(S):
    """phi=(1+3*pi^2*S^2)^(-1/4), phip=dphi/dS; phi=1+O(S^2)."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    small = S < 1.0e150
    logden = np.empty_like(S)
    if np.any(small):
        logden[small] = np.log1p(GAMMA * S[small] * S[small])
    if np.any(~small):
        logden[~small] = math.log(GAMMA) + 2.0 * np.log(S[~small])
    phi = np.exp(-0.25 * logden)
    ratio = np.empty_like(S)
    if np.any(small):
        ratio[small] = GAMMA * S[small] / (1.0 + GAMMA * S[small] * S[small])
    if np.any(~small):
        ratio[~small] = 1.0 / S[~small]
    return phi, -0.5 * phi * ratio


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _pole(f, ell2, solve, grad_dot):
    u1 = solve(f, ell2)
    u2 = solve(u1, ell2)
    return f * u2, u2, 2.0 * ell2 * ell2 * grad_dot(u1, u2)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda x, y: grid3d_helmholtz_grad_dot(x, y, grid)
    if np.all(active):
        gl = grid3d_grad(np.log(safe), grid)
        q2 = sum(q * q for q in gl)
        t_vw = grid3d_integrate(rho_p * q2 / 8.0, grid)
        v_vw = q2 / 8.0 - grid3d_div(tuple(rho_p * q for q in gl), grid) / (4.0 * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell1 = 1.0 / (D1 * kf2)
        ell2 = 1.0 / (D2 * kf2)
        S = q2 / (4.0 * kf2)
        phi, phip = _source(S)
        ratio = phip / phi
        f = safe ** P * phi
        ed1, u1, h1 = _pole(f, ell1, solve, gd)
        ed2, u2, h2 = _pole(f, ell2, solve, gd)
        W = C0 * f * f + C1 * ed1 + C2 * ed2
        t_p = TF_C3 * grid3d_integrate(W, grid)
        H1 = TF_C3 * C1 * h1
        H2 = TF_C3 * C2 * h2
        direct = 2.0 * TF_C3 * W * (P - (2.0 / 3.0) * S * ratio) / safe
        direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
        source_flux = tuple(TF_C3 * W * ratio * q / kf2 for q in gl)
        v_p = direct - grid3d_div(source_flux, grid) / safe
    else:
        psi = np.sqrt(rho_p)
        psi_safe = np.where(active, psi, 1.0)
        gp = grid3d_grad(psi, grid)
        t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
        if bool(grid.get("periodic", True)):
            v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
        else:
            v_vw = vw_potential_3d(rho_p, grid)
        gr = grid3d_grad(rho_p, grid)
        q2 = sum(g * g for g in gr) / (safe * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
        ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
        S = q2 / (4.0 * kf2)
        phi, phip = _source(S)
        ratio = phip / phi
        f = rho_p ** P * phi
        ed1, u1, h1 = _pole(f, ell1, solve, gd)
        ed2, u2, h2 = _pole(f, ell2, solve, gd)
        W = C0 * f * f + C1 * ed1 + C2 * ed2
        t_p = TF_C3 * grid3d_integrate(W, grid)
        H1 = TF_C3 * C1 * h1
        H2 = TF_C3 * C2 * h2
        direct = 2.0 * TF_C3 * W * (P - (8.0 / 3.0) * S * ratio) / safe
        direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
        source_flux = tuple(TF_C3 * W * ratio * g / (kf2 * safe * safe) for g in gr)
        v_p = np.where(active, direct - grid3d_div(source_flux, grid), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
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
    solve = lambda f, e: radial_helmholtz_solve(f, e, r)
    gd = lambda x, y: radial_helmholtz_grad_dot(x, y, r)
    if np.all(active):
        q = radial_grad(np.log(safe), r)
        q2 = q * q
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell1 = 1.0 / (D1 * kf2)
        ell2 = 1.0 / (D2 * kf2)
        S = q2 / (4.0 * kf2)
        phi, phip = _source(S)
        ratio = phip / phi
        f = safe ** P * phi
        ed1, u1, h1 = _pole(f, ell1, solve, gd)
        ed2, u2, h2 = _pole(f, ell2, solve, gd)
        W = C0 * f * f + C1 * ed1 + C2 * ed2
        t_p = TF_C3 * radial_integrate(W, r)
        H1 = TF_C3 * C1 * h1
        H2 = TF_C3 * C2 * h2
        direct = 2.0 * TF_C3 * W * (P - (2.0 / 3.0) * S * ratio) / safe
        direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
        source_flux = TF_C3 * W * ratio * q / kf2
        v_p = direct + radial_grad_adjoint(source_flux, r) / safe
    else:
        gr = radial_grad(rho_p, r)
        q2 = gr * gr / (safe * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
        ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
        S = q2 / (4.0 * kf2)
        phi, phip = _source(S)
        ratio = phip / phi
        f = rho_p ** P * phi
        ed1, u1, h1 = _pole(f, ell1, solve, gd)
        ed2, u2, h2 = _pole(f, ell2, solve, gd)
        W = C0 * f * f + C1 * ed1 + C2 * ed2
        t_p = TF_C3 * radial_integrate(W, r)
        H1 = TF_C3 * C1 * h1
        H2 = TF_C3 * C2 * h2
        direct = 2.0 * TF_C3 * W * (P - (8.0 / 3.0) * S * ratio) / safe
        direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
        source_flux = TF_C3 * W * ratio * gr / (kf2 * safe * safe)
        v_p = np.where(active, direct + radial_grad_adjoint(source_flux, r), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
