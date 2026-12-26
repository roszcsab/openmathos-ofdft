#!/usr/bin/env python3
"""Screened-(s_bar,q_tilde) source on a positive two-pole Lindhard KEDF.

Let S_j=(1-div(ell_j^2 grad))^-1 and Phi_j=C_TF*int u_j^(5/3),
u_j=S_j f.  The Pauli functional is 2*Phi_1-Phi_2, with the exact
UEG/GEA2/GEA4 pole constants alpha_1=4/3+sqrt(116/135),
alpha_2=alpha_1+sqrt(116/135), ell_j^-2=(4/alpha_j)(k_F^2+G/9),
G=|grad log rho|^2.  Thus ell_2>ell_1 and Phi_1>=Phi_2>=0.

The source is f=rho*h.  A second screen S_0, with
ell_0^-2=120*k_F^2+2*G, gives y=S_0 sqrt(rho), U=S_0 rho,
    z=(3/5)*s_bar^2=|grad y|^2/(2*C_TF*y^(10/3)),
    q_tilde=1-rho/U,
    h=(1+(27*pi^2/25)*z^2*exp(2*q_tilde))^(-1/4).
Here z and q_tilde are second order about a UEG, so h-1 is fourth order
and the exact two-pole quadratic response is unchanged.  The coefficient
27*pi^2/25=(3*pi^2)*(3/5)^2 is the dimensionless single-orbital source
suppression used in the exact reduced-gradient channel, not a fit.  The
120 and 2 are respectively the exact screened-amplitude GEA4 scale and
the smallest integer in the exponential-tail resolvent stability range.
The explicit vW coefficient is exactly one; all variable-screen and
log-density chains use the exact discrete standardized adjoints.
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
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import (
    TF_C3,
    TF_V_PREFACTOR,
    tf_potential,
    vw_potential_3d,
    vw_potential_radial,
)

C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0
SCREEN_A = 120.0
TAIL_B = 2.0
GAMMA_Z = 27.0 * math.pi**2 / 25.0
LOG_GAMMA_Z = math.log(GAMMA_Z)

METADATA = {
    "name": "w4_screened_sq_twopole",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Positive two-pole exact-GEA4 Lindhard Pauli energy with a "
        "Helmholtz-screened amplitude/curvature O(epsilon^4) source gate; "
        "unit explicit vW coefficient and exact discrete adjoints."
    ),
}


def sympy_expression():
    return (
        "T_vW + 2*C_TF*Integral(u1^(5/3)) - C_TF*Integral(u2^(5/3)); "
        "u1=S1(f); u2=S2(f); f=rho*h; "
        "h=(1+(27*pi^2/25)*z^2*exp(2*q))^(-1/4); "
        "z=grad_y_sq/(2*C_TF*y^(10/3)); q=1-rho/U; "
        "y=S0(sqrt(rho)); U=S0(rho); S0^-1=1-div(ell0^2*grad); "
        "ell0^-2=120*kF^2+2*grad_log_rho_sq; "
        "S1,S2=exact_two_pole_GEA2_GEA4; screened_sq_source_hybrid"
    )


def _logistic_exp(log_x):
    """Return exp(-log(1+exp(log_x))/4) and X/(1+X), stably."""
    lx = np.asarray(log_x, dtype=float)
    lc = np.clip(lx, -745.0, 745.0)
    softplus = np.where(
        lx > 0.0,
        lc + np.log1p(np.exp(-lc)),
        np.log1p(np.exp(lc)),
    )
    h = np.exp(-0.25 * softplus)
    el = np.exp(lc)
    sig = np.where(lx >= 0.0, 1.0 / (1.0 + np.exp(-lc)), el / (1.0 + el))
    return h, sig


def _core(rho, grad, integrate, solve, grad_dot, adjoint):
    """Evaluate on either grid; adjoint(flux) is the exact G^* convention."""
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)

    gpsi = grad(psi)
    glog = grad(np.log(safe))
    gpsi2 = sum(g * g for g in gpsi)
    glog2 = sum(g * g for g in glog)
    t_vw = integrate(0.5 * gpsi2)
    v_vw_exact = np.where(active, adjoint(tuple(gpsi)) / (2.0 * psi_safe), 0.0)
    kf2 = C_KF2 * safe ** (2.0 / 3.0)

    den0 = SCREEN_A * kf2 + TAIL_B * glog2
    ell0 = np.where(active, 1.0 / den0, 0.0)
    y = solve(psi, ell0)
    U = solve(rho_p, ell0)
    gy = grad(y)
    gy2 = sum(g * g for g in gy)
    y_active = active & (y > 0.0)
    u_active = active & (U > 0.0)
    y_safe = np.where(y_active, y, 1.0)
    U_safe = np.where(u_active, U, 1.0)
    tau_y = TF_C3 * np.maximum(y, 0.0) ** (10.0 / 3.0)
    tau_y_safe = np.where(tau_y > 0.0, tau_y, 1.0)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        z = np.where(y_active, 0.5 * gy2 / tau_y_safe, 0.0)
        q = np.where(u_active, 1.0 - rho_p / U_safe, 0.0)
        log_x = np.where(
            y_active & u_active & (z > 0.0),
            LOG_GAMMA_Z + 2.0 * np.log(np.where(z > 0.0, z, 1.0)) + 2.0 * q,
            -np.inf,
        )
    h, sig = _logistic_exp(log_x)
    h = np.where(active, h, 1.0)
    M = h * sig
    f = rho_p * h

    # Positive exact two-pole bulk Pauli energy and its source adjoint.
    t_p = 0.0
    J = np.zeros_like(rho_p)
    AR = np.zeros_like(rho_p)
    for coeff, apole in ((2.0, A1), (-1.0, A2)):
        den = apole * (kf2 + BETA * glog2)
        ell = np.where(active, 1.0 / den, 0.0)
        u = solve(f, ell)
        u_pos = np.maximum(u, 0.0)
        t_p += coeff * TF_C3 * integrate(u_pos ** (5.0 / 3.0))
        w = solve(TF_V_PREFACTOR * u_pos ** (2.0 / 3.0), ell)
        J += coeff * w
        R = ell * ell * grad_dot(w, u)
        AR += coeff * apole * R

    # Since f=rho*h, dE=(J*rho)*dh+J*h*drho at fixed gate fields.
    P = J * rho_p
    z_safe = np.where(z > 0.0, z, 1.0)
    hz = np.where(z > 0.0, -0.5 * M / z_safe, 0.0)
    hq = -0.5 * M

    jz = P * hz
    flux_y = tuple(np.where(tau_y > 0.0, jz * g / tau_y_safe, 0.0) for g in gy)
    j_y = np.where(y_active, (5.0 / 3.0) * P * M / y_safe, 0.0) + adjoint(flux_y)
    Sy = solve(j_y, ell0)
    Ry = ell0 * ell0 * grad_dot(Sy, y)
    v_y = np.where(active, Sy / (2.0 * psi_safe), 0.0)

    Hq = P * hq
    j_U = np.where(u_active, Hq * rho_p / (U_safe * U_safe), 0.0)
    SU = solve(j_U, ell0)
    RU = ell0 * ell0 * grad_dot(SU, U)
    v_q = np.where(u_active, -Hq / U_safe, 0.0) + SU

    Rgate = Ry + RU
    direct = J * h
    direct += (2.0 / 3.0) * kf2 * AR / safe
    direct += SCREEN_A * (2.0 / 3.0) * kf2 * Rgate / safe
    flux_log = tuple((2.0 * BETA * AR + 2.0 * TAIL_B * Rgate) * g for g in glog)
    v_p = np.where(active, direct + v_y + v_q + adjoint(flux_log) / safe, 0.0)

    t_s = t_vw + t_p
    v_s = v_vw_exact + v_p
    return float(t_s), v_s, v_p


def eval_3d_grid(rho, grid: dict[str, Any]):
    arr = np.asarray(rho, dtype=float)
    if arr.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(arr.shape) != tuple(grid.get("shape", arr.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    grad = lambda f: grid3d_grad(f, grid)
    integrate = lambda f: grid3d_integrate(f, grid)
    solve = lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000)
    grad_dot = lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid)
    adjoint = lambda flux: -grid3d_div(flux, grid)
    t_s, v_s, v_p = _core(arr, grad, integrate, solve, grad_dot, adjoint)
    rho_p = np.maximum(arr, 0.0)
    return t_s, v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


def eval_1d_radial(r, rho):
    r_arr = np.asarray(r, dtype=float)
    arr = np.asarray(rho, dtype=float)
    if r_arr.ndim != 1 or arr.shape != r_arr.shape or r_arr.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r_arr <= 0.0) or np.any(np.diff(r_arr) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    grad = lambda f: (radial_grad(f, r_arr),)
    integrate = lambda f: radial_integrate(f, r_arr)
    solve = lambda f, e: radial_helmholtz_solve(f, e, r_arr)
    grad_dot = lambda a, b: radial_helmholtz_grad_dot(a, b, r_arr)
    adjoint = lambda flux: radial_grad_adjoint(flux[0], r_arr)
    t_s, v_s, v_p = _core(arr, grad, integrate, solve, grad_dot, adjoint)
    rho_p = np.maximum(arr, 0.0)
    return t_s, v_s, v_s - vw_potential_radial(r_arr, rho_p), v_s - tf_potential(rho_p)
