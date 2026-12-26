#!/usr/bin/env python3
"""Fermi-scale Helmholtz ratio with an exact-GEA2 convex Pauli ramp.

T_s = T_vW + integral tau_TF F(zbar), zbar=S_ell(tau_vW)/S_ell(tau_TF),
ell^-2 = k_F^2 + 2 |grad log(rho)|^2, ell^2=0 in vacuum,
F(z)=(1-36z/41)^(82/81) for z<41/36 and F=0 otherwise.

F(0)=1, F'(0)=-8/9, F'(z)=-(8/9)(1-36z/41)^(1/81) in the ramp,
so -8/9 <= F' <= 0 and the local GEA2 vW weight is at least 1/9.  The
cutoff/exponent use only c=1+9^-2=82/81 and the GEA2 coefficient 8/9.
The ratio screen does not alter quadratic UEG response: integral S_ell w
= integral w for constant screening, hence exact UEG+GEA2 is retained.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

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
from verifier.schema import tf_potential, vw_potential_3d, vw_potential_radial

C_TF = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
SCREEN_A = 1.0
TAIL_B = 2.0
RAMP_POWER = 82.0 / 81.0
RAMP_SLOPE = (8.0 / 9.0) / RAMP_POWER
Z_CUTOFF = RAMP_POWER / (8.0 / 9.0)

METADATA = {
    "name": "m2_ratio_convex_gea2",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Fermi-scale Helmholtz-smoothed vW/TF ratio with a convex C1 ramp; "
        "exact UEG+GEA2, bounded slope >=-8/9, vacuum-decoupled exact adjoint."
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    z = sp.Symbol("screened_vW_over_TF", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return sp.Symbol("T_vW") + c3 * rho ** sp.Rational(5, 3) * (
        1 - sp.Rational(36, 41) * z
    ) ** sp.Rational(82, 81)


def _original_fields(rho, grad_psi_sq, grad_log_sq):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    rho_safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    w = np.where(active, 0.5 * grad_psi_sq, 0.0)
    t = C_TF * rho_p ** (5.0 / 3.0)
    a_term = SCREEN_A * C_KF2 * rho_safe ** (2.0 / 3.0)
    q = np.where(active, grad_log_sq, 0.0)
    ell2 = np.where(active, 1.0 / (a_term + TAIL_B * q), 0.0)
    return rho_p, active, rho_safe, psi_safe, w, t, a_term, q, ell2


def _ramp(z):
    x = np.maximum(1.0 - RAMP_SLOPE * z, 0.0)
    f = x ** RAMP_POWER
    fp = np.where(z < Z_CUTOFF, -(8.0 / 9.0) * x ** (RAMP_POWER - 1.0), 0.0)
    return f, fp


def _ell_parts(ell2, face, a_term, rho_safe, active):
    # delta E = face*delta(ell^2) = -ell^4*face*delta(ell^-2).
    pref = -ell2 * ell2 * face
    direct = np.where(active, pref * (2.0 / 3.0) * a_term / rho_safe, 0.0)
    # Exact discrete log chain: dq=2 grad(log rho).grad(d rho/rho).
    flux_pref = np.where(active, 2.0 * TAIL_B * pref, 0.0)
    return direct, flux_pref


def _ratio_adjoint(w, t, ell2, solve, grad_dot):
    A = solve(w, ell2)
    B = solve(t, ell2)
    A_pos = np.maximum(A, 0.0)
    B_safe = np.where(B > 0.0, B, 1.0)
    z = np.where(B > 0.0, A_pos / B_safe, 0.0)
    f, fp = _ramp(z)
    h = t * fp / B_safe
    H = solve(h, ell2)
    hz = h * z
    J = solve(hz, ell2)
    Cw = 1.0 + H
    Ct = f - J
    face = grad_dot(J, B) - grad_dot(H, A)
    return f, Cw, Ct, face


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_pos = np.maximum(rho, 0.0)
    rho_safe0 = np.where(rho_pos > 0.0, rho_pos, 1.0)
    psi = np.sqrt(rho_pos)
    gpsi = radial_grad(psi, r)
    gu = radial_grad(np.log(rho_safe0), r)
    rho_p, active, rho_safe, psi_safe, w, t, a_term, q, ell2 = _original_fields(
        rho, gpsi * gpsi, gu * gu
    )
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    f, Cw, Ct, face = _ratio_adjoint(w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_parts(ell2, face, a_term, rho_safe, active)
    v_ell = direct + radial_grad_adjoint(flux_pref * gu, r) / rho_safe
    T_s = radial_integrate(w + t * f, r)
    v_w = radial_grad_adjoint(Cw * gpsi, r) / (2.0 * psi_safe)
    v_s = np.where(active, v_w + Ct * tf_potential(rho_p) + v_ell, 0.0)
    return float(T_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    rho_pos = np.maximum(rho, 0.0)
    rho_safe0 = np.where(rho_pos > 0.0, rho_pos, 1.0)
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    ux, uy, uz = grid3d_grad(np.log(rho_safe0), grid)
    rho_p, active, rho_safe, psi_safe, w, t, a_term, q, ell2 = _original_fields(
        rho, gx * gx + gy * gy + gz * gz, ux * ux + uy * uy + uz * uz
    )
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    f, Cw, Ct, face = _ratio_adjoint(w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_parts(ell2, face, a_term, rho_safe, active)
    flux_div = grid3d_div((flux_pref * ux, flux_pref * uy, flux_pref * uz), grid)
    v_ell = direct - flux_div / rho_safe
    T_s = grid3d_integrate(w + t * f, grid)
    div_w = grid3d_div((Cw * gx, Cw * gy, Cw * gz), grid)
    v_w = -div_w / (2.0 * psi_safe)
    v_s = np.where(active, v_w + Ct * tf_potential(rho_p) + v_ell, 0.0)
    return float(T_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)
