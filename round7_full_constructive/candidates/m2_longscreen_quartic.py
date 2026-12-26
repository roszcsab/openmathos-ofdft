#!/usr/bin/env python3
"""Long-core/tail-decoupled Helmholtz ratio with a quartic elliptic gate.

    w=tau_vW, t=tau_TF, z0=w/t, S=(1-div(ell^2 grad))^-1,
    ell^2=(120/k_F^2)/(1+(z0/z_c)^2), z_c=9/8,
    z=S(w)/S(t), T_s=T_vW+integral t F(z).

The 120/k_F^2 long screen is damped by the raw scale-invariant kinetic
ratio only at O(eps^4) about UEG.  In exponential tails z0->infinity and
ell^2~k_F^2/|grad log rho|^4->0, so far-tail fluxes vanish without making
the atomic core screen collapse.  With a=8/9 and b=80/81, define
    delta=ln(b/a)^(1/4), k=b*Integral_{-delta}^infinity exp(-x^4) dx,
    F(z)=(b/k)*Integral_{k*z-delta}^infinity exp(-x^4) dx.
Thus F(0)=1, F_z(0)=-a, F>0, and -b<=F_z<=0.  The local vW coefficient
of the ratio gate is therefore at least 1/81.  The incomplete-gamma tail
is evaluated with scipy.special; no numerical stencils are introduced.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.special import gamma, gammainc, gammaincc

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
GEA_A = 8.0 / 9.0
ELLIPTIC_B = 80.0 / 81.0
SCREEN_120 = 120.0
Z_CUTOFF = 9.0 / 8.0
TAIL_FLOOR = 1.0e-30
DELTA = math.log(ELLIPTIC_B / GEA_A) ** 0.25
G4 = gamma(0.25) / 4.0
SPECIAL_X_CAP = 8.0

METADATA = {
    "name": "m2_longscreen_quartic_gea2",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Scale-covariant 120/k_F^2 Helmholtz screen with O(eps^4) tail "
        "decoupling and normalized quartic-bell gate; exact UEG+GEA2, "
        "T_P>=0 and ratio-gate vW weight >=1/81."
    ),
}


def _tail4(x):
    """Integral_x^infinity exp(-t^4) dt, stable for arbitrarily large |x|."""
    x = np.asarray(x, dtype=float)
    xc = np.clip(x, -SPECIAL_X_CAP, SPECIAL_X_CAP)
    x4 = xc * xc * xc * xc
    upper = G4 * gammaincc(0.25, x4)
    lower_plus_axis = G4 + G4 * gammainc(0.25, x4)
    return np.where(x >= 0.0, upper, lower_plus_axis)


K_SCREEN = ELLIPTIC_B * float(_tail4(np.array(-DELTA)))


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    z = sp.Symbol("screened_kinetic_ratio", nonnegative=True)
    x = sp.Symbol("quartic_bell_coordinate", real=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    # A structural signature using the defining quadrature-free tail symbol.
    return sp.Symbol("T_vW") + c3 * rho ** sp.Rational(5, 3) * sp.Function(
        "normalized_quartic_bell"
    )(z, x)


def _gate(z):
    x = K_SCREEN * z - DELTA
    xc = np.clip(x, -SPECIAL_X_CAP, SPECIAL_X_CAP)
    f = (ELLIPTIC_B / K_SCREEN) * _tail4(x)
    fz = -ELLIPTIC_B * np.exp(-(xc * xc * xc * xc))
    return f, fz


def _fields(rho, grad_psi_sq):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    compute = active & (rho_p > TAIL_FLOOR)
    rho_safe = np.where(active, rho_p, 1.0)
    psi_safe = np.where(active, np.sqrt(rho_p), 1.0)
    w = np.where(active, 0.5 * grad_psi_sq, 0.0)
    t = C_TF * rho_p ** (5.0 / 3.0)
    t_safe = np.where(t > 0.0, t, 1.0)
    z0 = np.where(compute, w / t_safe, 0.0)
    ell2 = np.where(
        compute,
        SCREEN_120 / (C_KF2 * rho_safe ** (2.0 / 3.0) * (1.0 + (z0 / Z_CUTOFF) ** 2)),
        0.0,
    )
    return rho_p, active, compute, rho_safe, psi_safe, w, t, t_safe, z0, ell2


def _adjoint(rho_p, compute, rho_safe, w, t, t_safe, z0, ell2, solve, grad_dot):
    A = solve(w, ell2)
    B = solve(t, ell2)
    B_safe = np.where(B > 0.0, B, 1.0)
    z = np.where(B > 0.0, A / B_safe, 0.0)
    f, fz = _gate(z)
    h = t * fz / B_safe
    H = solve(h, ell2)
    J = solve(h * z, ell2)
    face = grad_dot(J, B) - grad_dot(H, A)

    # ell^2=E0(rho)/(1+(w/(Zc*t))^2).  These are its exact partials.
    denom = Z_CUTOFF * Z_CUTOFF + z0 * z0
    chi = np.where(compute, z0 * z0 / np.where(compute, denom, 1.0), 0.0)
    ell_w = np.where(compute, -2.0 * ell2 * z0 / (t_safe * denom), 0.0)
    ell_t = np.where(compute, 2.0 * ell2 * chi / t_safe, 0.0)
    Cw = 1.0 + H + face * ell_w
    Ct = f - J + face * ell_t
    ell_rho = np.where(compute, -(2.0 / 3.0) * ell2 / rho_safe, 0.0)
    v_ell = face * ell_rho
    return f, Cw, Ct, v_ell


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_pos = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_pos)
    gpsi = radial_grad(psi, r)
    rho_p, active, compute, rho_safe, psi_safe, w, t, t_safe, z0, ell2 = _fields(rho, gpsi * gpsi)
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    f, Cw, Ct, v_ell = _adjoint(rho_p, compute, rho_safe, w, t, t_safe, z0, ell2, solve, grad_dot)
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
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    rho_p, active, compute, rho_safe, psi_safe, w, t, t_safe, z0, ell2 = _fields(
        rho, gx * gx + gy * gy + gz * gz
    )
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    f, Cw, Ct, v_ell = _adjoint(rho_p, compute, rho_safe, w, t, t_safe, z0, ell2, solve, grad_dot)
    T_s = grid3d_integrate(w + t * f, grid)
    div_w = grid3d_div((Cw * gx, Cw * gy, Cw * gz), grid)
    v_w = -div_w / (2.0 * psi_safe)
    v_s = np.where(active, v_w + Ct * tf_potential(rho_p) + v_ell, 0.0)
    return float(T_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)
