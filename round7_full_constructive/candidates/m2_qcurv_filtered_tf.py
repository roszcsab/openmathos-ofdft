#!/usr/bin/env python3
"""C-infinity strictly elliptic Helmholtz-curvature Pauli bridge.

Let S=(1-div(ell^2 grad))^-1, w=tau_vW, t=tau_TF,
    ell^-2=k_F^2+2|grad log rho|^2,
    u=S rho, A=S w, B=S t, z=A/B, R=rho/u,
    qtilde=1-R=(u-rho)/u, delta=delta0*exp(qtilde).
The energy is T_s=T_vW+integral B F(z,delta), where
    F=(1-tanh(k*z-delta))/(1+tanh(delta)),
    k=b*(1+tanh(delta)), b=80/81, delta0=artanh(1/sqrt(10)).
At qtilde=0, F_z(0,0)=-8/9 (exact UEG+GEA2).  For every delta>=0,
0<F and 0<=-F_z<=b, so the local vW coefficient is at least 1-b=1/81.
Curvature enters only through z*qtilde and higher orders about UEG and
therefore leaves the quadratic Lindhard response unchanged.  Negative
curvature lowers the bell shift and positive curvature raises it; the
resulting finite-z response is diagnosed rather than assumed monotone.
No nabla^4 operator appears.

The tail cutoff is a numerical identity-screening guard only: below 1e-30
absolute density, ell^2=0 and R is held at its local identity-solve value.
It is far below every Gate-0 density and makes separated compact supports
and all tested scaling laws exact to machine precision.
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
GEA_A = 8.0 / 9.0
ELLIPTIC_B = 80.0 / 81.0
DELTA_0 = math.atanh(1.0 / math.sqrt(10.0))
TAIL_B = 2.0
TAIL_FLOOR = 1.0e-30
RATIO_EXP_CAP = 750.0

METADATA = {
    "name": "m2_qcurv_filtered_tf_gea2_elliptic",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "C-infinity shifted-tanh bridge with Helmholtz curvature and filtered "
        "TF source B; exact UEG+GEA2, T_P>=0, analytic full Cw>=1/81."
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    z = sp.Symbol("screened_kinetic_ratio", real=True)
    q = sp.Symbol("helmholtz_curvature", real=True)
    delta0 = sp.atanh(1 / sp.sqrt(10))
    delta = delta0 * sp.exp(q)
    b = sp.Rational(80, 81)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return sp.Symbol("T_vW") + c3 * rho ** sp.Rational(5, 3) * (
        (1 - sp.tanh(b * (1 + sp.tanh(delta)) * z - delta))
        / (1 + sp.tanh(delta))
    )


def _sech2(x):
    """Overflow-safe sech(x)^2, including far-tail kinetic-ratio values."""
    e = np.exp(-2.0 * np.abs(x))
    return 4.0 * e / ((1.0 + e) * (1.0 + e))


def _enhancement(z, delta):
    """Return F,F_z,F_delta for the normalized shifted-tanh construction."""
    th = np.tanh(delta)
    sh = _sech2(delta)
    k = ELLIPTIC_B * (1.0 + th)
    x = k * z - delta
    tx = np.tanh(x)
    sx = _sech2(x)
    den = 1.0 + th
    f = (1.0 - tx) / den
    fz = -ELLIPTIC_B * sx
    x_delta = ELLIPTIC_B * sh * z - 1.0
    tx_delta = sx * x_delta
    fd = (-tx_delta * den - (1.0 - tx) * sh) / (den * den)
    return f, fz, fd


def _fields(rho, grad_psi_sq, grad_log_sq):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    compute = active & (rho_p > TAIL_FLOOR)
    rho_safe = np.where(active, rho_p, 1.0)
    psi_safe = np.where(active, np.sqrt(rho_p), 1.0)
    w = np.where(active, 0.5 * grad_psi_sq, 0.0)
    t = C_TF * rho_p ** (5.0 / 3.0)
    a_term = C_KF2 * rho_safe ** (2.0 / 3.0)
    qgrad = np.where(compute, grad_log_sq, 0.0)
    ell2 = np.where(compute, 1.0 / (a_term + TAIL_B * qgrad), 0.0)
    return rho_p, active, compute, rho_safe, psi_safe, w, t, a_term, ell2


def _adjoint(rho_p, active, compute, rho_safe, w, t, a_term, ell2, solve, grad_dot):
    u = solve(rho_p, ell2)
    A = solve(w, ell2)
    B = solve(t, ell2)
    u_safe = np.where(u > 0.0, u, 1.0)
    B_safe = np.where(B > 0.0, B, 1.0)
    z = np.where(B > 0.0, A / B_safe, 0.0)

    # R=rho/u only where the screen is active.  In the identity-screened
    # tail R=1 and in exact vacuum R=0; both are locally constant branches.
    R_raw = np.where(compute & (u > 0.0), rho_p / u_safe, np.where(active, 1.0, 0.0))
    R = np.minimum(R_raw, RATIO_EXP_CAP)
    r_vary = compute & (u > 0.0) & (R_raw < RATIO_EXP_CAP)
    delta = DELTA_0 * np.exp(1.0 - R)
    f, fz, fd = _enhancement(z, delta)

    # E=integral B*F(A/B,delta): H is the A-adjoint and K the B-adjoint.
    H = solve(fz, ell2)
    K = solve(f - fz * z, ell2)
    Cw = 1.0 + H
    Ct = K

    # lambda multiplies dR.  Since delta=delta0*exp(1-R), d delta=-delta dR.
    lam = np.where(r_vary, -B * fd * delta, 0.0)
    c_u = np.where(r_vary, -lam * R / u_safe, 0.0)
    Q = solve(c_u, ell2)
    v_q = np.where(r_vary, lam / u_safe, 0.0) + Q

    # delta E=face*delta(ell^2), including the curvature resolvent u.
    face = -grad_dot(H, A) - grad_dot(K, B) - grad_dot(Q, u)
    pref = np.where(compute, -ell2 * ell2 * face, 0.0)
    ell_direct = np.where(compute, pref * (2.0 / 3.0) * a_term / rho_safe, 0.0)
    ell_flux_pref = np.where(compute, 2.0 * TAIL_B * pref, 0.0)
    return f, Cw, Ct, v_q, ell_direct, ell_flux_pref, B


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
    rho_p, active, compute, rho_safe, psi_safe, w, t, a_term, ell2 = _fields(
        rho, gpsi * gpsi, gu * gu
    )
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    f, Cw, Ct, v_q, ell_direct, ell_flux_pref, B_energy = _adjoint(
        rho_p, active, compute, rho_safe, w, t, a_term, ell2, solve, grad_dot
    )
    v_ell = ell_direct + radial_grad_adjoint(ell_flux_pref * gu, r) / rho_safe
    # Reuse the B adjoint field to form the filtered-TF energy without a new solve.
    T_s = radial_integrate(w + B_energy * f, r)
    v_w = radial_grad_adjoint(Cw * gpsi, r) / (2.0 * psi_safe)
    v_s = np.where(active, v_w + Ct * tf_potential(rho_p) + v_q + v_ell, 0.0)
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
    rho_p, active, compute, rho_safe, psi_safe, w, t, a_term, ell2 = _fields(
        rho, gx * gx + gy * gy + gz * gz, ux * ux + uy * uy + uz * uz
    )
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    f, Cw, Ct, v_q, ell_direct, ell_flux_pref, B_energy = _adjoint(
        rho_p, active, compute, rho_safe, w, t, a_term, ell2, solve, grad_dot
    )
    ell_div = grid3d_div((ell_flux_pref * ux, ell_flux_pref * uy, ell_flux_pref * uz), grid)
    v_ell = ell_direct - ell_div / rho_safe
    T_s = grid3d_integrate(w + B_energy * f, grid)
    div_w = grid3d_div((Cw * gx, Cw * gy, Cw * gz), grid)
    v_w = -div_w / (2.0 * psi_safe)
    v_s = np.where(active, v_w + Ct * tf_potential(rho_p) + v_q + v_ell, 0.0)
    return float(T_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)
