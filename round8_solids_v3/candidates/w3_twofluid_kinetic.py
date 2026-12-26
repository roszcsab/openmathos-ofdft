#!/usr/bin/env python3
"""Bounded-slope two-fluid kinetic/curvature envelope for smooth LPP grids.

y=Y(q)/(1+z^2), z=S(tau_vW)/tau_TF, q=1-rho/S(rho), and
Y=exp(c*q+d*q^2-16*q^4). The q channel imposes exact GEA2, GEA4, high-q vW,
and the exact high-q constant -3/5 through alpha=(5+2sqrt(6))/3,
c=56*(5-2sqrt(6))/15, d=28*(48-20sqrt(6))/45. The quadratic kinetic
factor is invisible to UEG linear response and supplies the single-orbital
valence suppression absent from curvature alone. The (2q)^4 factor uses the
filtered-packet scale |q|=1/2 and is also invisible to quadratic response. Its adjoint is bounded:
|2z/(1+z^2)^2|<=3sqrt(3)/8, so the local vW coefficient stays positive.
The attained fraction is f=1-(2/5)y^(3/2), with 0<y<1.06 for q<=1.
This Round-8 port removes the inherited potential-only tail mask: every
adjoint is exactly the derivative of the integrated energy wherever the
operators are evaluated.  The v_s baseline is the exact discrete sqrt-rho
vW adjoint in radial and 3D evaluation, while standardized vW potentials
are used only for the Schema physical-Pauli slot.  All constants are
analytical; no benchmark densities are fitted.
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
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
SQRT6 = math.sqrt(6.0)
ALPHA = (5.0 + 2.0 * SQRT6) / 3.0
SCREEN_A = 4.0 / ALPHA
C_CURV = 56.0 * (5.0 - 2.0 * SQRT6) / 15.0
D_CURV = 28.0 * (48.0 - 20.0 * SQRT6) / 45.0
TAIL_B = 2.0

METADATA = {
    "name": "w3_twofluid_kinetic_gea24",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Attained convex two-fluid bulk/orthogonality minimum; analytic "
        "fraction f=1-(2/5)*y^(3/2), F=(25y-4y^(5/2))/21, "
        "y=exp(c*q+d*q^2-16*q^4)/(1+z^2); response-invisible kinetic/midpoint "
        "channels; bounded positive vW adjoint; exact sqrt/log chains without tail masks."
    ),
}


def sympy_expression():
    return (
        "T_vW+C_TF*rho^(5/3)*(25*y-4*y^(5/2))/21; "
        "f=1-(2/5)*y^(3/2); y=exp(c*q+d*q^2-16*q^4)/(1+z^2); "
        "z=Helmholtz(tau_vW)/tau_TF; q=1-rho/Helmholtz(rho); "
        "alpha=(5+2*sqrt(6))/3; c=56*(5-2*sqrt(6))/15; "
        "d=28*(48-20*sqrt(6))/45; exact_GEA2_GEA4_high_q; w3_bounded_kinetic_no_tail_mask"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _curvature_factor(q):
    """exp(c*q+d*q^2-16*q^4) and its derivative, safe in extreme tails."""
    q = np.asarray(q, dtype=float)
    # Inactive only beyond 100 orders of density/curvature ratio; prevents
    # overflow in q^2 while the analytically limiting value is exactly zero.
    qc = np.clip(q, -1.0e100, 1.0e100)
    log_y = qc * (C_CURV + D_CURV * qc) - 16.0 * qc ** 4
    y = np.exp(log_y)
    yp = np.where(log_y < -700.0, 0.0,
                  y * (C_CURV + 2.0 * D_CURV * qc - 64.0 * qc ** 3))
    return y, yp


def _ell_adjoint(ell2, face, kf2, safe, active):
    # delta ell^2=-ell^4 delta(ell^-2); face multiplies delta ell^2.
    pref = -ell2 * ell2 * face
    direct = np.where(active, pref * (2.0 / 3.0) * SCREEN_A * kf2 / safe, 0.0)
    flux_pref = np.where(active, 2.0 * TAIL_B * pref, 0.0)
    return direct, flux_pref


def _overlap(rho_p, active, w, t, ell2, solve, grad_dot):
    t_safe = np.where(t > 0.0, t, 1.0)

    a = solve(w, ell2)
    z = np.where(t > 0.0, np.maximum(a, 0.0) / t_safe, 0.0)
    zc = np.minimum(z, 1.0e150)
    y_k = 1.0 / (1.0 + zc * zc)
    dy_k = np.where(z < 1.0e150, -2.0 * zc * y_k * y_k, 0.0)

    u = solve(rho_p, ell2)
    valid = active & (u > 0.0)
    u_safe = np.where(valid, u, 1.0)
    q = np.where(valid, 1.0 - rho_p / u_safe, 0.0)
    y_q, dy_q = _curvature_factor(q)
    y = y_k * y_q
    y32 = y * np.sqrt(y)
    f = (25.0 * y - 4.0 * y * y32) / 21.0
    df_dy = (25.0 - 10.0 * y32) / 21.0

    p_z = df_dy * dy_k * y_q
    p_q = t * df_dy * y_k * dy_q
    h_z = solve(p_z, ell2)
    b_q = np.where(valid, p_q * rho_p / (u_safe * u_safe), 0.0)
    h_q = solve(b_q, ell2)
    c_w = 1.0 + h_z
    c_t = f - z * p_z
    v_curvature = h_q - np.where(valid, p_q / u_safe, 0.0)
    face = -grad_dot(h_z, a) - grad_dot(h_q, u)
    return f, c_w, c_t, face, v_curvature


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    kf2 = C_KF2 * safe ** (2.0 / 3.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gpsi = radial_grad(psi, r)
    q = radial_grad(np.log(safe), r)
    q2 = q * q
    # The baseline vW energy/adjoint must use sqrt(rho): the log-energy
    # transpose amplifies neighboring interior densities in steep tails.
    w = 0.5 * gpsi * gpsi
    ell2 = np.where(active, 1.0 / (SCREEN_A * kf2 + TAIL_B * q2), 0.0)
    t = TF_C3 * rho_p ** (5.0 / 3.0)
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    f, c_w, c_t, face, v_curvature = _overlap(rho_p, active, w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    v_ell = direct + radial_grad_adjoint(flux_pref * q, r) / safe
    schema_vw = vw_potential_radial(r, rho_p)
    # Exact W-adjoint of the sqrt-rho energy integrated above.
    exact_vw = np.where(active, radial_grad_adjoint(gpsi, r) / (2.0 * psi_safe), 0.0)
    v_w = exact_vw + radial_grad_adjoint((c_w - 1.0) * gpsi, r) / (2.0 * psi_safe)
    t_s = radial_integrate(w + t * f, r)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell + v_curvature, 0.0)
    return float(t_s), v_s, v_s - schema_vw, v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_p.shape) != tuple(grid.get("shape", rho_p.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    kf2 = C_KF2 * safe ** (2.0 / 3.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gx, gy, gz = grid3d_grad(psi, grid)
    ux, uy, uz = grid3d_grad(np.log(safe), grid)
    q2 = ux * ux + uy * uy + uz * uz
    w = 0.5 * (gx * gx + gy * gy + gz * gz)
    ell2 = np.where(active, 1.0 / (SCREEN_A * kf2 + TAIL_B * q2), 0.0)
    t = TF_C3 * rho_p ** (5.0 / 3.0)
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    f, c_w, c_t, face, v_curvature = _overlap(rho_p, active, w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    flux_div = grid3d_div((flux_pref * ux, flux_pref * uy, flux_pref * uz), grid)
    v_ell = direct - flux_div / safe
    schema_vw = vw_potential_3d(rho_p, grid)
    div_w = grid3d_div(((c_w - 1.0) * gx, (c_w - 1.0) * gy, (c_w - 1.0) * gz), grid)
    # Exact discrete adjoint of the integrated sqrt-rho vW energy.
    exact_vw = np.where(active, -grid3d_div((gx, gy, gz), grid) / (2.0 * psi_safe), 0.0)
    v_w = exact_vw - div_w / (2.0 * psi_safe)
    t_s = grid3d_integrate(w + t * f, grid)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell + v_curvature, 0.0)
    return float(t_s), v_s, v_s - schema_vw, v_s - tf_potential(rho_p)
