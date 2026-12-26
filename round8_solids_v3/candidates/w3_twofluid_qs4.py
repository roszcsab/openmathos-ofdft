#!/usr/bin/env python3
"""Two-fluid envelope with smooth curvature-modulated O(s^4) regulation.

The auxiliary fraction rho1=f*rho, rho2=(1-f)*rho minimizes bulk TF energy
plus a positive orthogonality cost. With y=P/P0, f=1-(2/5)y^(3/2), and
T_s=T_vW+integral tau_TF*(25y-4y^(5/2))/21. Here
q=1-rho/S_ell(rho), y=exp(c*q+d*q^2), and
ell^-2=A*k_F^2+2*|grad log rho|^2.
For R=(1+alpha*eta^2)^-1 and A=4/alpha, the exact UEG response is
K_s/K_TF=1+3*eta^2+(15c/7)*(R-1)+(9d/7)*(R-1)^2.
The constants alpha=(5+2sqrt(6))/3, c=56*(5-2sqrt(6))/15, and
d=28*(48-20sqrt(6))/45 are the positive large-alpha branch imposing exact
GEA2, GEA4, high-q vW, and the exact high-q constant -3/5. No benchmark
fitting is used. The response is strictly positive.  This port uses the exact discrete
sqrt-rho vW energy adjoint for v_s in both radial and 3D evaluation; the
standardized vW potential is used only for the physical Pauli schema slot.
The Round-7 radial log/sqrt mismatch is therefore removed without changing
the periodic Lindhard functional.  The dimensionless argument is
y=Y(q)h(S,q), S=|grad log rho|^2/(4 k_F^2), and
h=(1+3*pi^2*D)^(-1/4), D=S^2*exp(-q)+q^4/(1+exp(q)).
Both terms of D are O(epsilon^4) about a UEG, so the complete quadratic
response and GEA2/GEA4 constants are unchanged.  Negative-curvature
single-orbital maxima enhance suppression; positive-curvature interstitial
regions reduce the S penalty and preserve gapless response.  The full,
strictly positive vW coefficient remains unity. Since q<=1, 0<y<1.06 and the fraction is attained
and strictly interior. All operators and adjoints are from the verifier.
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
GAMMA = 3.0 * math.pi**2

METADATA = {
    "name": "w3_twofluid_qs4_gea24",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Attained convex two-fluid bulk/orthogonality minimum; analytic "
        "fraction f=1-(2/5)*y^(3/2), F=(25y-4y^(5/2))/21, "
        "y=exp(c*q+d*q^2), q=1-rho/S(rho); exact UEG/GEA2/GEA4/high-q "
        "response; curvature-modulated algebraic O(s^4) regulator; exact adjoints."
    ),
}


def sympy_expression():
    return (
        "T_vW+C_TF*rho^(5/3)*(25*y-4*y^(5/2))/21; "
        "f=1-(2/5)*y^(3/2); y=exp(c*q+d*q^2); "
        "q=1-rho/Helmholtz(rho); y=Y(q)*(1+3*pi^2*D)^(-1/4); "
        "D=S^2*exp(-q)+q^4/(1+exp(q)); "
        "S=grad_ln_rho^2/(4*kF^2); ell^-2=(4/alpha)*kF^2+2*grad_ln_rho^2; "
        "alpha=(5+2*sqrt(6))/3; c=56*(5-2*sqrt(6))/15; "
        "d=28*(48-20*sqrt(6))/45; exact_GEA2_GEA4_high_q; w3_curvature_modulated_s4_regulator"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _curvature_factor(q):
    """exp(c*q+d*q^2) and its derivative, safe in extreme tails."""
    q = np.asarray(q, dtype=float)
    # Inactive only beyond 100 orders of density/curvature ratio; prevents
    # overflow in q^2 while the analytically limiting value is exactly zero.
    qc = np.clip(q, -1.0e100, 1.0e100)
    log_y = qc * (C_CURV + D_CURV * qc)
    y = np.exp(log_y)
    yp = np.where(log_y < -700.0, 0.0, y * (C_CURV + 2.0 * D_CURV * qc))
    return y, yp


def _regulator(S, q):
    """h=(1+gamma*D)^(-1/4), with stable S,q partial derivatives."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    q = np.asarray(q, dtype=float)
    posS = S > 0.0
    posQ = np.abs(q) > 0.0
    safeS = np.where(posS, S, 1.0)
    safeQ = np.where(posQ, np.abs(q), 1.0)
    logA = np.where(posS, 2.0 * np.log(safeS) - q, float("-inf"))
    logB = np.where(posQ, 4.0 * np.log(safeQ) - np.logaddexp(0.0, q), float("-inf"))
    logden = np.logaddexp(0.0, np.logaddexp(math.log(GAMMA) + logA, math.log(GAMMA) + logB))
    h = np.exp(-0.25 * logden)
    WA = np.exp(math.log(GAMMA) + logA - logden)
    WB = np.exp(math.log(GAMMA) + logB - logden)
    expit_q = np.exp(-np.logaddexp(0.0, -q))
    dlogB = np.where(posQ, 4.0 / np.where(posQ, q, 1.0) - expit_q, 0.0)
    hS = np.where(posS, -0.5 * h * WA / safeS, 0.0)
    hq = 0.25 * h * (WA - WB * dlogB)
    return h, hS, hq


def _ell_adjoint(ell2, face, kf2, safe, active):
    # delta ell^2=-ell^4 delta(ell^-2); face multiplies delta ell^2.
    pref = -ell2 * ell2 * face
    direct = np.where(active, pref * (2.0 / 3.0) * SCREEN_A * kf2 / safe, 0.0)
    flux_pref = np.where(active, 2.0 * TAIL_B * pref, 0.0)
    return direct, flux_pref


def _overlap(rho_p, active, w, t, ell2, solve, grad_dot, S, kf2, safe):
    del w  # The exact-high-q branch has full vW and no kinetic-ratio channel.
    u = solve(rho_p, ell2)
    valid = active & (u > 0.0)
    u_safe = np.where(valid, u, 1.0)
    q = np.where(valid, 1.0 - rho_p / u_safe, 0.0)
    y0, dy0 = _curvature_factor(q)
    h, dh, dhq = _regulator(S, q)
    y = y0 * h
    y32 = y * np.sqrt(y)
    f = (25.0 * y - 4.0 * y * y32) / 21.0
    df_dy = (25.0 - 10.0 * y32) / 21.0
    p_q = t * df_dy * (h * dy0 + y0 * dhq)
    b_q = np.where(valid, p_q * rho_p / (u_safe * u_safe), 0.0)
    h_q = solve(b_q, ell2)
    c_w = np.ones_like(t)
    c_t = f
    v_curvature = h_q - np.where(valid, p_q / u_safe, 0.0)
    face = -grad_dot(h_q, u)
    lambda_s = t * df_dy * y0 * dh
    v_s_direct = -(2.0 / 3.0) * S * lambda_s / safe
    s_flux_pref = lambda_s / (2.0 * kf2)
    return f, c_w, c_t, face, v_curvature, v_s_direct, s_flux_pref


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
    S = q2 / (4.0 * kf2)
    f, c_w, c_t, face, v_curvature, v_s_direct, s_flux = _overlap(
        rho_p, active, w, t, ell2, solve, grad_dot, S, kf2, safe
    )
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    v_ell = direct + radial_grad_adjoint(flux_pref * q, r) / safe
    v_reg = v_s_direct + radial_grad_adjoint(s_flux * q, r) / safe
    schema_vw = vw_potential_radial(r, rho_p)
    # Exact W-adjoint of the sqrt-rho energy integrated above.
    exact_vw = np.where(active, radial_grad_adjoint(gpsi, r) / (2.0 * psi_safe), 0.0)
    v_w = exact_vw + radial_grad_adjoint((c_w - 1.0) * gpsi, r) / (2.0 * psi_safe)
    t_s = radial_integrate(w + t * f, r)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell + v_curvature + v_reg, 0.0)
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
    S = q2 / (4.0 * kf2)
    f, c_w, c_t, face, v_curvature, v_s_direct, s_flux = _overlap(
        rho_p, active, w, t, ell2, solve, grad_dot, S, kf2, safe
    )
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    flux_div = grid3d_div((flux_pref * ux, flux_pref * uy, flux_pref * uz), grid)
    v_ell = direct - flux_div / safe
    v_reg = v_s_direct - grid3d_div((s_flux * ux, s_flux * uy, s_flux * uz), grid) / safe
    schema_vw = vw_potential_3d(rho_p, grid)
    div_w = grid3d_div(((c_w - 1.0) * gx, (c_w - 1.0) * gy, (c_w - 1.0) * gz), grid)
    # Exact discrete adjoint of the integrated sqrt-rho vW energy.
    exact_vw = np.where(active, -grid3d_div((gx, gy, gz), grid) / (2.0 * psi_safe), 0.0)
    v_w = exact_vw - div_w / (2.0 * psi_safe)
    t_s = grid3d_integrate(w + t * f, grid)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell + v_curvature + v_reg, 0.0)
    return float(t_s), v_s, v_s - schema_vw, v_s - tf_potential(rho_p)
