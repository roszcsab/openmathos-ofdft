#!/usr/bin/env python3
"""Convex two-fluid envelope with a scale-covariant Helmholtz overlap.

For a fixed overlap indicator z, rho1=f*rho and rho2=(1-f)*rho carry
bulk C_TF*rho2^(5/3)/A0 and orthogonality cost C_TF*rho^(5/3)*P(z)*f/A0.
Here P(z)=P0/(1+gamma*z)^2, P0=(5/3)*(2/5)^(2/3), and
A0=(7/5)*(2/5)^(2/3). The pointwise minimum over f in [0,1] is attained at
f=1-(2/5)*y^(3/2), y=(1+gamma*z)^(-2), and has value tau_TF*F(z),
F=(25*y-4*y^(5/2))/21. The fraction 3/5 at z=0 is the smallest uniform
fraction for which y*f(y) is monotone; 2*gamma=56/45 then follows uniquely
from F'(0)=-8/9 (exact GEA2). The power two is the quadratic overlap penalty. No benchmark data enter these constants.

The nonlocal overlap is z=S_ell(tau_vW)/tau_TF, with S_ell the self-adjoint
verifier Helmholtz resolvent and ell^-2=k_F^2+2*|grad log rho|^2. Thus
1+S_ell(F') is bounded in [1/9,1] by positivity preservation and S_ell(1)=1.
Danskin's theorem removes df/drho; the remaining resolvent and ell adjoints
are evaluated exactly with the verifier's discrete operators.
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
POLE_POWER = 2.0
GAMMA = 56.0 / (45.0 * POLE_POWER)
TAIL_B = 2.0

METADATA = {
    "name": "m4_twofluid_quadratic_gea2",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Attained convex two-fluid bulk/orthogonality minimum; analytic "
        "fraction f=1-(2/5)*y^(3/2), F=(25y-4y^(5/2))/21, "
        "y=(1+28*z/45)^-2; quadratic orthogonality, exact UEG+GEA2, bounded vW coefficient, "
        "vacuum-decoupled Helmholtz overlap and exact discrete adjoints."
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    z = sp.Symbol("helmholtz_vW_over_TF", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    y = (1 + sp.Rational(28, 45) * z) ** -2
    f = 1 - sp.Rational(2, 5) * y ** sp.Rational(3, 2)
    return sp.Symbol("T_vW") + c3 * rho ** sp.Rational(5, 3) * (
        sp.Rational(25, 21) * y - sp.Rational(4, 21) * y ** sp.Rational(5, 2)
    ) + sp.Symbol("fraction") * f


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _enhancement(z):
    """F and dF/dz, evaluated stably also in exponential tails."""
    z = np.maximum(np.asarray(z, dtype=float), 0.0)
    y = (1.0 + GAMMA * z) ** (-POLE_POWER)
    y32 = y * np.sqrt(y)
    f = (25.0 * y - 4.0 * y * y32) / 21.0
    fp = (-POLE_POWER * GAMMA * y ** (1.0 + 1.0 / POLE_POWER)
          * (25.0 - 10.0 * y32) / 21.0)
    return f, fp


def _ell_adjoint(ell2, face, kf2, safe, active):
    # delta ell^2=-ell^4 delta(ell^-2); face multiplies delta ell^2.
    pref = -ell2 * ell2 * face
    direct = np.where(active, pref * (2.0 / 3.0) * kf2 / safe, 0.0)
    flux_pref = np.where(active, 2.0 * TAIL_B * pref, 0.0)
    return direct, flux_pref


def _overlap(w, t, ell2, solve, grad_dot):
    t_safe = np.where(t > 0.0, t, 1.0)
    a = solve(w, ell2)
    z = np.where(t > 0.0, np.maximum(a, 0.0) / t_safe, 0.0)
    f, fp = _enhancement(z)
    h = solve(fp, ell2)
    c_w = 1.0 + h
    c_t = f - z * fp
    face = -grad_dot(h, a)
    return f, c_w, c_t, face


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
    log_form = False
    w = 0.5 * gpsi * gpsi
    ell2 = np.where(active, 1.0 / (kf2 + TAIL_B * q2), 0.0)
    t = TF_C3 * rho_p ** (5.0 / 3.0)
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    f, c_w, c_t, face = _overlap(w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    v_ell = direct + radial_grad_adjoint(flux_pref * q, r) / safe
    if log_form:
        v_w = c_w * q2 / 8.0 + radial_grad_adjoint(c_w * rho_p * q / 4.0, r) / safe
    else:
        v_w = radial_grad_adjoint(c_w * gpsi, r) / (2.0 * psi_safe)
    t_s = radial_integrate(w + t * f, r)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell, 0.0)
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)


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
    log_form = False
    w = 0.5 * (gx * gx + gy * gy + gz * gz)
    ell2 = np.where(active, 1.0 / (kf2 + TAIL_B * q2), 0.0)
    t = TF_C3 * rho_p ** (5.0 / 3.0)
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    f, c_w, c_t, face = _overlap(w, t, ell2, solve, grad_dot)
    direct, flux_pref = _ell_adjoint(ell2, face, kf2, safe, active)
    flux_div = grid3d_div((flux_pref * ux, flux_pref * uy, flux_pref * uz), grid)
    v_ell = direct - flux_div / safe
    if log_form:
        flux_w = (c_w * rho_p * ux / 4.0, c_w * rho_p * uy / 4.0, c_w * rho_p * uz / 4.0)
        v_w = c_w * q2 / 8.0 - grid3d_div(flux_w, grid) / safe
    else:
        div_w = grid3d_div((c_w * gx, c_w * gy, c_w * gz), grid)
        v_w = -div_w / (2.0 * psi_safe)
    t_s = grid3d_integrate(w + t * f, grid)
    v_s = np.where(active, v_w + c_t * tf_potential(rho_p) + v_ell, 0.0)
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)
