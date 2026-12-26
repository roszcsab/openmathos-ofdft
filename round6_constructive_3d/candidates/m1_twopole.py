#!/usr/bin/env python3
"""Positive-energy exact-GEA4 two-pole Helmholtz KEDF (Path 1A).

With u_j = (1-div(ell_j^2 grad))^(-1) rho and Phi_j=C_TF integral u_j^(5/3),

    T_s = T_vW + 2 Phi_1 - Phi_2,
    ell_j^(-2) = a_j (k_F^2 + |grad rho|^2/(9 rho^2)),
    a_j = 4/alpha_j, delta=sqrt(116/135),
    alpha_1=4/3+delta, alpha_2=4/3+2 delta.

The UEG response is 3 eta^2 + 2/(1+alpha_1 eta^2)^2
-1/(1+alpha_2 eta^2)^2 in units pi^2/k_F.  It agrees with the exact
Lindhard response through eta^4.  Since alpha_2>alpha_1, ell_2>ell_1
pointwise.  Vacuum has ell_j=0, which decouples separated compact supports.
All differential, quadrature and Helmholtz operations are standardized.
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
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import (
    TF_C3,
    tf_potential,
    vw_potential_3d,
    vw_potential_radial,
)

TF_V = (5.0 / 3.0) * TF_C3
C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0

METADATA = {
    "name": "m1_twopole_gea4",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "T_vW+2 Phi_ell1-Phi_ell2 with u_ell=L_ell^-1 rho, "
        "ell_j^-2=a_j(k_F^2+|grad rho|^2/(9 rho^2)); exact UEG/GEA2/GEA4, "
        "c=1, delta=sqrt(116/135), vacuum-decoupled standardized Helmholtz"
    ),
}


def sympy_expression():
    # A string signature is intentional: SymPy has no self-adjoint
    # density-dependent Helmholtz-resolvent expression node.
    return (
        "T_vW + 2*C_TF*Integral(u1**(5/3)) - C_TF*Integral(u2**(5/3)); "
        "u1=L_helmholtz(ell1)^(-1)*rho; u2=L_helmholtz(ell2)^(-1)*rho; "
        "ell1^-2=a1*(kF^2+grad_rho_sq/(9*rho^2)); "
        "ell2^-2=a2*(kF^2+grad_rho_sq/(9*rho^2))"
    )


def _parts(rho: np.ndarray):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _pole3d(rho_p, active, safe, grad_rho, a, grid):
    g2 = sum(g * g for g in grad_rho)
    reduced_log2 = g2 / (safe * safe)
    den = a * (C_F * safe ** (2.0 / 3.0) + BETA * reduced_log2)
    ell2 = np.where(active, 1.0 / den, 0.0)
    u = grid3d_helmholtz_solve(rho_p, ell2, grid, tol=1.0e-13, maxiter=3000)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(u_pos ** (5.0 / 3.0), grid)

    source = TF_V * u_pos ** (2.0 / 3.0)
    w = grid3d_helmholtz_solve(source, ell2, grid, tol=1.0e-13, maxiter=3000)
    # If R=ell^4 <grad w,grad u>, then delta Phi contains
    # R*delta(D) with D=ell^-2.  The direct and gradient parts of delta D
    # are ((2D/3-8*a*BETA*G/3)/rho) drho and
    # 2*a*BETA*grad(rho)/rho^2 . grad(drho).
    R = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    direct = R * ((2.0 / 3.0) * den - (8.0 / 3.0) * a * BETA * reduced_log2) / safe
    coeff = 2.0 * a * BETA * R / (safe * safe)
    flux = tuple(coeff * g for g in grad_rho)
    potential = w + direct - grid3d_div(flux, grid)
    potential = np.where(active, potential, 0.0)
    return energy, potential


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gx, gy, gz = grid3d_grad(psi, grid)
    tau_vw = 0.5 * (gx * gx + gy * gy + gz * gz)
    t_vw = grid3d_integrate(tau_vw, grid)

    periodic = bool(grid.get("periodic", True))
    if periodic:
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        # The schema's logarithmic form is stable for the positive nonperiodic
        # tails used by Gate 0; the periodic branch above is the exact adjoint.
        v_vw = vw_potential_3d(rho_p, grid)

    grad_rho = grid3d_grad(rho_p, grid)
    e1, v1 = _pole3d(rho_p, active, safe, grad_rho, A1, grid)
    e2, v2 = _pole3d(rho_p, active, safe, grad_rho, A2, grid)
    t_s = t_vw + 2.0 * e1 - e2
    v_s = v_vw + 2.0 * v1 - v2
    v_p = v_s - vw_potential_3d(rho_p, grid)
    v_tf_excess = v_s - tf_potential(rho_p)
    return float(t_s), v_s, v_p, v_tf_excess


def _pole_radial(rho_p, active, safe, grad_rho, a, r):
    g2 = grad_rho * grad_rho
    reduced_log2 = g2 / (safe * safe)
    den = a * (C_F * safe ** (2.0 / 3.0) + BETA * reduced_log2)
    ell2 = np.where(active, 1.0 / den, 0.0)
    u = radial_helmholtz_solve(rho_p, ell2, r)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(u_pos ** (5.0 / 3.0), r)

    source = TF_V * u_pos ** (2.0 / 3.0)
    w = radial_helmholtz_solve(source, ell2, r)
    R = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    direct = R * ((2.0 / 3.0) * den - (8.0 / 3.0) * a * BETA * reduced_log2) / safe
    coeff = 2.0 * a * BETA * R / (safe * safe)
    # radial_grad_adjoint is the exact W-adjoint of radial_grad.
    potential = w + direct + radial_grad_adjoint(coeff * grad_rho, r)
    potential = np.where(active, potential, 0.0)
    return energy, potential


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)

    grad_rho = radial_grad(rho_p, r)
    e1, v1 = _pole_radial(rho_p, active, safe, grad_rho, A1, r)
    e2, v2 = _pole_radial(rho_p, active, safe, grad_rho, A2, r)
    t_s = t_vw + 2.0 * e1 - e2
    v_s = v_vw + 2.0 * v1 - v2
    v_p = v_s - vw_potential_radial(r, rho_p)
    v_tf_excess = v_s - tf_potential(rho_p)
    return float(t_s), v_s, v_p, v_tf_excess
