#!/usr/bin/env python3
"""Positive ordered-square rho^(5/6) KEDF with a 1/16 response floor.

f=rho**(5/6), R_j=(1-div(ell_j**2 grad))**-1, and
E_P=C_TF*Integral(f*((1/4)*f+(3/2)*R_1**2*f-(3/4)*R_2**2*f)).
The kernel is (1/4)I+(3/4)R_1**2+(3/4)(R_1**2-R_2**2),
hence positive semidefinite because a_2>a_1 and the two resolvents
commute.  Exact GEA2/GEA4 give a_1=8(8+sqrt(31))/45 and
 a_2=16(4+sqrt(31))/45.  The UEG Pauli response is
1/16+(15/16)(2 R_1**2-R_2**2)>=1/16, including every finite-volume
Nyquist symbol.  No rho0, fitted constant, or custom operator is used.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from verifier.operators import (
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
A1 = 8.0 * (8.0 + math.sqrt(31.0)) / 45.0
A2 = 16.0 * (4.0 + math.sqrt(31.0)) / 45.0
D1 = 4.0 / A1
D2 = 4.0 / A2
C0 = 1.0 / 4.0
C1 = 3.0 / 2.0
C2 = -3.0 / 4.0

METADATA = {
    "name": "w3_pos2sq_floor16",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive ordered-square rho^(5/6) kernel with exact UEG/GEA2/GEA4 and a 1/16 all-mode Pauli-response floor",
}


def sympy_expression() -> str:
    return (
        "T_vW=Integral(|grad sqrt(rho)|^2/2); "
        "T_P=C_TF*Integral(f*((1/4)*f+(3/2)*R1^2*f-(3/4)*R2^2*f)); "
        "f=rho^(5/6); Rj=(1-div(ellj^2*grad))^-1; ellj^-2=(4/aj)*kF^2; "
        "a1=8*(8+sqrt(31))/45; a2=16*(4+sqrt(31))/45; "
        "Pauli_response=1/16+(15/16)*(2*R1^2-R2^2); "
        "positive_ordered_square_floor16_pure_kf_exact_sqrt_vw"
    )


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
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    kf2 = C_F * safe ** (2.0 / 3.0)
    ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
    ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
    f = rho_p**P
    ed1, u1, h1 = _pole(f, ell1, solve, gd)
    ed2, u2, h2 = _pole(f, ell2, solve, gd)
    t_p = TF_C3 * grid3d_integrate(C0 * f * f + C1 * ed1 + C2 * ed2, grid)
    H1 = TF_C3 * C1 * h1
    H2 = TF_C3 * C2 * h2
    direct = C0 * tf_potential(rho_p)
    direct = direct + 2.0 * TF_C3 * P * (C1 * u1 + C2 * u2) * f / safe
    direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
    v_p = np.where(active, direct, 0.0)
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
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    kf2 = C_F * safe ** (2.0 / 3.0)
    ell1 = np.where(active, 1.0 / (D1 * kf2), 0.0)
    ell2 = np.where(active, 1.0 / (D2 * kf2), 0.0)
    f = rho_p**P
    ed1, u1, h1 = _pole(f, ell1, solve, gd)
    ed2, u2, h2 = _pole(f, ell2, solve, gd)
    t_p = TF_C3 * radial_integrate(C0 * f * f + C1 * ed1 + C2 * ed2, r)
    H1 = TF_C3 * C1 * h1
    H2 = TF_C3 * C2 * h2
    direct = C0 * tf_potential(rho_p)
    direct = direct + 2.0 * TF_C3 * P * (C1 * u1 + C2 * u2) * f / safe
    direct = direct + (H1 * D1 + H2 * D2) * (2.0 / 3.0) * kf2 / safe
    v_p = np.where(active, direct, 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
