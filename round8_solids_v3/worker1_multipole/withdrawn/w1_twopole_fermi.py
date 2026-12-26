#!/usr/bin/env python3
"""Positive-energy two-pole Lindhard KEDF with pure Fermi screening.

u_j=(1-div(ell_j^2 grad))^-1 rho, Phi_j=C_TF*integral u_j^(5/3),
T_s=T_vW+2 Phi_1-Phi_2 and ell_j^-2=a_j k_F^2.  The exact UEG/GEA2/GEA4
pole constants are alpha_1=4/3+sqrt(116/135), alpha_2=alpha_1+delta,
a_j=4/alpha_j.  No gradient gate is used: steep valence regions retain
ell_j proportional to k_F^-1.  Exact zero-density cells use ell_j^2=0.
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

TF_V = (5.0 / 3.0) * TF_C3
C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2

METADATA = {
    "name": "w1_twopole_fermi",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive-energy exact-GEA4 two-pole Helmholtz KEDF; pure local Fermi screening, zero gradient gates",
}


def sympy_expression() -> str:
    return (
        "T_vW+2*C_TF*Integral(u1^(5/3))-C_TF*Integral(u2^(5/3)); "
        "u1=L_helmholtz(ell1)^(-1)*rho; u2=L_helmholtz(ell2)^(-1)*rho; "
        "ell1^-2=a1*kF^2; ell2^-2=a2*kF^2; "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); pure_fermi"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _screen(rho_p, active, safe, a):
    den = a * C_F * safe ** (2.0 / 3.0)
    well_posed = active & np.isfinite(den) & (den > 0.0)
    ell2 = np.where(well_posed, 1.0 / den, 0.0)
    return den, ell2, well_posed


def _pole3d(rho_p, active, safe, a, grid):
    den, ell2, valid = _screen(rho_p, active, safe, a)
    u = grid3d_helmholtz_solve(rho_p, ell2, grid, tol=1.0e-13, maxiter=3000)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(up ** (5.0 / 3.0), grid)
    w = grid3d_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, grid,
                               tol=1.0e-13, maxiter=3000)
    face = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    direct = np.where(valid, (2.0 / 3.0) * face * den / safe, 0.0)
    return energy, np.where(valid, w + direct, 0.0)


def _pole_radial(rho_p, active, safe, a, r):
    den, ell2, valid = _screen(rho_p, active, safe, a)
    u = radial_helmholtz_solve(rho_p, ell2, r)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(up ** (5.0 / 3.0), r)
    w = radial_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, r)
    face = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    direct = np.where(valid, (2.0 / 3.0) * face * den / safe, 0.0)
    return energy, np.where(valid, w + direct, 0.0)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    e1, v1 = _pole3d(rho_p, active, safe, A1, grid)
    e2, v2 = _pole3d(rho_p, active, safe, A2, grid)
    v_s = v_vw + 2.0 * v1 - v2
    return (float(t_vw + 2.0 * e1 - e2), v_s,
            v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p))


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
    e1, v1 = _pole_radial(rho_p, active, safe, A1, r)
    e2, v2 = _pole_radial(rho_p, active, safe, A2, r)
    v_s = v_vw + 2.0 * v1 - v2
    return (float(t_vw + 2.0 * e1 - e2), v_s,
            v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p))
