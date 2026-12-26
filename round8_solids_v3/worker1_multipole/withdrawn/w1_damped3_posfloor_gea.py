#!/usr/bin/env python3
"""Positive-floored damped three-pole quadratic Lindhard KEDF.

K=C1 R+C2 R^2+C3 R^3 has the exact UEG/GEA2/GEA4/eta=1 response and
ell^-2=(4/alpha)(k_F^2+|grad log rho|^2/9).  Since this signed quadratic
form is indefinite on collapsed trial densities, the physical Pauli energy
uses max(C_TF f*K f,0) pointwise.  Its derivative mask multiplies both the
source and every repeated-resolvent screening adjoint.  The mask is one
near every UEG, leaving Gate-0 response unchanged, while T_P>=0 by
construction on arbitrary SCF densities.  No numerical constant is added.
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
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
A_D = 8.401082376196177493471159274520799
C1 = -9.814370156654914994514074322789937
C2 = 18.14816304600520199251019703250211
C3 = -7.333792889350286997996122709712177
BETA = 1.0 / 9.0
P = 5.0 / 6.0

METADATA = {
    "name": "w1_damped3_posfloor_gea",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive-floored bare quadratic three-resolvent Lindhard KEDF; exact UEG/GEA2/GEA4/eta1 response, masked exact adjoints",
}


def sympy_expression():
    return (
        "T_vW+C_TF*Integral(max(f*(A*u1+B*u2+C*u3),0)); f=rho^(5/6); "
        "u1=R*f; u2=R*u1; u3=R*u2; R=(1-div(ell^2*grad))^-1; "
        "ell^-2=(4/alpha)*(kF^2+grad_ln_rho_sq/9); "
        "alpha=positive_root(-3*a^3/5-24*a^2/5+8*a/5+88/225); "
        "A+B+C=1; K(1)=-3/5; positive_part_pauli_floor_full_masked_adjoint"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _energy_and_fields(f, ell2, solve, grad_dot):
    u1 = solve(f, ell2)
    u2 = solve(u1, ell2)
    u3 = solve(u2, ell2)
    combined = C1 * u1 + C2 * u2 + C3 * u3
    raw_density = f * combined
    # The exact Lindhard quadratic form is indefinite away from the UEG.
    # Apply the physical Pauli floor pointwise, and include its derivative
    # mask in BOTH the source and screening adjoints.  The mask is one in a
    # whole neighborhood of every UEG, so the exact linear response is intact.
    active_pauli = raw_density > 0.0
    energy_density = np.maximum(raw_density, 0.0)
    masked_combined = np.where(active_pauli, combined, 0.0)
    sensitivity = (
        C1 * grad_dot(u1, u1)
        + 2.0 * C2 * grad_dot(u1, u2)
        + C3 * (2.0 * grad_dot(u1, u3) + grad_dot(u2, u2))
    )
    sensitivity = np.where(active_pauli, sensitivity, 0.0)
    return energy_density, masked_combined, ell2 * ell2 * sensitivity


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid)
    if np.all(active):
        gl = grid3d_grad(np.log(safe), grid)
        q2 = sum(q * q for q in gl)
        t_vw = grid3d_integrate(rho_p * q2 / 8.0, grid)
        flux_vw = tuple(rho_p * q for q in gl)
        v_vw = q2 / 8.0 - grid3d_div(flux_vw, grid) / (4.0 * safe)
        kF2 = C_F * safe ** (2.0 / 3.0)
        D = A_D * (kF2 + BETA * q2)
        ell2 = 1.0 / D
        f = safe ** P
        ed, U, H = _energy_and_fields(f, ell2, solve, gd)
        t_p = TF_C3 * grid3d_integrate(ed, grid)
        H *= TF_C3
        direct = 2.0 * TF_C3 * P * U * f / safe + H * A_D * (2.0 / 3.0) * kF2 / safe
        coeff = 2.0 * A_D * BETA * H
        flux = tuple(coeff * q for q in gl)
        v_p = direct - grid3d_div(flux, grid) / safe
    else:
        psi = np.sqrt(rho_p)
        psi_safe = np.where(active, psi, 1.0)
        gx, gy, gz = grid3d_grad(psi, grid)
        t_vw = grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid)
        if bool(grid.get("periodic", True)):
            v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
        else:
            v_vw = vw_potential_3d(rho_p, grid)
        gr = grid3d_grad(rho_p, grid)
        q2 = sum(g * g for g in gr) / (safe * safe)
        kF2 = C_F * safe ** (2.0 / 3.0)
        D = A_D * (kF2 + BETA * q2)
        ell2 = np.where(active, 1.0 / D, 0.0)
        f = rho_p ** P
        ed, U, H = _energy_and_fields(f, ell2, solve, gd)
        t_p = TF_C3 * grid3d_integrate(ed, grid)
        H *= TF_C3
        direct = (2.0 * TF_C3 * P * U * f / safe
                  + H * A_D * ((2.0 / 3.0) * kF2 - 2.0 * BETA * q2) / safe)
        coeff = 2.0 * A_D * BETA * H / (safe * safe)
        flux = tuple(coeff * g for g in gr)
        v_p = np.where(active, direct - grid3d_div(flux, grid), 0.0)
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
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    # Exact W-adjoint of the radial energy actually integrated above.
    v_vw = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)
    solve = lambda f, e: radial_helmholtz_solve(f, e, r)
    gd = lambda a, b: radial_helmholtz_grad_dot(a, b, r)
    if np.all(active):
        q = radial_grad(np.log(safe), r)
        q2 = q * q
        kF2 = C_F * safe ** (2.0 / 3.0)
        D = A_D * (kF2 + BETA * q2)
        ell2 = 1.0 / D
        f = safe ** P
        ed, U, H = _energy_and_fields(f, ell2, solve, gd)
        t_p = TF_C3 * radial_integrate(ed, r)
        H *= TF_C3
        direct = 2.0 * TF_C3 * P * U * f / safe + H * A_D * (2.0 / 3.0) * kF2 / safe
        flux = 2.0 * A_D * BETA * H * q
        v_p = direct + radial_grad_adjoint(flux, r) / safe
    else:
        gr = radial_grad(rho_p, r)
        q2 = gr * gr / (safe * safe)
        kF2 = C_F * safe ** (2.0 / 3.0)
        D = A_D * (kF2 + BETA * q2)
        ell2 = np.where(active, 1.0 / D, 0.0)
        f = rho_p ** P
        ed, U, H = _energy_and_fields(f, ell2, solve, gd)
        t_p = TF_C3 * radial_integrate(ed, r)
        H *= TF_C3
        direct = (2.0 * TF_C3 * P * U * f / safe
                  + H * A_D * ((2.0 / 3.0) * kF2 - 2.0 * BETA * q2) / safe)
        flux = 2.0 * A_D * BETA * H * gr / (safe * safe)
        v_p = np.where(active, direct + radial_grad_adjoint(flux, r), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
