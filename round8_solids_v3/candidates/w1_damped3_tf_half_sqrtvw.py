#!/usr/bin/env python3
"""Singlet-TF-floored damped three-pole quadratic Lindhard KEDF.

K=C1 R+C2 R^2+C3 R^3 has exact UEG/GEA2/GEA4/eta=1 response and
ell^-2=(4/alpha)(k_F^2+|grad log rho|^2/9).  With f=rho^(5/6), U=Kf and
z=U/f, the Pauli density is f^2 Phi(z).  Phi=z above one, Phi=1/2 below
zero, and Phi=1/2+z^3-z^4/2 between.  The closed-shell singlet factor 1/2
makes Phi monotone with Phi>=max(z,1/2), enforcing T_P>=T_TF/2.  Value,
slope and curvature match at both joins, so UEG and its full quadratic
Lindhard response are exact.  All R^j(lambda) adjoints, lambda=f Phi'(z),
are included exactly; no mask is commuted through a resolvent.  The 3D
base energy is T_vW=Integral |grad sqrt(rho)|^2/2 with its matching
sqrt-rho adjoint, identical to the verifier's physical T_vW convention.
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
    "name": "w1_damped3_tf_half_sqrtvw",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Three-resolvent Lindhard KEDF with monotone singlet TF/2 lower envelope and complete repeated-resolvent adjoints",
}


def sympy_expression():
    return (
        "T_vW+C_TF*Integral(f^2*Phi((A*u1+B*u2+C*u3)/f)); f=rho^(5/6); "
        "Phi(z)=z for z>=1; Phi(z)=1/2 for z<=0; Phi=1/2+z^3-z^4/2 inside; "
        "u1=R*f; u2=R*u1; u3=R*u2; R=(1-div(ell^2*grad))^-1; "
        "ell^-2=(4/alpha)*(kF^2+grad_ln_rho_sq/9); "
        "alpha=positive_root(-3*a^3/5-24*a^2/5+8*a/5+88/225); "
        "A+B+C=1; K(1)=-3/5; monotone_singlet_TF_half_floor_full_adjoints; T_vW=Integral(|grad sqrt(rho)|^2/2)"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _energy_and_fields(f, ell2, solve, grad_dot):
    """F=f^2 Phi(U/f) and its complete source/screening adjoints.

    Phi(z)=z for z>=1, one-half for z<=0, and Phi=1/2+z^3-z^4/2 between.
    The closed-shell singlet factor 1/2 gives Phi>=max(z,1/2), monotonicity,
    and exact value/slope/curvature matching at both joins.  UEG energy and
    its first TWO derivatives are unchanged while T_P>=T_TF/2 everywhere.
    """
    u1 = solve(f, ell2)
    u2 = solve(u1, ell2)
    u3 = solve(u2, ell2)
    U = C1 * u1 + C2 * u2 + C3 * u3
    positive_f = f > 0.0
    fsafe = np.where(positive_f, f, 1.0)
    z = np.where(positive_f, U / fsafe, 0.0)
    zc = np.clip(z, 0.0, 1.0)
    phi_mid = 0.5 + zc**3 - 0.5 * zc**4
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, phi_mid, 0.5))
    phip_mid = zc * zc * (3.0 - 2.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, phip_mid, 0.0))

    # lambda=F_U=f Phi'(z).  The repeated adjoint fields do NOT commute
    # with Phi', so all three must be solved independently.
    lam = f * phip
    r1 = solve(lam, ell2)
    r2 = solve(r1, ell2)
    r3 = solve(r2, ell2)
    Klam = C1 * r1 + C2 * r2 + C3 * r3
    F_f = f * (2.0 * phi - z * phip)
    source_adjoint = F_f + Klam

    sensitivity = C1 * grad_dot(r1, u1)
    sensitivity = sensitivity + C2 * (grad_dot(r1, u2) + grad_dot(r2, u1))
    sensitivity = sensitivity + C3 * (
        grad_dot(r1, u3) + grad_dot(r2, u2) + grad_dot(r3, u1)
    )
    return f * f * phi, source_adjoint, ell2 * ell2 * sensitivity


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid)
    if np.all(active):
        gl = grid3d_grad(np.log(safe), grid)
        q2 = sum(q * q for q in gl)
        # The physical vW energy and its derivative must use the SAME
        # sqrt-rho discrete functional as verifier.lpp_common.eval_vw_3d.
        # The log-energy form is only a continuum identity and is not equal
        # on this grid, especially on steep SCF trial densities.
        psi = np.sqrt(rho_p)
        gp = grid3d_grad(psi, grid)
        t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
        if bool(grid.get("periodic", True)):
            v_vw = -0.5 * grid3d_laplacian(psi, grid) / psi
        else:
            v_vw = vw_potential_3d(rho_p, grid)
        kF2 = C_F * safe ** (2.0 / 3.0)
        D = A_D * (kF2 + BETA * q2)
        ell2 = 1.0 / D
        f = safe ** P
        ed, U, H = _energy_and_fields(f, ell2, solve, gd)
        t_p = TF_C3 * grid3d_integrate(ed, grid)
        H *= TF_C3
        direct = TF_C3 * P * U * f / safe + H * A_D * (2.0 / 3.0) * kF2 / safe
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
        direct = (TF_C3 * P * U * f / safe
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
        direct = TF_C3 * P * U * f / safe + H * A_D * (2.0 / 3.0) * kF2 / safe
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
        direct = (TF_C3 * P * U * f / safe
                  + H * A_D * ((2.0 / 3.0) * kF2 - 2.0 * BETA * q2) / safe)
        flux = 2.0 * A_D * BETA * H * gr / (safe * safe)
        v_p = np.where(active, direct + radial_grad_adjoint(flux, r), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
