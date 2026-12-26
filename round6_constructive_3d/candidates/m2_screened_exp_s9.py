#!/usr/bin/env python3
"""Screened exponential Pauli bridge with quartic-response cusp suppression.

    T_s = T_vW[rho] + C_TF integral rho**(5/3) f d^3r,
    f = exp(-(8/9) zbar - 9 zloc**2),  zloc=tau_vW/tau_TF,
    y = S_ell sqrt(rho),  S_ell=(1-div(ell**2 grad))**(-1),
    zbar = (|grad y|**2/2)/(C_TF y**(10/3)),
    ell**(-2)=120 k_F**2 + 2 |grad log(rho)|**2.

The coefficient 8/9 gives exact UEG+GEA2.  The zloc**2 suppressor is
O(epsilon**4) about UEG and therefore leaves the full linear response and
GEA4 unchanged; scale 3 is the inverse exact low-q GEA2 coefficient 1/3.
Screening the amplitude before forming the quadratic gradient gives, at rho0=1 and x=eta**2,
    K_s/K_TF = 1 + 3*x - (8/3)*x/(1+x/30)**2
             = 1 + x/3 + (8/45)*x**2 + O(x**3),
so exact GEA4 fixes the 120 coefficient with no benchmark parameter.  The
gradient term keeps tail screening finite: for rho~exp(-2*kappa*r), b>1
makes the tail resolvent nonsingular and y~b/(b-1)*sqrt(rho); b=2 is the
smallest integer in this exact asymptotic stability range.  ell**2=0 in
exact vacuum, so disjoint compact supports decouple exactly.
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
SCREEN_B = 120.0
TAIL_B = 2.0
# Above this z, z*exp(-a*z) is below double-precision underflow.  This is
# solely a stable evaluation guard for 0*Inf in exponentially small tails.
Z_UNDERFLOW = 800.0 / GEA_A
Z_LOCAL_UNDERFLOW = math.sqrt(800.0 / 9.0)

METADATA = {
    "name": "m2_screened_exp_s9",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Full vW plus TF times exp(-(8/9) zbar-9*zloc^2), zbar from "
        "Helmholtz-screened sqrt(rho); 120 k_F^2 fixed by exact UEG+GEA2+GEA4; "
        "tail term 2|grad log rho|^2 fixed by one-orbital resolvent stability; "
        "vacuum-decoupled and exact discrete variable-screening adjoint."
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    y = sp.Symbol("screened_amplitude", positive=True)
    grad_y_sq = sp.Symbol("screened_amplitude_gradient_sq", nonnegative=True)
    zloc = sp.Symbol("local_vW_over_TF", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    zbar = grad_y_sq / (2 * c3 * y ** sp.Rational(10, 3))
    return sp.Symbol("T_vW") + c3 * rho ** sp.Rational(5, 3) * sp.exp(
        -sp.Rational(8, 9) * zbar - 9 * zloc**2
    )


def _original_fields(rho: np.ndarray, grad_psi_sq: np.ndarray, grad_log_sq: np.ndarray):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    rho_safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    tau_vw = np.where(active, 0.5 * grad_psi_sq, 0.0)
    tau_tf = C_TF * rho_p ** (5.0 / 3.0)
    a_term = SCREEN_B * C_KF2 * rho_safe ** (2.0 / 3.0)
    q = np.where(active, grad_log_sq, 0.0)
    ell2 = np.where(active, 1.0 / (a_term + TAIL_B * q), 0.0)
    return rho_p, active, rho_safe, psi, psi_safe, tau_vw, tau_tf, ell2, a_term, q


def _ell_potential(ell2, a_term, q, face, rho_safe, active):
    # dE=-face*d(ell^2)=face*ell^4*d(a_term+b*q).
    pref = ell2 * ell2 * face
    # Exact discrete log chain rule: dq=2*grad(log rho)*grad(d rho/rho).
    # Keep 1/rho OUTSIDE the adjoint, rather than using the continuum product rule.
    direct = np.where(active, pref * (2.0 / 3.0) * a_term / rho_safe, 0.0)
    flux_pref = np.where(active, 2.0 * TAIL_B * pref, 0.0)
    return direct, flux_pref


def _screened_fields(y, gy_sq, tau_tf, z_local):
    """Screened fields and stable products for exp(-a*zbar-9*z_local**2)."""
    active_y = np.asarray(y) > 0.0
    y_safe = np.where(active_y, y, 1.0)
    tau_bar = C_TF * np.maximum(y, 0.0) ** (10.0 / 3.0)
    bar_safe = np.where(tau_bar > 0.0, tau_bar, 1.0)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        zbar = np.where(active_y, 0.5 * gy_sq / bar_safe, 0.0)
        f = np.exp(
            -GEA_A * np.minimum(zbar, Z_UNDERFLOW)
            -np.minimum(9.0 * z_local * z_local, 800.0)
        )
        fz = np.where(zbar < Z_UNDERFLOW, f * np.minimum(zbar, Z_UNDERFLOW), 0.0)
        # lambda*grad(y)/tau_bar without ever forming 0*Inf.
        flux_factor = np.where(
            zbar < Z_UNDERFLOW,
            -GEA_A * tau_tf * f / bar_safe,
            0.0,
        )
        direct_j = (10.0 / 3.0) * GEA_A * tau_tf * fz / y_safe
        # zloc=w/t contributes -t*f*(18*zloc)*dz.  Thus its vW and TF
        # coefficients are 1-18*f*zloc and f*(1+18*zloc**2).
        fz_local = np.where(
            z_local < Z_LOCAL_UNDERFLOW,
            f * np.minimum(z_local, Z_LOCAL_UNDERFLOW),
            0.0,
        )
        fz2_local = fz_local * np.minimum(z_local, Z_LOCAL_UNDERFLOW)
        local_w_coeff = 1.0 - 18.0 * fz_local
        local_tf_factor = f + 18.0 * fz2_local
    return (y_safe, tau_bar, zbar, f, flux_factor, direct_j,
            local_w_coeff, local_tf_factor)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")

    rho_pos = np.maximum(rho, 0.0)
    rho_safe0 = np.where(rho_pos > 0.0, rho_pos, 1.0)
    gu = radial_grad(np.log(rho_safe0), r)
    rho_p, active, rho_safe, psi, psi_safe, w, t, ell2, a_term, q = _original_fields(
        rho, radial_grad(np.sqrt(rho_pos), r) ** 2, gu * gu
    )
    gpsi = radial_grad(psi, r)
    y = radial_helmholtz_solve(psi, ell2, r)
    gy = radial_grad(y, r)
    z_local = np.where(t > 0.0, w / np.where(t > 0.0, t, 1.0), 0.0)
    (y_safe, tau_bar, zbar, f, flux_factor, direct_j,
     local_w_coeff, local_tf_factor) = _screened_fields(y, gy * gy, t, z_local)

    # j=dE/dy holding ell fixed.  Both Helmholtz adjoints and the face
    # sensitivity are exact for the standardized discrete radial solve.
    j = radial_grad_adjoint(flux_factor * gy, r) + direct_j
    sj = radial_helmholtz_solve(j, ell2, r)
    face = radial_helmholtz_grad_dot(sj, y, r)
    ell_direct, ell_flux_pref = _ell_potential(ell2, a_term, q, face, rho_safe, active)
    v_ell = ell_direct + radial_grad_adjoint(ell_flux_pref * gu, r) / rho_safe

    T_s = radial_integrate(w + t * f, r)
    v_w_part = (radial_grad_adjoint(local_w_coeff * gpsi, r) + sj) / (2.0 * psi_safe)
    v_s = np.where(active, v_w_part + local_tf_factor * tf_potential(rho_p) + v_ell, 0.0)
    v_vw = vw_potential_radial(r, rho_p)
    return float(T_s), v_s, v_s - v_vw, v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")

    rho_pos = np.maximum(rho, 0.0)
    rho_safe0 = np.where(rho_pos > 0.0, rho_pos, 1.0)
    psi0 = np.sqrt(rho_pos)
    gx, gy0, gz = grid3d_grad(psi0, grid)
    ux, uy, uz = grid3d_grad(np.log(rho_safe0), grid)
    rho_p, active, rho_safe, psi, psi_safe, w, t, ell2, a_term, q = _original_fields(
        rho, gx * gx + gy0 * gy0 + gz * gz, ux * ux + uy * uy + uz * uz
    )
    y = grid3d_helmholtz_solve(psi, ell2, grid)
    yx, yy, yz = grid3d_grad(y, grid)
    z_local = np.where(t > 0.0, w / np.where(t > 0.0, t, 1.0), 0.0)
    (y_safe, tau_bar, zbar, f, flux_factor, direct_j,
     local_w_coeff, local_tf_factor) = _screened_fields(
        y, yx * yx + yy * yy + yz * yz, t, z_local
    )
    # radial_grad_adjoint=-grad^T approaches -div; grid3d_div is +div,
    # hence the minus sign gives the same G^* convention on periodic grids.
    j = -grid3d_div((flux_factor * yx, flux_factor * yy, flux_factor * yz), grid) + direct_j
    sj = grid3d_helmholtz_solve(j, ell2, grid)
    face = grid3d_helmholtz_grad_dot(sj, y, grid)
    ell_direct, ell_flux_pref = _ell_potential(ell2, a_term, q, face, rho_safe, active)
    ell_flux_div = grid3d_div(
        (ell_flux_pref * ux, ell_flux_pref * uy, ell_flux_pref * uz), grid
    )
    v_ell = ell_direct - ell_flux_div / rho_safe

    T_s = grid3d_integrate(w + t * f, grid)
    base_div = grid3d_div((local_w_coeff * gx, local_w_coeff * gy0, local_w_coeff * gz), grid)
    v_w_part = (-base_div + sj) / (2.0 * psi_safe)
    v_s = np.where(active, v_w_part + local_tf_factor * tf_potential(rho_p) + v_ell, 0.0)
    v_vw = vw_potential_3d(rho_p, grid)
    return float(T_s), v_s, v_s - v_vw, v_s - tf_potential(rho_p)
