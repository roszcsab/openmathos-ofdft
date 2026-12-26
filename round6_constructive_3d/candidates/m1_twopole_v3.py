#!/usr/bin/env python3
"""Two-pole Helmholtz KEDF with sech source and large-s local screening.

u_j=L_j^-1 f, f=rho*(1+gamma*s^4)^(-1/4)*sech(gamma*s^4), gamma=3*pi^2, and
ell_j^-2=a_j*k_F^2*phi^(-4).
Both the sech source correction and the additional screening factor are
O(s^4) about a UEG, leaving its full linear response unchanged. At large s
the source vanishes and ell becomes local, avoiding slow nonlocal tails.
The pole coefficients retain exact UEG/GEA2/GEA4. Positive grids use the
log-density chain and its exact discrete adjoint; compact zero grids use the
algebraically equivalent direct-rho chain.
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
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

TF_V = (5.0 / 3.0) * TF_C3
C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0

METADATA = {
    "name": "m1_twopole_v3_sech_local",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "T_vW+2Phi1-Phi2 with u_j=L_j^-1[rho*(1+3*pi^2*s^4)^(-1/4)*sech(3*pi^2*s^4)], "
        "ell_j^-2=a_j*k_F^2*phi^(-4); exact "
        "UEG/GEA2/GEA4, log-tail adjoints, vacuum ell=0"
    ),
}


def sympy_expression():
    return (
        "T_vW+2*C_TF*Integral(u1**(5/3))-C_TF*Integral(u2**(5/3)); "
        "u1=L(ell1)^(-1)*(rho*(1+3*pi^2*s2^2)^(-1/4)*sech(3*pi^2*s2^2)); u2=same source at ell2; "
        "s2=grad_ln_rho_sq/(4*kF^2); "
        "ell_j^-2=a_j*kF^2*phi^(-4)"
    )


SOURCE_GAMMA = 3.0 * math.pi**2
SOURCE_POWER = 1.0 / 4.0


def _source(S):
    """(1+gamma*S^2)^(-1/4)*sech(gamma*S^2) and d/dS."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    loga = np.empty_like(S)
    small = S < 1.0e150
    if np.any(small):
        loga[small] = np.log1p(SOURCE_GAMMA * S[small] * S[small])
    if np.any(~small):
        loga[~small] = math.log(SOURCE_GAMMA) + 2.0 * np.log(S[~small])
    algebraic = np.exp(-SOURCE_POWER * loga)
    sech = np.zeros_like(S)
    active_s = S < 10.0
    B = np.zeros_like(S)
    if np.any(active_s):
        B[active_s] = SOURCE_GAMMA * S[active_s]**2
        ordinary = active_s & (B < 350.0)
        if np.any(ordinary):
            sech[ordinary] = 1.0 / np.cosh(B[ordinary])
        extreme = active_s & ~ordinary
        if np.any(extreme):
            e = np.exp(-B[extreme])
            sech[extreme] = 2.0 * e / (1.0 + e * e)
    phi = algebraic * sech
    phip = np.zeros_like(S)
    mask = phi > 1.0e-60
    if np.any(mask):
        alg_log_deriv = (-SOURCE_GAMMA * S[mask]
                         / (2.0 * (1.0 + SOURCE_GAMMA * S[mask] * S[mask])))
        sech_log_deriv = -2.0 * SOURCE_GAMMA * S[mask] * np.tanh(B[mask])
        phip[mask] = phi[mask] * (alg_log_deriv + sech_log_deriv)
    return phi, phip


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _pole3d_log(rho_p, active, safe, a, grid):
    kF2 = C_F * safe ** (2.0 / 3.0)
    grad_log = grid3d_grad(np.log(safe), grid)
    q2 = sum(q * q for q in grad_log)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    nonzero = phi > 1.0e-60
    phi_safe = np.where(nonzero, phi, 1.0)
    den = a * kF2 / phi_safe**4
    ell2 = np.where(active & nonzero, 1.0 / den, 0.0)
    source = rho_p * phi
    u = grid3d_helmholtz_solve(source, ell2, grid, tol=1.0e-13, maxiter=3000)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(u_pos ** (5.0 / 3.0), grid)
    w = grid3d_helmholtz_solve(TF_V * u_pos ** (2.0 / 3.0), ell2, grid,
                               tol=1.0e-13, maxiter=3000)
    R = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    direct = (w * (phi - (2.0 / 3.0) * S * phip)
              + R * a * kF2 / phi_safe**4
              * ((2.0 / 3.0) + (8.0 / 3.0) * S * phip / phi_safe) / safe)
    coeff = (w * safe * phip / (2.0 * kF2)
             - 2.0 * a * R * phip / phi_safe**5)
    flux = tuple(coeff * q for q in grad_log)
    potential = direct - grid3d_div(flux, grid) / safe
    return energy, np.where(active, potential, 0.0)


def _pole3d_direct(rho_p, active, safe, grad_rho, a, grid):
    kF2 = C_F * safe ** (2.0 / 3.0)
    q2 = sum(g * g for g in grad_rho) / (safe * safe)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    nonzero = phi > 1.0e-60
    phi_safe = np.where(nonzero, phi, 1.0)
    den = a * kF2 / phi_safe**4
    ell2 = np.where(active & nonzero, 1.0 / den, 0.0)
    u = grid3d_helmholtz_solve(rho_p * phi, ell2, grid, tol=1.0e-13, maxiter=3000)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(u_pos ** (5.0 / 3.0), grid)
    w = grid3d_helmholtz_solve(TF_V * u_pos ** (2.0 / 3.0), ell2, grid,
                               tol=1.0e-13, maxiter=3000)
    R = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    direct = (
        w * (phi - (8.0 / 3.0) * S * phip)
        + R * (a * kF2 / phi_safe**4
               * ((2.0 / 3.0) + (8.0 / 3.0) * S * phip / phi_safe)
               + 2.0 * a * phip * q2 / phi_safe**5) / safe
    )
    coeff = (w * phip / (2.0 * kF2 * safe)
             - 2.0 * a * R * phip / (phi_safe**5 * safe * safe))
    flux = tuple(coeff * g for g in grad_rho)
    potential = direct - grid3d_div(flux, grid)
    return energy, np.where(active, potential, 0.0)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if np.all(active):
        grad_log = grid3d_grad(np.log(safe), grid)
        q2 = sum(q * q for q in grad_log)
        t_vw = grid3d_integrate(rho_p * q2 / 8.0, grid)
        flux = tuple(rho_p * q for q in grad_log)
        v_vw = q2 / 8.0 - grid3d_div(flux, grid) / (4.0 * safe)
        e1, v1 = _pole3d_log(rho_p, active, safe, A1, grid)
        e2, v2 = _pole3d_log(rho_p, active, safe, A2, grid)
    else:
        psi = np.sqrt(rho_p)
        psi_safe = np.where(active, psi, 1.0)
        gx, gy, gz = grid3d_grad(psi, grid)
        t_vw = grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid)
        if bool(grid.get("periodic", True)):
            v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
        else:
            v_vw = vw_potential_3d(rho_p, grid)
        grad_rho = grid3d_grad(rho_p, grid)
        e1, v1 = _pole3d_direct(rho_p, active, safe, grad_rho, A1, grid)
        e2, v2 = _pole3d_direct(rho_p, active, safe, grad_rho, A2, grid)
    t_s = t_vw + 2.0 * e1 - e2
    v_s = v_vw + 2.0 * v1 - v2
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


def _pole_radial_log(rho_p, active, safe, a, r):
    kF2 = C_F * safe ** (2.0 / 3.0)
    q = radial_grad(np.log(safe), r)
    q2 = q * q
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    nonzero = phi > 1.0e-60
    phi_safe = np.where(nonzero, phi, 1.0)
    den = a * kF2 / phi_safe**4
    ell2 = np.where(active & nonzero, 1.0 / den, 0.0)
    u = radial_helmholtz_solve(rho_p * phi, ell2, r)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(u_pos ** (5.0 / 3.0), r)
    w = radial_helmholtz_solve(TF_V * u_pos ** (2.0 / 3.0), ell2, r)
    R = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    direct = (w * (phi - (2.0 / 3.0) * S * phip)
              + R * a * kF2 / phi_safe**4
              * ((2.0 / 3.0) + (8.0 / 3.0) * S * phip / phi_safe) / safe)
    coeff = (w * safe * phip / (2.0 * kF2)
             - 2.0 * a * R * phip / phi_safe**5)
    potential = direct + radial_grad_adjoint(coeff * q, r) / safe
    return energy, np.where(active, potential, 0.0)


def _pole_radial_direct(rho_p, active, safe, grad_rho, a, r):
    kF2 = C_F * safe ** (2.0 / 3.0)
    q2 = grad_rho * grad_rho / (safe * safe)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    nonzero = phi > 1.0e-60
    phi_safe = np.where(nonzero, phi, 1.0)
    den = a * kF2 / phi_safe**4
    ell2 = np.where(active & nonzero, 1.0 / den, 0.0)
    u = radial_helmholtz_solve(rho_p * phi, ell2, r)
    u_pos = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(u_pos ** (5.0 / 3.0), r)
    w = radial_helmholtz_solve(TF_V * u_pos ** (2.0 / 3.0), ell2, r)
    R = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    direct = (
        w * (phi - (8.0 / 3.0) * S * phip)
        + R * (a * kF2 / phi_safe**4
               * ((2.0 / 3.0) + (8.0 / 3.0) * S * phip / phi_safe)
               + 2.0 * a * phip * q2 / phi_safe**5) / safe
    )
    coeff = (w * phip / (2.0 * kF2 * safe)
             - 2.0 * a * R * phip / (phi_safe**5 * safe * safe))
    potential = direct + radial_grad_adjoint(coeff * grad_rho, r)
    return energy, np.where(active, potential, 0.0)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw = vw_potential_radial(r, rho_p)
    if np.all(active):
        e1, v1 = _pole_radial_log(rho_p, active, safe, A1, r)
        e2, v2 = _pole_radial_log(rho_p, active, safe, A2, r)
    else:
        grad_rho = radial_grad(rho_p, r)
        e1, v1 = _pole_radial_direct(rho_p, active, safe, grad_rho, A1, r)
        e2, v2 = _pole_radial_direct(rho_p, active, safe, grad_rho, A2, r)
    t_s = t_vw + 2.0 * e1 - e2
    v_s = v_vw + 2.0 * v1 - v2
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
