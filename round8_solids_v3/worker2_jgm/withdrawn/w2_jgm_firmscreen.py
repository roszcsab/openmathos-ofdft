#!/usr/bin/env python3
"""Real-space gapped-Lindhard two-pole KEDF with a Fermi-floor screen.

The Pauli energy is 2*Phi_1-Phi_2, Phi_j=C_TF*integral u_j^(5/3),
u_j=L_j^-1(rho*h), with the exact Round-6 two-pole screening. The gap factor h
uses S=s^2 and z=L_g^-1 rho, ell_g^(-2)=4*k_F^2, q=1-rho/z. In a slowly
varying gas q is the standard reduced Laplacian. With A=S^2 exp(-q),
B=q^4/(1+exp(q)), D=A+B and h=exp(-3*pi^2*D). Thus h=1+O(epsilon^4)
about every UEG; negative-curvature one-orbital maxima suppress Pauli energy
and positive-curvature intershell regions restore the gapless response.
The pole denominator is a_j*(k_F^2+G2/(9*(1+S))), not the inherited
G2*(1+S) form. Since G2/(1+S) -> 4*k_F^2 at large S, steep valence
regions retain a Fermi-scale nonlocal pole instead of collapsing to TF.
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
GAP_B = 4.0
GAMMA = 3.0 * math.pi**2
LOG_GAMMA = math.log(GAMMA)
NEG_INF = float("-inf")
TAIL_REL_FLOOR = 1.0e-18


def _tail_potential_factor(rho_p, active, safe):
    floor = TAIL_REL_FLOOR * float(np.max(rho_p))
    with np.errstate(over="ignore", under="ignore", divide="ignore"):
        return np.where(active, np.exp(-((floor / safe) ** 2)), 0.0)

METADATA = {
    "name": "w2_jgm_fermi_floor_two_pole",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Exact two-pole Lindhard response with source gap h=exp(-3*pi^2*D), "
        "D=s^4*exp(-q)+q^4/(1+exp(q)); q from self-adjoint 4*k_F^2 Helmholtz "
        "reduced-Laplacian screen with independent |grad log rho|^2 vacuum cap; exact adjoints"
    ),
}


def sympy_expression() -> str:
    return (
        "T_vW+2*C_TF*Integral(u1_gap^(5/3))-C_TF*Integral(u2_gap^(5/3)); "
        "u_j_gap=L_j^-1(rho*h_gap); "
        "h_gap=exp(-3*pi^2*(s2^2*exp(-q_gap)+q_gap^4/(1+exp(q_gap)))); "
        "q_gap=1-rho/z_gap; z_gap=(1-div((4*kF^2+grad_ln_rho_sq)^-1*grad))^-1 rho; "
        "pole_den=a_j*(kF^2+grad_ln_rho_sq/(9*(1+S)))"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _gap_source(S, q):
    """Exponential large-gap source and derivatives in logarithmic form."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    q = np.asarray(q, dtype=float)
    posS = S > 0.0
    posQ = np.abs(q) > 0.0
    safeS = np.where(posS, S, 1.0)
    safeQ = np.where(posQ, np.abs(q), 1.0)
    logA = np.where(posS, 2.0 * np.log(safeS) - q, NEG_INF)
    logB = np.where(posQ, 4.0 * np.log(safeQ) - np.logaddexp(0.0, q), NEG_INF)
    logRA = LOG_GAMMA + logA
    logRB = LOG_GAMMA + logB
    logD = np.logaddexp(logRA, logRB)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        logh = -np.exp(logD)
        h = np.exp(logh)
        HA = np.exp(logh + logRA)  # h*gamma*A
        HB = np.exp(logh + logRB)  # h*gamma*B
    expit_q = np.exp(-np.logaddexp(0.0, -q))
    dlogB = np.where(posQ, 4.0 / np.where(posQ, q, 1.0) - expit_q, 0.0)
    hS = np.where(posS, -2.0 * HA / safeS, 0.0)
    hq = HA - HB * dlogB
    return h, hS, hq


def _pole_radial(source, active, kF2, G2, S, a, r):
    den = a * (kF2 + BETA * G2 / (1.0 + S))
    ell2 = np.where(active, 1.0 / den, 0.0)
    u = radial_helmholtz_solve(source, ell2, r)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * radial_integrate(up ** (5.0 / 3.0), r)
    w = radial_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, r)
    R = ell2 * ell2 * radial_helmholtz_grad_dot(w, u, r)
    return energy, w, R


def _pole3d(source, active, kF2, G2, S, a, grid):
    den = a * (kF2 + BETA * G2 / (1.0 + S))
    ell2 = np.where(active, 1.0 / den, 0.0)
    u = grid3d_helmholtz_solve(source, ell2, grid, tol=1.0e-13, maxiter=3000)
    up = np.maximum(u, 0.0)
    energy = TF_C3 * grid3d_integrate(up ** (5.0 / 3.0), grid)
    w = grid3d_helmholtz_solve(TF_V * up ** (2.0 / 3.0), ell2, grid,
                               tol=1.0e-13, maxiter=3000)
    R = ell2 * ell2 * grid3d_helmholtz_grad_dot(w, u, grid)
    return energy, w, R


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    g = radial_grad(np.log(safe), r)
    G2 = g * g
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = G2 / (4.0 * kF2)
    den_g = GAP_B * kF2 + G2  # separate vacuum cap; no pole-screening change
    ellg = np.where(active, 1.0 / den_g, 0.0)
    z = radial_helmholtz_solve(rho_p, ellg, r)
    zpos = active & (z > 0.0)
    zsafe = np.where(zpos, z, 1.0)
    q = np.where(zpos, 1.0 - rho_p / zsafe, 0.0)
    h, hS, hq = _gap_source(S, q)
    source = rho_p * h

    e1, w1, R1 = _pole_radial(source, active, kF2, G2, S, A1, r)
    e2, w2, R2 = _pole_radial(source, active, kF2, G2, S, A2, r)
    H = 2.0 * w1 - w2
    Q = rho_p * H * hq
    J = Q * rho_p / (zsafe * zsafe)
    p = radial_helmholtz_solve(J, ellg, r)
    Rg = ellg * ellg * radial_helmholtz_grad_dot(p, z, r)
    direct = H * (h - (2.0 / 3.0) * S * hS)
    direct = direct + (2.0 / 3.0) * (2.0 * A1 * R1 - A2 * R2) * (
        kF2 + BETA * G2 * S / (1.0 + S)**2
    ) / safe
    direct = direct - Q / zsafe + p + (2.0 / 3.0) * GAP_B * kF2 * Rg / safe
    coeff = rho_p * H * hS / (2.0 * kF2)
    coeff = coeff + 2.0 * BETA * (2.0 * A1 * R1 - A2 * R2) / (1.0 + S)**2
    coeff = coeff + 2.0 * Rg  # exact adjoint of the independent gap vacuum cap
    vp = direct + radial_grad_adjoint(coeff * g, r) / safe
    tail = _tail_potential_factor(rho_p, active, safe)

    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw_exact = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)
    v_vw_std = vw_potential_radial(r, rho_p)
    v_s = tail * (v_vw_exact + vp) + (1.0 - tail) * v_vw_std
    return float(t_vw + 2.0 * e1 - e2), v_s, v_s - v_vw_std, v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    grad_log = grid3d_grad(np.log(safe), grid)
    G2 = sum(g * g for g in grad_log)
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = G2 / (4.0 * kF2)
    den_g = GAP_B * kF2 + G2
    ellg = np.where(active, 1.0 / den_g, 0.0)
    z = grid3d_helmholtz_solve(rho_p, ellg, grid, tol=1.0e-13, maxiter=3000)
    zpos = active & (z > 0.0)
    zsafe = np.where(zpos, z, 1.0)
    q = np.where(zpos, 1.0 - rho_p / zsafe, 0.0)
    h, hS, hq = _gap_source(S, q)
    source = rho_p * h

    e1, w1, R1 = _pole3d(source, active, kF2, G2, S, A1, grid)
    e2, w2, R2 = _pole3d(source, active, kF2, G2, S, A2, grid)
    H = 2.0 * w1 - w2
    Q = rho_p * H * hq
    J = Q * rho_p / (zsafe * zsafe)
    p = grid3d_helmholtz_solve(J, ellg, grid, tol=1.0e-13, maxiter=3000)
    Rg = ellg * ellg * grid3d_helmholtz_grad_dot(p, z, grid)
    direct = H * (h - (2.0 / 3.0) * S * hS)
    direct = direct + (2.0 / 3.0) * (2.0 * A1 * R1 - A2 * R2) * (
        kF2 + BETA * G2 * S / (1.0 + S)**2
    ) / safe
    direct = direct - Q / zsafe + p + (2.0 / 3.0) * GAP_B * kF2 * Rg / safe
    coeff = rho_p * H * hS / (2.0 * kF2)
    coeff = coeff + 2.0 * BETA * (2.0 * A1 * R1 - A2 * R2) / (1.0 + S)**2
    coeff = coeff + 2.0 * Rg
    flux = tuple(coeff * g for g in grad_log)
    vp = direct - grid3d_div(flux, grid) / safe
    tail = _tail_potential_factor(rho_p, active, safe)

    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    v_vw_exact = np.where(active, -grid3d_div(gp, grid) / (2.0 * psi_safe), 0.0)
    v_vw_std = vw_potential_3d(rho_p, grid)
    v_s = tail * (v_vw_exact + vp) + (1.0 - tail) * v_vw_std
    return float(t_vw + 2.0 * e1 - e2), v_s, v_s - v_vw_std, v_s - tf_potential(rho_p)
