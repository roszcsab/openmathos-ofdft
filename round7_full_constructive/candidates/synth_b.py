#!/usr/bin/env python3
"""Two-fluid Lindhard envelope with a zero-fit inverse-vW odds regulator.

The Pauli energy is the single two-fluid term
    E_P = Integral C_TF rho^(5/3) F(y),  F(y)=(25*y-4*y^(5/2))/21,
    y = Y(q_b) H_8(x),  Y(q)=exp(c*q+d*q^2).
Here q_b=1-rho/S_b(rho), with S_b the self-adjoint Helmholtz screen
ell_b^-2=(4/alpha)k_F^2+2|grad log rho|^2.  The constants
alpha=(5+2 sqrt(6))/3, c=56(5-2 sqrt(6))/15 and
d=28(48-20 sqrt(6))/45 impose exact UEG, GEA2, GEA4, high-q vW and the
high-q constant -3/5 on the unregulated response.

The regulator is Worker3's analytic inverse-vW single-orbital channel.  With
S=|grad log rho|^2/(4 k_F^2), q_g=1-rho/z_g and
ell_g^-2=4 k_F^2+|grad log rho|^2, define
    D=S^2 exp(-q_g)+q_g^4/(1+exp(q_g)), h0=exp(-3*pi^2*D),
    wbar=S_w(1-h0), ell_w^-2=(k_F^2+|grad log rho|^2)/9,
    x=1-wbar, H_8(x)=64*x^2/(1+63*x^2).
The coefficient 8 is the inverse exact vW gradient coefficient 1/8.  In exact
vacuum the odds source is one.  Since D=O(eps^4) about every UEG,
H_8(x)=1+O(eps^4), so the regulator leaves the complete quadratic Lindhard
response and both GEA coefficients unchanged.  It multiplies the argument of
one envelope, rather than adding another TF/GEA channel.

All screen, flux, and log-density adjoints are discrete and include every
ell^2 face term.  The radial total-vW potential is the exact sqrt-rho energy
adjoint in the energy-resolved region; the smooth relative 1e-18 tail guard
only removes roundoff below an energy-negligible density, as in Worker3.
All constants follow from UEG/GEA/Lindhard/vW/singlet limits; no benchmark
density or energy was fitted.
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

C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
SQRT6 = math.sqrt(6.0)
ALPHA = (5.0 + 2.0 * SQRT6) / 3.0
SCREEN_A = 4.0 / ALPHA
C_CURV = 56.0 * (5.0 - 2.0 * SQRT6) / 15.0
D_CURV = 28.0 * (48.0 - 20.0 * SQRT6) / 45.0
TAIL_B = 2.0
GAP_B = 4.0
GAMMA = 3.0 * math.pi**2
LOG_GAMMA = math.log(GAMMA)
NEG_INF = float("-inf")
ODDS_P2 = 64.0
ODDS_DEN_W = 9.0
TAIL_REL_FLOOR = 1.0e-18

METADATA = {
    "name": "synth_b_twofluid_inverse_vw_odds8",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "One two-fluid Pauli envelope, exact UEG/GEA2/GEA4/high-q response, "
        "regulated in its dimensionless argument by the analytic inverse-vW "
        "H8 single-orbital channel; all three resolvent and log adjoints."
    ),
}


def sympy_expression() -> str:
    return (
        "T_vW+C_TF*Integral(rho^(5/3)*(25*y-4*y^(5/2))/21); "
        "y=exp(c*q_b+d*q_b^2)*64*x^2/(1+63*x^2); "
        "q_b=1-rho/S_b(rho); x=1-S_w(1-exp(-3*pi^2*D)); "
        "D=s2^2*exp(-q_g)+q_g^4/(1+exp(q_g)); "
        "alpha=(5+2*sqrt(6))/3; c=56*(5-2*sqrt(6))/15; "
        "d=28*(48-20*sqrt(6))/45; single_channel_no_GEA_double_count"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _tail_potential_factor(rho_p, active, safe):
    floor = TAIL_REL_FLOOR * float(np.max(rho_p))
    with np.errstate(over="ignore", under="ignore", divide="ignore"):
        return np.where(active, np.exp(-((floor / safe) ** 2)), 0.0)


def _base_envelope(q):
    qc = np.clip(q, -1.0e100, 1.0e100)
    log_y = qc * (C_CURV + D_CURV * qc)
    y = np.exp(log_y)
    dy = np.where(log_y < -700.0, 0.0,
                  y * (C_CURV + 2.0 * D_CURV * qc))
    return y, dy


def _gap_source(S, q):
    """exp(-gamma*D), with partial derivatives in S and q."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    q = np.asarray(q, dtype=float)
    posS = S > 0.0
    posQ = np.abs(q) > 0.0
    safeS = np.where(posS, S, 1.0)
    safeQ = np.where(posQ, np.abs(q), 1.0)
    logA = np.where(posS, 2.0 * np.log(safeS) - q, NEG_INF)
    logB = np.where(posQ, 4.0 * np.log(safeQ) - np.logaddexp(0.0, q), NEG_INF)
    logD = np.logaddexp(LOG_GAMMA + logA, LOG_GAMMA + logB)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        logh = -np.exp(logD)
        h = np.exp(logh)
        HA = np.exp(logh + LOG_GAMMA + logA)
        HB = np.exp(logh + LOG_GAMMA + logB)
    expit_q = np.exp(-np.logaddexp(0.0, -q))
    dlogB = np.where(posQ, 4.0 / np.where(posQ, q, 1.0) - expit_q, 0.0)
    hS = np.where(posS, -2.0 * HA / safeS, 0.0)
    hq = HA - HB * dlogB
    return h, hS, hq


def _odds(x):
    den = 1.0 + (ODDS_P2 - 1.0) * x * x
    h = ODDS_P2 * x * x / den
    dh = 2.0 * ODDS_P2 * x / (den * den)
    return h, dh


def _pauli(rho_p, active, safe, g, solve, grad_dot):
    """Return Pauli energy density and all non-flux/flux adjoint fields."""
    G2 = g * g if isinstance(g, np.ndarray) else sum(gi * gi for gi in g)
    kf2 = C_KF2 * safe ** (2.0 / 3.0)
    S = G2 / (4.0 * kf2)
    t = TF_C3 * rho_p ** (5.0 / 3.0)

    ellb = np.where(active, 1.0 / (SCREEN_A * kf2 + TAIL_B * G2), 0.0)
    u = solve(rho_p, ellb)
    ubpos = active & (u > 0.0)
    ubsafe = np.where(ubpos, u, 1.0)
    qb = np.where(ubpos, 1.0 - rho_p / ubsafe, 0.0)
    y0, dy0 = _base_envelope(qb)

    ellg = np.where(active, 1.0 / (GAP_B * kf2 + G2), 0.0)
    z = solve(rho_p, ellg)
    zpos = active & (z > 0.0)
    zsafe = np.where(zpos, z, 1.0)
    qg = np.where(zpos, 1.0 - rho_p / zsafe, 0.0)
    h0, h0S, h0q = _gap_source(S, qg)
    ellw = np.where(active, ODDS_DEN_W / (kf2 + G2), 0.0)
    w = np.where(active, 1.0 - h0, 1.0)
    wbar = solve(w, ellw)
    x = 1.0 - wbar
    h, dh = _odds(x)

    y = y0 * h
    y32 = y * np.sqrt(np.maximum(y, 0.0))
    F = (25.0 * y - 4.0 * y * y32) / 21.0
    dF = (25.0 - 10.0 * y32) / 21.0

    lam = t * dF * y0
    B = solve(lam * dh, ellw)
    y_adj_w = -B
    Rw = ellw * ellw * grad_dot(y_adj_w, wbar)

    Q = B * h0q
    p = solve(Q * rho_p / (zsafe * zsafe), ellg)
    Rg = ellg * ellg * grad_dot(p, z)

    p_q = t * dF * h * dy0
    h_q = solve(p_q * rho_p / (ubsafe * ubsafe), ellb)
    Rb = ellb * ellb * grad_dot(h_q, u)

    direct = F * tf_potential(rho_p)
    direct = direct + h_q - np.where(ubpos, p_q / ubsafe, 0.0)
    direct = direct - np.where(zpos, Q / zsafe, 0.0) + p
    direct = direct - (2.0 / 3.0) * S * B * h0S / safe
    direct = direct + (2.0 / 3.0) * SCREEN_A * kf2 * Rb / safe
    direct = direct + (2.0 / 3.0) * GAP_B * kf2 * Rg / safe
    direct = direct + (2.0 / 3.0) * kf2 * Rw / (ODDS_DEN_W * safe)

    coeff = B * h0S / (2.0 * kf2)
    coeff = coeff + 2.0 * TAIL_B * Rb + 2.0 * Rg + 2.0 * Rw / ODDS_DEN_W
    return t * F, direct, coeff


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    g = radial_grad(np.log(safe), r)
    solve = lambda rhs, ell2: radial_helmholtz_solve(rhs, ell2, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    ep, direct, coeff = _pauli(rho_p, active, safe, g, solve, grad_dot)
    vp = direct + radial_grad_adjoint(coeff * g, r) / safe

    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw_exact = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)
    v_vw_std = vw_potential_radial(r, rho_p)
    tail = _tail_potential_factor(rho_p, active, safe)
    v_s = tail * (v_vw_exact + vp) + (1.0 - tail) * v_vw_std
    return float(t_vw + radial_integrate(ep, r)), v_s, v_s - v_vw_std, v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_p.shape) != tuple(grid.get("shape", rho_p.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    g = grid3d_grad(np.log(safe), grid)
    solve = lambda rhs, ell2: grid3d_helmholtz_solve(rhs, ell2, grid, tol=1.0e-13, maxiter=3000)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    ep, direct, coeff = _pauli(rho_p, active, safe, g, solve, grad_dot)
    vp = direct - grid3d_div(tuple(coeff * gi for gi in g), grid) / safe

    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(gi * gi for gi in gp), grid)
    v_vw_exact = np.where(active, -grid3d_div(gp, grid) / (2.0 * psi_safe), 0.0)
    v_vw_std = vw_potential_3d(rho_p, grid)
    tail = _tail_potential_factor(rho_p, active, safe)
    v_s = tail * (v_vw_exact + vp) + (1.0 - tail) * v_vw_std
    return float(t_vw + grid3d_integrate(ep, grid)), v_s, v_s - v_vw_std, v_s - tf_potential(rho_p)
