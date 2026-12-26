#!/usr/bin/env python3
"""Zero-fit gapped-response semilocal stability control (Worker 2).

    T_s[rho] = T_vW[rho] + integral tau_TF(rho) * sech(a * s) d^3r,
    s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3)) = |grad sqrt(rho)| / ((3 pi^2)^(1/3) rho^(5/6)),
    a = 1.3.

Implemented strictly with standardized operators from `verifier.operators` and
exact discrete functional derivatives in the sqrt(rho) amplitude channel so both
periodic solids and vacuum clusters converge cleanly in DFTpy 2.2.0.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

from verifier.operators import (
    grid3d_div,
    grid3d_grad,
    grid3d_integrate,
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_integrate,
)
from verifier.schema import (
    TF_C3,
    TF_V_PREFACTOR,
    tf_potential,
    vw_potential_3d,
)

B_REL = 1.6885144143956479
A_REL = math.sqrt((3.0 - B_REL) / 0.9)
F_ETA3 = 0.5 - (2.0 / 3.0) * math.log(2.0)
B_L2 = 1.0 / (10.0 * F_ETA3)
A_L2 = math.sqrt((3.0 - B_L2) / 0.9)
GAP_GAMMA = 3.0 * math.pi**2
CS = (3.0 * math.pi**2) ** (1.0 / 3.0)
CS2 = CS * CS

METADATA = {
    "name": "proto_a_minimax_lindhard_response_bridge",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "is_baseline_control": False,
    "description": "T_vW + int tau_TF sech(sqrt(20)s/3)/(1+3pi^2s^4)^(1/8); minimax-absolute-Lindhard quadratic response continuously bridged to the stable high-gradient envelope",
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    cs = (3 * sp.pi**2) ** sp.Rational(1, 3)
    s = sp.sqrt(g2) / (2 * cs * rho ** sp.Rational(4, 3))
    ar = sp.sqrt(3 - sp.Float(B_REL)) / sp.sqrt(sp.Float(0.9))
    ag = sp.sqrt(3 - sp.Float(B_L2)) / sp.sqrt(sp.Float(0.9))
    gamma = 3 * sp.pi**2
    w = 1 / (1 + gamma * s**4)
    H = w * sp.sech(ag * s) + (1 - w) * sp.sech(ar * s)
    return g2 / (8 * rho) + c3 * rho ** sp.Rational(5, 3) * H / (1 + gamma * s**4) ** sp.Rational(1, 8)


def _sech_derivative(p: np.ndarray, a: float) -> tuple[np.ndarray, np.ndarray]:
    """Return sech(a sqrt(p)) and its p derivative, smoothly at p=0."""
    s = np.sqrt(p)
    x = a * s
    xc = np.minimum(x, 700.0)
    emx = np.exp(-xc)
    em2x = emx * emx
    denom = 1.0 + em2x
    H = (2.0 * emx) / denom
    large_x = x > 1.0e-5
    x_safe = np.where(large_x, x, 1.0)
    tanh_over_x = np.where(
        large_x,
        (1.0 - em2x) / (denom * x_safe),
        1.0 - (x * x) / 3.0 + (2.0 / 15.0) * (x**4),
    )
    return H, -0.5 * a * a * tanh_over_x * H


def _lkt_enhancement(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Global-L2 low-S response, relgap8 high-S limit, inverse-vW envelope."""
    p_pos = np.maximum(np.asarray(p, dtype=float), 0.0)
    Hg, dHg = _sech_derivative(p_pos, A_L2)
    Hr, dHr = _sech_derivative(p_pos, A_REL)
    small = p_pos < 1.0e150
    logden = np.empty_like(p_pos)
    if np.any(small):
        logden[small] = np.log1p(GAP_GAMMA * p_pos[small] * p_pos[small])
    if np.any(~small):
        logden[~small] = math.log(GAP_GAMMA) + 2.0 * np.log(p_pos[~small])
    w = np.exp(-logden)
    dw = np.empty_like(p_pos)
    if np.any(small):
        dw[small] = -2.0 * GAP_GAMMA * p_pos[small] * w[small] * w[small]
    if np.any(~small):
        dw[~small] = -2.0 * w[~small] / p_pos[~small]
    H = w * Hg + (1.0 - w) * Hr
    dH = w * dHg + (1.0 - w) * dHr + dw * (Hg - Hr)
    G = np.exp(-0.125 * logden)
    ratio = np.empty_like(p_pos)
    if np.any(small):
        ratio[small] = GAP_GAMMA * p_pos[small] / (1.0 + GAP_GAMMA * p_pos[small] * p_pos[small])
    if np.any(~small):
        ratio[~small] = 1.0 / p_pos[~small]
    F = H * G
    dFdp = G * dH - 0.25 * ratio * F
    return F, dFdp


def eval_1d_radial(r, rho):
    r_arr = np.asarray(r, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    if r_arr.ndim != 1 or rho_arr.shape != r_arr.shape or r_arr.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r_arr <= 0.0) or np.any(np.diff(r_arr) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")

    rho_pos = np.maximum(rho_arr, 0.0)
    psi = np.sqrt(rho_pos)
    g = radial_grad(psi, r_arr)
    g2 = g * g
    tau_vw = 0.5 * g2
    tau_tf = TF_C3 * rho_pos ** (5.0 / 3.0)

    active = rho_pos > 1.0e-300
    denom = np.where(active, CS2 * rho_pos ** (5.0 / 3.0), 1.0)
    p = np.where(active, g2 / denom, 0.0)
    F, dFdp = _lkt_enhancement(p)
    F = np.where(active, F, 0.0)
    dFdp = np.where(active, dFdp, 0.0)

    t_s = radial_integrate(tau_vw + tau_tf * F, r_arr)
    v_tf = tf_potential(rho_pos)
    psi_active = psi > 1.0e-150
    psi_safe = np.where(psi_active, psi, 1.0)
    v_vw = np.where(psi_active, radial_grad_adjoint(g, r_arr) / (2.0 * psi_safe), 0.0)
    v_p = v_tf * (F - p * dFdp) + np.where(
        psi_active,
        radial_grad_adjoint(0.6 * dFdp * g, r_arr) / (2.0 * psi_safe),
        0.0,
    )
    v_s = v_vw + v_p
    v_tf_excess = v_s - v_tf
    return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_p, dtype=float), np.asarray(v_tf_excess, dtype=float)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_arr = np.asarray(rho, dtype=float)
    if rho_arr.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_arr.shape) != tuple(grid.get("shape", rho_arr.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    periodic = bool(grid.get("periodic", True))

    rho_pos = np.maximum(rho_arr, 0.0)
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    g2 = gx * gx + gy * gy + gz * gz
    tau_vw = 0.5 * g2
    tau_tf = TF_C3 * rho_pos ** (5.0 / 3.0)

    active = rho_pos > 1.0e-300
    denom = np.where(active, CS2 * rho_pos ** (5.0 / 3.0), 1.0)
    p = np.where(active, g2 / denom, 0.0)
    F, dFdp = _lkt_enhancement(p)
    F = np.where(active, F, 0.0)
    dFdp = np.where(active, dFdp, 0.0)

    t_s = grid3d_integrate(tau_vw + tau_tf * F, grid)
    v_tf = tf_potential(rho_pos)
    psi_active = psi > 1.0e-15
    psi_safe = np.where(psi_active, psi, 1.0)

    if periodic:
        v_vw = np.where(psi_active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_pos, grid)

    div_pauli = grid3d_div((0.6 * dFdp * gx, 0.6 * dFdp * gy, 0.6 * dFdp * gz), grid)
    v_p = v_tf * (F - p * dFdp) + np.where(psi_active, -0.5 * div_pauli / psi_safe, 0.0)
    v_s = v_vw + v_p
    v_tf_excess = v_s - v_tf
    return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_p, dtype=float), np.asarray(v_tf_excess, dtype=float)
