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
    grid3d_helmholtz_solve,
    grid3d_helmholtz_grad_dot,
    radial_grad,
    radial_grad_adjoint,
    radial_integrate,
    radial_helmholtz_solve,
    radial_helmholtz_grad_dot,
)
from verifier.schema import (
    TF_C3,
    TF_V_PREFACTOR,
    tf_potential,
    vw_potential_3d,
)

B_REL = 1.6885144143956479
A_REL = math.sqrt((3.0 - B_REL) / 0.9)
B_L2 = 2.719213328117252
A_L2 = math.sqrt((3.0 - B_L2) / 0.9)
GAP_GAMMA = 3.0 * math.pi**2
CS = (3.0 * math.pi**2) ** (1.0 / 3.0)
CS2 = CS * CS
TF_V = TF_V_PREFACTOR
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0
C_QUAD = -0.5 * A_L2 * A_L2

METADATA = {
    "name": "proto_a_positive_twopole_response_decomposition",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "is_baseline_control": False,
    "description": "T_vW + int tau_TF sech(sqrt(20)s/3)/(1+3pi^2s^4)^(1/8); global-L2 quadratic response continuously bridged to the stable high-gradient envelope",
}


def sympy_expression() -> str:
    return (
        "T_vW + Integral(tau_TF*F_bridge(S)) + Integral(w(S)*D_response); "
        "F_bridge=w*sech(a_global*sqrt(S))+(1-w)*sech(a_relative*sqrt(S)); "
        "F_bridge*=(1+3*pi^2*S^2)^(-1/8); w=(1+3*pi^2*S^2)^(-1); "
        "D_response=C_TF*(2*u1^(5/3)-u2^(5/3)-rho^(5/3)*(1+c_global*S)); "
        "u_j=(1-div(ell_j^2*grad))^(-1)*rho; "
        "ell_j^-2=a_j*(kF^2+grad_ln_rho_sq/9); "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); "
        "a_j=4/alpha_j; c_global=(B_global_L2-3)/1.8; "
        "quadratic-response-subtraction; positive-ordered-poles; quartic-output-gate"
    )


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


def _correction_fields(rho_p, active, safe, S, G2, w, dw, solve, grad_dot):
    """Densities and direct/flux coefficients for w*(two_pole-E_quad)."""
    kF2 = CS2 * safe ** (2.0 / 3.0)
    den1 = A1 * (kF2 + BETA * G2)
    den2 = A2 * (kF2 + BETA * G2)
    valid = active & np.isfinite(den2) & (den2 > 0.0)
    ell1 = np.where(valid, 1.0 / den1, 0.0)
    ell2 = np.where(valid, 1.0 / den2, 0.0)
    u1 = solve(rho_p, ell1)
    u2 = solve(rho_p, ell2)
    up1 = np.maximum(u1, 0.0)
    up2 = np.maximum(u2, 0.0)
    D = TF_C3 * (
        2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0)
        - safe ** (5.0 / 3.0) * (1.0 + C_QUAD * S)
    )
    D = np.where(active, D, 0.0)
    # Output weights are inside each resolvent source, not masked afterwards.
    lam1 = solve(w * TF_V * up1 ** (2.0 / 3.0), ell1)
    lam2 = solve(w * TF_V * up2 ** (2.0 / 3.0), ell2)
    R1 = ell1 * ell1 * grad_dot(lam1, u1)
    R2 = ell2 * ell2 * grad_dot(lam2, u2)
    Rcomb = 2.0 * A1 * R1 - A2 * R2
    direct = (
        2.0 * lam1 - lam2
        + (2.0 / 3.0) * Rcomb * kF2 / safe
        - w * tf_potential(rho_p)
        - (5.0 / 3.0) * D * S * dw / safe
    )
    psi_coefficient = 2.0 * D * dw / (CS2 * safe ** (5.0 / 3.0)) - 0.6 * w * C_QUAD
    return D, np.where(active, direct, 0.0), Rcomb, psi_coefficient


def eval_1d_radial(r, rho):
    r_arr = np.asarray(r, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    if r_arr.ndim != 1 or rho_arr.shape != r_arr.shape or r_arr.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r_arr <= 0.0) or np.any(np.diff(r_arr) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_p = np.maximum(rho_arr, 0.0)
    active = rho_p > 1.0e-300
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_active = psi > 1.0e-150
    psi_safe = np.where(psi_active, psi, 1.0)
    g = radial_grad(psi, r_arr)
    glog = radial_grad(np.log(safe), r_arr)
    S = np.where(active, g*g/(CS2*safe**(5.0/3.0)), 0.0)
    F, dF = _lkt_enhancement(S)
    F = np.where(active, F, 0.0)
    dF = np.where(active, dF, 0.0)
    t = TF_C3 * rho_p ** (5.0/3.0)
    logw = -np.log1p(GAP_GAMMA*S*S)
    w = np.exp(logw)
    dw = -2.0*GAP_GAMMA*S*np.exp(2.0*logw)
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r_arr)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r_arr)
    D, direct, Rcomb, psi_coef = _correction_fields(rho_p, active, safe, S, glog*glog, w, dw, solve, gd)
    T_s = radial_integrate(0.5*g*g + t*F + w*D, r_arr)
    v_vw = np.where(psi_active, radial_grad_adjoint(g, r_arr)/(2.0*psi_safe), 0.0)
    v_base = tf_potential(rho_p)*(F-S*dF) + np.where(
        psi_active, radial_grad_adjoint(0.6*dF*g, r_arr)/(2.0*psi_safe), 0.0)
    v_corr = direct
    v_corr = v_corr + np.where(psi_active,
        radial_grad_adjoint(psi_coef*g, r_arr)/(2.0*psi_safe), 0.0)
    v_corr = v_corr + radial_grad_adjoint(2.0*BETA*Rcomb*glog, r_arr)/safe
    v_p = v_base + v_corr
    v_s = v_vw + v_p
    return float(T_s), np.asarray(v_s), np.asarray(v_p), v_s-tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_arr = np.asarray(rho, dtype=float)
    if rho_arr.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_arr.shape) != tuple(grid.get("shape", rho_arr.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    periodic = bool(grid.get("periodic", True))
    rho_p = np.maximum(rho_arr, 0.0)
    active = rho_p > 1.0e-300
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_active = psi > 1.0e-15
    psi_safe = np.where(psi_active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    glog = grid3d_grad(np.log(safe), grid)
    S = np.where(active, sum(x*x for x in gp)/(CS2*safe**(5.0/3.0)), 0.0)
    F, dF = _lkt_enhancement(S)
    F = np.where(active, F, 0.0)
    dF = np.where(active, dF, 0.0)
    t = TF_C3 * rho_p ** (5.0/3.0)
    logw = -np.log1p(GAP_GAMMA*S*S)
    w = np.exp(logw)
    dw = -2.0*GAP_GAMMA*S*np.exp(2.0*logw)
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    D, direct, Rcomb, psi_coef = _correction_fields(rho_p, active, safe, S, sum(x*x for x in glog), w, dw, solve, gd)
    T_s = grid3d_integrate(0.5*sum(x*x for x in gp) + t*F + w*D, grid)
    if periodic:
        v_vw = np.where(psi_active, -0.5*grid3d_laplacian(psi, grid)/psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    v_base = tf_potential(rho_p)*(F-S*dF) - np.where(
        psi_active, 0.5*grid3d_div(tuple(0.6*dF*x for x in gp), grid)/psi_safe, 0.0)
    v_corr = direct - np.where(psi_active,
        0.5*grid3d_div(tuple(psi_coef*x for x in gp), grid)/psi_safe, 0.0)
    v_corr = v_corr - grid3d_div(tuple(2.0*BETA*Rcomb*x for x in glog), grid)/safe
    v_p = v_base + v_corr
    v_s = v_vw + v_p
    return float(T_s), np.asarray(v_s), np.asarray(v_p), v_s-tf_potential(rho_p)
