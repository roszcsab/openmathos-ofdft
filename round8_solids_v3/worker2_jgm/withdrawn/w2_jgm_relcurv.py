#!/usr/bin/env python3
"""Zero-fit gapped-response KEDF with exact-L2 sech and curvature regulator.

The energy is T_vW + Integral tau_TF*F, F=H(S)G(D), where
H(S)=sech(a sqrt(S)), G(D)=(1+3*pi^2*D)^(-1/4), and
D=S^2 exp(-Q)+Q^4/(1+exp(Q)). Here S=|grad log rho|^2/(4 k_F^2)
and Q=1-rho/z, z=(1-div(ell_g^2 grad))^-1 rho with
ell_g^-2=4 k_F^2+|grad log rho|^2. The curvature term is O(epsilon^4)
about a UEG and is separately screened from vacuum.

For x=eta^2, a semilocal H has K_s/K_TF=1+B x with B=3-0.9 a^2.
Minimizing the exact ten-point Lindhard relative L2 norm gives
B=sum(x(F_Lind-1)/F_Lind^2)/sum(x^2/F_Lind^2)=1.6885144143956479 and hence
a=sqrt((3-B)/0.9)=1.207147963684261. No material or benchmark parameter
is used. All derivative, integral and Helmholtz operations and all adjoints
use verifier.operators. The curvature channel is a stability control for the
JGM track, not an exact rational multipole representation of F_GAP.
"""
from __future__ import annotations

import math
from typing import Any
import numpy as np
import sympy as sp

from verifier.operators import (
    grid3d_div, grid3d_grad, grid3d_helmholtz_grad_dot,
    grid3d_helmholtz_solve, grid3d_integrate, grid3d_laplacian,
    radial_grad, radial_grad_adjoint, radial_helmholtz_grad_dot,
    radial_helmholtz_solve, radial_integrate,
)
from verifier.schema import TF_C3, tf_potential, vw_potential_3d

CS2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
B_L2 = 1.6885144143956479
A_L2 = math.sqrt((3.0 - B_L2) / 0.9)
GAMMA = 3.0 * math.pi**2
LOG_GAMMA = math.log(GAMMA)
NEG_INF = float("-inf")

METADATA = {
    "name": "w2_jgm_relative_l2_sech_curvature",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Pointwise-relative-L2 semilocal JGM response with a smooth Helmholtz-curvature gap regulator and exact discrete adjoints",
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    S = sp.Symbol("reduced_gradient_sq", nonnegative=True)
    Q = sp.Symbol("helmholtz_reduced_laplacian", real=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    D = S**2 * sp.exp(-Q) + Q**4 / (1 + sp.exp(Q))
    return (sp.Symbol("T_vW") + c3 * rho**sp.Rational(5, 3)
            * sp.sech(A_L2 * sp.sqrt(S)) / (1 + 3 * sp.pi**2 * D)**sp.Rational(1, 4))


def _sech(S):
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    x = A_L2 * np.sqrt(S)
    xc = np.minimum(x, 700.0)
    emx = np.exp(-xc)
    em2 = emx * emx
    den = 1.0 + em2
    H = 2.0 * emx / den
    large = x > 1.0e-5
    xs = np.where(large, x, 1.0)
    thx = np.where(large, (1.0 - em2) / (den * xs),
                   1.0 - x*x/3.0 + 2.0*x**4/15.0)
    HS = -0.5 * A_L2 * A_L2 * thx * H
    return H, HS


def _gap_source(S, Q):
    """G, dG/dS, dG/dQ for the smooth algebraic curvature envelope."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    Q = np.asarray(Q, dtype=float)
    posS = S > 0.0
    posQ = np.abs(Q) > 0.0
    safeS = np.where(posS, S, 1.0)
    safeQ = np.where(posQ, np.abs(Q), 1.0)
    logA = np.where(posS, 2.0*np.log(safeS)-Q, NEG_INF)
    logB = np.where(posQ, 4.0*np.log(safeQ)-np.logaddexp(0.0, Q), NEG_INF)
    logden = np.logaddexp(0.0, np.logaddexp(LOG_GAMMA+logA, LOG_GAMMA+logB))
    G = np.exp(-0.25*logden)
    WA = np.exp(LOG_GAMMA+logA-logden)
    WB = np.exp(LOG_GAMMA+logB-logden)
    sigmoid = np.exp(-np.logaddexp(0.0, -Q))
    dlogB = np.where(posQ, 4.0/np.where(posQ, Q, 1.0)-sigmoid, 0.0)
    GS = np.where(posS, -0.5*G*WA/safeS, 0.0)
    GQ = 0.25*G*(WA-WB*dlogB)
    return G, GS, GQ


def _enhancement(S, Q):
    H, HS = _sech(S)
    G, GS, GQ = _gap_source(S, Q)
    F = H * G
    dFds = G * HS + H * GS
    # Multiply by tau_TF to form the coefficient of delta Q.
    q_coefficient = H * GQ
    return F, dFds, q_coefficient


def _q_fields(rho_p, active, safe, G2, solve):
    kF2 = CS2 * safe**(2.0/3.0)
    ellg = np.where(active, 1.0/(4.0*kF2+G2), 0.0)
    z = solve(rho_p, ellg)
    zpos = active & (z > 0.0)
    zsafe = np.where(zpos, z, 1.0)
    Q = np.where(zpos, 1.0-rho_p/zsafe, 0.0)
    return kF2, ellg, z, zpos, zsafe, Q


def _q_adjoint(t, qcoef, rho_p, safe, kF2, ellg, z, zpos, zsafe, G2, solve, grad_dot):
    lam = t * qcoef
    rhs = lam * rho_p / (zsafe*zsafe)
    p = solve(rhs, ellg)
    Rg = ellg * ellg * grad_dot(p, z)
    direct = -np.where(zpos, lam/zsafe, 0.0) + p
    direct = direct + (2.0/3.0) * 4.0 * kF2 * Rg / safe
    flux_coefficient = 2.0 * Rg
    return direct, flux_coefficient


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    active = rho_p > 1.0e-300
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_active = psi > 1.0e-150
    psi_safe = np.where(psi_active, psi, 1.0)
    g = radial_grad(psi, r)
    gu = radial_grad(np.log(safe), r)
    G2 = gu*gu
    S = np.where(active, g*g/(CS2*safe**(5.0/3.0)), 0.0)
    solve = lambda rhs, ell2: radial_helmholtz_solve(rhs, ell2, r)
    kF2, ellg, z, zpos, zsafe, Q = _q_fields(rho_p, active, safe, G2, solve)
    F, dFds, qcoef = _enhancement(S, Q)
    t = TF_C3 * rho_p**(5.0/3.0)
    T_s = radial_integrate(0.5*g*g + t*F, r)
    v_vw = np.where(psi_active, radial_grad_adjoint(g, r)/(2.0*psi_safe), 0.0)
    v_p = tf_potential(rho_p) * (F-S*dFds)
    v_p = v_p + np.where(psi_active,
        radial_grad_adjoint(0.6*dFds*g, r)/(2.0*psi_safe), 0.0)
    qd, qflux = _q_adjoint(t, qcoef, rho_p, safe, kF2, ellg, z, zpos, zsafe,
                           G2, solve, lambda a,b: radial_helmholtz_grad_dot(a,b,r))
    v_p = v_p + qd + radial_grad_adjoint(qflux*gu, r)/safe
    v_s = v_vw + v_p
    return float(T_s), v_s, np.asarray(v_p), v_s-tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_p.shape) != tuple(grid.get("shape", rho_p.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    active = rho_p > 1.0e-300
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_active = psi > 1.0e-15
    psi_safe = np.where(psi_active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    gu = grid3d_grad(np.log(safe), grid)
    G2 = sum(x*x for x in gu)
    S = np.where(active, sum(x*x for x in gp)/(CS2*safe**(5.0/3.0)), 0.0)
    solve = lambda rhs, ell2: grid3d_helmholtz_solve(rhs, ell2, grid, tol=1.0e-13, maxiter=3000)
    kF2, ellg, z, zpos, zsafe, Q = _q_fields(rho_p, active, safe, G2, solve)
    F, dFds, qcoef = _enhancement(S, Q)
    t = TF_C3 * rho_p**(5.0/3.0)
    T_s = grid3d_integrate(0.5*sum(x*x for x in gp) + t*F, grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(psi_active, -0.5*grid3d_laplacian(psi, grid)/psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    div_p = grid3d_div(tuple(0.6*dFds*x for x in gp), grid)
    v_p = tf_potential(rho_p)*(F-S*dFds) - np.where(psi_active, 0.5*div_p/psi_safe, 0.0)
    qd, qflux = _q_adjoint(t, qcoef, rho_p, safe, kF2, ellg, z, zpos, zsafe,
                           G2, solve, lambda a,b: grid3d_helmholtz_grad_dot(a,b,grid))
    v_p = v_p + qd - grid3d_div(tuple(qflux*x for x in gu), grid)/safe
    v_s = v_vw + v_p
    return float(T_s), v_s, np.asarray(v_p), v_s-tf_potential(rho_p)
