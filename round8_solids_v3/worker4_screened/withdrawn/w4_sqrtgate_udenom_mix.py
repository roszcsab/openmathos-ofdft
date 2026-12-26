#!/usr/bin/env python3
"""Screened-(s_bar,q_tilde) mix of Lindhard and strictly elliptic KEDFs.

The low-gradient Pauli density is e_A=2*C_TF*u_1^(5/3)-C_TF*u_2^(5/3),
u_j=S_j rho, with the exact positive two-pole UEG/GEA2/GEA4 constants.
The high-gradient channel is e_B=tau_TF*F(z), z=tau_vW/tau_TF and
F=sech(a*sqrt(3*z/5))/(1+3*pi^2*(3*z/5)^2)^(1/8), with
a=sqrt((3-B)/0.9), B=1.6885144143956479 from the exact pointwise-relative
Lindhard L2 minimum.  Its explicit sqrt-rho gradient coefficient has a
positive 0.1542527 floor in the convention C_psi=0.5+0.3*dF/dS.

The indicators reuse U=u_1=S_1*rho as a smooth screened TF scale:
    Z=tau_vW/(C_TF*U^(5/3)),   Q=1-rho/U,
    X=(27*pi^2/25)*Z^2*exp(-Q)+3*pi^2*Q^4/(1+exp(Q)), lambda=sqrt(X)/(1+sqrt(X)).
The Q^4 term remains active on spectral Nyquist modes, where the reduced
gradient vanishes.  Only U and its adjoint are needed for the screened
indicators.  The total is T_vW+integral[(1-lambda)e_A+lambda*e_B].
Z and Q are second order about a UEG, hence lambda=O(epsilon), while
e_A-e_B=O(epsilon^2); the mixed energy is third order and cannot alter
the exact two-pole quadratic Lindhard response.  Moreover e_A and e_B have
the same UEG value and first variation, so the mix cannot alter the exact
two-pole quadratic Lindhard response.  The dimensionless coefficient is
(3*pi^2)*(3/5)^2 and the tail exponent 2 is the exact resolvent-stability
integer; neither is benchmark fitted.  The mixed explicit vW coefficient
is at least 1/9.  All screen and log chains are exact discrete adjoints.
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
from verifier.schema import (
    TF_C3,
    TF_V_PREFACTOR,
    tf_potential,
    vw_potential_3d,
    vw_potential_radial,
)

C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
BETA = 1.0 / 9.0
GAMMA_Z = 27.0 * math.pi**2 / 25.0
GAMMA_Q = 3.0 * math.pi**2
LOG_GAMMA_Z = math.log(GAMMA_Z)
LOG_GAMMA_Q = math.log(GAMMA_Q)
REL_B = 1.6885144143956479
REL_A = math.sqrt((3.0 - REL_B) / 0.9)

METADATA = {
    "name": "w4_sqrtgate_udenom_relgap_elliptic_mix",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Third-order-response-safe Helmholtz-screened s/q interpolation between exact "
        "two-pole Lindhard response and an exact-relative-L2 regulated channel with "
        "an analytic 1/9 effective-vW floor; exact discrete adjoints."
    ),
}


def sympy_expression():
    return (
        "T_vW+Integral((1-lambda)*eA+lambda*eB); "
        "eA=2*C_TF*u1^(5/3)-C_TF*u2^(5/3); u1=S1(rho);u2=S2(rho); "
        "eB=tau_TF*sech(a*sqrt(3*tau_vW/(5*tau_TF)))/(1+3*pi^2*(3*tau_vW/(5*tau_TF))^2)^(1/8);a=sqrt((3-1.6885144143956479)/0.9); "
        "lambda=sqrt(X)/(1+sqrt(X));X=(27*pi^2/25)*Z^2*exp(-Q)+3*pi^2*Q^4/(1+exp(Q)); "
        "Z=tau_vW/(C_TF*U^(5/3));Q=1-rho/U;U=u1; "
        "exact_two_pole_plus_strictly_elliptic_curv4_udenom_relgap_mix"
    )


def _relgap_gea2(z):
    """Pointwise-relative-L2 semilocal channel and its z derivative."""
    p = (3.0 / 5.0) * np.maximum(np.asarray(z, dtype=float), 0.0)
    s = np.sqrt(p)
    x = REL_A * s
    xc = np.minimum(x, 700.0)
    ex = np.exp(-xc)
    e2 = ex * ex
    H = 2.0 * ex / (1.0 + e2)
    large = x > 1.0e-5
    xs = np.where(large, x, 1.0)
    ratio = np.where(
        large,
        (1.0 - e2) / ((1.0 + e2) * xs),
        1.0 - x * x / 3.0 + 2.0 * x**4 / 15.0,
    )
    small = p < 1.0e150
    logden = np.empty_like(p)
    if np.any(small):
        logden[small] = np.log1p(GAMMA_Q * p[small] * p[small])
    if np.any(~small):
        logden[~small] = math.log(GAMMA_Q) + 2.0 * np.log(p[~small])
    G = np.exp(-0.125 * logden)
    decay = np.empty_like(p)
    if np.any(small):
        decay[small] = GAMMA_Q * p[small] / (1.0 + GAMMA_Q * p[small] * p[small])
    if np.any(~small):
        decay[~small] = 1.0 / p[~small]
    F = H * G
    dFdp = F * (-0.5 * REL_A * REL_A * ratio - 0.25 * decay)
    return F, 0.6 * dFdp


def _core(rho, grad, integrate, solve, grad_dot, adjoint):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gpsi = grad(psi)
    glog = grad(np.log(safe))
    gpsi2 = sum(g * g for g in gpsi)
    glog2 = sum(g * g for g in glog)
    w_vw = 0.5 * gpsi2
    t_tf = TF_C3 * rho_p ** (5.0 / 3.0)
    t_vw = integrate(w_vw)
    v_vw = np.where(active, adjoint(tuple(gpsi)) / (2.0 * psi_safe), 0.0)
    kf2 = C_KF2 * safe ** (2.0 / 3.0)

    # Forward pole fields and energy densities.  Density-weighted adjoints
    # are formed only after lambda is known; lambda must sit INSIDE each solve.
    eA = np.zeros_like(rho_p)
    poles = []
    U = ell1 = None
    for ipole, (coeff, apole) in enumerate(((2.0, A1), (-1.0, A2))):
        ell = np.where(active, 1.0 / (apole * (kf2 + BETA * glog2)), 0.0)
        u = solve(rho_p, ell)
        if ipole == 0:
            U, ell1 = u, ell
        up = np.maximum(u, 0.0)
        eA += coeff * TF_C3 * up ** (5.0 / 3.0)
        poles.append((coeff, apole, ell, u, up))

    t_safe = np.where(t_tf > 0.0, t_tf, 1.0)
    zB = np.where(active, w_vw / t_safe, 0.0)
    F, Fz = _relgap_gea2(zB)
    eB = t_tf * F

    # Smooth screened TF scale and Helmholtz density curvature from U=S1*rho.
    U_active = active & (U > 0.0)
    U_safe = np.where(U_active, U, 1.0)
    U53 = TF_C3 * np.maximum(U, 0.0) ** (5.0 / 3.0)
    U53_safe = np.where(U53 > 0.0, U53, 1.0)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        Z = np.where(U_active, w_vw / U53_safe, 0.0)
        Q = np.where(U_active, 1.0 - rho_p / U_safe, 0.0)
        # The Q^4 channel remains active on spectral Nyquist modes, where
        # grad(sqrt(rho)) and therefore the reduced-gradient channel vanish.
        logA = np.where(
            U_active & (Z > 0.0),
            LOG_GAMMA_Z + 2.0 * np.log(np.where(Z > 0.0, Z, 1.0)) - Q,
            -np.inf,
        )
        qclip = np.clip(Q, -700.0, 700.0)
        soft_q = np.where(Q > 0.0, qclip + np.log1p(np.exp(-qclip)), np.log1p(np.exp(qclip)))
        logB = np.where(
            U_active & (Q != 0.0),
            LOG_GAMMA_Q + 4.0 * np.log(np.where(Q != 0.0, np.abs(Q), 1.0)) - soft_q,
            -np.inf,
        )
    logX = np.logaddexp(logA, logB)
    # sqrt(X) is first order about a UEG.  Since eB-eA is second order,
    # the mixed energy is third order and the quadratic response is unchanged.
    logY = 0.5 * logX
    lc = np.clip(logY, -700.0, 700.0)
    lam = np.where(logY >= 0.0, 1.0 / (1.0 + np.exp(-lc)), np.exp(lc) / (1.0 + np.exp(lc)))
    mu = lam * (1.0 - lam)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        wa = np.where(np.isfinite(logA), np.exp(logA - logX), 0.0)
        wb = np.where(np.isfinite(logB), np.exp(logB - logX), 0.0)

    # Exact output-weighted derivatives of integral[(1-lambda)eA+lambda*eB].
    # For nonlocal/differential energy densities, (1-lambda)*vA and lambda*vB
    # would be wrong: the weights belong in the adjoint sources and fluxes.
    vA = np.zeros_like(rho_p)
    AR = np.zeros_like(rho_p)
    for coeff, apole, ell, u, up in poles:
        w = solve((1.0 - lam) * TF_V_PREFACTOR * up ** (2.0 / 3.0), ell)
        vA += coeff * w
        AR += coeff * apole * ell * ell * grad_dot(w, u)
    vA += (2.0 / 3.0) * kf2 * AR / safe
    vA += adjoint(tuple(2.0 * BETA * AR * g for g in glog)) / safe
    vA = np.where(active, vA, 0.0)

    vB = lam * tf_potential(rho_p) * (F - zB * Fz)
    vB += np.where(
        active,
        adjoint(tuple(lam * Fz * g for g in gpsi)) / (2.0 * psi_safe),
        0.0,
    )
    vB = np.where(active, vB, 0.0)

    # d=eB-eA multiplies the independent variation of lambda.
    d = eB - eA
    sig_q = 1.0 / (1.0 + np.exp(-qclip))
    lambda_Q = 0.5 * mu * (
        -wa + np.where(Q != 0.0, wb * (4.0 / np.where(Q != 0.0, Q, 1.0) - sig_q), 0.0)
    )
    Hq = d * lambda_Q
    Z_safe = np.where(Z > 0.0, Z, 1.0)
    jz = np.where(Z > 0.0, d * mu * wa / Z_safe, 0.0)
    j_U = np.where(
        U_active,
        Hq * rho_p / (U_safe * U_safe) - (5.0 / 3.0) * jz * Z / U_safe,
        0.0,
    )
    SU = solve(j_U, ell1)
    Rlam = ell1 * ell1 * grad_dot(SU, U)
    v_mix = np.where(active, adjoint(tuple(jz * g / U53_safe for g in gpsi)) / (2.0 * psi_safe), 0.0)
    v_mix += np.where(U_active, -Hq / U_safe, 0.0) + SU
    v_mix += A1 * (2.0 / 3.0) * kf2 * Rlam / safe
    v_mix += adjoint(tuple(2.0 * A1 * BETA * Rlam * g for g in glog)) / safe
    v_mix = np.where(active, v_mix, 0.0)

    energy = t_vw + integrate((1.0 - lam) * eA + lam * eB)
    v_p = np.where(active, vA + vB + v_mix, 0.0)
    return float(energy), v_vw + v_p, v_p


def eval_3d_grid(rho, grid: dict[str, Any]):
    arr = np.asarray(rho, dtype=float)
    if arr.ndim != 3 or tuple(arr.shape) != tuple(grid.get("shape", arr.shape)):
        raise ValueError("rho must match the 3D grid")
    t, v, vp = _core(
        arr,
        lambda f: grid3d_grad(f, grid),
        lambda f: grid3d_integrate(f, grid),
        lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000),
        lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid),
        lambda fl: -grid3d_div(fl, grid),
    )
    rp = np.maximum(arr, 0.0)
    return t, v, v - vw_potential_3d(rp, grid), v - tf_potential(rp)


def eval_1d_radial(r, rho):
    rr = np.asarray(r, dtype=float)
    arr = np.asarray(rho, dtype=float)
    if rr.ndim != 1 or arr.shape != rr.shape or rr.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(rr <= 0.0) or np.any(np.diff(rr) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    t, v, vp = _core(
        arr,
        lambda f: (radial_grad(f, rr),),
        lambda f: radial_integrate(f, rr),
        lambda f, e: radial_helmholtz_solve(f, e, rr),
        lambda a, b: radial_helmholtz_grad_dot(a, b, rr),
        lambda fl: radial_grad_adjoint(fl[0], rr),
    )
    rp = np.maximum(arr, 0.0)
    return t, v, v - vw_potential_radial(rr, rp), v - tf_potential(rp)
