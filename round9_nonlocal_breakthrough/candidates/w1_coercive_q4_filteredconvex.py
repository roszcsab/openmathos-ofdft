#!/usr/bin/env python3
"""Coercive Helmholtz-filtered convex curvature pure-kF nonlocal KEDF.

The failed signed bulk density is rewritten exactly as
C_TF*rho^(5/3)*z, z=2*(u1/rho)^(5/3)-(u2/rho)^(5/3), and replaced by
C_TF*rho^(5/3)*Phi(z).  Here Phi(z)=z for z>=1, Phi(z)=1/2 for z<=0,
and Phi(z)=1/2+z^3-z^4/2 between.  Thus Phi>=max(z,1/2), Phi is C2,
and Phi(z)=z to second order at the UEG point z=1.  Every pointwise
integrand (1-lambda)*eA+lambda*eB is therefore nonnegative for
0<=lambda<=1, while UEG, GEA2, GEA4, and quadratic Lindhard response are
unchanged.  The floor is the closed-shell singlet TF/2 lower envelope,
not a fitted threshold.  All output weights remain inside the exact
resolvent adjoints and gradient fluxes.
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
BETA = 0.0  # vacuum-safe pure local-Fermi pole screening
GAMMA_Z = 27.0 * math.pi**2 / 25.0
LOG_GAMMA_Z = math.log(GAMMA_Z)
GAMMA_Q = 3.0 * math.pi**2
LOG_GAMMA_Q = math.log(GAMMA_Q)

METADATA = {
    "name": "w1_coercive_q4_filteredconvex",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "C2 singlet-floored two-pole bulk channel and O(epsilon^4) "
        "Helmholtz-screened exact-GEA2 sech channel; nonnegative "
        "pointwise Pauli density, pure-kF poles, positive filtered convex weight."
    ),
}


def sympy_expression():
    return (
        "T_vW+Integral((1-lambda)*eA+lambda*eB); "
        "eA=C_TF*rho^(5/3)*Phi(2*(u1/rho)^(5/3)-(u2/rho)^(5/3)); "
        "Phi=C2_monotone_singlet_TF_half_floor; u1=S1(rho);u2=S2(rho); "
        "eB=tau_TF*sech(4*sqrt(tau_vW/tau_TF)/3); "
        "lambda=S1(X/(1+2*X));X=(27*pi^2/25)*Z^2*exp(-Q)+3*pi^2*Q^4/(1+exp(Q)); "
        "Z=S1(tau_vW)/S1(tau_TF);Q=1-rho/U;U=u1; "
        "coercive_C2_singlet_floor_Q4_Helmholtz_filtered_convex_cap_purekf"
    )


def _singlet_floor(z):
    """C2 monotone Phi>=max(z,1/2), exact through second order at z=1."""
    zc = np.clip(z, 0.0, 1.0)
    mid = 0.5 + zc**3 - 0.5 * zc**4
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, mid, 0.5))
    pmid = zc * zc * (3.0 - 2.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, pmid, 0.0))
    return phi, phip


def _sech_gea2(z):
    """F=sech(4 sqrt(z)/3), dF/dz, with analytic |F_z|<=8/9."""
    zp = np.maximum(np.asarray(z, dtype=float), 0.0)
    x = (4.0 / 3.0) * np.sqrt(zp)
    xc = np.minimum(x, 700.0)
    ex = np.exp(-xc)
    e2 = ex * ex
    F = 2.0 * ex / (1.0 + e2)
    large = x > 1.0e-5
    xs = np.where(large, x, 1.0)
    ratio = np.where(
        large,
        (1.0 - e2) / ((1.0 + e2) * xs),
        1.0 - x * x / 3.0 + 2.0 * x**4 / 15.0,
    )
    return F, -(8.0 / 9.0) * F * ratio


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
    poles = []
    U = ell1 = None
    for ipole, apole in enumerate((A1, A2)):
        ell = np.where(active, 1.0 / (apole * (kf2 + BETA * glog2)), 0.0)
        u = solve(rho_p, ell)
        if ipole == 0:
            U, ell1 = u, ell
        up = np.maximum(u, 0.0)
        poles.append((apole, ell, u, up))
    up1, up2 = poles[0][3], poles[1][3]
    rho53 = rho_p ** (5.0 / 3.0)
    zA = np.where(
        active,
        (2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0))
        / np.where(active, rho53, 1.0),
        0.0,
    )
    Phi, Phip = _singlet_floor(zA)
    eA = TF_C3 * rho53 * Phi

    t_safe = np.where(t_tf > 0.0, t_tf, 1.0)
    zB = np.where(active, w_vw / t_safe, 0.0)
    F, Fz = _sech_gea2(zB)
    eB = t_tf * F

    # Local screened TF scale and Helmholtz density curvature.
    U_active = active & (U > 0.0)
    U_safe = np.where(U_active, U, 1.0)
    U53 = TF_C3 * np.maximum(U, 0.0) ** (5.0 / 3.0)
    U53_safe = np.where(U53 > 0.0, U53, 1.0)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        Z = np.where(U_active, w_vw / U53_safe, 0.0)
        Q = np.where(U_active, 1.0 - rho_p / U_safe, 0.0)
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
    lc = np.clip(logX, -700.0, 700.0)
    lam = np.where(logX >= 0.0, 1.0 / (1.0 + np.exp(-lc)), np.exp(lc) / (1.0 + np.exp(lc)))
    # Convex-order singlet cap: lambda_* = X/(1+2X) = lambda/(1+lambda).
    # It is monotone, at most 1/2, and has the same O(epsilon^4) onset.
    lam = lam / (1.0 + lam)
    mu = lam * (1.0 - 2.0 * lam)  # exact d lambda_* / d log(X)
    # Positive constant-preserving source-level filtering: lambda_bar=S1(lambda).
    # The raw logarithmic derivative mu stays with lambda; energy weights use
    # lambda_bar.  The extra S1 screening adjoint is included below.
    lam_raw = lam
    mu_raw = mu
    lam = solve(lam_raw, ell1)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        wa = np.where(np.isfinite(logA), np.exp(logA - logX), 0.0)
        wb = np.where(np.isfinite(logB), np.exp(logB - logX), 0.0)

    # Exact output-weighted derivatives of integral[(1-lambda)eA+lambda*eB].
    # For nonlocal/differential energy densities, (1-lambda)*vA and lambda*vB
    # would be wrong: the weights belong in the adjoint sources and fluxes.
    vA = (1.0 - lam) * tf_potential(rho_p) * (Phi - zA * Phip)
    AR = np.zeros_like(rho_p)
    for ipole, (apole, ell, u, up) in enumerate(poles):
        pref = (2.0 if ipole == 0 else -1.0) * TF_V_PREFACTOR
        w = solve((1.0 - lam) * pref * Phip * up ** (2.0 / 3.0), ell)
        vA += w
        AR += apole * ell * ell * grad_dot(w, u)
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
    d_eff = solve(d, ell1)  # adjoint of lambda_bar=S1(lambda_raw)
    sig_q = 1.0 / (1.0 + np.exp(-qclip))
    lambda_Q = mu_raw * (
        -wa + np.where(Q != 0.0, wb * (4.0 / np.where(Q != 0.0, Q, 1.0) - sig_q), 0.0)
    )
    Hq = d_eff * lambda_Q
    Z_safe = np.where(Z > 0.0, Z, 1.0)
    jz = np.where(Z > 0.0, 2.0 * d_eff * mu_raw * wa / Z_safe, 0.0)
    j_U = np.where(
        U_active,
        Hq * rho_p / (U_safe * U_safe) - (5.0 / 3.0) * jz * Z / U_safe,
        0.0,
    )
    SU = solve(j_U, ell1)
    # Both screening fluxes use their true adjoint fields; in particular
    # d_eff=S1(d), not d, is paired with lambda_bar=S1(lambda_raw).
    Rlam = ell1 * ell1 * (grad_dot(SU, U) + grad_dot(d_eff, lam))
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
