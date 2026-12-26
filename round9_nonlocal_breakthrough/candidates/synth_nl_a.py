#!/usr/bin/env python3
"""Six-solve smoothness/energy synthesis of the two strict-pass KEDFs.

The Pauli channel is the exact-GEA4 C2 singlet-floored two-pole functional
with pure local-Fermi poles and the Helmholtz-filtered convex Q4 mixture of
worker 1.  Added independently is worker 2's bounded partition-window
regulator, with its window formed from the existing filtered amplitude:
-(8/9)*Integral(tau_vW*S_U^2/(1+S_U^2)^2), S_U=S[sqrt(U)].  The former mixture
and the latter regulator are both O(epsilon^6) about a UEG, so neither changes UEG,
GEA2, GEA4, quadratic Lindhard response, or the Nyquist symbols of the
unmodified two-pole channel.  All output weights occur inside their discrete
resolvent adjoints and sqrt-density fluxes.

Two pole-1 adjoints are combined exactly by linearity: if W=S1(A+j_U),
then W=w1+SU and grad_dot(W,U)=grad_dot(w1,U)+grad_dot(SU,U).  Thus the
original seven solves become six without changing the functional.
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
BETA = 0.0
GAMMA_Z = 27.0 * math.pi**2 / 25.0
LOG_GAMMA_Z = math.log(GAMMA_Z)
GAMMA_Q = 3.0 * math.pi**2
LOG_GAMMA_Q = math.log(GAMMA_Q)
C_VW = 8.0 / 9.0

METADATA = {
    "name": "synth_nl_a",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Six-solve exact-adjoint synthesis: filtered convex Q4 coercive "
        "two-pole channel plus bounded filtered-amplitude partition window"
    ),
}


def sympy_expression():
    return (
        "T_vW+Integral((1-lambda_bar)*eA+lambda_bar*eB)"
        "-(8/9)*Integral(tau_vW*Wpart); "
        "eA=C_TF*rho^(5/3)*Phi(2*(u1/rho)^(5/3)-(u2/rho)^(5/3)); "
        "Phi=C2_monotone_singlet_TF_half_floor; u1=S1(rho);u2=S2(rho); "
        "eB=tau_TF*sech(4*sqrt(tau_vW/tau_TF)/3); "
        "lambda_bar=S1(X/(1+2*X)); "
        "X=(27*pi^2/25)*Z^2*exp(-Q)+3*pi^2*Q^4/(1+exp(Q)); "
        "Z=tau_vW/(C_TF*U^(5/3));Q=1-rho/U;U=u1; "
        "Wpart=S_U^2/(1+S_U^2)^2;S_U=grad_sqrt_U_sq/(C_F*U^(5/3)); "
        "ell_j^-2=a_j*kF^2;alpha1=4/3+sqrt(116/135);alpha2=alpha1+sqrt(116/135); "
        "filtered_convex_Q4_plus_filtered_partition_window_six_solve"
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


def _regulator(s):
    """Return W=S^2/(1+S^2)^2, S W_S, and J=W+S W_S."""
    s = np.maximum(np.asarray(s, dtype=float), 0.0)
    small = s <= 1.0
    h = np.empty_like(s)
    shp = np.empty_like(s)
    j = np.empty_like(s)
    if np.any(small):
        x = s[small] * s[small]
        den = 1.0 + x
        h[small] = x / (den * den)
        shp[small] = 2.0 * x * (1.0 - x) / (den * den * den)
        j[small] = x * (3.0 - x) / (den * den * den)
    if np.any(~small):
        y = 1.0 / (s[~small] * s[~small])
        den = 1.0 + y
        h[~small] = y / (den * den)
        shp[~small] = 2.0 * y * (y - 1.0) / (den * den * den)
        j[~small] = y * (3.0 * y - 1.0) / (den * den * den)
    return h, shp, j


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

    # Three forward solves: two density poles and the positive weight filter.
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
    lam = lam / (1.0 + lam)  # X/(1+2X), the convex-order singlet cap.
    mu = lam * (1.0 - 2.0 * lam)
    lam_raw = lam
    mu_raw = mu
    lam = solve(lam_raw, ell1)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        wa = np.where(np.isfinite(logA), np.exp(logA - logX), 0.0)
        wb = np.where(np.isfinite(logB), np.exp(logB - logX), 0.0)

    # The adjoint of the output filter is needed before forming j_U.
    d = eB - eA
    d_eff = solve(d, ell1)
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

    # Filtered partition window S_U, with its complete sqrt(U) adjoint
    # included in the same pole-1 solve as the bulk and switch derivatives.
    chi = np.sqrt(np.maximum(U, 0.0))
    chi_safe = np.where(U_active, chi, 1.0)
    gchi = grad(chi)
    gchi2 = sum(g * g for g in gchi)
    U53n_safe = U53_safe / TF_C3
    s_red = np.where(U_active, gchi2 / (C_KF2 * U53n_safe), 0.0)
    hreg, shp, _ = _regulator(s_red)
    wp = np.where(s_red > 0.0, shp / np.where(s_red > 0.0, s_red, 1.0), 0.0)
    eS = -C_VW * w_vw * wp
    j_reg = np.where(U_active, -(5.0 / 3.0) * eS * s_red / U_safe, 0.0)
    flux_chi = tuple(2.0 * eS * g / (C_KF2 * U53n_safe) for g in gchi)
    chi_adj = np.where(U_active, adjoint(flux_chi) / (2.0 * chi_safe), 0.0)

    # Merge w1 and SU exactly.  These are adjoint solves five and six; the
    # screening term below also includes d_eff paired with lambda_bar.
    source1 = (1.0 - lam) * 2.0 * TF_V_PREFACTOR * Phip * up1 ** (2.0 / 3.0) + j_U + j_reg + chi_adj
    W1 = solve(source1, ell1)
    w2 = solve(-(1.0 - lam) * TF_V_PREFACTOR * Phip * up2 ** (2.0 / 3.0), poles[1][1])
    AR = A1 * ell1 * ell1 * (grad_dot(W1, U) + grad_dot(d_eff, lam))
    ell2 = poles[1][1]
    AR += A2 * ell2 * ell2 * grad_dot(w2, poles[1][2])

    v_p = (1.0 - lam) * tf_potential(rho_p) * (Phi - zA * Phip)
    v_p += lam * tf_potential(rho_p) * (F - zB * Fz)
    v_p += np.where(
        active,
        adjoint(tuple((lam * Fz + jz / U53_safe) * g for g in gpsi)) / (2.0 * psi_safe),
        0.0,
    )
    v_p += np.where(U_active, -Hq / U_safe, 0.0) + W1 + w2
    v_p += (2.0 / 3.0) * kf2 * AR / safe
    v_p += adjoint(tuple(2.0 * BETA * AR * g for g in glog)) / safe

    # The explicit rho flux uses W(S_U), not J(S_U): S_U has no explicit
    # rho dependence.  Its implicit U adjoint is already inside W1.
    t_reg = -C_VW * integrate(w_vw * hreg)
    flux_reg = tuple(np.where(active, -C_VW * hreg * g, 0.0) for g in gpsi)
    v_reg = np.where(active, adjoint(flux_reg) / (2.0 * psi_safe), 0.0)

    energy = t_vw + integrate((1.0 - lam) * eA + lam * eB) + t_reg
    v_p = np.where(active, v_p + v_reg, 0.0)
    return float(energy), v_vw + v_p, v_p


def eval_3d_grid(rho, grid: dict[str, Any]):
    arr = np.asarray(rho, dtype=float)
    if arr.ndim != 3 or tuple(arr.shape) != tuple(grid.get("shape", arr.shape)):
        raise ValueError("rho must match the 3D grid")
    t, v, vp = _core(
        arr,
        lambda f: grid3d_grad(f, grid),
        lambda f: grid3d_integrate(f, grid),
        lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-11, maxiter=3000),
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
