# WITHDRAWN: four-solve filtered-amplitude prototype; strict pass but weaker Gate-2 accuracy, not a final candidate.

#!/usr/bin/env python3
"""Four-solve filtered-amplitude smoothness/energy nonlocal KEDF synthesis.

The exact-GEA4 C2 singlet-floored two-pole Pauli channel is mixed with the
exact-GEA2 sech channel by a convex Q4 switch formed from the existing
filtered amplitude U=S1(rho).  The partition-window regulator is
-(8/9)*Integral(tau_vW(rho)*W(S_U)), with S_U formed from sqrt(U).
Thus no new fitted constant, forward filter, or filter-adjoint solve appears.
Both nonlinear corrections are O(epsilon^6) about a UEG and preserve UEG,
GEA2, GEA4, quadratic Lindhard response, and Nyquist symbols.  Since
0<=W<=1/4 and the energy weight is the original tau_vW, the same bounded
coercivity estimate as the direct window regulator remains valid.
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
from verifier.schema import TF_C3, TF_V_PREFACTOR, tf_potential, vw_potential_3d, vw_potential_radial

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
    "description": "Four-solve filtered-amplitude convex-Q4 two-pole KEDF with bounded filtered partition-window vW regulator",
}


def sympy_expression():
    return (
        "T_vW+Integral((1-lambda_U)*eA+lambda_U*eB)-(8/9)*Integral(tau_vW*W(S_U)); "
        "eA=C_TF*rho^(5/3)*Phi(2*(u1/rho)^(5/3)-(u2/rho)^(5/3));u1=S1(rho);u2=S2(rho); "
        "Phi=C2_monotone_singlet_TF_half_floor;eB=tau_TF*sech(4*sqrt(tau_vW/tau_TF)/3); "
        "lambda_U=X_U/(1+2*X_U);X_U=(27*pi^2/25)*Z_U^2*exp(-Q)+3*pi^2*Q^4/(1+exp(Q)); "
        "Z_U=grad_sqrt_U_sq/(2*C_TF*U^(5/3));Q=1-rho/U;U=u1; "
        "W(S_U)=S_U^2/(1+S_U^2)^2;S_U=grad_sqrt_U_sq/(C_F*U^(5/3)); "
        "ell_j^-2=a_j*kF^2;filtered_amplitude_Q4_and_partition_window_four_solve"
    )


def _singlet_floor(z):
    zc = np.clip(z, 0.0, 1.0)
    mid = 0.5 + zc**3 - 0.5 * zc**4
    phi = np.where(z >= 1.0, z, np.where(z > 0.0, mid, 0.5))
    pmid = zc * zc * (3.0 - 2.0 * zc)
    phip = np.where(z >= 1.0, 1.0, np.where(z > 0.0, pmid, 0.0))
    return phi, phip


def _sech_gea2(z):
    zp = np.maximum(np.asarray(z, dtype=float), 0.0)
    x = (4.0 / 3.0) * np.sqrt(zp)
    xc = np.minimum(x, 700.0)
    ex = np.exp(-xc)
    e2 = ex * ex
    F = 2.0 * ex / (1.0 + e2)
    large = x > 1.0e-5
    xs = np.where(large, x, 1.0)
    ratio = np.where(large, (1.0 - e2) / ((1.0 + e2) * xs), 1.0 - x * x / 3.0 + 2.0 * x**4 / 15.0)
    return F, -(8.0 / 9.0) * F * ratio


def _window(s):
    """W, S W_S, and W_S with stable small/large-S branches."""
    s = np.maximum(np.asarray(s, dtype=float), 0.0)
    small = s <= 1.0
    h = np.empty_like(s)
    shp = np.empty_like(s)
    wp = np.empty_like(s)
    if np.any(small):
        ss = s[small]
        x = ss * ss
        den = 1.0 + x
        h[small] = x / (den * den)
        shp[small] = 2.0 * x * (1.0 - x) / (den * den * den)
        wp[small] = 2.0 * ss * (1.0 - x) / (den * den * den)
    if np.any(~small):
        ss = s[~small]
        y = 1.0 / (ss * ss)
        den = 1.0 + y
        h[~small] = y / (den * den)
        shp[~small] = 2.0 * y * (y - 1.0) / (den * den * den)
        wp[~small] = 2.0 * (y - 1.0) / (ss * ss * ss * den * den * den)
    return h, shp, wp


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

    # Only the two original forward density-pole solves are needed.
    poles = []
    U = ell1 = None
    for ipole, apole in enumerate((A1, A2)):
        ell = np.where(active, 1.0 / (apole * (kf2 + BETA * glog2)), 0.0)
        u = solve(rho_p, ell)
        if ipole == 0:
            U, ell1 = u, ell
        poles.append((apole, ell, u, np.maximum(u, 0.0)))
    up1, up2 = poles[0][3], poles[1][3]
    rho53 = rho_p ** (5.0 / 3.0)
    zA = np.where(active, (2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0)) / np.where(active, rho53, 1.0), 0.0)
    Phi, Phip = _singlet_floor(zA)
    eA = TF_C3 * rho53 * Phi
    zB = np.where(active, w_vw / np.where(t_tf > 0.0, t_tf, 1.0), 0.0)
    F, Fz = _sech_gea2(zB)
    eB = t_tf * F

    # Filtered-amplitude switch and partition window reuse U=S1(rho).
    U_active = active & (U > 0.0)
    U_safe = np.where(U_active, U, 1.0)
    chi = np.sqrt(np.maximum(U, 0.0))
    chi_safe = np.where(U_active, chi, 1.0)
    gchi = grad(chi)
    gchi2 = sum(g * g for g in gchi)
    U53n = np.maximum(U, 0.0) ** (5.0 / 3.0)
    U53n_safe = np.where(U53n > 0.0, U53n, 1.0)
    U53_safe = TF_C3 * U53n_safe
    w_U = 0.5 * gchi2
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        Z = np.where(U_active, w_U / U53_safe, 0.0)
        Q = np.where(U_active, 1.0 - rho_p / U_safe, 0.0)
        logA = np.where(U_active & (Z > 0.0), LOG_GAMMA_Z + 2.0 * np.log(np.where(Z > 0.0, Z, 1.0)) - Q, -np.inf)
        qclip = np.clip(Q, -700.0, 700.0)
        soft_q = np.where(Q > 0.0, qclip + np.log1p(np.exp(-qclip)), np.log1p(np.exp(qclip)))
        logB = np.where(U_active & (Q != 0.0), LOG_GAMMA_Q + 4.0 * np.log(np.where(Q != 0.0, np.abs(Q), 1.0)) - soft_q, -np.inf)
    logX = np.logaddexp(logA, logB)
    lc = np.clip(logX, -700.0, 700.0)
    lam = np.where(logX >= 0.0, 1.0 / (1.0 + np.exp(-lc)), np.exp(lc) / (1.0 + np.exp(lc)))
    lam = lam / (1.0 + lam)
    mu = lam * (1.0 - 2.0 * lam)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        wa = np.where(np.isfinite(logA), np.exp(logA - logX), 0.0)
        wb = np.where(np.isfinite(logB), np.exp(logB - logX), 0.0)

    d = eB - eA
    sig_q = 1.0 / (1.0 + np.exp(-qclip))
    lambda_Q = mu * (-wa + np.where(Q != 0.0, wb * (4.0 / np.where(Q != 0.0, Q, 1.0) - sig_q), 0.0))
    Hq = d * lambda_Q
    Z_safe = np.where(Z > 0.0, Z, 1.0)
    jz = np.where(Z > 0.0, 2.0 * d * mu * wa / Z_safe, 0.0)

    # The regulator energy keeps the original tau_vW weight but uses S_U.
    s_U = np.where(U_active, gchi2 / (C_KF2 * U53n_safe), 0.0)
    hreg, shp, wp = _window(s_U)
    eS = -C_VW * w_vw * wp  # derivative of regulator energy density wrt S_U
    t_reg = -C_VW * integrate(w_vw * hreg)

    # Total U-adjoint, including sqrt(U) differential adjoints, enters the
    # same pole-1 solve as the ordinary bulk adjoint.
    j_U = np.where(U_active, Hq * rho_p / (U_safe * U_safe) - (5.0 / 3.0) * jz * Z / U_safe - (5.0 / 3.0) * eS * s_U / U_safe, 0.0)
    flux_chi = tuple((jz / U53_safe + 2.0 * eS / (C_KF2 * U53n_safe)) * g for g in gchi)
    chi_adj = np.where(U_active, adjoint(flux_chi) / (2.0 * chi_safe), 0.0)
    source1 = (1.0 - lam) * 2.0 * TF_V_PREFACTOR * Phip * up1 ** (2.0 / 3.0) + j_U + chi_adj
    W1 = solve(source1, ell1)
    w2 = solve(-(1.0 - lam) * TF_V_PREFACTOR * Phip * up2 ** (2.0 / 3.0), poles[1][1])
    AR = A1 * ell1 * ell1 * grad_dot(W1, U)
    ell2 = poles[1][1]
    AR += A2 * ell2 * ell2 * grad_dot(w2, poles[1][2])

    v_p = (1.0 - lam) * tf_potential(rho_p) * (Phi - zA * Phip)
    v_p += lam * tf_potential(rho_p) * (F - zB * Fz)
    # Explicit rho fluxes: sech mixture and bounded regulator.  The latter
    # has coefficient -C_VW*W because S_U is independent of explicit rho.
    psi_flux = tuple((lam * Fz - C_VW * hreg) * g for g in gpsi)
    v_p += np.where(active, adjoint(psi_flux) / (2.0 * psi_safe), 0.0)
    v_p += np.where(U_active, -Hq / U_safe, 0.0) + W1 + w2
    v_p += (2.0 / 3.0) * kf2 * AR / safe
    v_p += adjoint(tuple(2.0 * BETA * AR * g for g in glog)) / safe

    energy = t_vw + integrate((1.0 - lam) * eA + lam * eB) + t_reg
    v_p = np.where(active, v_p, 0.0)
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
