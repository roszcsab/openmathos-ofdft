#!/usr/bin/env python3
"""Two-pole Lindhard KEDF with a compensated positive-vW Pauli floor.

u_j=R_j rho, R_j=(1-div(ell_j^2 grad))^-1, ell_j^-2=a_j k_F^2,
with the exact UEG/GEA2/GEA4 constants alpha1=4/3+sqrt(116/135),
alpha2=alpha1+delta and a_j=4/alpha_j.  Let B=2u1^(5/3)-u2^(5/3),
S=|grad log rho|^2/(4kF^2), and C=(8/9)tau_vW*S^2/(1+S^2)/C_TF.
The physical Pauli energy is C_TF*Integral max(B-C,C+rho^(5/3)/2).
In the raw branch the effective vW coefficient is 1-(8/9)S^2/(1+S^2),
bounded below by 1/9; in the compensating branch it is at least one.
The floor proves T_s>=T_vW.  Near a UEG C=O(epsilon^6), so the entire
quadratic Lindhard response is unchanged.  The sqrt-rho base and every
source, screening, tau_vW and reduced-gradient adjoint are discrete.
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
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
DELTA = math.sqrt(116.0 / 135.0)
ALPHA1 = 4.0 / 3.0 + DELTA
ALPHA2 = ALPHA1 + DELTA
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
C_VW = 8.0 / 9.0

METADATA = {
    "name": "w1_twopole_vw_compensated",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Positive two-pole exact-GEA4 Lindhard KEDF with monotone singlet TF/2 lower envelope and full adjoints",
}


def sympy_expression() -> str:
    return (
        "T_vW=Integral(|grad sqrt(rho)|^2/2); "
        "T_P=C_TF*Integral(max(B-C,C+rho^(5/3)/2)); "
        "B=2*u1^(5/3)-u2^(5/3); C=(8/9)*tau_vW*S^2/(1+S^2)/C_TF; "
        "S=grad_ln_rho_sq/(4*kF^2); u1=R1*rho; u2=R2*rho; "
        "R_j=(1-div(ell_j^2*grad))^-1; ell_j^-2=a_j*kF^2; "
        "alpha1=4/3+sqrt(116/135); alpha2=alpha1+sqrt(116/135); positive_vW_compensated_pauli_floor"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _fields(rho_p, active, safe, q2, tau_vw, a1, a2, solve1, solve2, gd1, gd2):
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    denH = 1.0 + S * S
    H = S * S / denH
    Hp = 2.0 * S / (denH * denH)
    C = C_VW * tau_vw * H / TF_C3
    C_S = C_VW * tau_vw * Hp / TF_C3

    d1 = a1 * kF2
    d2 = a2 * kF2
    valid = active & np.isfinite(d2) & (d2 > 0.0)
    ell1 = np.where(valid, 1.0 / d1, 0.0)
    ell2 = np.where(valid, 1.0 / d2, 0.0)
    u1 = solve1(rho_p, ell1)
    u2 = solve2(rho_p, ell2)
    up1 = np.maximum(u1, 0.0)
    up2 = np.maximum(u2, 0.0)
    rho53 = safe ** (5.0 / 3.0)
    B = 2.0 * up1 ** (5.0 / 3.0) - up2 ** (5.0 / 3.0)
    raw = B > 2.0 * C + 0.5 * rho53
    m = raw.astype(float)

    # lambda_j=m*dB/du_j: the max mask is held fixed in its own adjoint.
    lam1 = m * (10.0 / 3.0) * up1 ** (2.0 / 3.0)
    lam2 = -m * (5.0 / 3.0) * up2 ** (2.0 / 3.0)
    w1 = solve1(lam1, ell1)
    w2 = solve2(lam2, ell2)
    h1 = ell1 * ell1 * gd1(w1, u1)
    h2 = ell2 * ell2 * gd2(w2, u2)
    direct = w1 + w2 + np.where(valid, (2.0 / 3.0) * (h1 * d1 + h2 * d2) / safe, 0.0)
    direct = direct - (1.0 - 2.0 * m) * (2.0 / 3.0) * C_S * S / safe
    direct = direct + (1.0 - m) * (5.0 / 6.0) * safe ** (2.0 / 3.0)
    flux_coeff = (1.0 - 2.0 * m) * C_S / (2.0 * kF2)
    vw_coeff = 1.0 + (1.0 - 2.0 * m) * C_VW * H
    energy = m * B + (1.0 - 2.0 * m) * C + (1.0 - m) * 0.5 * rho53
    return (np.where(active, energy, 0.0), np.where(active, direct, 0.0),
            np.where(active, flux_coeff, 0.0), vw_coeff)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    tau_vw = 0.5 * sum(g * g for g in gp)
    t_vw = grid3d_integrate(tau_vw, grid)
    grad_log = grid3d_grad(np.log(safe), grid)
    q2 = sum(q * q for q in grad_log)
    solve = lambda rhs, ell: grid3d_helmholtz_solve(rhs, ell, grid, tol=1.0e-11, maxiter=3000)
    gd = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    ep, vp, flux_coeff, vw_coeff = _fields(
        rho_p, active, safe, q2, tau_vw, A1, A2, solve, solve, gd, gd
    )
    vp = np.where(active, vp - grid3d_div(tuple(flux_coeff * q for q in grad_log), grid) / safe, 0.0)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -grid3d_div(tuple(vw_coeff * g for g in gp), grid) / (2.0 * psi_safe), 0.0)
    else:
        correction = grid3d_div(tuple((vw_coeff - 1.0) * g for g in gp), grid)
        v_vw = vw_potential_3d(rho_p, grid) - np.where(active, correction / (2.0 * psi_safe), 0.0)
    t_s = t_vw + TF_C3 * grid3d_integrate(ep, grid)
    v_s = v_vw + TF_C3 * vp
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    tau_vw = 0.5 * psi_r * psi_r
    t_vw = radial_integrate(tau_vw, r)
    grad_log = radial_grad(np.log(safe), r)
    solve = lambda rhs, ell: radial_helmholtz_solve(rhs, ell, r)
    gd = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    ep, vp, flux_coeff, vw_coeff = _fields(
        rho_p, active, safe, grad_log * grad_log, tau_vw, A1, A2, solve, solve, gd, gd
    )
    vp = np.where(active, vp + radial_grad_adjoint(flux_coeff * grad_log, r) / safe, 0.0)
    v_vw = np.where(active, radial_grad_adjoint(vw_coeff * psi_r, r) / (2.0 * psi_safe), 0.0)
    t_s = t_vw + TF_C3 * radial_integrate(ep, r)
    v_s = v_vw + TF_C3 * vp
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
