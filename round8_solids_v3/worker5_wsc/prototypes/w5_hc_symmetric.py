#!/usr/bin/env python3
"""Rho0-free HC symmetric density-weighted repeated-Helmholtz kernel.

E_P=C_TF*Integral(rho**alpha*(K1*R+K2*R**2+K3*R**3)rho**beta),
R=(1-div(ell**2 grad))**-1, alpha=beta=5/6, the real-space Huang-Carter symmetric weighting.
The exact UEG Pauli Hessian is A+B*K with B=5/4 and A=1-B=-1/4.
The pole rate and coefficients impose exact TF, GEA2, GEA4 and eta=1
Lindhard crossing.  All screening and adjoints use verifier operators.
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
ALPHA = 5.0 / 6.0
BETA = 5.0 / 6.0
RATE = 0.4761291249010593
A_D = 8.4010823761961824
K1 = -9.8143701566549204
K2 = 18.148163046005212
K3 = -7.3337928893502911
TAIL_B = 1.0 / 9.0

METADATA = {
    "name": "w5_hc_symmetric_rho0_free",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "HC symmetric rho^(5/6)*K*rho^(5/6), exact UEG/GEA2/GEA4/eta1 response; local-kF screening with smooth log-gradient vacuum cutoff",
}


def sympy_expression():
    return (
        "T_vW+C_TF*Integral(rho^(5/6)*(K1*u1+K2*u2+K3*u3)); "
        "u1=R*rho^(5/6); u2=R*u1; u3=R*u2; R=(1-div(ell^2*grad))^-1; "
        "B_response=5/4; A_response=-1/4; ell^-2=(4/rate)*(kF^2+grad_ln_rho_sq/9); "
        "45*(2-B)*rate^3+270*rate^2-90*rate-22=0; "
        "K(0)=1; exact_GEA2_GEA4_eta1; hc_symmetric_single_source"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _kernel(a, b, ell2, solve, grad_dot):
    # Symmetric HC pair: one source and three resolvent applications.
    del b
    a1 = solve(a, ell2)
    a2 = solve(a1, ell2)
    a3 = solve(a2, ell2)
    ua = K1 * a1 + K2 * a2 + K3 * a3
    sensitivity = (
        K1 * grad_dot(a1, a1)
        + 2.0 * K2 * grad_dot(a1, a2)
        + K3 * (2.0 * grad_dot(a1, a3) + grad_dot(a2, a2))
    )
    return a * ua, ua, ua, ell2 * ell2 * sensitivity


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    solve = lambda f, e: grid3d_helmholtz_solve(f, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda x, y: grid3d_helmholtz_grad_dot(x, y, grid)
    if np.all(active):
        gl = grid3d_grad(np.log(safe), grid)
        q2 = sum(q * q for q in gl)
        t_vw = grid3d_integrate(rho_p * q2 / 8.0, grid)
        v_vw = q2 / 8.0 - grid3d_div(tuple(rho_p * q for q in gl), grid) / (4.0 * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell2 = 1.0 / (A_D * (kf2 + TAIL_B * q2))
        a = safe ** ALPHA
        b = safe ** BETA
        ed, ua, ub, face = _kernel(a, b, ell2, solve, gd)
        t_p = TF_C3 * grid3d_integrate(ed, grid)
        H = TF_C3 * face
        direct = (
            TF_C3 * (ALPHA * a * ub + BETA * b * ua) / safe
            + H * A_D * (2.0 / 3.0) * kf2 / safe
        )
        flux = tuple(2.0 * A_D * TAIL_B * H * q for q in gl)
        v_p = direct - grid3d_div(flux, grid) / safe
    else:
        psi = np.sqrt(rho_p)
        psi_safe = np.where(active, psi, 1.0)
        gp = grid3d_grad(psi, grid)
        t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
        if bool(grid.get("periodic", True)):
            v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
        else:
            v_vw = vw_potential_3d(rho_p, grid)
        gr = grid3d_grad(rho_p, grid)
        q2 = sum(g * g for g in gr) / (safe * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell2 = np.where(active, 1.0 / (A_D * (kf2 + TAIL_B * q2)), 0.0)
        a = rho_p ** ALPHA
        b = rho_p ** BETA
        ed, ua, ub, face = _kernel(a, b, ell2, solve, gd)
        t_p = TF_C3 * grid3d_integrate(ed, grid)
        H = TF_C3 * face
        direct = (
            TF_C3 * (ALPHA * a * ub + BETA * b * ua) / safe
            + H * A_D * ((2.0 / 3.0) * kf2 - 2.0 * TAIL_B * q2) / safe
        )
        flux = tuple(2.0 * A_D * TAIL_B * H * g / (safe * safe) for g in gr)
        v_p = np.where(active, direct - grid3d_div(flux, grid), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * gp * gp, r)
    v_vw = np.where(active, radial_grad_adjoint(gp, r) / (2.0 * psi_safe), 0.0)
    solve = lambda f, e: radial_helmholtz_solve(f, e, r)
    gd = lambda x, y: radial_helmholtz_grad_dot(x, y, r)
    if np.all(active):
        q = radial_grad(np.log(safe), r)
        q2 = q * q
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell2 = 1.0 / (A_D * (kf2 + TAIL_B * q2))
        a = safe ** ALPHA
        b = safe ** BETA
        ed, ua, ub, face = _kernel(a, b, ell2, solve, gd)
        t_p = TF_C3 * radial_integrate(ed, r)
        H = TF_C3 * face
        direct = (
            TF_C3 * (ALPHA * a * ub + BETA * b * ua) / safe
            + H * A_D * (2.0 / 3.0) * kf2 / safe
        )
        v_p = direct + radial_grad_adjoint(2.0 * A_D * TAIL_B * H * q, r) / safe
    else:
        gr = radial_grad(rho_p, r)
        q2 = gr * gr / (safe * safe)
        kf2 = C_F * safe ** (2.0 / 3.0)
        ell2 = np.where(active, 1.0 / (A_D * (kf2 + TAIL_B * q2)), 0.0)
        a = rho_p ** ALPHA
        b = rho_p ** BETA
        ed, ua, ub, face = _kernel(a, b, ell2, solve, gd)
        t_p = TF_C3 * radial_integrate(ed, r)
        H = TF_C3 * face
        direct = (
            TF_C3 * (ALPHA * a * ub + BETA * b * ua) / safe
            + H * A_D * ((2.0 / 3.0) * kf2 - 2.0 * TAIL_B * q2) / safe
        )
        flux = 2.0 * A_D * TAIL_B * H * gr / (safe * safe)
        v_p = np.where(active, direct + radial_grad_adjoint(flux, r), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)
