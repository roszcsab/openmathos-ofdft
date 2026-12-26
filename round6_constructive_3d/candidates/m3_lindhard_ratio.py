#!/usr/bin/env python3
"""Positive two-resolvent Lindhard-crossover KEDF (Round 6, Path 1B).

T_s = T_vW + C_TF integral u2^(5/3) g(u1/u2) d^3r,
g(t) = t exp(kappa (1-t^18)),
(1-div(ell_j^2 grad))u_j = rho,
ell_j^(-2) = (4/alpha_j) k_F^2 + |grad(log rho)|^2/9.

alpha1, alpha2, kappa solve exact GEA2, GEA4 and K_s(2k_F)=2 K_TF.
No constants are fitted to atomic, molecular, or solid reference densities.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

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
    tf_potential,
    vw_potential_3d,
    vw_potential_radial,
)

C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
P = 5.0 / 3.0
N_RATIO = 18
ALPHA1 = 0.27777267518002170911883064306037915727960074335451825934357
ALPHA2 = 0.469379057469608502211669624380970193884718113530451485613039
KAPPA = 0.473056086215205427320115287154236487605824664881884455076729
A1 = 4.0 / ALPHA1
A2 = 4.0 / ALPHA2
B_GEA2 = 1.0 / 9.0

METADATA = {
    "name": "m3_lindhard_ratio18",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "T_vW plus positive homogeneous two-Helmholtz-resolvent energy "
        "u2^(5/3)*t*exp(kappa*(1-t^18)), t=u1/u2; exact UEG, GEA2, "
        "GEA4 and Lindhard eta=1 response constraints"
    ),
}


def sympy_expression():
    # A named structural expression keeps the nonlocal solve explicit instead
    # of disguising it as a semilocal enhancement factor.
    u1, u2, t = sp.symbols("u1 u2 t", positive=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    g = t * sp.exp(sp.Float(KAPPA, 30) * (1 - t**18))
    return sp.Symbol("T_vW") + c3 * u2 ** sp.Rational(5, 3) * g


def _ratio_factors(u1: np.ndarray, u2: np.ndarray):
    """Return g and the four exponentially scaled powers needed in adjoints."""
    positive = (u1 > 0.0) & (u2 > 0.0)
    safe1 = np.where(positive, u1, 1.0)
    safe2 = np.where(positive, u2, 1.0)
    logt = np.where(positive, np.log(safe1) - np.log(safe2), 0.0)
    logtn = N_RATIO * logt
    # At log(t^n)>700 every adjoint factor has a double-exponential zero.
    finite = positive & (logtn < 700.0)
    tn = np.where(finite, np.exp(np.minimum(logtn, 700.0)), 0.0)
    base = KAPPA * (1.0 - tn)
    base = np.where(finite, base, -np.inf)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        h0 = np.exp(base)
        h1 = np.exp(logt + base)
        hn = np.exp(logtn + base)
        hnp1 = np.exp((N_RATIO + 1.0) * logt + base)
    # The continuous t->0 limits are h0=exp(kappa), all other factors zero.
    at_zero = positive & ~finite
    h0 = np.where(at_zero, math.exp(KAPPA), h0)
    h1 = np.where(positive, h1, 0.0)
    hn = np.where(positive, hn, 0.0)
    hnp1 = np.where(positive, hnp1, 0.0)
    h0 = np.where(positive, h0, 0.0)
    for arr in (h0, h1, hn, hnp1):
        np.nan_to_num(arr, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    return h0, h1, hn, hnp1


def _energy_and_screened_derivatives(u1: np.ndarray, u2: np.ndarray):
    h0, h1, hn, hnp1 = _ratio_factors(u1, u2)
    u2p = np.maximum(u2, 0.0)
    energy_density = TF_C3 * u2p**P * h1
    # g=t*h0, g'=h0-KAPPA*N*t^N*h0; direct stable forms avoid 0*inf.
    d1 = TF_C3 * u2p ** (P - 1.0) * (h0 - KAPPA * N_RATIO * hn)
    d2 = TF_C3 * u2p ** (P - 1.0) * (
        (P - 1.0) * h1 + KAPPA * N_RATIO * hnp1
    )
    return energy_density, d1, d2


def _screening(rho: np.ndarray, q2: np.ndarray):
    pos = rho > 0.0
    safe = np.where(pos, rho, 1.0)
    kf2 = C_F * safe ** (2.0 / 3.0)
    d1 = A1 * kf2 + B_GEA2 * q2
    d2 = A2 * kf2 + B_GEA2 * q2
    e1 = np.where(pos, 1.0 / np.maximum(d1, 1.0e-300), 0.0)
    e2 = np.where(pos, 1.0 / np.maximum(d2, 1.0e-300), 0.0)
    return e1, e2


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if rho.ndim != 3:
        raise ValueError("rho must be a three-dimensional array")
    pos = rho > 0.0
    safe = np.where(pos, rho, 1.0)
    logrho = np.where(pos, np.log(safe), 0.0)
    lx, ly, lz = grid3d_grad(logrho, grid)
    q2 = lx * lx + ly * ly + lz * lz
    ell1, ell2 = _screening(rho, q2)
    u1 = grid3d_helmholtz_solve(rho, ell1, grid)
    u2 = grid3d_helmholtz_solve(rho, ell2, grid)
    u1 = np.maximum(u1, 0.0)
    u2 = np.maximum(u2, 0.0)

    ed, a1, a2 = _energy_and_screened_derivatives(u1, u2)
    t_p = grid3d_integrate(ed, grid)

    psi = np.sqrt(rho)
    px, py, pz = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * (px * px + py * py + pz * pz), grid)
    psi_safe = np.where(pos, psi, 1.0)
    v_vw_exact = np.where(
        pos, -grid3d_div((px, py, pz), grid) / (2.0 * psi_safe), 0.0
    )

    z1 = grid3d_helmholtz_solve(a1, ell1, grid)
    z2 = grid3d_helmholtz_solve(a2, ell2, grid)
    p1 = grid3d_helmholtz_grad_dot(z1, u1, grid)
    p2 = grid3d_helmholtz_grad_dot(z2, u2, grid)
    r1 = p1 * ell1 * ell1
    r2 = p2 * ell2 * ell2
    direct = (2.0 / 3.0) * C_F * safe ** (-1.0 / 3.0) * (A1 * r1 + A2 * r2)
    flux = 2.0 * B_GEA2 * (r1 + r2)
    log_adj = -grid3d_div((flux * lx, flux * ly, flux * lz), grid) / safe
    v_pauli = np.where(pos, z1 + z2 + direct + log_adj, 0.0)

    v_s = v_vw_exact + v_pauli
    # Schema slots use the standardized vW potentials exactly.  On periodic
    # grids v_vw_exact == vw_potential_3d to machine precision.
    v_p = v_s - vw_potential_3d(rho, grid)
    v_excess = v_s - tf_potential(rho)
    return float(t_vw + t_p), v_s, v_p, v_excess


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.maximum(np.asarray(rho, dtype=float), 0.0)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching one-dimensional arrays")
    pos = rho > 0.0
    safe = np.where(pos, rho, 1.0)
    logrho = np.where(pos, np.log(safe), 0.0)
    log_r = radial_grad(logrho, r)
    q2 = log_r * log_r
    ell1, ell2 = _screening(rho, q2)
    u1 = np.maximum(radial_helmholtz_solve(rho, ell1, r), 0.0)
    u2 = np.maximum(radial_helmholtz_solve(rho, ell2, r), 0.0)

    ed, a1, a2 = _energy_and_screened_derivatives(u1, u2)
    t_p = radial_integrate(ed, r)
    psi = np.sqrt(rho)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    psi_safe = np.where(pos, psi, 1.0)
    v_vw_exact = np.where(
        pos, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0
    )

    z1 = radial_helmholtz_solve(a1, ell1, r)
    z2 = radial_helmholtz_solve(a2, ell2, r)
    p1 = radial_helmholtz_grad_dot(z1, u1, r)
    p2 = radial_helmholtz_grad_dot(z2, u2, r)
    r1 = p1 * ell1 * ell1
    r2 = p2 * ell2 * ell2
    direct = (2.0 / 3.0) * C_F * safe ** (-1.0 / 3.0) * (A1 * r1 + A2 * r2)
    flux = 2.0 * B_GEA2 * (r1 + r2) * log_r
    log_adj = radial_grad_adjoint(flux, r) / safe
    v_pauli = np.where(pos, z1 + z2 + direct + log_adj, 0.0)

    v_s = v_vw_exact + v_pauli
    v_p = v_s - vw_potential_radial(r, rho)
    v_excess = v_s - tf_potential(rho)
    return float(t_vw + t_p), v_s, v_p, v_excess
