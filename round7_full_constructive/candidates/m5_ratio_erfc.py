#!/usr/bin/env python3
"""Scale-covariant Helmholtz kinetic-ratio functional with a true vW floor.

Let w=|grad(sqrt(rho))|^2/2, t=C_TF rho^(5/3), and let S be the
self-adjoint vacuum-decoupled Helmholtz resolvent with
    ell^-2 = k_F^2 + 2 |grad(log(rho))|^2.
With A=S(w), B=S(t), z=A/B, the functional is
    T_s = integral [ w + B F(z) ],  F(z)=erfc(sqrt(pi)*(4/9)z).
F(0)=1 and F'(0)=-8/9 give the exact UEG and second-order gradient
expansion.  Equivalently F(z)=1-a integral_0^z exp(-pi*a^2*y^2/4) dy,
so F goes from one to zero with -a <= F' <= 0.  Unlike
integral t F(Sw/St), the direct vW coefficient is
    C_w = 1 + S(F') in [1/9,1],
because S is positivity preserving and -8/9 <= F' <= 0.  There is no
cutoff and B F(A/B) >= 0, so T_s >= T_vW.  The exact discrete adjoint
includes the ell dependence through the standardized face-gradient form.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.special import erfc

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
from verifier.schema import tf_potential, vw_potential_3d, vw_potential_radial

C_TF = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
C_KF2 = (3.0 * math.pi**2) ** (2.0 / 3.0)
GEA2_SLOPE = 8.0 / 9.0
TAIL_B = 2.0
TAIL_REL_FLOOR = 1.0e-14

METADATA = {
    "name": "m5_ratio_erfc_vwfloor",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "B erfc(4 sqrt(pi) A/(9B)) with A,B the same scale-covariant self-adjoint "
        "Helmholtz filters of vW and TF energy densities; exact UEG+GEA2, "
        "Gaussian-orbital C-infinity gate, positive Pauli energy and direct vW coefficient >=1/9."
    ),
}


def sympy_expression():
    a = sp.Symbol("H_vW", nonnegative=True)
    b = sp.Symbol("H_TF", positive=True)
    return sp.Symbol("T_vW") + b * sp.erfc(4 * sp.sqrt(sp.pi) * a / (9 * b))


def _fields(rho, grad_psi_sq, grad_log_sq):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    rho_safe = np.where(active, rho_p, 1.0)
    psi_safe = np.where(active, np.sqrt(rho_p), 1.0)
    w = np.where(active, 0.5 * grad_psi_sq, 0.0)
    t = C_TF * rho_p ** (5.0 / 3.0)
    a_term = C_KF2 * rho_safe ** (2.0 / 3.0)
    q = np.where(active, grad_log_sq, 0.0)
    ell2 = np.where(active, 1.0 / (a_term + TAIL_B * q), 0.0)
    return rho_p, active, rho_safe, psi_safe, w, t, a_term, ell2


def _gate(z):
    # F(z)=1-a integral_0^z exp(-pi*a^2*y^2/4) dy.  Its slope starts
    # at -a and never leaves [-a,0]; F(infinity)=0 exactly.
    x = 0.5 * math.sqrt(math.pi) * GEA2_SLOPE * z
    f = erfc(x)
    fp = -GEA2_SLOPE * np.exp(-np.minimum(x * x, 700.0))
    return f, fp


def _ratio_energy_adjoint(w, t, ell2, solve, grad_dot):
    A = solve(w, ell2)
    B_raw = solve(t, ell2)
    positive = B_raw > 0.0
    B = np.where(positive, B_raw, 0.0)
    B_safe = np.where(positive, B_raw, 1.0)
    A_pos = np.maximum(A, 0.0)
    z = np.where(positive, A_pos / B_safe, 0.0)
    f, fp = _gate(z)
    f = np.where(positive, f, 0.0)
    fp = np.where(positive, fp, 0.0)
    H = solve(fp, ell2)
    K = np.where(positive, f - z * fp, 0.0)
    J = solve(K, ell2)
    Cw = 1.0 + H
    # d<B F(A/B)> = <H,dw> + <J,dt> + <face,d ell^2>.
    face = -grad_dot(H, A) - grad_dot(J, B)
    energy_density = B * f
    return energy_density, Cw, J, face


def _ell_adjoint(ell2, face, a_term, rho_safe, active, tail_active):
    # ell^2=1/P, P=k_F^2+2q, hence d ell^2=-ell^4 dP.
    pref = np.where(active & tail_active, -ell2 * ell2 * face, 0.0)
    direct = pref * (2.0 / 3.0) * a_term / rho_safe
    flux_pref = 2.0 * TAIL_B * pref
    return direct, flux_pref


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_pos = np.maximum(rho, 0.0)
    active0 = rho_pos > 0.0
    rho_safe0 = np.where(active0, rho_pos, 1.0)
    psi = np.sqrt(rho_pos)
    gpsi = radial_grad(psi, r)
    gu = radial_grad(np.log(rho_safe0), r)
    rho_p, active, rho_safe, psi_safe, w, t, a_term, ell2 = _fields(
        rho, gpsi * gpsi, gu * gu
    )
    solve = lambda rhs, screening: radial_helmholtz_solve(rhs, screening, r)
    grad_dot = lambda left, right: radial_helmholtz_grad_dot(left, right, r)
    ed, Cw, J, face = _ratio_energy_adjoint(w, t, ell2, solve, grad_dot)
    rho_max = float(np.max(rho_p)) if rho_p.size else 0.0
    tail_active = rho_p > TAIL_REL_FLOOR * rho_max
    direct, flux_pref = _ell_adjoint(
        ell2, face, a_term, rho_safe, active, tail_active
    )
    v_ell = direct + radial_grad_adjoint(flux_pref * gu, r) / rho_safe
    T_s = radial_integrate(w + ed, r)
    v_w = radial_grad_adjoint(Cw * gpsi, r) / (2.0 * psi_safe)
    v_vw = vw_potential_radial(r, rho_p)
    # In an energy-negligible exponential tail, Cw -> 1 and the exact
    # continuum limit is v_w -> v_vW.  Using the standardized log-density
    # form there avoids amplifying banded-solve roundoff by 1/sqrt(rho).
    v_w = np.where(tail_active, v_w, v_vw)
    v_s = np.where(active, v_w + J * tf_potential(rho_p) + v_ell, 0.0)
    return float(T_s), v_s, v_s - v_vw, v_s - tf_potential(rho_p)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    rho_pos = np.maximum(rho, 0.0)
    active0 = rho_pos > 0.0
    rho_safe0 = np.where(active0, rho_pos, 1.0)
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    ux, uy, uz = grid3d_grad(np.log(rho_safe0), grid)
    rho_p, active, rho_safe, psi_safe, w, t, a_term, ell2 = _fields(
        rho, gx * gx + gy * gy + gz * gz, ux * ux + uy * uy + uz * uz
    )
    solve = lambda rhs, screening: grid3d_helmholtz_solve(rhs, screening, grid)
    grad_dot = lambda left, right: grid3d_helmholtz_grad_dot(left, right, grid)
    ed, Cw, J, face = _ratio_energy_adjoint(w, t, ell2, solve, grad_dot)
    rho_max = float(np.max(rho_p)) if rho_p.size else 0.0
    tail_active = rho_p > TAIL_REL_FLOOR * rho_max
    direct, flux_pref = _ell_adjoint(
        ell2, face, a_term, rho_safe, active, tail_active
    )
    flux_div = grid3d_div((flux_pref * ux, flux_pref * uy, flux_pref * uz), grid)
    v_ell = direct - flux_div / rho_safe
    T_s = grid3d_integrate(w + ed, grid)
    div_w = grid3d_div((Cw * gx, Cw * gy, Cw * gz), grid)
    v_w = -div_w / (2.0 * psi_safe)
    v_vw = vw_potential_3d(rho_p, grid)
    v_w = np.where(tail_active, v_w, v_vw)
    v_s = np.where(active, v_w + J * tf_potential(rho_p) + v_ell, 0.0)
    return float(T_s), v_s, v_s - v_vw, v_s - tf_potential(rho_p)
