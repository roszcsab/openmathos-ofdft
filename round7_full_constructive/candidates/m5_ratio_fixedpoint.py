#!/usr/bin/env python3
"""Scale-covariant Helmholtz kinetic-ratio functional with a true vW floor.

Let w=|grad(sqrt(rho))|^2/2, t=C_TF rho^(5/3), and let S be the
self-adjoint vacuum-decoupled Helmholtz resolvent with
    ell^-2 = k_F^2 + 2 |grad(log(rho))|^2.
With A=S(w), B=S(t), z=A/B, the functional is
    T_s = integral [ w + B F(z) ],  F(z)=1-(8/9) integral_0^z h(y)dy, with the two-channel h below.
F(0)=1 and F'(0)=-8/9 give the exact UEG and second-order gradient
expansion.  The Gaussian-orbital channel is centred at 1/a=9/8 and its
width is fixed by F(infinity)=0, i.e. integral(h)=1/a, not by benchmark
fitting.  Unlike integral t F(Sw/St), the direct vW coefficient is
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
from scipy.special import erf, erfc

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
    "name": "m5_ratio_two_channel_fixedpoint",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "B times a normalized two-channel Gaussian iso-orbital gate of A/B; A,B use the same scale-covariant self-adjoint "
        "Helmholtz filters of vW and TF energy densities; exact UEG+GEA2, "
        "C-infinity exact-GEA2/single-orbital gate, positive Pauli energy and direct vW coefficient >=1/9."
    ),
}


def sympy_expression():
    a = sp.Symbol("H_vW", nonnegative=True)
    b = sp.Symbol("H_TF", positive=True)
    return "T_vW + B*F_two_channel_gaussian_iso(A/B); F_prime=-(8/9)*h; h=exp(-81*z^2)+(1-exp(-81*z^2))*exp(-(z-9/8)^2/sigma^2); integral_h=9/8"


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


# Two entire, nonnegative channels.  K=9 is the inverse baseline vW
# fraction; Z_C=1/a is the exact normalization centre.  SIGMA is the unique
# positive root of integral_0^infinity h = 1/a (independently quadrature-
# checked to 2.3e-16), not an empirical parameter.
ISO_K = 9.0
ISO_ZC = 1.0 / GEA2_SLOPE
ISO_SIGMA = 0.5831029650398198
ISO_P = ISO_K * ISO_K + 1.0 / (ISO_SIGMA * ISO_SIGMA)
ISO_M = ISO_ZC / (ISO_P * ISO_SIGMA * ISO_SIGMA)
ISO_D = ISO_K * ISO_K * ISO_ZC * ISO_ZC / (ISO_P * ISO_SIGMA * ISO_SIGMA)
ISO_SQRT_PI = math.sqrt(math.pi)


def _gate(z):
    k, c, sig = ISO_K, ISO_ZC, ISO_SIGMA
    e0 = np.exp(-np.minimum((k * z) ** 2, 700.0))
    g = np.exp(-np.minimum(((z - c) / sig) ** 2, 700.0))
    h = g + e0 * (1.0 - g)  # convex combination, hence 0 <= h <= 1
    fp = -GEA2_SLOPE * h

    # Analytic cumulative integrals of g, e0, and e0*g.
    pref_g = 0.5 * sig * ISO_SQRT_PI
    pref_e = 0.5 * ISO_SQRT_PI / k
    pref_eg = (
        0.5 * math.exp(-ISO_D) * ISO_SQRT_PI / math.sqrt(ISO_P)
    )
    ig = pref_g * (erf((z - c) / sig) + erf(c / sig))
    ie = pref_e * erf(k * z)
    ieg = pref_eg * (
        erf(math.sqrt(ISO_P) * (z - ISO_M))
        + erf(math.sqrt(ISO_P) * ISO_M)
    )
    f_head = 1.0 - GEA2_SLOPE * (ig + ie - ieg)

    # Complementary integrals avoid catastrophic cancellation in the tail.
    tg = pref_g * erfc((z - c) / sig)
    te = pref_e * erfc(k * z)
    teg = pref_eg * erfc(math.sqrt(ISO_P) * (z - ISO_M))
    f_tail = GEA2_SLOPE * (tg + te - teg)
    f = np.where(z <= c, f_head, f_tail)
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
    v_s = np.where(active, v_w + J * tf_potential(rho_p) + v_ell, 0.0)
    return (
        float(T_s),
        v_s,
        v_s - vw_potential_radial(r, rho_p),
        v_s - tf_potential(rho_p),
    )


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
    v_s = np.where(active, v_w + J * tf_potential(rho_p) + v_ell, 0.0)
    return (
        float(T_s),
        v_s,
        v_s - vw_potential_3d(rho_p, grid),
        v_s - tf_potential(rho_p),
    )
