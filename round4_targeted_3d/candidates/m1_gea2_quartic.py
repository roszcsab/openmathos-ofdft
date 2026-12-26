#!/usr/bin/env python3
"""m1: smooth quartic iso-orbital gate with an exact-GEA2 endpoint.

Let a=S(tau_vW), b=S(tau_TF), eta=a/(b+eps), y=eta/eta_c, and
    g(y) = 1/(1+y^4),       eta_c = 10/9.
The kinetic functional is
    T_s = integral [(1-(8/9)g) tau_vW + g tau_TF] d^3r.
At g=1 it is the exact GEA2 endpoint TF+vW/9; at g=0 it is the exact
single-orbital endpoint vW.  The even algebraic gate is C-infinity, has
g(0)=1 and vanishes at large reduced gradient.  Quartic is the largest even
power for which |dg/deta| remains below one, so the old bounded
slope mechanism is retained without the smoothed absolute-value switch.

S is the original compact normalized Gaussian average.  All radial and 3D
differentiation and integration, including exact adjoints, is imported from
verifier.operators.  There are no fitted parameters.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.ndimage import convolve1d

from verifier.operators import (
    grid3d_div,
    grid3d_grad,
    grid3d_integrate,
    radial_grad,
    radial_grad_adjoint,
    radial_integrate,
    radial_laplacian,
    radial_weights,
)

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
SIGMA_CELLS = 12.0
RADIUS_CELLS = 36
ETA_C = 10.0 / 9.0
EPS_RAD = 1.0e-30
EPS_DEN = 1.0e-300
RADIAL_SIGMA_BOHR = 3.0
RADIAL_CUTOFF_BOHR = 9.0

METADATA = {
    "name": "m1_gea2_quartic_iso",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "description": (
        "C-infinity quartic iso-orbital gate interpolating exact vW and "
        "TF+vW/9 endpoints; finite-range smoothing and standardized adjoints"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    eta = sp.Symbol("bar_eta", nonnegative=True)
    tau_vw = sp.Symbol("tau_vw", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    g = 1 / (1 + (eta / sp.Rational(10, 9)) ** 4)
    return sp.expand((1 - sp.Rational(8, 9) * g) * tau_vw
                     + g * c3 * rho ** sp.Rational(5, 3))


def _gate_and_deriv(eta: np.ndarray):
    eta = np.maximum(np.asarray(eta, dtype=float), 0.0)
    y = eta / ETA_C
    low = y <= 1.0
    yl = np.where(low, y, 1.0)
    yh = np.where(low, 1.0, y)
    t = yh ** -4
    g_low = 1.0 / (1.0 + yl ** 4)
    g_high = t / (1.0 + t)
    gp_low = -4.0 * yl ** 3 / (ETA_C * (1.0 + yl ** 4) ** 2)
    gp_high = -4.0 * t / (ETA_C * yh * (1.0 + t) ** 2)
    return np.where(low, g_low, g_high), np.where(low, gp_low, gp_high)


_K3_CACHE: dict[int, np.ndarray] = {}


def _kernel_1d() -> np.ndarray:
    k = _K3_CACHE.get(RADIUS_CELLS)
    if k is None:
        x = np.arange(-RADIUS_CELLS, RADIUS_CELLS + 1, dtype=float)
        k = np.exp(-0.5 * (x / SIGMA_CELLS) ** 2)
        k /= k.sum()
        _K3_CACHE[RADIUS_CELLS] = k
    return k


def _smooth_nd(v: np.ndarray, periodic: bool) -> np.ndarray:
    k = _kernel_1d()
    mode = "wrap" if periodic else "constant"
    out = convolve1d(v, k, axis=0, mode=mode, cval=0.0)
    out = convolve1d(out, k, axis=1, mode=mode, cval=0.0)
    return convolve1d(out, k, axis=2, mode=mode, cval=0.0)


_RAD_K_CACHE: dict[tuple[int, float, float], np.ndarray] = {}


def _radial_kernel(r: np.ndarray) -> np.ndarray:
    key = (int(r.size), float(r[0]), float(r[-1]))
    K = _RAD_K_CACHE.get(key)
    if K is None:
        d = r[:, None] - r[None, :]
        K = np.where(np.abs(d) <= RADIAL_CUTOFF_BOHR,
                     np.exp(-0.5 * (d / RADIAL_SIGMA_BOHR) ** 2), 0.0)
        _RAD_K_CACHE[key] = K
    return K


def _radial_smooth(f: np.ndarray, W: np.ndarray, K: np.ndarray, den: np.ndarray):
    return (K @ (W * f)) / den


def _radial_smooth_adjoint(p: np.ndarray, W: np.ndarray, K: np.ndarray,
                           den: np.ndarray):
    return K @ (W * p / den)


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays")
    W = radial_weights(r)
    rho_reg = np.maximum(rho, 0.0) + EPS_RAD
    psi = np.sqrt(rho_reg)
    psi_r = radial_grad(psi, r)
    tau_vw = 0.5 * psi_r * psi_r
    tau_tf = TF_C3 * rho_reg ** (5.0 / 3.0)
    K = _radial_kernel(r)
    den = np.maximum(K @ W, EPS_DEN)
    a_s = _radial_smooth(tau_vw, W, K, den)
    b_s = _radial_smooth(tau_tf, W, K, den)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    f = tau_tf - (8.0 / 9.0) * tau_vw
    h = f * gp / B
    cvw = 1.0 - (8.0 / 9.0) * g + _radial_smooth_adjoint(h, W, K, den)
    ctf = g - _radial_smooth_adjoint(h * eta, W, K, den)
    v_vw = radial_grad_adjoint(cvw * psi_r, r) / (2.0 * psi)
    v_s = v_vw + ctf * TF_V * rho_reg ** (2.0 / 3.0)
    v_tf = TF_V * np.maximum(rho, 0.0) ** (2.0 / 3.0)
    t_s = radial_integrate(tau_vw + g * f, r)
    return t_s, v_s, v_s - v_tf


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    if rho.ndim != 3:
        raise ValueError("rho must be 3D")
    periodic = bool(grid.get("periodic", True))
    rho_p = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(psi > 0.0, psi, 1.0)
    gx, gy, gz = grid3d_grad(psi, grid)
    tau_vw = 0.5 * (gx * gx + gy * gy + gz * gz)
    tau_tf = TF_C3 * rho_p ** (5.0 / 3.0)
    a_s = _smooth_nd(tau_vw, periodic)
    b_s = _smooth_nd(tau_tf, periodic)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    f = tau_tf - (8.0 / 9.0) * tau_vw
    h = f * gp / B
    cvw = 1.0 - (8.0 / 9.0) * g + _smooth_nd(h, periodic)
    ctf = g - _smooth_nd(h * eta, periodic)
    divf = grid3d_div((cvw * gx, cvw * gy, cvw * gz), grid)
    v_s = -divf / (2.0 * psi_safe) + ctf * TF_V * rho_p ** (2.0 / 3.0)
    v_tf = TF_V * rho_p ** (2.0 / 3.0)
    t_s = grid3d_integrate(tau_vw + g * f, grid)
    return t_s, v_s, v_s - v_tf
