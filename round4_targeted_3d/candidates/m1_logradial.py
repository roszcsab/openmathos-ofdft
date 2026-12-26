#!/usr/bin/env python3
"""m1 Round-4 revision: logarithmic radial vW with a smoothed iso-orbital gate.

The continuum functional is unchanged from m4_frac_smooth:
    T_s = integral [tau_vW + g(eta) tau_TF] d^3r,
    eta = S(tau_vW) / (S(tau_TF) + eps),
    g(eta) = (x + sqrt(x^2+delta))/(1+sqrt(1+delta)),
    x = 1 - (eta/eta_c)^q.

The radial repair uses the algebraically identical continuum logarithmic
amplitude tau_vW = rho |grad(log rho)|^2/8 and its exact standardized
W-adjoint.  This avoids taking a one-sided log-grid derivative of sqrt(rho)
at the nuclear boundary and removes the absolute 1e-30 tail-density floor.
All radial and 3D differentiation/integration is from verifier.operators.
The only nonlocal operation is the original normalized, compact Gaussian
average; it is self-adjoint under the standardized quadrature.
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
GATE_Q = 21.0 / 20.0
GATE_DELTA = 1.0e-8
EPS_RAD = 1.0e-300
EPS_DEN = 1.0e-300
RADIAL_SIGMA_BOHR = 3.0
RADIAL_CUTOFF_BOHR = 9.0

METADATA = {
    "name": "m1_logradial_iso",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "description": (
        "m4 finite-range smoothed iso-orbital gate with standardized "
        "operators and an exact-adjoint logarithmic radial vW channel"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    eta = sp.Symbol("bar_eta", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    x = 1 - (eta / sp.Rational(10, 9)) ** sp.Rational(21, 20)
    g = (x + sp.sqrt(x**2 + sp.Rational(1, 100000000))) / (
        1 + sp.sqrt(1 + sp.Rational(1, 100000000))
    )
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) * g)


def _gate_and_deriv(eta: np.ndarray):
    eta = np.maximum(np.asarray(eta, dtype=float), 0.0)
    r = np.minimum(eta, 1.0e100) / ETA_C
    rq = np.minimum(r ** GATE_Q, 1.0e100)
    x = 1.0 - rq
    s = np.sqrt(x * x + GATE_DELTA)
    denom = 1.0 + math.sqrt(1.0 + GATE_DELTA)
    g = np.where(x >= 0.0, (x + s) / denom, GATE_DELTA / (denom * (s - x)))
    dgdx = np.where(x >= 0.0, (1.0 + x / s) / denom,
                    GATE_DELTA / (denom * s * (s - x)))
    dxdeta = -GATE_Q * np.minimum(r, 1.0e100) ** (GATE_Q - 1.0) / ETA_C
    dxdeta = np.where((eta > 0.0) & (eta < 1.0e100), dxdeta, 0.0)
    return g, dgdx * dxdeta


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
    u = np.log(rho_reg)
    q = radial_grad(u, r)
    tau_vw = rho_reg * q * q / 8.0
    tau_tf = TF_C3 * rho_reg ** (5.0 / 3.0)
    K = _radial_kernel(r)
    den = np.maximum(K @ W, EPS_DEN)
    a_s = _radial_smooth(tau_vw, W, K, den)
    b_s = _radial_smooth(tau_tf, W, K, den)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    h = tau_tf * gp / B
    cvw = 1.0 + _radial_smooth_adjoint(h, W, K, den)
    ctf = g - _radial_smooth_adjoint(h * eta, W, K, den)
    v_vw = cvw * q * q / 8.0 + radial_grad_adjoint(
        cvw * rho_reg * q / 4.0, r
    ) / rho_reg
    v_s = v_vw + ctf * TF_V * rho_reg ** (2.0 / 3.0)
    v_tf = TF_V * np.maximum(rho, 0.0) ** (2.0 / 3.0)
    t_s = radial_integrate(tau_vw + g * tau_tf, r)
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
    h = tau_tf * gp / B
    cvw = 1.0 + _smooth_nd(h, periodic)
    ctf = g - _smooth_nd(h * eta, periodic)
    divf = grid3d_div((cvw * gx, cvw * gy, cvw * gz), grid)
    v_s = -divf / (2.0 * psi_safe) + ctf * TF_V * rho_p ** (2.0 / 3.0)
    v_tf = TF_V * rho_p ** (2.0 / 3.0)
    t_s = grid3d_integrate(tau_vw + g * tau_tf, grid)
    return t_s, v_s, v_s - v_tf
