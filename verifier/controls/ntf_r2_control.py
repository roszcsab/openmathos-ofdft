#!/usr/bin/env python3
"""Negative control: Round-2 particle-number-gated NTF functional.

The Round-2 functional is
    T_s[rho] = T_vW[rho] + a(N[rho]) T_TF[rho],
with the same C^1 shell coefficient a(N) and the same global N[rho] gating as
round2_nonlocal_sos/ntf_r2.py.  The mandatory verifier interface is 3D, so the
same structural form and gating are expressed with the exact 3D TF constant.
This control must fail Gate 0 on size consistency and must never reach Gate 1.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
DELTA = math.pi / 2.0**1.5 - 1.0
BRIDGE_K = 3.0 * math.pi / (4.0 * (math.pi - 2.0 * math.sqrt(2.0)))

METADATA = {
    "name": "ntf_r2_control",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": "Round-2 NTF form T_vW + a(N) T_TF with global particle-number gating",
}


def coefficient(N: float) -> float:
    if N <= 2.0:
        return 0.0
    b = 1.0 - math.pi / N**1.5
    if N < 3.0:
        return b + DELTA * (3.0 - N) ** BRIDGE_K
    return b


def coefficient_derivative(N: float) -> float:
    if N <= 2.0:
        return 0.0
    bp = 1.5 * math.pi / N**2.5
    if N < 3.0:
        return bp - DELTA * BRIDGE_K * (3.0 - N) ** (BRIDGE_K - 1.0)
    return bp


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    N = sp.Symbol("N", positive=True)
    a = sp.Function("a")(N)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return g2 / (8 * rho) + a * c3 * rho ** sp.Rational(5, 3)


def _radial_integral(y: np.ndarray, r: np.ndarray) -> float:
    return float(np.trapezoid(y, r))


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_pos = np.maximum(rho, 0.0)
    active = rho_pos > 1.0e-300
    rho_fit = np.where(active, rho_pos, 1.0e-300)
    u = np.log(rho_fit)
    spline = CubicSpline(r, u, bc_type="not-a-knot")
    u_r = spline.derivative(1)(r)
    u_rr = spline.derivative(2)(r)
    tau_vw_density = np.where(active, rho_pos * u_r * u_r / 8.0, 0.0)
    v_vw = np.where(
        active,
        -0.125 * u_r * u_r - 0.25 * u_rr - 0.5 * u_r / r,
        0.0,
    )
    vol = 4.0 * math.pi * r * r
    N = _radial_integral(vol * rho_pos, r)
    a = coefficient(N)
    ap = coefficient_derivative(N)
    t_vw = _radial_integral(vol * tau_vw_density, r)
    t_tf = TF_C3 * _radial_integral(vol * rho_pos ** (5.0 / 3.0), r)
    t_s = t_vw + a * t_tf
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_s = v_vw + a * v_tf + ap * t_tf
    v_p = v_s - v_vw
    v_tf_excess = v_s - v_tf
    return float(t_s), np.asarray(v_s, float), np.asarray(v_p, float), np.asarray(v_tf_excess, float)


def _axis_derivative_fft(values: np.ndarray, spacing: tuple[float, float, float]):
    shape = values.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    hat = np.fft.fftn(values)
    grads = []
    for axis in range(3):
        shape_k = [1, 1, 1]
        shape_k[axis] = shape[axis]
        kk = k[axis].reshape(shape_k)
        grads.append(np.fft.ifftn(1j * kk * hat).real)
    return tuple(grads)


def _divergence_fft(flux: tuple[np.ndarray, ...], spacing) -> np.ndarray:
    shape = flux[0].shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    total = np.zeros(shape, dtype=float)
    for axis in range(3):
        shape_k = [1, 1, 1]
        shape_k[axis] = shape[axis]
        kk = k[axis].reshape(shape_k)
        total += np.fft.ifftn(1j * kk * np.fft.fftn(flux[axis])).real
    return total


_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    return correlate1d(values, _C4 / h, axis=axis, mode="constant", cval=0.0)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    if spacing[0] <= 0 or spacing[1] <= 0 or spacing[2] <= 0:
        raise ValueError("grid spacing must be positive")
    dV = spacing[0] * spacing[1] * spacing[2]
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho, 0.0)
    rho_max = float(np.max(rho_pos))
    # Ignore only the numerically empty compact-support skirt where dividing
    # finite-difference derivatives by an exponentially tiny density amplifies
    # roundoff without changing any energy integral at the reported tolerance.
    active = rho_pos > 1.0e-8 * rho_max if rho_max > 0.0 else np.zeros_like(rho_pos, dtype=bool)
    safe = np.where(active, rho_pos, 1.0)

    if periodic:
        gx, gy, gz = _axis_derivative_fft(rho_pos, spacing)
        q = gx * gx + gy * gy + gz * gz
        flux = (
            np.where(active, gx / safe, 0.0),
            np.where(active, gy / safe, 0.0),
            np.where(active, gz / safe, 0.0),
        )
        div_flux = _divergence_fft(flux, spacing)
        v_vw = np.where(active, -0.25 * div_flux - 0.125 * q / (safe * safe), 0.0)
        q = np.where(active, q, 0.0)
    else:
        gx = _d_axis(rho_pos, spacing[0], 0)
        gy = _d_axis(rho_pos, spacing[1], 1)
        gz = _d_axis(rho_pos, spacing[2], 2)
        dxx = _d_axis(gx, spacing[0], 0)
        dyy = _d_axis(gy, spacing[1], 1)
        dzz = _d_axis(gz, spacing[2], 2)
        q = gx * gx + gy * gy + gz * gz
        lap = dxx + dyy + dzz
        v_vw = np.where(active, q / (8.0 * safe * safe) - lap / (4.0 * safe), 0.0)
        q = np.where(active, q, 0.0)

    N = float(np.sum(rho_pos)) * dV
    a = coefficient(N)
    ap = coefficient_derivative(N)
    t_vw = 0.125 * float(np.sum(np.where(active, q / safe, 0.0))) * dV
    t_tf = TF_C3 * float(np.sum(rho_pos ** (5.0 / 3.0))) * dV
    t_s = t_vw + a * t_tf
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_s = v_vw + a * v_tf + ap * t_tf
    v_p = v_s - v_vw
    v_tf_excess = v_s - v_tf
    return float(t_s), v_s, v_p, v_tf_excess
