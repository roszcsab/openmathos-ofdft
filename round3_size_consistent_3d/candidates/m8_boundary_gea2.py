#!/usr/bin/env python3
"""m8 Track-D2 boundary candidate: exact-GEA2 functional T_s = T_TF + (1/9) T_vW.

This is the canonical functional at the boundary of Theorem D2a: it satisfies
exact 3D coordinate scaling, exact UEG/TF limit, exact GEA2 (C_TF + 5/27 C_TF p),
and 21-Bohr size consistency, but it cannot have globally nonnegative Pauli
potential (physical or schema) because sharp extrema force
  v_P^phys(0) = v_TF + (2/9) lap(rho)/rho -> -infinity at sharp maxima,
  v_s - v_TF(0) = -(1/36) lap(rho)/rho -> -infinity at sharp minima.
3D discretization uses the exact self-adjoint psi = sqrt(rho) form
  T_vW = (1/2) dV <psi, (-Lap) psi>,   v_vW = (-Lap psi)/(2 psi),
with spectral FFT Laplacian on periodic grids and the exact transpose of the
4th-order finite-difference operator on non-periodic grids.
Radial Gate-1 discretization uses the standard cubic-spline ln(rho) continuum
Euler derivative (same convention as the control baseline) to avoid boundary
flux artefacts in the 300-point logarithmic radial SCF.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi ** 2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3

METADATA = {
    "name": "m8_boundary_gea2",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": (
        "D2 boundary candidate: exact GEA2 TF+vW/9 with self-adjoint psi "
        "vW discretization; violates global vP positivity at sharp extrema "
        "as proved in Theorem D2a"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi ** 2) ** sp.Rational(2, 3)
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) + g2 / (72 * rho))


def _radial_weights(r: np.ndarray) -> np.ndarray:
    r = np.asarray(r, dtype=float)
    dlog = np.diff(np.log(r))
    if r.size >= 2 and np.all(r > 0.0) and np.all(dlog > 0.0) and np.allclose(
        dlog, dlog[0], rtol=1.0e-10, atol=1.0e-14
    ):
        dr = r * float(dlog[0])
        dr[0] *= 0.5
        dr[-1] *= 0.5
        return 4.0 * math.pi * r * r * dr
    w = np.empty_like(r)
    w[0] = 0.5 * (r[1] - r[0])
    w[-1] = 0.5 * (r[-1] - r[-2])
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    return 4.0 * math.pi * r * r * w


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    W = _radial_weights(r)
    rho_pos = np.maximum(rho, 0.0)
    active = rho_pos > 1.0e-300
    rho_fit = np.where(active, rho_pos, 1.0e-300)
    u = np.log(rho_fit)
    spline = CubicSpline(r, u, bc_type="not-a-knot")
    u_r = spline.derivative(1)(r)
    u_rr = spline.derivative(2)(r)
    tau_vw = np.where(active, rho_pos * u_r * u_r / 8.0, 0.0)
    v_vw = np.where(
        active,
        -0.25 * (u_rr + u_r * u_r + 2.0 * u_r / r) + 0.125 * u_r * u_r,
        0.0,
    )
    t_tf = TF_C3 * float(np.sum(W * rho_pos ** (5.0 / 3.0)))
    t_vw = float(np.sum(W * tau_vw))
    t_s = t_tf + t_vw / 9.0
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_p = v_vw / 9.0
    v_s = v_tf + v_p
    return float(t_s), v_s, v_p


_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    return correlate1d(values, _C4 / h, axis=axis, mode="constant", cval=0.0)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    dV = spacing[0] * spacing[1] * spacing[2]
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_pos)
    if periodic:
        shape = rho.shape
        k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
        kx = k[0].reshape(-1, 1, 1)
        ky = k[1].reshape(1, -1, 1)
        kz = k[2].reshape(1, 1, -1)
        lap_psi = np.fft.ifftn(-(kx * kx + ky * ky + kz * kz) * np.fft.fftn(psi)).real
        Apsi = -lap_psi
    else:
        p = psi
        D2 = (
            _d_axis(_d_axis(p, spacing[0], 0), spacing[0], 0)
            + _d_axis(_d_axis(p, spacing[1], 1), spacing[1], 1)
            + _d_axis(_d_axis(p, spacing[2], 2), spacing[2], 2)
        )
        Apsi = -D2
    safe = np.where(psi > 0.0, psi, 1.0)
    v_vw = np.where(psi > 0.0, Apsi / (2.0 * safe), 0.0)
    t_tf = TF_C3 * float(np.sum(rho_pos ** (5.0 / 3.0))) * dV
    t_vw = 0.5 * float(np.sum(psi * Apsi)) * dV
    t_s = t_tf + t_vw / 9.0
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_p = v_vw / 9.0
    v_s = v_tf + v_p
    return float(t_s), v_s, v_p
