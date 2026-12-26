#!/usr/bin/env python3
"""m7: 3D size-consistent semilocal GEA2 KEDF with exact spectral/vW discretization.

T_s[rho] = T_TF[rho] + (1/9) T_vW[rho]
T_vW = 1/2 int |grad psi|^2, psi = sqrt(rho), so T_vW = -1/2 int psi Lap(psi)
On periodic grids the Laplacian is the exact spectral operator; on non-periodic
grids a local 4th-order finite-difference gradient with its exact transpose is
used, preserving strict finite-stencil additivity and exact discrete derivatives.
"""
from __future__ import annotations
import math
import numpy as np
import sympy as sp
from scipy.ndimage import correlate1d
from scipy.interpolate import CubicSpline

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3

METADATA = {
    "name": "m7_gea2psi",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": ("3D size-consistent semilocal GEA2 (TF + one-ninth vW) with exact "
                    "spectral psi=sqrt(rho) discretization on periodic grids and local "
                    "4th-order finite-difference exact-adjoint vW on non-periodic grids."),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) + g2 / (72 * rho))


# ------------------------- 1D radial evaluator -------------------------
_GRID_CACHE = {}


def _grid_ops_radial(r):
    r = np.asarray(r, dtype=float)
    key = (r.size, float(r[0]), float(r[-1]))
    ops = _GRID_CACHE.get(key)
    if ops is not None:
        return ops
    n = r.size
    dlog = np.diff(np.log(r))
    if n >= 2 and np.all(dlog > 0) and np.allclose(dlog, dlog[0], rtol=1e-10, atol=1e-14):
        dr = r * float(dlog[0]); dr[0] *= 0.5; dr[-1] *= 0.5
        W = 4.0 * math.pi * r * r * dr
    else:
        w = np.empty_like(r)
        w[0] = 0.5 * (r[1] - r[0]); w[-1] = 0.5 * (r[-1] - r[-2])
        w[1:-1] = 0.5 * (r[2:] - r[:-2])
        W = 4.0 * math.pi * r * r * w
    cs = CubicSpline(r, np.eye(n), axis=0, bc_type="not-a-knot")
    S1 = cs.derivative(1)(r)
    S2 = cs.derivative(2)(r)
    ops = (W, S1, S2)
    _GRID_CACHE[key] = ops
    return ops


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    rho_pos = np.maximum(rho, 0.0)
    active = rho_pos > 1e-300
    rf = np.where(active, rho_pos, 1e-300)
    u = np.log(rf)
    spu = CubicSpline(r, u, bc_type="not-a-knot")
    g = spu.derivative(1)(r)
    urr = spu.derivative(2)(r)
    rho23 = rf ** (2.0 / 3.0)
    vol = 4.0 * math.pi * r * r
    t_tf = TF_C3 * float(np.trapezoid(vol * rf ** (5.0 / 3.0), r))
    t_vw = float(np.trapezoid(vol * rf * g * g / 8.0, r))
    T = t_tf + t_vw / 9.0
    v_s = TF_V * rho23 + (1.0 / 9.0) * (-0.125 * g * g - 0.25 * urr - 0.5 * g / r)
    v_s = np.where(active, v_s, 0.0)
    v_tf = TF_V * rho23
    v_tf = np.where(active, v_tf, 0.0)
    v_p = v_s - v_tf
    return float(T), v_s, v_p


# ------------------------- 3D grid evaluator -------------------------
_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(values, h, axis):
    return correlate1d(values, _C4 / h, axis=axis, mode="constant", cval=0.0)


def _dt_axis(values, h, axis):
    # Transpose of _d_axis (correlation with reversed kernel, zero boundary).
    return correlate1d(values, (_C4[::-1]) / h, axis=axis, mode="constant", cval=0.0)


def _fft_k2(shape, spacing):
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    KX, KY, KZ = np.meshgrid(*k, indexing="ij")
    return KX * KX + KY * KY + KZ * KZ


def eval_3d_grid(rho, grid):
    rho = np.asarray(rho, dtype=float)
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    if min(spacing) <= 0.0:
        raise ValueError("grid spacing must be positive")
    dV = spacing[0] * spacing[1] * spacing[2]
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho, 0.0)
    active = rho_pos > 0.0
    psi = np.sqrt(rho_pos)
    # TF energy and potential
    t_tf = TF_C3 * float(np.sum(rho_pos ** (5.0 / 3.0))) * dV
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    # vW term: T_vW = 1/2 dV sum (G psi)^2
    if periodic:
        k2 = _fft_k2(rho.shape, spacing)
        psih = np.fft.fftn(psi)
        m_lap_psi = np.fft.ifftn(k2 * psih).real   # -Lap psi
        t_vw = 0.5 * float(np.sum(psi * m_lap_psi)) * dV
        v_vw = np.where(active, m_lap_psi / (2.0 * psi), 0.0)
    else:
        gx = _d_axis(psi, spacing[0], 0)
        gy = _d_axis(psi, spacing[1], 1)
        gz = _d_axis(psi, spacing[2], 2)
        t_vw = 0.5 * float(np.sum(gx * gx + gy * gy + gz * gz)) * dV
        # exact transpose: G^T G psi = sum_a D_a^T (D_a psi)
        lap_psi = (
            _dt_axis(gx, spacing[0], 0)
            + _dt_axis(gy, spacing[1], 1)
            + _dt_axis(gz, spacing[2], 2)
        )
        v_vw = np.where(active, lap_psi / (2.0 * psi), 0.0)
    t_s = t_tf + t_vw / 9.0
    v_s = v_tf + v_vw / 9.0
    v_p = v_s - v_tf
    return float(t_s), v_s, v_p
