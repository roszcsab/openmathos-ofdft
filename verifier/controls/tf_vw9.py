#!/usr/bin/env python3
"""Control candidate: T_s = T_TF + (1/9) T_vW in 3D.

This is the Gate-1 baseline functional.  It is semilocal, has no empirical
parameters, and does not claim a globally nonnegative Pauli potential.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline

from verifier.operators import grid3d_grad, grid3d_integrate, grid3d_laplacian
from verifier.schema import vw_potential_3d

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3

METADATA = {
    "name": "tf_vw9_control",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "is_baseline_control": True,
    "description": "3D Thomas-Fermi plus one-ninth von Weizsacker (GEA2 baseline)",
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) + g2 / (72 * rho))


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

    # Interpolate u = ln(rho).  This is stable in the exponentially small
    # atomic tail (no 0/0 in the von Weizsacker potential) and still resolves
    # the linear Kato cusp near the nucleus.  With u'=rho'/rho:
    #   v_vW = -u'^2/8 - u''/4 - u'/(2r).
    active = rho_pos > 1.0e-300
    rho_fit = np.where(active, rho_pos, 1.0e-300)
    u = np.log(rho_fit)
    spline = CubicSpline(r, u, bc_type="not-a-knot")
    u_r = spline.derivative(1)(r)
    u_rr = spline.derivative(2)(r)
    tau_vw_density = np.where(
        active, rho_pos * u_r * u_r / 8.0, 0.0
    )
    v_vw = np.where(
        active,
        -0.125 * u_r * u_r - 0.25 * u_rr - 0.5 * u_r / r,
        0.0,
    )

    volume_integrand = 4.0 * math.pi * r * r
    t_tf = TF_C3 * _radial_integral(volume_integrand * rho_pos ** (5.0 / 3.0), r)
    t_vw = _radial_integral(volume_integrand * tau_vw_density, r)
    t_s = t_tf + t_vw / 9.0

    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_tf_excess = v_vw / 9.0
    v_s = v_tf + v_tf_excess
    v_p = v_s - v_vw
    return float(t_s), vs_array(v_s), vs_array(v_p), vs_array(v_tf_excess)


def vs_array(a: np.ndarray) -> np.ndarray:
    return np.asarray(a, dtype=float)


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
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid)
    t_tf = grid3d_integrate(TF_C3 * rho_pos ** (5.0 / 3.0), grid)
    t_s = t_tf + t_vw / 9.0

    if periodic:
        psi_active = psi > 1.0e-15
        psi_safe = np.where(psi_active, psi, 1.0)
        v_vw = np.where(psi_active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_pos, grid)

    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_tf_excess = v_vw / 9.0
    v_s = v_tf + v_tf_excess
    v_p = v_s - v_vw
    return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_p, dtype=float), np.asarray(v_tf_excess, dtype=float)
