#!/usr/bin/env python3
"""Control reference ceiling: Wang-Teter (1992) nonlocal Lindhard KEDF (WT).

    T_s[rho] = T_TF[rho] + T_vW[rho] + T_NL^WT[rho],
    T_NL^WT[rho] = integral rho(r)^(5/6) (w_WT(rho0) * rho^(5/6))(r) d^3r,

where rho0 = N / V is the cell-average density and the reciprocal-space kernel
w_hat_WT(q; rho0) = (4/5) C_TF [1/F_Lind(q/(2 k_F0)) - 3 eta^2 - 1] matches the
exact 3D UEG Lindhard linear response to all wavevectors q.

IMPORTANT: Because rho0 = N / V depends globally on the cell volume and total
particle number, this functional is NOT size-consistent and MUST FAIL Gate 0 on
the 21-Bohr size-consistency check.  It serves strictly as a bulk periodic
reference ceiling (`reference_data_lpp/wt_bulk_ceiling_ref.json`).
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

from verifier.operators import (
    grid3d_grad,
    grid3d_integrate,
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_integrate,
)
from verifier.schema import (
    TF_C3,
    tf_potential,
    vw_potential_3d,
)

WT_ALPHA = 5.0 / 6.0
WT_PREFACTOR = (5.0 / (9.0 * WT_ALPHA * WT_ALPHA)) * TF_C3  # (4/5) * TF_C3

METADATA = {
    "name": "wt_bulk_ceiling_control",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "is_baseline_control": True,
    "bulk_reference_ceiling_only": True,
    "description": (
        "Wang-Teter (1992) nonlocal Lindhard KEDF at cell-average density rho0=N/V; "
        "non-size-consistent bulk reference ceiling (expected to FAIL Gate 0)"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    rho0 = sp.Symbol("rho0", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    w_wt = sp.Function("w_WT")(rho0)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    return (
        c3 * rho ** sp.Rational(5, 3)
        + g2 / (8 * rho)
        + rho ** sp.Rational(5, 6) * w_wt * rho ** sp.Rational(5, 6)
    )


def _lindhard_G_and_eta_dG(eta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return G(eta) = 1/F_Lind(eta) - 3 eta^2 - 1 and eta * dG/deta."""
    eta_arr = np.asarray(eta, dtype=float)
    G = np.zeros_like(eta_arr)
    eta_dG = np.zeros_like(eta_arr)

    small = eta_arr < 1.0e-4
    near1 = (~small) & (np.abs(eta_arr - 1.0) < 1.0e-7)
    large = eta_arr > 50.0
    mid = (~small) & (~near1) & (~large)

    if np.any(small):
        e = eta_arr[small]
        e2 = e * e
        G[small] = -(8.0 / 3.0) * e2 + (8.0 / 45.0) * (e2 * e2) + (104.0 / 945.0) * (e2**3)
        eta_dG[small] = (
            -(16.0 / 3.0) * e2 + (32.0 / 45.0) * (e2 * e2) + (624.0 / 945.0) * (e2**3)
        )
    if np.any(near1):
        G[near1] = -2.0
        eta_dG[near1] = 0.0
    if np.any(large):
        e = eta_arr[large]
        inv2 = 1.0 / (e * e)
        G[large] = -1.6 - (24.0 / 175.0) * inv2 - (448.0 / 13125.0) * (inv2 * inv2)
        eta_dG[large] = (48.0 / 175.0) * inv2 + (1792.0 / 13125.0) * (inv2 * inv2)
    if np.any(mid):
        e = eta_arr[mid]
        e2 = e * e
        ln_term = np.log(np.abs((1.0 + e) / (1.0 - e)))
        F = 0.5 + ((1.0 - e2) / (4.0 * e)) * ln_term
        dF = (1.0 / (2.0 * e)) - ((1.0 + e2) / (4.0 * e2)) * ln_term
        G[mid] = (1.0 / F) - 3.0 * e2 - 1.0
        eta_dG[mid] = e * (-dF / (F * F) - 6.0 * e)

    return G, eta_dG


def eval_1d_radial(r, rho):
    """Radial fallback (TF + vW); WT is defined on periodic 3D bulk cells."""
    r_arr = np.asarray(r, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    if r_arr.ndim != 1 or rho_arr.shape != r_arr.shape or r_arr.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    rho_pos = np.maximum(rho_arr, 0.0)
    psi = np.sqrt(rho_pos)
    g = radial_grad(psi, r_arr)
    t_s = radial_integrate(TF_C3 * rho_pos ** (5.0 / 3.0) + 0.5 * g * g, r_arr)
    v_tf = tf_potential(rho_pos)
    psi_active = psi > 1.0e-150
    psi_safe = np.where(psi_active, psi, 1.0)
    v_vw = np.where(psi_active, radial_grad_adjoint(g, r_arr) / (2.0 * psi_safe), 0.0)
    v_s = v_tf + v_vw
    return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_tf, dtype=float), np.asarray(v_vw, dtype=float)


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_arr = np.asarray(rho, dtype=float)
    if rho_arr.ndim != 3:
        raise ValueError("rho must be a 3D array")
    shape = tuple(int(n) for n in rho_arr.shape)
    if shape != tuple(grid.get("shape", shape)):
        raise ValueError("rho shape does not match grid['shape']")
    spacing = tuple(float(v) for v in grid["spacing"])
    cell = tuple(float(v) for v in grid["cell"])
    periodic = bool(grid.get("periodic", True))
    V = float(cell[0] * cell[1] * cell[2])

    rho_pos = np.maximum(rho_arr, 0.0)
    psi = np.sqrt(rho_pos)
    gx, gy, gz = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid)
    t_tf = grid3d_integrate(TF_C3 * rho_pos ** (5.0 / 3.0), grid)

    v_tf = tf_potential(rho_pos)
    psi_active = psi > 1.0e-15
    psi_safe = np.where(psi_active, psi, 1.0)
    if periodic:
        v_vw = np.where(psi_active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_pos, grid)

    rho0 = float(np.mean(rho_pos))
    if rho0 <= 1.0e-30:
        t_s = t_tf + t_vw
        v_s = v_tf + v_vw
        return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_tf, dtype=float), np.asarray(v_vw, dtype=float)

    # Reciprocal-space WT kernel with Nyquist modes zeroed to match
    # verifier.operators' skew-symmetric spectral FFT grid (prevents spurious
    # negative-energy checkerboard instabilities at Nyquist frequencies).
    k_f0 = (3.0 * math.pi**2 * rho0) ** (1.0 / 3.0)
    ks = []
    nyq_masks = []
    for n, h in zip(shape, spacing):
        k = 2.0 * math.pi * np.fft.fftfreq(n, d=h)
        nyq = np.zeros(n, dtype=bool)
        if n % 2 == 0:
            k[n // 2] = 0.0
            nyq[n // 2] = True
        ks.append(k)
        nyq_masks.append(nyq)
    k2 = ks[0][:, None, None] ** 2 + ks[1][None, :, None] ** 2 + ks[2][None, None, :] ** 2
    is_nyq = nyq_masks[0][:, None, None] | nyq_masks[1][None, :, None] | nyq_masks[2][None, None, :]
    eta = np.sqrt(k2) / (2.0 * k_f0)
    G, eta_dG = _lindhard_G_and_eta_dG(eta)

    w_hat = np.where(is_nyq, 0.0, WT_PREFACTOR * G)
    w_hat[0, 0, 0] = 0.0

    rho_a = rho_pos ** WT_ALPHA
    rho_a_hat = np.fft.fftn(rho_a)
    conv = np.fft.ifftn(w_hat * rho_a_hat).real
    t_nl = grid3d_integrate(rho_a * conv, grid)

    # Exact functional derivative including global rho0 = (1/V) integral rho:
    # d(w_hat)/d(rho0) = -(WT_PREFACTOR / (3 rho0)) * (eta * dG/deta).
    dw_drho0 = np.where(is_nyq, 0.0, -(WT_PREFACTOR / (3.0 * rho0)) * eta_dG)
    dw_drho0[0, 0, 0] = 0.0
    dconv = np.fft.ifftn(dw_drho0 * rho_a_hat).real
    dtnl_drho0 = grid3d_integrate(rho_a * dconv, grid)

    rho_active = rho_pos > 1.0e-30
    rho_safe = np.where(rho_active, rho_pos, 1.0)
    rho_am1 = np.where(rho_active, rho_safe ** (WT_ALPHA - 1.0), 0.0)
    v_nl = 2.0 * WT_ALPHA * rho_am1 * conv + dtnl_drho0 / V

    t_s = t_tf + t_vw + t_nl
    v_s = v_tf + v_vw + v_nl
    v_p = v_tf + v_nl
    v_tf_excess = v_vw + v_nl
    return float(t_s), np.asarray(v_s, dtype=float), np.asarray(v_p, dtype=float), np.asarray(v_tf_excess, dtype=float)
