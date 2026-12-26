#!/usr/bin/env python3
"""m8 Track-D2 second boundary witness: GEA4-truncated laplacian MGGA.

T_s = T_vW + int rho^(5/3) G(p,q),
G(p,q) = C_TF + c1 p + (1/2) G_qq q^2,
p = |grad rho|^2/(4 c rho^(8/3)), q = lap(rho)/(4 c rho^(5/3)), c=(3pi^2)^(2/3),
c1 = -4c/9 (exact GEA2), G_qq = 32 c^2 a4 with
a4 = 1/(180 * 3^(5/3) * pi^(4/3)) from the 3D Lindhard expansion.
It satisfies exact scaling, UEG/TF, GEA2, GEA4, and 21-Bohr size consistency,
but by Theorem D2a G_qq != 0 forces v_P -> -infinity at symmetric inflection
points with large lap^2 rho.  Gate-0 symbolic derivative is exact in the
discrete spectral/FD functional.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d

C3D = (3.0 * math.pi ** 2) ** (2.0 / 3.0)
TF_C3 = 0.3 * C3D
TF_V = (5.0 / 3.0) * TF_C3
C1 = -4.0 * C3D / 9.0
A4 = 1.0 / (180.0 * 3.0 ** (5.0 / 3.0) * math.pi ** (4.0 / 3.0))
GQQ = 32.0 * C3D ** 2 * A4

METADATA = {
    "name": "m8_boundary_quartic",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": (
        "D2a quartic MGGA boundary witness: exact UEG/GEA2/GEA4 with "
        "G_qq(0,0)=32 c^2 a4 != 0; provably negative v_P at sharp inflection"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    lap = sp.Symbol("lap_rho", real=True)
    c = (3 * sp.pi ** 2) ** sp.Rational(2, 3)
    p = g2 / (4 * c * rho ** sp.Rational(8, 3))
    q = lap / (4 * c * rho ** sp.Rational(5, 3))
    G = sp.Rational(3, 10) * c + (-4 * c / 9) * p + sp.Rational(1, 2) * (
        32 * c ** 2 * sp.Rational(1, 1) / (180 * 3 ** sp.Rational(5, 3) * sp.pi ** sp.Rational(4, 3))
    ) * q ** 2
    return sp.simplify((c / 2) * p + G)  # T_s/rho^(5/3) = T_vW density + G


def _radial_weights(r):
    r = np.asarray(r, dtype=float)
    dlog = np.diff(np.log(r))
    if r.size >= 2 and np.all(r > 0.0) and np.all(dlog > 0.0) and np.allclose(
        dlog, dlog[0], rtol=1e-10, atol=1e-14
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
    W = _radial_weights(r)
    rp = np.maximum(rho, 1e-300)
    u = np.log(rp)
    sp_u = CubicSpline(r, u, bc_type="not-a-knot")
    ur = sp_u.derivative(1)(r)
    urr = sp_u.derivative(2)(r)
    tau_vw = rp * ur * ur / 8.0
    T_vw = float(np.sum(W * tau_vw))
    v_vw = -0.25 * (urr + ur * ur + 2.0 * ur / r) + 0.125 * ur * ur
    p = ur * ur / (4.0 * C3D * rp ** (2.0 / 3.0))
    laprel = urr + ur * ur + 2.0 * ur / r
    q = laprel / (4.0 * C3D * rp ** (2.0 / 3.0))
    # numerical safety in extreme SCF trial tails: the quartic term is only
    # used at moderate reduced laplacian; clamp to avoid float overflow.
    p = np.clip(p, 0.0, 1.0e16)
    q = np.clip(q, -1.0e8, 1.0e8)
    G = TF_C3 + C1 * p + 0.5 * GQQ * q * q
    T_P = float(np.sum(W * rp ** (5.0 / 3.0) * G))
    Gq = GQQ * q
    local = rp ** (2.0 / 3.0) * ((5.0 / 3.0) * G - (8.0 / 3.0) * p * C1 - (5.0 / 3.0) * q * Gq)
    flux = C1 * ur / (2.0 * C3D)
    sp_f = CubicSpline(r, flux, bc_type="not-a-knot")
    div_flux = sp_f.derivative(1)(r) + 2.0 * flux / r
    sp_g = CubicSpline(r, Gq, bc_type="not-a-knot")
    lap_Gq = sp_g.derivative(2)(r) + 2.0 * sp_g.derivative(1)(r) / r
    v_P = local - div_flux + lap_Gq / (4.0 * C3D)
    T_s = T_vw + T_P
    v_s = v_vw + v_P
    return float(T_s), v_s, v_P


_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(v, h, axis):
    return correlate1d(v, _C4 / h, axis=axis, mode="constant", cval=0.0)


def _spec_grad(f, spacing):
    shape = f.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    hat = np.fft.fftn(f)
    out = []
    for ax in range(3):
        kk = k[ax].reshape([-1 if i == ax else 1 for i in range(3)])
        out.append(np.fft.ifftn(1j * kk * hat).real)
    return out


def _spec_lap(f, spacing):
    shape = f.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    kx = k[0].reshape(-1, 1, 1)
    ky = k[1].reshape(1, -1, 1)
    kz = k[2].reshape(1, 1, -1)
    return np.fft.ifftn(-(kx * kx + ky * ky + kz * kz) * np.fft.fftn(f)).real


def _spec_div(v, spacing):
    shape = v[0].shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    total = np.zeros(shape, dtype=float)
    for ax in range(3):
        kk = k[ax].reshape([-1 if i == ax else 1 for i in range(3)])
        total += np.fft.ifftn(1j * kk * np.fft.fftn(v[ax])).real
    return total


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    dV = spacing[0] * spacing[1] * spacing[2]
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho, 0.0)
    rho_max = float(np.max(rho_pos)) if rho_pos.size else 0.0
    # Keep tiny far-tail points from overflowing q^2/rho divisions; the Gate-0
    # periodic test densities are strictly positive and unaffected.
    active = rho_pos > 1.0e-14 * rho_max if rho_max > 0.0 else np.zeros_like(rho_pos, dtype=bool)
    psi = np.sqrt(np.where(active, rho_pos, 0.0))
    safe = np.where(active, rho_pos, 1.0)
    if periodic:
        lap_psi = _spec_lap(psi, spacing)
        Apsi = -lap_psi
        g = _spec_grad(rho_pos, spacing)
        lap_rho = _spec_lap(rho_pos, spacing)
    else:
        psi_d = psi
        D2psi = (
            _d_axis(_d_axis(psi_d, spacing[0], 0), spacing[0], 0)
            + _d_axis(_d_axis(psi_d, spacing[1], 1), spacing[1], 1)
            + _d_axis(_d_axis(psi_d, spacing[2], 2), spacing[2], 2)
        )
        Apsi = -D2psi
        g = [
            _d_axis(rho_pos, spacing[0], 0),
            _d_axis(rho_pos, spacing[1], 1),
            _d_axis(rho_pos, spacing[2], 2),
        ]
        lap_rho = (
            _d_axis(g[0], spacing[0], 0)
            + _d_axis(g[1], spacing[1], 1)
            + _d_axis(g[2], spacing[2], 2)
        )
    v_vw = np.where(psi > 0.0, Apsi / (2.0 * np.where(psi > 0.0, psi, 1.0)), 0.0)
    g2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2]
    p = np.where(active, g2 / (4.0 * C3D * safe ** (8.0 / 3.0)), 0.0)
    q = np.where(active, lap_rho / (4.0 * C3D * safe ** (5.0 / 3.0)), 0.0)
    G = TF_C3 + C1 * p + 0.5 * GQQ * q * q
    t_tf = TF_C3 * float(np.sum(safe ** (5.0 / 3.0) * active)) * dV
    t_vw = 0.5 * float(np.sum(psi * Apsi)) * dV
    t_p = float(np.sum(np.where(active, safe ** (5.0 / 3.0) * G, 0.0))) * dV
    Gq = np.where(active, GQQ * q, 0.0)
    local = np.where(
        active,
        safe ** (2.0 / 3.0)
        * ((5.0 / 3.0) * G - (8.0 / 3.0) * p * C1 - (5.0 / 3.0) * q * Gq),
        0.0,
    )
    w = np.where(active, C1 / (2.0 * C3D * safe), 0.0)
    wg = [w * g[0], w * g[1], w * g[2]]
    if periodic:
        div_wg = _spec_div(wg, spacing)
        lap_Gq = _spec_lap(Gq, spacing)
    else:
        div_wg = (
            _d_axis(wg[0], spacing[0], 0)
            + _d_axis(wg[1], spacing[1], 1)
            + _d_axis(wg[2], spacing[2], 2)
        )
        lap_Gq = (
            _d_axis(_d_axis(Gq, spacing[0], 0), spacing[0], 0)
            + _d_axis(_d_axis(Gq, spacing[1], 1), spacing[1], 1)
            + _d_axis(_d_axis(Gq, spacing[2], 2), spacing[2], 2)
        )
    v_p_phys = local - div_wg + lap_Gq / (4.0 * C3D)
    # T_s = T_vW + T_P ; schema v_P = v_s - v_TF = v_P_phys + v_vW - v_TF
    t_s = t_vw + t_p
    v_tf = TF_V * np.where(active, safe ** (2.0 / 3.0), 0.0)
    v_s = v_vw + v_p_phys
    v_p_schema = v_s - v_tf
    # note: t_p already contains the T_TF part via G(0,0)=C_TF
    return float(t_s), v_s, v_p_schema
