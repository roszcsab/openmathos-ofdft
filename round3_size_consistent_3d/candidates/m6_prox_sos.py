#!/usr/bin/env python3
"""m6_prox_sos: 3D size-consistent Moreau-envelope / Prox-SOS KEDF.

Functional
----------
T_s[rho] = T_vW[rho] + T_P[rho], with the pointwise Moreau (proximal) envelope

    T_P(rho) = inf_{u >= 0} [ C_TF u^{5/3} + (w[rho](r)/2) (u - rho)^2 ].

With u = y rho and dimensionless weight W = w rho^{1/3}/C_TF the envelope is

    T_P[rho] = int C_TF rho^{5/3} G(W(s)) d^3r,

    G(W) = min_{0 <= y <= 1} [ y^{5/3} + (W/2)(1-y)^2 ],

whose minimiser satisfies (5/3) y^{2/3} = W(1-y) and, by the envelope theorem,
G'(W) = (1-y)^2/2.  The local scale-covariant weight is parameterised by
z = c/W with c = 25/18 (the coefficient of the exact large-W expansion
G = 1 - c/W + (4/5)(c/W)^2 - ...):

    z(s) = a s exp(2 a s),    a = 40/27,
    s    = |grad rho|^2 / (4 c_k rho^{8/3}) = |grad sqrt(rho)|^2 / (c_k rho^{5/3}),
    c_k  = (3 pi^2)^{2/3}.

This gives G(W) = 1 - a s + O(s^2) at s -> 0: exact UEG limit G(0)=1 and exact
GEA2 (second-order gradient / Lindhard q^2) coefficient 40/27, while z -> inf
(G -> 0) at large s so the Pauli term vanishes in the vacuum and the tail
potential approaches the von Weizsaecker potential.  All constants are fixed
by exact constraints / the Moreau expansion; there are no fitted parameters.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
CK = (3.0 * math.pi**2) ** (2.0 / 3.0)
A0 = 40.0 / 27.0          # exact GEA2 coefficient
CEXP = 2.0                # integer resummation exponent (boundedness)
C_MOREAU = 25.0 / 18.0    # exact Moreau-envelope expansion constant
XLIM = 18.0 / A0          # beyond this s, G(W) < 1e-15: set exactly zero

METADATA = {
    "name": "m6_prox_sos",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": (
        "3D size-consistent Moreau-envelope Prox-SOS KEDF; exact UEG/TF, "
        "GEA2 40/27 coefficient, lambda^2 scaling, local vacuum decoupling "
        "z=a*s*exp(2*a*s), a=40/27, c=25/18; no fitted parameters"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    ck = (3 * sp.pi**2) ** sp.Rational(2, 3)
    s = g2 / (4 * ck * rho ** sp.Rational(8, 3))
    return (
        "ProxSOS[TF]: T_s = (1/8) int |grad rho|^2/rho "
        "+ C_TF int rho^(5/3) G(W(s)) d^3r; "
        "G(W)=min_{0<=y<=1}[y^(5/3)+(W/2)(1-y)^2]; "
        "W = (25/18)/z, z=(40/27)*s*exp((80/27)*s); "
        "s=|grad rho|^2/(4*(3*pi^2)^(2/3)*rho^(8/3))"
    )


# ---------------------------------------------------------------------------
# Moreau envelope G(z) where z = C_MOREAU / W
# ---------------------------------------------------------------------------
def _G_and_dz(z: np.ndarray):
    """Return G(z) and dG/dz for z >= 0 (vectorised Newton on y^(1/3))."""
    z = np.asarray(z, dtype=float)
    small = z < 1.0e-10
    big = z > 1.0e12
    zs = np.where(small | big, 1.0, z)
    w = np.maximum(C_MOREAU / np.maximum(zs, 1.0e-300), 1.0e-300)
    t = np.where(w > 1.0, 1.0 - 1.0 / w, np.sqrt(1.5 / w))
    t = np.clip(t, 1.0e-12, 1.0)
    for _ in range(18):
        f = w * t**3 + (5.0 / 3.0) * t**2 - w
        fp = 3.0 * w * t**2 + (10.0 / 3.0) * t
        d = f / fp
        t = np.clip(t - d, 1.0e-15, 1.0)
        if float(np.max(np.abs(d))) < 1.0e-14:
            break
    y = t**3
    G = y ** (5.0 / 3.0) + 0.5 * w * (1.0 - y) ** 2
    Gp = -(w / (2.0 * zs)) * (1.0 - y) ** 2
    G = np.where(small, 1.0, np.where(big, 0.0, G))
    Gp = np.where(small, -1.0, np.where(big, 0.0, Gp))
    return G, Gp


def _F_and_Fs(s: np.ndarray):
    """F(s)=G(a s exp(2 a s)); Fs = dF/ds."""
    s = np.maximum(np.asarray(s, dtype=float), 0.0)
    big = s > XLIM
    xs = np.where(big, 0.0, s)
    e = np.exp(CEXP * A0 * xs)
    z = A0 * xs * e
    G, Gp = _G_and_dz(z)
    dz = A0 * e * (1.0 + CEXP * A0 * xs)
    F = np.where(big, 0.0, G)
    Fs = np.where(big, 0.0, Gp * dz)
    return F, Fs


# ---------------------------------------------------------------------------
# 1D radial grid: local 4th-order finite differences in x = ln r
# ---------------------------------------------------------------------------
def _radial_weights(r: np.ndarray) -> np.ndarray:
    r = np.asarray(r, dtype=float)
    dlog = np.diff(np.log(r))
    if r.size >= 2 and np.all(dlog > 0.0) and np.allclose(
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


def _uniform_x_fd(n: int, h: float):
    D1 = np.zeros((n, n), dtype=float)
    D2 = np.zeros((n, n), dtype=float)
    c1 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12.0 * h)
    c2 = np.array([-1.0, 16.0, -30.0, 16.0, -1.0]) / (12.0 * h * h)
    for i in range(2, n - 2):
        for k, off in enumerate(range(-2, 3)):
            D1[i, i + off] = c1[k]
            D2[i, i + off] = c2[k]
    w0_1 = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / (12.0 * h)
    w1_1 = np.array([-3.0, -10.0, 18.0, -6.0, 1.0]) / (12.0 * h)
    w0_2 = np.array([35.0, -104.0, 114.0, -56.0, 11.0]) / (12.0 * h * h)
    w1_2 = np.array([11.0, -20.0, 6.0, 4.0, -1.0]) / (12.0 * h * h)
    D1[0, 0:5] = w0_1
    D1[1, 0:5] = w1_1
    D1[n - 1, n - 5 : n] = -w0_1[::-1]
    D1[n - 2, n - 5 : n] = -w1_1[::-1]
    D2[0, 0:5] = w0_2
    D2[1, 0:5] = w1_2
    D2[n - 1, n - 5 : n] = w0_2[::-1]
    D2[n - 2, n - 5 : n] = w1_2[::-1]
    return D1, D2


_XCACHE: dict[tuple[int, float], tuple[np.ndarray, np.ndarray]] = {}


def _get_xmats(n: int, h: float):
    key = (int(n), round(float(h), 14))
    if key not in _XCACHE:
        _XCACHE[key] = _uniform_x_fd(int(n), float(h))
    return _XCACHE[key]


def eval_1d_radial(r, rho):
    """Exact discrete gradient of the hybrid radial discretisation.

    Energy: T_s = T_vW[psi=sqrt(rho)] + int C_TF rho^{5/3} F(s) d^3r
    with local 4-point (x=ln r) finite differences for u=ln rho (s) and psi
    (von Weizsaecker term).  v_s = (1/W) dT/drho is the exact discrete
    derivative on the spherical log-grid quadrature W used by Gate 1.
    """
    r = np.asarray(r, dtype=float)
    rho_in = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho_in.shape != r.shape or r.size < 8:
        raise ValueError("r and rho must be matching 1D arrays")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be increasing and positive")
    rho_pos = np.maximum(rho_in, 0.0)
    W = _radial_weights(r)
    dlog = np.diff(np.log(r))
    h = float(dlog[0]) if np.allclose(dlog, dlog[0], rtol=1e-8, atol=1e-12) else float(np.mean(dlog))
    D1, D2 = _get_xmats(r.size, h)
    x = np.log(r)
    ex = np.exp(-x)
    em2 = ex * ex
    floor = 1.0e-300
    rp = np.maximum(rho_pos, floor)
    u = np.log(rp)
    ux = D1 @ u
    Y = em2 * ux * ux
    s = Y * rp ** (-2.0 / 3.0) / (4.0 * CK)
    F, Fs = _F_and_Fs(s)
    R = rp ** (5.0 / 3.0)
    t_p = TF_C3 * float(np.sum(W * R * F))
    psi = np.sqrt(rho_pos)
    psi_x = D1 @ psi
    pr = ex * psi_x
    t_vw = 0.5 * float(np.sum(W * pr * pr))
    # exact derivative of T_P wrt u = ln rho
    e_rho = TF_C3 * rp ** (2.0 / 3.0) * (
        (5.0 / 3.0) * F - (2.0 / 3.0) * s * Fs
    )
    e_Y = TF_C3 * rp * Fs / (4.0 * CK)
    dTP_du = W * e_rho * rp + D1.T @ (W * e_Y * (2.0 * em2 * ux))
    dTP_drho = dTP_du / rp
    dTvw_dpsi = D1.T @ (W * em2 * psi_x)
    dTvw_drho = np.where(
        psi > 0.0,
        dTvw_dpsi / (2.0 * np.where(psi > 0.0, psi, 1.0)),
        0.0,
    )
    v_s = (dTP_drho + dTvw_drho) / W
    active = rho_pos > 0.0
    v_s = np.where(active, v_s, 0.0)
    v_s = np.nan_to_num(v_s, nan=0.0, posinf=1.0e200, neginf=-1.0e200)
    t_s = float(np.nan_to_num(t_p + t_vw, nan=0.0, posinf=1.0e200))
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_p = np.where(active, v_s - v_tf, 0.0)
    return t_s, v_s, v_p


# ---------------------------------------------------------------------------
# 3D grid evaluations: periodic (FFT) and non-periodic (FD4)
# ---------------------------------------------------------------------------
_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis_fd4(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    from scipy.ndimage import correlate1d

    return correlate1d(values, _C4 / h, axis=axis, mode="constant", cval=0.0)


def _dT_axis_fd4(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    from scipy.ndimage import correlate1d

    return correlate1d(values, -_C4 / h, axis=axis, mode="constant", cval=0.0)


def _eval_periodic(rho: np.ndarray, spacing):
    shape = rho.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    psi = np.sqrt(np.maximum(rho, 0.0))
    psi_hat = np.fft.fftn(psi)
    grads = []
    G2 = np.zeros(shape, dtype=float)
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = shape[ax]
        g = np.fft.ifftn(1j * k[ax].reshape(sh) * psi_hat).real
        grads.append(g)
        G2 += g * g
    k2 = (k[0].reshape((-1, 1, 1)) ** 2 +
          k[1].reshape((1, -1, 1)) ** 2 +
          k[2].reshape((1, 1, -1)) ** 2)
    neg_lap_psi = np.fft.ifftn(k2 * psi_hat).real
    t_vw = 0.5 * float(np.sum(psi * neg_lap_psi))
    rp = np.maximum(rho, 0.0)
    floor = 1.0e-120
    rps = np.maximum(rp, floor)
    s = G2 / (CK * rps ** (5.0 / 3.0))
    s = np.nan_to_num(s, nan=0.0, posinf=1.0e300, neginf=0.0)
    F, Fs = _F_and_Fs(s)
    s_safe = np.where(s > XLIM, 0.0, s)
    t_p = TF_C3 * float(np.sum(rps ** (5.0 / 3.0) * F))
    # exact discrete derivative wrt rho
    active = rp > 0.0
    psi_s = np.where(active, psi, 1.0)
    denom = np.where(active, 2.0 * psi_s, 1.0)
    # v_vw = (-Lap psi)/(2 psi)
    v_vw = np.where(active, neg_lap_psi / denom, 0.0)
    # v_P = (1/(2 psi)) [ C_TF (10/3) psi^{7/3} (F - s Fs) - div(2 C_TF Fs grad psi / ck) ]
    coef = 2.0 * TF_C3 / CK
    flux = [coef * Fs * grads[ax] for ax in range(3)]
    flux_hat = [np.fft.fftn(fl) for fl in flux]
    div_flux = np.zeros(shape, dtype=float)
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = shape[ax]
        div_flux += np.fft.ifftn(1j * k[ax].reshape(sh) * flux_hat[ax]).real
    e_psi = TF_C3 * (10.0 / 3.0) * psi_s ** (7.0 / 3.0) * (F - s_safe * Fs)
    v_p_phys = np.where(active, (e_psi - div_flux) / denom, 0.0)
    v_s = np.where(active, v_vw + v_p_phys, 0.0)
    return float(t_vw + t_p), v_s


def _eval_nonperiodic(rho: np.ndarray, spacing):
    shape = rho.shape
    hx, hy, hz = spacing
    psi = np.sqrt(np.maximum(rho, 0.0))
    grads = [
        _d_axis_fd4(psi, hx, 0),
        _d_axis_fd4(psi, hy, 1),
        _d_axis_fd4(psi, hz, 2),
    ]
    G2 = grads[0] ** 2 + grads[1] ** 2 + grads[2] ** 2
    t_vw = 0.5 * float(np.sum(G2))
    rp = np.maximum(rho, 0.0)
    active = rp > 0.0
    rps = np.maximum(rp, 1.0e-120)
    s = G2 / (CK * rps ** (5.0 / 3.0))
    s = np.nan_to_num(s, nan=0.0, posinf=1.0e300, neginf=0.0)
    F, Fs = _F_and_Fs(s)
    s_safe = np.where(s > XLIM, 0.0, s)
    t_p = TF_C3 * float(np.sum(rps ** (5.0 / 3.0) * F))
    psi_s = np.where(active, psi, 1.0)
    denom = np.where(active, 2.0 * psi_s, 1.0)
    # v_vw = D^T D psi / (2 psi)
    DTD = (
        _dT_axis_fd4(grads[0], hx, 0)
        + _dT_axis_fd4(grads[1], hy, 1)
        + _dT_axis_fd4(grads[2], hz, 2)
    )
    v_vw = np.where(active, DTD / denom, 0.0)
    coef = 2.0 * TF_C3 / CK
    flux = [coef * Fs * grads[ax] for ax in range(3)]
    Dflux = (
        _dT_axis_fd4(flux[0], hx, 0)
        + _dT_axis_fd4(flux[1], hy, 1)
        + _dT_axis_fd4(flux[2], hz, 2)
    )
    e_psi = TF_C3 * (10.0 / 3.0) * psi_s ** (7.0 / 3.0) * (F - s_safe * Fs)
    v_p_phys = np.where(active, (e_psi + Dflux) / denom, 0.0)
    v_s = np.where(active, v_vw + v_p_phys, 0.0)
    return float(t_vw + t_p), v_s


def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_arr = np.asarray(rho, dtype=float)
    if rho_arr.ndim != 3:
        raise ValueError("rho must be 3D")
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    dV = float(grid.get("volume_element", spacing[0] * spacing[1] * spacing[2]))
    periodic = bool(grid.get("periodic", True))
    rho_pos = np.maximum(rho_arr, 0.0)
    if periodic:
        t_s_vol, v_s = _eval_periodic(rho_pos, spacing)
    else:
        t_s_vol, v_s = _eval_nonperiodic(rho_pos, spacing)
    t_s = float(t_s_vol * dV)
    v_s = v_s
    v_s = np.nan_to_num(v_s, nan=0.0, posinf=1.0e200, neginf=-1.0e200)
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_p = v_s - v_tf
    v_p = np.where(rho_pos > 0.0, v_p, 0.0)
    return t_s, v_s, v_p
