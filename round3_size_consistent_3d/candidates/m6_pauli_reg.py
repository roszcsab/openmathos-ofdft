#!/usr/bin/env python3
"""m6_pauli_reg: 3D size-consistent bounded-Hodges Pauli-resummed KEDF.

T_s[rho] = T_TF + (1/9) T_vW + H_reg,

H_reg = int C_TF rho^{5/3} h(u,v) d^3r,
h(u,v) = (8/81) v^2 - (1/9) v u + (8/243) u^2 >= 0,
u = s^2/(1 + c_s s^2),  v = q/(1 + c_q q^2),
s^2 = |grad rho|^2/(4 c_k rho^{8/3}), q = lap(rho)/(4 c_k rho^{5/3}),
c_s = 2, c_q = 1, c_k=(3 pi^2)^{2/3}.

At small gradients u=s^2, v=q, so H_reg reproduces the exact Hodges fourth-
order GEA4 correction (8/81 q^2 - (1/9) q s^2 + (8/243) s^4).  The bounded
invariants keep H_reg >= 0 (the quadratic form is positive definite), bounded
and smooth at arbitrarily large s,q, giving finite Pauli potential in the
nuclear cusp and in vacuum and a coercive T_s >= T_TF + (1/9)T_vW.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
CK = (3.0 * math.pi**2) ** (2.0 / 3.0)
CS = 2.0
CQ = 1.0

METADATA = {
    "name": "m6_pauli_reg",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": (
        "3D size-consistent bounded-Hodges Pauli KEDF: exact UEG/TF, exact "
        "GEA2 and fourth-order Hodges terms, bounded positive-definite "
        "regularised invariants u=s^2/(1+2s^2), v=q/(1+q^2); no fitted constants"
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    lap = sp.Symbol("lap_rho", real=True)
    ck = (3 * sp.pi**2) ** sp.Rational(2, 3)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    s2 = g2 / (4 * ck * rho ** sp.Rational(8, 3))
    q = lap / (4 * ck * rho ** sp.Rational(5, 3))
    u = s2 / (1 + 2 * s2)
    v = q / (1 + q**2)
    h = sp.Rational(8, 81) * v**2 - sp.Rational(1, 9) * v * u + sp.Rational(8, 243) * u**2
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) + g2 / (72 * rho) + c3 * rho ** sp.Rational(5, 3) * h)


def _h_and_derivs(s2, q):
    s2 = np.maximum(np.asarray(s2, dtype=float), 0.0)
    q = np.asarray(q, dtype=float)
    ds = 1.0 + CS * s2
    u = s2 / ds
    du = 1.0 / (ds * ds)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        dq = 1.0 + CQ * q * q
        v = q / dq
        dv = (1.0 - CQ * q * q) / (dq * dq)
    v = np.nan_to_num(v, nan=0.0)
    dv = np.nan_to_num(dv, nan=0.0)
    h = (8.0 / 81.0) * v * v - (1.0 / 9.0) * v * u + (8.0 / 243.0) * u * u
    h_u = -(1.0 / 9.0) * v + (16.0 / 243.0) * u
    h_v = (16.0 / 81.0) * v - (1.0 / 9.0) * u
    hs = h_u * du
    hq = h_v * dv
    return h, hs, hq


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
    rp = np.maximum(rho_pos, 1.0e-300)
    u = np.log(rp)
    ux = D1 @ u
    uxx = D2 @ u
    Y = em2 * ux * ux
    S = uxx + ux + ux * ux
    X = em2 * S
    inv = rp ** (-2.0 / 3.0)
    s2 = Y * inv / (4.0 * CK)
    q = X * inv / (4.0 * CK)
    hval, hs, hq = _h_and_derivs(s2, q)
    R = rp ** (5.0 / 3.0)
    t_tf = TF_C3 * float(np.sum(W * R))
    psi = np.sqrt(rho_pos)
    psi_x = D1 @ psi
    pr = ex * psi_x
    t_vw = 0.5 * float(np.sum(W * pr * pr))
    t_h = TF_C3 * float(np.sum(W * R * hval))
    t_s = t_tf + t_vw / 9.0 + t_h
    v_tf = TF_V * rp ** (2.0 / 3.0)
    dTvw_dpsi = D1.T @ (W * em2 * psi_x)
    v_vw = np.where(psi > 0.0, dTvw_dpsi / (2.0 * np.where(psi > 0.0, psi, 1.0)), 0.0) / W
    e_X = TF_C3 * rp * hq / (4.0 * CK)
    e_Y = TF_C3 * rp * hs / (4.0 * CK)
    e_rho = TF_C3 * rp ** (2.0 / 3.0) * (
        (5.0 / 3.0) * hval - (2.0 / 3.0) * (s2 * hs + q * hq)
    )
    gX = W * e_X
    gY = W * e_Y
    dH_du = (
        W * e_rho * rp
        + D2.T @ gX
        + D1.T @ (gX * em2 * (1.0 + 2.0 * ux) + gY * (2.0 * em2 * ux))
    )
    v_h = (dH_du / rp) / W
    v_s = v_tf + v_vw / 9.0 + v_h
    active = rho_pos > 0.0
    v_s = np.where(active, v_s, 0.0)
    v_s = np.nan_to_num(v_s, nan=0.0, posinf=1.0e200, neginf=-1.0e200)
    t_s = float(np.nan_to_num(t_s, nan=0.0, posinf=1.0e200, neginf=-1.0e200))
    v_p = np.where(active, v_s - TF_V * rho_pos ** (2.0 / 3.0), 0.0)
    return t_s, v_s, v_p


# ---------------------------------------------------------------------------
# 3D grid evaluations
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
    rp = np.maximum(rho, 0.0)
    psi = np.sqrt(rp)
    psi_hat = np.fft.fftn(psi)
    grads = []
    G2 = np.zeros(shape, dtype=float)
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = shape[ax]
        g = np.fft.ifftn(1j * k[ax].reshape(sh) * psi_hat).real
        grads.append(g)
        G2 += g * g
    k2 = (
        k[0].reshape((-1, 1, 1)) ** 2
        + k[1].reshape((1, -1, 1)) ** 2
        + k[2].reshape((1, 1, -1)) ** 2
    )
    lap_psi = np.fft.ifftn(-k2 * psi_hat).real
    t_vw = 0.5 * float(np.sum(psi * (-lap_psi)))
    t_tf = TF_C3 * float(np.sum(rp ** (5.0 / 3.0)))
    active = rp > 0.0
    rps = np.maximum(rp, 1.0e-120)
    psi_s = np.where(active, psi, 1.0)
    R = psi_s ** (10.0 / 3.0)
    s2 = G2 / (CK * R)
    q = (G2 + psi_s * lap_psi) / (2.0 * CK * R)
    s2 = np.nan_to_num(s2, nan=0.0, posinf=1.0e300, neginf=0.0)
    q = np.nan_to_num(q, nan=0.0, posinf=1.0e300, neginf=-1.0e300)
    hval, hs, hq = _h_and_derivs(s2, q)
    t_h = TF_C3 * float(np.sum(rp ** (5.0 / 3.0) * hval))
    denom = np.where(active, 2.0 * psi_s, 1.0)
    v_tf = TF_V * rp ** (2.0 / 3.0)
    v_vw = np.where(active, (-lap_psi) / denom, 0.0)
    # gradients of H wrt psi
    e_psi = (
        TF_C3 * psi_s ** (7.0 / 3.0) * ((10.0 / 3.0) * hval - (10.0 / 3.0) * s2 * hs)
        - TF_C3 * hq * ((5.0 / 3.0) * G2 / psi_s + (2.0 / 3.0) * lap_psi) / (2.0 * CK)
    )
    e_g = [TF_C3 * grads[ax] * (2.0 * hs + hq) / CK for ax in range(3)]
    e_lap = TF_C3 * psi_s * hq / (2.0 * CK)
    eg_hat = [np.fft.fftn(e_g[ax]) for ax in range(3)]
    div_eg = np.zeros(shape, dtype=float)
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = shape[ax]
        div_eg += np.fft.ifftn(1j * k[ax].reshape(sh) * eg_hat[ax]).real
    lap_elap = np.fft.ifftn(-k2 * np.fft.fftn(e_lap)).real
    dH_dpsi = e_psi - div_eg + lap_elap
    v_h = np.where(active, dH_dpsi / denom, 0.0)
    v_s = np.where(active, v_tf + v_vw / 9.0 + v_h, 0.0)
    return float(t_tf + t_vw / 9.0 + t_h), v_s


def _eval_nonperiodic(rho: np.ndarray, spacing):
    shape = rho.shape
    hx, hy, hz = spacing
    rp = np.maximum(rho, 0.0)
    psi = np.sqrt(rp)
    grads = [
        _d_axis_fd4(psi, hx, 0),
        _d_axis_fd4(psi, hy, 1),
        _d_axis_fd4(psi, hz, 2),
    ]
    G2 = grads[0] ** 2 + grads[1] ** 2 + grads[2] ** 2
    DTD = (
        _dT_axis_fd4(grads[0], hx, 0)
        + _dT_axis_fd4(grads[1], hy, 1)
        + _dT_axis_fd4(grads[2], hz, 2)
    )
    lap_psi = -DTD
    t_vw = 0.5 * float(np.sum(G2))
    t_tf = TF_C3 * float(np.sum(rp ** (5.0 / 3.0)))
    active = rp > 0.0
    psi_s = np.where(active, psi, 1.0)
    R = psi_s ** (10.0 / 3.0)
    s2 = G2 / (CK * R)
    q = (G2 + psi_s * lap_psi) / (2.0 * CK * R)
    s2 = np.nan_to_num(s2, nan=0.0, posinf=1.0e300, neginf=0.0)
    q = np.nan_to_num(q, nan=0.0, posinf=1.0e300, neginf=-1.0e300)
    hval, hs, hq = _h_and_derivs(s2, q)
    t_h = TF_C3 * float(np.sum(rp ** (5.0 / 3.0) * hval))
    denom = np.where(active, 2.0 * psi_s, 1.0)
    v_tf = TF_V * rp ** (2.0 / 3.0)
    v_vw = np.where(active, (-lap_psi) / denom, 0.0)
    e_psi = (
        TF_C3 * psi_s ** (7.0 / 3.0) * ((10.0 / 3.0) * hval - (10.0 / 3.0) * s2 * hs)
        - TF_C3 * hq * ((5.0 / 3.0) * G2 / psi_s + (2.0 / 3.0) * lap_psi) / (2.0 * CK)
    )
    e_g = [TF_C3 * grads[ax] * (2.0 * hs + hq) / CK for ax in range(3)]
    e_lap = TF_C3 * psi_s * hq / (2.0 * CK)
    D_eg = (
        _dT_axis_fd4(e_g[0], hx, 0)
        + _dT_axis_fd4(e_g[1], hy, 1)
        + _dT_axis_fd4(e_g[2], hz, 2)
    )
    DTD_elap = (
        _dT_axis_fd4(_d_axis_fd4(e_lap, hx, 0), hx, 0)
        + _dT_axis_fd4(_d_axis_fd4(e_lap, hy, 1), hy, 1)
        + _dT_axis_fd4(_d_axis_fd4(e_lap, hz, 2), hz, 2)
    )
    dH_dpsi = e_psi + D_eg - DTD_elap
    v_h = np.where(active, dH_dpsi / denom, 0.0)
    v_s = np.where(active, v_tf + v_vw / 9.0 + v_h, 0.0)
    return float(t_tf + t_vw / 9.0 + t_h), v_s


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
    v_s = np.nan_to_num(v_s, nan=0.0, posinf=1.0e200, neginf=-1.0e200)
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)
    v_p = np.where(rho_pos > 0.0, v_s - v_tf, 0.0)
    return t_s, v_s, v_p
