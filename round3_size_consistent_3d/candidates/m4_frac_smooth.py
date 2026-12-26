#!/usr/bin/env python3
"""m4: 3D size-consistent finite-range smoothed iso-orbital KEDF.

Functional:
    T_s[rho] = int [ tau_vW(r) + g(bar_eta(r)) tau_TF(r) ] d^3r
    tau_TF = C_TF rho^(5/3),   tau_vW = (1/2)|grad sqrt(rho)|^2,
    bar_eta = S tau_vW / S tau_TF,
    S = finite-range normalised Gaussian average (sigma=12 grid cells,
        cutoff 3 sigma = 36 cells, i.e. 9 Bohr at h=0.25 Bohr),
    g(eta) = [ x + sqrt(x^2 + delta) ] / [ 1 + sqrt(1+delta) ],
             x = 1 - (eta / eta_c)^q, eta_c = 10/9, q = 21/20.

Properties:
* UEG: tau_vW=0 -> bar_eta=0 -> x=1 -> g=1 -> T_s=T_TF exactly.
* Exact 3D coordinate scaling: S is a fixed-index symmetric convolution and
  tau_vW, tau_TF both scale as lambda^5 on a grid scaled by 1/lambda;
  the energy integral scales as lambda^2 exactly.
* Finite range: the kernel has compact support radius 36 cells = 9 Bohr at
  h=0.25 Bohr, and gradients use a 2-cell stencil.  Two compact bumps with a
  21-Bohr vacuum gap (84 cells) therefore have exactly additive energies.
* g'(eta) is bounded above by ~0.95 and g'(0)=0 (q>1), so the coefficient of
  the von Weizsaecker term 1+g' ~ 0.05..1 stays nonnegative, avoiding the
  nuclear-cusp collapse of steep T2 gates.
* Exact discrete adjoints on periodic 3D grids and 1D radial grids.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.ndimage import convolve1d, correlate1d

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
SIGMA_CELLS = 12.0
RADIUS_CELLS = 36
ETA_C = 10.0 / 9.0
GATE_Q = 21.0 / 20.0
GATE_DELTA = 1.0e-8
EPS_RAD = 1.0e-30
EPS_DEN = 1.0e-300
RADIAL_SIGMA_BOHR = 3.0
RADIAL_CUTOFF_BOHR = 9.0

METADATA = {
    "name": "m4_frac_smooth_iso",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "description": (
        "T_vW + g(bar_eta) T_TF with bar_eta from a finite-range "
        "scale-covariant Gaussian-smoothed von-Weizsaecker/TF ratio; "
        "C^infinity bounded-derivative iso-orbital gate; compact 9-Bohr "
        "smoothing kernel on nonperiodic grids and exact periodic/radial adjoints."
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


# ---------------------------------------------------------------------------
# smooth bounded-derivative iso-orbital gate
# ---------------------------------------------------------------------------
def _gate_and_deriv(eta: np.ndarray):
    eta = np.maximum(np.asarray(eta, dtype=float), 0.0)
    eta_c = np.minimum(eta, 1.0e100)
    r = eta_c / ETA_C
    rq = np.minimum(r ** GATE_Q, 1.0e100)
    x = 1.0 - rq
    s = np.sqrt(x * x + GATE_DELTA)
    denom = 1.0 + math.sqrt(1.0 + GATE_DELTA)
    # stable x + sqrt(x^2+delta): for x<0 use delta/(s-x)
    g = np.where(x >= 0.0, (x + s) / denom, GATE_DELTA / (denom * (s - x)))
    dgdx = np.where(x >= 0.0, (1.0 + x / s) / denom,
                    GATE_DELTA / (denom * s * (s - x)))
    dxdeta = -GATE_Q * (r ** (GATE_Q - 1.0)) / ETA_C
    dxdeta = np.where((eta > 0.0) & (eta < 1.0e100), dxdeta, 0.0)
    gp = dgdx * dxdeta
    return g, gp


# ---------------------------------------------------------------------------
# smoothing kernels
# ---------------------------------------------------------------------------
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
    out = convolve1d(out, k, axis=2, mode=mode, cval=0.0)
    return out


_RAD_K_CACHE: dict[tuple[int, float, float], np.ndarray] = {}


def _radial_kernel(r: np.ndarray) -> np.ndarray:
    key = (int(r.size), float(r[0]), float(r[-1]))
    K = _RAD_K_CACHE.get(key)
    if K is None:
        d = r[:, None] - r[None, :]
        K = np.where(
            np.abs(d) <= RADIAL_CUTOFF_BOHR,
            np.exp(-0.5 * (d / RADIAL_SIGMA_BOHR) ** 2),
            0.0,
        )
        _RAD_K_CACHE[key] = K
    return K


def _smooth_radial(f: np.ndarray, W: np.ndarray, K: np.ndarray, den: np.ndarray) -> np.ndarray:
    return (K @ (W * f)) / den


def _radial_den(K: np.ndarray, W: np.ndarray) -> np.ndarray:
    return np.maximum(K @ W, 1.0e-300)


# ---------------------------------------------------------------------------
# radial quadrature
# ---------------------------------------------------------------------------
def _radial_weights(r: np.ndarray):
    if r.size >= 2 and np.all(r > 0.0):
        dlog = np.diff(np.log(r))
        if np.all(dlog > 0.0) and np.allclose(
            dlog, dlog[0], rtol=1.0e-10, atol=1.0e-14
        ):
            dt = float(dlog[0])
            dr = r * dt
            dr[0] *= 0.5
            dr[-1] *= 0.5
            return 4.0 * math.pi * r * r * dr, dt
    w = np.empty_like(r)
    w[0] = 0.5 * (r[1] - r[0])
    w[-1] = 0.5 * (r[-1] - r[-2])
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    return 4.0 * math.pi * r * r * w, None


_DERIV_CACHE: dict[int, np.ndarray] = {}


def _deriv_matrix(n: int) -> np.ndarray:
    D = _DERIV_CACHE.get(n)
    if D is not None:
        return D
    if n < 8:
        D = np.zeros((n, n))
        for i in range(n):
            if 0 < i < n - 1:
                D[i, i - 1] = -0.5
                D[i, i + 1] = 0.5
            elif i == 0:
                D[i, 0], D[i, 1] = -1.0, 1.0
            else:
                D[i, n - 2], D[i, n - 1] = -1.0, 1.0
        _DERIV_CACHE[n] = D
        return D
    D = np.zeros((n, n))
    idx = np.arange(2, n - 2)
    D[idx, idx - 2] = 1.0 / 12.0
    D[idx, idx - 1] = -8.0 / 12.0
    D[idx, idx + 1] = 8.0 / 12.0
    D[idx, idx + 2] = -1.0 / 12.0
    D[0, 0:5] = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / 12.0
    D[1, 0:5] = np.array([-3.0, -10.0, 18.0, -6.0, 1.0]) / 12.0
    D[n - 2, n - 5 : n] = np.array([-1.0, 6.0, -18.0, 10.0, 3.0]) / 12.0
    D[n - 1, n - 5 : n] = np.array([3.0, -16.0, 36.0, -48.0, 25.0]) / 12.0
    _DERIV_CACHE[n] = D
    return D


# ---------------------------------------------------------------------------
# periodic 3D evaluation (exact discrete adjoint)
# ---------------------------------------------------------------------------
def _periodic_eval(rho: np.ndarray, spacing):
    shape = rho.shape
    rho_p = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(psi > 0.0, psi, 1.0)
    ks = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    KX, KY, KZ = np.meshgrid(*ks, indexing="ij")
    ph = np.fft.fftn(psi)
    gx = np.fft.ifftn(1j * KX * ph).real
    gy = np.fft.ifftn(1j * KY * ph).real
    gz = np.fft.ifftn(1j * KZ * ph).real
    tau_vw = 0.5 * (gx * gx + gy * gy + gz * gz)
    tau_tf = TF_C3 * rho_p ** (5.0 / 3.0)
    a_s = _smooth_nd(tau_vw, periodic=True)
    b_s = _smooth_nd(tau_tf, periodic=True)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    c_vw = 1.0 + _smooth_nd(tau_tf * gp / B, periodic=True)
    c_tf = g - _smooth_nd(tau_tf * gp * eta / B, periodic=True)
    fx = c_vw * gx
    fy = c_vw * gy
    fz = c_vw * gz
    divf = np.fft.ifftn(
        1j * KX * np.fft.fftn(fx)
        + 1j * KY * np.fft.fftn(fy)
        + 1j * KZ * np.fft.fftn(fz)
    ).real
    v_s = -divf / (2.0 * psi_safe) + c_tf * TF_V * rho_p ** (2.0 / 3.0)
    v_tf = TF_V * rho_p ** (2.0 / 3.0)
    return tau_vw, tau_tf, g, v_s, v_s - v_tf


# ---------------------------------------------------------------------------
# nonperiodic 3D evaluation (compact finite-range discretisation)
# ---------------------------------------------------------------------------
_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    return correlate1d(values, _C4 / h, axis=axis, mode="constant", cval=0.0)


def _nonperiodic_eval(rho: np.ndarray, spacing):
    rho_p = np.maximum(rho, 0.0)
    psi = np.sqrt(rho_p)
    psi_safe = np.where(psi > 0.0, psi, 1.0)
    gx = _d_axis(psi, spacing[0], 0)
    gy = _d_axis(psi, spacing[1], 1)
    gz = _d_axis(psi, spacing[2], 2)
    tau_vw = 0.5 * (gx * gx + gy * gy + gz * gz)
    tau_tf = TF_C3 * rho_p ** (5.0 / 3.0)
    a_s = _smooth_nd(tau_vw, periodic=False)
    b_s = _smooth_nd(tau_tf, periodic=False)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    c_vw = 1.0 + _smooth_nd(tau_tf * gp / B, periodic=False)
    c_tf = g - _smooth_nd(tau_tf * gp * eta / B, periodic=False)
    fx = c_vw * gx
    fy = c_vw * gy
    fz = c_vw * gz
    divf = (
        _d_axis(fx, spacing[0], 0)
        + _d_axis(fy, spacing[1], 1)
        + _d_axis(fz, spacing[2], 2)
    )
    v_s = -divf / (2.0 * psi_safe) + c_tf * TF_V * rho_p ** (2.0 / 3.0)
    v_tf = TF_V * rho_p ** (2.0 / 3.0)
    return tau_vw, tau_tf, g, v_s, v_s - v_tf


# ---------------------------------------------------------------------------
# public interfaces
# ---------------------------------------------------------------------------
def eval_3d_grid(rho, grid: dict[str, Any]):
    rho = np.asarray(rho, dtype=float)
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    if rho.ndim != 3:
        raise ValueError("rho must be 3D")
    if tuple(rho.shape) != tuple(grid.get("shape", rho.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    if any(h <= 0.0 for h in spacing):
        raise ValueError("grid spacing must be positive")
    dV = spacing[0] * spacing[1] * spacing[2]
    periodic = bool(grid.get("periodic", True))
    if periodic:
        tau_vw, tau_tf, g, v_s, v_p = _periodic_eval(rho, spacing)
    else:
        tau_vw, tau_tf, g, v_s, v_p = _nonperiodic_eval(rho, spacing)
    t_s = float(np.sum(tau_vw + g * tau_tf) * dV)
    return t_s, v_s, v_p


def eval_1d_radial(r, rho):
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    W, dt = _radial_weights(r)
    if dt is None:
        t = np.log(r)
        dt_arr = np.diff(t)
        n = r.size
        D = np.zeros((n, n))
        for i in range(n):
            if i == 0:
                D[i, 0] = -(2.0 * dt_arr[0] + dt_arr[1]) / (dt_arr[0] * (dt_arr[0] + dt_arr[1]))
                D[i, 1] = (dt_arr[0] + dt_arr[1]) / (dt_arr[0] * dt_arr[1])
                D[i, 2] = -dt_arr[0] / (dt_arr[1] * (dt_arr[0] + dt_arr[1]))
            elif i == n - 1:
                D[i, n - 3] = dt_arr[-1] / (dt_arr[-2] * (dt_arr[-1] + dt_arr[-2]))
                D[i, n - 2] = -(dt_arr[-1] + dt_arr[-2]) / (dt_arr[-1] * dt_arr[-2])
                D[i, n - 1] = (2.0 * dt_arr[-1] + dt_arr[-2]) / (dt_arr[-1] * (dt_arr[-1] + dt_arr[-2]))
            else:
                D[i, i - 1] = -dt_arr[i] / (dt_arr[i - 1] * (dt_arr[i - 1] + dt_arr[i]))
                D[i, i] = (dt_arr[i] - dt_arr[i - 1]) / (dt_arr[i - 1] * dt_arr[i])
                D[i, i + 1] = dt_arr[i - 1] / (dt_arr[i] * (dt_arr[i - 1] + dt_arr[i]))
    else:
        D = _deriv_matrix(r.size) / dt
    rho_reg = rho + EPS_RAD
    psi = np.sqrt(rho_reg)
    psi_t = D @ psi
    tau_vw = 0.5 * (psi_t / r) ** 2
    tau_tf = TF_C3 * rho_reg ** (5.0 / 3.0)
    K = _radial_kernel(r)
    den = _radial_den(K, W)
    a_s = _smooth_radial(tau_vw, W, K, den)
    b_s = _smooth_radial(tau_tf, W, K, den)
    B = b_s + EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = _gate_and_deriv(eta)
    Avec = W * tau_tf * gp / (B * den)
    cvw = W * (1.0 + K @ Avec)
    ctf = W * (g - K @ (Avec * eta))
    adj = D.T @ (cvw * psi_t / (r * r))
    v_s = (adj / (2.0 * psi)) / W + ctf * (5.0 / 3.0) * TF_C3 * rho_reg ** (2.0 / 3.0) / W
    rho_p = np.maximum(rho, 0.0)
    v_tf = TF_V * rho_p ** (2.0 / 3.0)
    v_p = v_s - v_tf
    t_s = float(np.sum(W * (tau_vw + g * tau_tf)))
    return t_s, v_s, v_p
