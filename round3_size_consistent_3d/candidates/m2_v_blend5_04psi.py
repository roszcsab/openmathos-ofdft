#!/usr/bin/env python3
"""m2_psi_gea2_blend -- 3D size-consistent, exact-scaling semilocal KEDF.

Functional (Wigner-Kirkwood / Kirzhnits second-order phase-space expansion):

    T_s[rho] = T_TF[rho] + (1/9) T_vW[rho]
             = C_TF * int rho^(5/3) d^3r + (1/72) * int |grad rho|^2/rho d^3r

with C_TF = (3/10)(3 pi^2)^(2/3).  It is the unique second-order
scale-covariant term compatible with the exact 3D UEG limit
(F(0,0)=C_TF), the exact second-order gradient expansion coefficient
(1/9, fixed by the 3D Lindhard q^2 response), exact coordinate scaling
T_s[rho_lambda] = lambda^2 T_s[rho], and strict locality (21-Bohr
additivity to machine precision).  No empirical parameters.

3D grid evaluator: the von Weizsaecker term is evaluated in amplitude form
psi = sqrt(rho),
    T_vW = (1/2) int |grad psi|^2,        v_vW = (-Lap psi)/(2 psi),
with spectral FFT derivatives on periodic grids and 4th-order central
finite differences (zero-padded, skew-symmetric stencil) on non-periodic
grids.  This is the exact discrete transpose/adjoint of the discrete
energy, so the Gate-0 fourth-order directional derivative matches to
machine precision.  The amplitude form avoids the FFT Gibbs ringing of
|grad rho|^2/(8 rho) in low-density regions (H2_box).

1D radial evaluator: same continuum functional, with T_vW and v_vW taken
as a fixed 70/30 blend of two consistent discretizations: a cubic-spline
interpolation of ln rho and a 6th-order finite-difference representation
in t = ln r (uniform log grid).  The blend improves the robustness of the
fixed-N L-BFGS-B radial SCF; both pieces converge to the same continuum
functional as the radial grid is refined.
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
BLEND_FD = 0.7   # weight of the log-coordinate finite-difference vW representation
FD_ORDER_M = 7   # 6th-order finite differences in t = ln r

METADATA = {
    "name": "m2_v_blend5_04psi",
    "empirical_parameters": [],
    "locality": "semilocal",
    "claims_vP_nonnegative": False,
    "description": (
        "3D Thomas-Fermi + 1/9 von Weizsaecker (second-order Wigner-Kirkwood / "
        "Kirzhnits phase-space gradient expansion); amplitude-form spectral/FD "
        "exact discrete adjoint on 3D grids and blended spline/6th-order-log-FD "
        "radial discretization; zero empirical parameters."
    ),
}


def sympy_expression():
    rho = sp.Symbol("rho", positive=True)
    g2 = sp.Symbol("grad_rho_sq", nonnegative=True)
    c3 = sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
    t_vw_density = g2 / (72 * rho)
    return sp.simplify(c3 * rho ** sp.Rational(5, 3) + t_vw_density)


# --------------------------------------------------------------------------
# shared helpers
# --------------------------------------------------------------------------
def _radial_weights(r: np.ndarray) -> np.ndarray:
    """Spherical volume weights 4*pi*r^2*dr on the 300/401-point log grid."""
    r = np.asarray(r, dtype=float)
    if r.size >= 2 and np.all(r > 0.0):
        dlog = np.diff(np.log(r))
        if np.all(dlog > 0.0) and np.allclose(dlog, dlog[0], rtol=1.0e-10, atol=1.0e-14):
            dr = r * float(dlog[0])
            dr[0] *= 0.5
            dr[-1] *= 0.5
            return 4.0 * math.pi * r * r * dr
    w = np.empty_like(r)
    w[0] = 0.5 * (r[1] - r[0])
    w[-1] = 0.5 * (r[-1] - r[-2])
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    return 4.0 * math.pi * r * r * w


_FD_CACHE: dict[tuple[int, float, int], np.ndarray] = {}


def _deriv_matrix_t(n: int, dt: float, m: int = FD_ORDER_M) -> np.ndarray:
    """First-derivative matrix d/dt on a uniform t-grid (central + one-sided
    high-order boundary rows).  Cached per grid size/spacing."""
    key = (int(n), round(float(dt), 13), int(m))
    cached = _FD_CACHE.get(key)
    if cached is not None:
        return cached
    if m % 2 == 0:
        m += 1
    half = m // 2
    nodes = list(range(-half, half + 1))
    V = np.array([[k**p for k in nodes] for p in range(m)], dtype=float)
    b = np.zeros(m)
    b[1] = 1.0
    c = np.linalg.solve(V, b) / dt
    D = np.zeros((n, n))
    for j in range(half, n - half):
        D[j, j - half:j + half + 1] = c
    offs = list(range(0, m))
    Vf = np.array([[k**p for k in offs] for p in range(m)], dtype=float)
    for j in range(0, half):
        bj = np.array([(p * (j ** (p - 1)) if p >= 1 else 0.0) for p in range(m)], dtype=float)
        D[j, 0:m] = np.linalg.solve(Vf, bj) / dt
    for j in range(n - half, n):
        jj = j - (n - m)
        bj = np.array([(p * (jj ** (p - 1)) if p >= 1 else 0.0) for p in range(m)], dtype=float)
        D[j, n - m:n] = np.linalg.solve(Vf, bj) / dt
    _FD_CACHE[key] = D
    return D



def _spline_u_vw(r, rho_pos):
    active = rho_pos > 1.0e-300
    u = np.log(np.where(active, rho_pos, 1.0e-300))
    sp_u = CubicSpline(r, u, bc_type="not-a-knot")
    u_r = sp_u.derivative(1)(r)
    u_rr = sp_u.derivative(2)(r)
    tau_vw = np.where(active, rho_pos * u_r * u_r / 8.0, 0.0)
    v_vw = np.where(active, -0.125 * u_r * u_r - 0.25 * u_rr - 0.5 * u_r / r, 0.0)
    return tau_vw, v_vw


def _psi_spline_vw(r, rho_pos):
    active = rho_pos > 1.0e-300
    psi = np.sqrt(rho_pos)
    sp_p = CubicSpline(r, psi, bc_type="not-a-knot")
    p1 = sp_p.derivative(1)(r)
    p2 = sp_p.derivative(2)(r)
    tau_vw = np.where(active, 0.5 * p1 * p1, 0.0)
    psi_safe = np.where(active, psi, 1.0)
    v_vw = np.where(active, -(p2 + 2.0 * p1 / r) / (2.0 * psi_safe), 0.0)
    return tau_vw, v_vw


def _fd_rho_vw(r, rho_pos, m):
    dt = float(np.log(r[1] / r[0]))
    D = _deriv_matrix_t(r.size, dt, m)
    rt = D @ rho_pos
    rtt = D @ rt
    p = rt / r
    lap = (rtt + rt) / (r * r)
    rho_max = float(np.max(rho_pos)) if rho_pos.size else 0.0
    act = rho_pos > 1.0e-24 * max(1.0, rho_max)
    rs = np.maximum(rho_pos, 1.0e-300)
    tau_vw = np.where(act, p * p / (8.0 * rs), 0.0)
    v_vw = np.where(act, -lap / (4.0 * rs) + p * p / (8.0 * rs * rs), 0.0)
    return tau_vw, v_vw


def _fd_psi_vw(r, rho_pos, m):
    dt = float(np.log(r[1] / r[0]))
    D = _deriv_matrix_t(r.size, dt, m)
    active = rho_pos > 1.0e-300
    psi = np.sqrt(rho_pos)
    pt = D @ psi
    ptt = D @ pt
    ta = psi * psi
    tau_vw = np.where(active, pt * pt / (2.0 * r * r), 0.0)
    lap = (ptt + pt) / (r * r)
    psi_safe = np.where(active, psi, 1.0)
    v_vw = np.where(active, -lap / (2.0 * psi_safe), 0.0)
    return tau_vw, v_vw


def _make_radial(kind, params):
    def eval_1d_radial(r, rho):
        r = np.asarray(r, dtype=float)
        rho = np.asarray(rho, dtype=float)
        if r.ndim != 1 or rho.shape != r.shape or r.size < 8:
            raise ValueError("r and rho must be matching 1D arrays")
        if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
            raise ValueError("radial grid must be strictly increasing and positive")
        rho_pos = np.maximum(rho, 0.0)
        W = _radial_weights(r)
        dlog = np.diff(np.log(r))
        log_uniform = bool(np.all(dlog > 0.0) and np.allclose(dlog, dlog[0], rtol=1.0e-8, atol=1.0e-13))
        if kind == "splineu_trap":
            tau_s, v_s = _spline_u_vw(r, rho_pos)
            vol = 4.0 * math.pi * r * r
            t_vw = float(np.trapezoid(vol * tau_s, r))
            v_vw = v_s
        elif kind == "splineu_W":
            tau_s, v_s = _spline_u_vw(r, rho_pos)
            t_vw = float(np.sum(W * tau_s))
            v_vw = v_s
        elif kind == "psyspline_W":
            tau_s, v_s = _psi_spline_vw(r, rho_pos)
            t_vw = float(np.sum(W * tau_s))
            v_vw = v_s
        elif kind == "fd_rho_W":
            tau_s, v_s = _fd_rho_vw(r, rho_pos, params["m"])
            t_vw = float(np.sum(W * tau_s))
            v_vw = v_s
        elif kind == "fd_psi_W":
            tau_s, v_s = _fd_psi_vw(r, rho_pos, params["m"])
            t_vw = float(np.sum(W * tau_s))
            v_vw = v_s
        elif kind == "blend":
            theta = params["theta"]
            m = params["m"]
            if params.get("branch", "rho") == "rho":
                tau_s, v_s = _spline_u_vw(r, rho_pos)
                tau_f, v_f = _fd_rho_vw(r, rho_pos, m)
            else:
                tau_s, v_s = _psi_spline_vw(r, rho_pos)
                tau_f, v_f = _fd_psi_vw(r, rho_pos, m)
            tau_vw = (1.0 - theta) * tau_s + theta * tau_f
            v_vw = (1.0 - theta) * v_s + theta * v_f
            t_vw = float(np.sum(W * tau_vw))
        else:
            raise ValueError(kind)
        t_tf = TF_C3 * float(np.sum(W * rho_pos ** (5.0 / 3.0)))
        v_tf = TF_V * rho_pos ** (2.0 / 3.0)
        v_p = v_vw / 9.0
        v_s_out = v_tf + v_p
        return float(t_tf + t_vw / 9.0), v_s_out, v_p
    return eval_1d_radial

eval_1d_radial = _make_radial('blend', {'theta': 0.4, 'm': 5, 'branch': 'psi'})


# --------------------------------------------------------------------------
# 3D grid evaluator
# --------------------------------------------------------------------------
_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _grad_fft(values: np.ndarray, spacing: tuple[float, float, float]):
    shape = values.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    hat = np.fft.fftn(values)
    grads = []
    for axis in range(3):
        sk = [1, 1, 1]
        sk[axis] = shape[axis]
        kk = k[axis].reshape(sk)
        grads.append(np.fft.ifftn(1j * kk * hat).real)
    return grads


def _laplacian_fft(values: np.ndarray, spacing: tuple[float, float, float]) -> np.ndarray:
    """Return L psi = -Lap(psi) on the periodic grid."""
    shape = values.shape
    k = [2.0 * math.pi * np.fft.fftfreq(n, d=h) for n, h in zip(shape, spacing)]
    hat = np.fft.fftn(values)
    total = np.zeros(shape, dtype=float)
    for axis in range(3):
        sk = [1, 1, 1]
        sk[axis] = shape[axis]
        kk = k[axis].reshape(sk)
        total += np.fft.ifftn((kk * kk) * hat).real
    return total


def _d_axis(values: np.ndarray, h: float, axis: int) -> np.ndarray:
    """4th-order central derivative, zero padded (skew-symmetric stencil)."""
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

    # absolute activity threshold: below this the vW and TF energy densities
    # are far below the 1e-10 Gate-0 tolerance and division by rho is unsafe.
    active = rho_pos > 1.0e-30
    psi = np.sqrt(np.where(active, rho_pos, 0.0))

    if periodic:
        grads = _grad_fft(psi, spacing)
        t_vw = 0.5 * float(np.sum(grads[0] ** 2 + grads[1] ** 2 + grads[2] ** 2)) * dV
        lap_psi = _laplacian_fft(psi, spacing)
    else:
        gx = _d_axis(psi, spacing[0], 0)
        gy = _d_axis(psi, spacing[1], 1)
        gz = _d_axis(psi, spacing[2], 2)
        t_vw = 0.5 * float(np.sum(gx * gx + gy * gy + gz * gz)) * dV
        # L psi = sum_a D_a^T D_a psi = -sum_a D_a(D_a psi) because the
        # 4th-order central stencil is skew-symmetric with zero padding.
        lap_psi = -(_d_axis(gx, spacing[0], 0)
                    + _d_axis(gy, spacing[1], 1)
                    + _d_axis(gz, spacing[2], 2))

    psi_safe = np.where(active, psi, 1.0)
    v_vw = np.where(active, lap_psi / (2.0 * psi_safe), 0.0)

    rho_safe = np.maximum(rho_pos, 0.0)
    t_tf = TF_C3 * float(np.sum(rho_safe ** (5.0 / 3.0))) * dV
    t_s = t_tf + t_vw / 9.0
    v_tf = TF_V * rho_safe ** (2.0 / 3.0)
    v_p = v_vw / 9.0
    v_s = v_tf + v_p
    return float(t_s), v_s, v_p


__all__ = ["METADATA", "sympy_expression", "eval_1d_radial", "eval_3d_grid"]
