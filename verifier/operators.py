#!/usr/bin/env python3
"""Standardized, read-only numerical operators for orbital-free KEDF evaluation.

All Round 4+ candidate modules MUST import their radial and 3D differential,
integration, and Helmholtz operators from this module instead of defining
custom finite-difference, spline, or quadrature stencils.

Conventions
-----------
1. Radial log-grid operators (Gate 1 convention):
   - `radial_weights(r)`   : spherical volume weights W_i = 4*pi*r_i^2*dr_i
                             matching Gate 1's exact log-grid quadrature
                             (`w_4pi_r2`, half-cells at endpoints; trapezoidal
                             fallback on non-logarithmic grids).
   - `radial_integrate(f, r)` : 3D spherical integral sum_i W_i f_i.
   - `radial_grad(f, r)`      : radial derivative df/dr = (1/r) df/d(ln r) via
                                5-point 4th-order finite differences in ln r.
   - `radial_laplacian(f, r)` : 3D spherical Laplacian
                                d^2f/dr^2 + (2/r) df/dr = (1/r^2)(d^2f/dt^2 + df/dt)
                                via 5-point 4th-order finite differences in t=ln r.
   - `radial_grad_adjoint(phi, r)`, `radial_divergence(flux, r)`,
     `radial_laplacian_adjoint(phi, r)`:
                                exact discrete W-adjoints under `radial_integrate`
                                so Gate 1 L-BFGS-B SCF directional derivatives
                                match to machine precision.
   - `radial_helmholtz_solve(rhs, ell2, r)` and
     `radial_helmholtz_grad_dot(w, u, r)`:
                                exact symmetric finite-volume solver and face
                                energy density for (1 - div(ell^2 grad)) u = rhs.

2. 3D grid operators (Gate 2 / Gate 3 periodic FFT convention, with automatic
   standardized 4th-order non-periodic finite-difference handling when
   `grid["periodic"] == False` in Gate 0 box checks):
   - `grid3d_integrate(f, grid)` : sum(f) * dV.
   - `grid3d_grad(f, grid)`      : (df/dx, df/dy, df/dz).  Exact zero-Nyquist
                                   spectral FFT gradient on periodic grids
                                   (skew-symmetric: D_a^T = -D_a); 5-point
                                   4th-order FD on non-periodic grids.
   - `grid3d_div(flux, grid)`    : d(fx)/dx + d(fy)/dy + d(fz)/dz (exact -grad^T
                                   on periodic grids).
   - `grid3d_laplacian(f, grid)` : 3D Laplacian.  Exact spectral FFT multiplier
                                   -(kx^2 + ky^2 + kz^2) with zeroed Nyquist
                                   on periodic grids so laplacian == div(grad)
                                   and <u, -laplacian v> == <grad u, grad v> to
                                   machine precision; 5-point 4th-order D2 on
                                   non-periodic grids.
   - `grid3d_helmholtz_solve(rhs, ell2, grid, ...)`:
                                   solves (1 - div(ell^2 grad)) u = rhs.
                                   Uses exact 1-shot 3D FFT inversion for
                                   constant scalar `ell2 >= 0` on periodic grids,
                                   and symmetric finite-volume preconditioned CG
                                   for spatially varying `ell2(r)` or
                                   non-periodic grids.
   - `grid3d_helmholtz_grad_dot(w, u, grid)`:
                                   exact discrete face-gradient inner product
                                   matching the finite-volume variation wrt ell^2.
"""
from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.linalg import solve_banded

# Read-only 5-point 4th-order finite-difference stencil coefficients.
_FD4_D1_INTERIOR = np.array([1.0, -8.0, 0.0, 8.0, -1.0], dtype=float) / 12.0
_FD4_D1_B0 = np.array([-25.0, 48.0, -36.0, 16.0, -3.0], dtype=float) / 12.0
_FD4_D1_B1 = np.array([-3.0, -10.0, 18.0, -6.0, 1.0], dtype=float) / 12.0
_FD4_D1_BN2 = np.array([-1.0, 6.0, -18.0, 10.0, 3.0], dtype=float) / 12.0
_FD4_D1_BN1 = np.array([3.0, -16.0, 36.0, -48.0, 25.0], dtype=float) / 12.0

_FD4_D2_INTERIOR = np.array([-1.0, 16.0, -30.0, 16.0, -1.0], dtype=float) / 12.0
_FD4_D2_B0 = np.array([35.0, -104.0, 114.0, -56.0, 11.0], dtype=float) / 12.0
_FD4_D2_B1 = np.array([11.0, -20.0, 6.0, 4.0, -1.0], dtype=float) / 12.0
_FD4_D2_BN2 = np.array([-1.0, 4.0, 6.0, -20.0, 11.0], dtype=float) / 12.0
_FD4_D2_BN1 = np.array([11.0, -56.0, 114.0, -104.0, 35.0], dtype=float) / 12.0

for _arr in (
    _FD4_D1_INTERIOR,
    _FD4_D1_B0,
    _FD4_D1_B1,
    _FD4_D1_BN2,
    _FD4_D1_BN1,
    _FD4_D2_INTERIOR,
    _FD4_D2_B0,
    _FD4_D2_B1,
    _FD4_D2_BN2,
    _FD4_D2_BN1,
):
    _arr.setflags(write=False)

_UNIFORM_LOG_CACHE: dict[tuple[int, float], tuple[np.ndarray, np.ndarray]] = {}
_K_CACHE: dict[
    tuple[tuple[int, int, int], tuple[float, float, float]],
    tuple[tuple[np.ndarray, np.ndarray, np.ndarray], np.ndarray],
] = {}


# ---------------------------------------------------------------------------
# Radial log-grid operators (Gate 1 convention)
# ---------------------------------------------------------------------------
def _validate_radial_inputs(f: Any, r: Any) -> tuple[np.ndarray, np.ndarray]:
    r_arr = np.asarray(r, dtype=float)
    f_arr = np.asarray(f, dtype=float)
    if r_arr.ndim != 1 or r_arr.size < 4:
        raise ValueError("radial grid r must be a 1D array with at least 4 points")
    if f_arr.shape != r_arr.shape:
        raise ValueError(f"radial field shape {f_arr.shape} does not match r shape {r_arr.shape}")
    if np.any(r_arr <= 0.0) or np.any(np.diff(r_arr) <= 0.0):
        raise ValueError("radial grid r must be strictly positive and strictly increasing")
    return f_arr, r_arr


def _uniform_log_step(r: np.ndarray) -> float | None:
    dlog = np.diff(np.log(r))
    if np.all(dlog > 0.0) and np.allclose(dlog, dlog[0], rtol=1.0e-10, atol=1.0e-14):
        return float(dlog[0])
    return None


def _uniform_fd4_matrices(n: int, h: float) -> tuple[np.ndarray, np.ndarray]:
    key = (int(n), round(float(h), 15))
    cached = _UNIFORM_LOG_CACHE.get(key)
    if cached is not None:
        return cached
    D1 = np.zeros((n, n), dtype=float)
    D2 = np.zeros((n, n), dtype=float)
    if n >= 5:
        c1 = _FD4_D1_INTERIOR / h
        c2 = _FD4_D2_INTERIOR / (h * h)
        for i in range(2, n - 2):
            D1[i, i - 2 : i + 3] = c1
            D2[i, i - 2 : i + 3] = c2
        D1[0, :5] = _FD4_D1_B0 / h
        D1[1, :5] = _FD4_D1_B1 / h
        D1[-2, -5:] = _FD4_D1_BN2 / h
        D1[-1, -5:] = _FD4_D1_BN1 / h
        D2[0, :5] = _FD4_D2_B0 / (h * h)
        D2[1, :5] = _FD4_D2_B1 / (h * h)
        D2[-2, -5:] = _FD4_D2_BN2 / (h * h)
        D2[-1, -5:] = _FD4_D2_BN1 / (h * h)
    else:
        # 4-point grid fallback (2nd-order three-point stencils).
        for i in range(1, n - 1):
            D1[i, i - 1] = -0.5 / h
            D1[i, i + 1] = 0.5 / h
            D2[i, i - 1] = 1.0 / (h * h)
            D2[i, i] = -2.0 / (h * h)
            D2[i, i + 1] = 1.0 / (h * h)
        D1[0, :3] = np.array([-1.5, 2.0, -0.5]) / h
        D1[-1, -3:] = np.array([0.5, -2.0, 1.5]) / h
        D2[0, :4] = np.array([2.0, -5.0, 4.0, -1.0]) / (h * h)
        D2[-1, -4:] = np.array([-1.0, 4.0, -5.0, 2.0]) / (h * h)
    D1.setflags(write=False)
    D2.setflags(write=False)
    _UNIFORM_LOG_CACHE[key] = (D1, D2)
    return D1, D2


def _nonuniform_t_matrices(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Second-order three-point derivative matrices in t = ln(r) for non-uniform r."""
    t = np.log(r)
    dt = np.diff(t)
    n = r.size
    D1 = np.zeros((n, n), dtype=float)
    for i in range(n):
        if i == 0:
            h0, h1 = dt[0], dt[1]
            D1[0, 0] = -(2.0 * h0 + h1) / (h0 * (h0 + h1))
            D1[0, 1] = (h0 + h1) / (h0 * h1)
            D1[0, 2] = -h0 / (h1 * (h0 + h1))
        elif i == n - 1:
            hm2, hm1 = dt[-2], dt[-1]
            D1[-1, -3] = hm1 / (hm2 * (hm1 + hm2))
            D1[-1, -2] = -(hm1 + hm2) / (hm1 * hm2)
            D1[-1, -1] = (2.0 * hm1 + hm2) / (hm1 * (hm1 + hm2))
        else:
            hm, hp = dt[i - 1], dt[i]
            D1[i, i - 1] = -hp / (hm * (hm + hp))
            D1[i, i] = (hp - hm) / (hm * hp)
            D1[i, i + 1] = hm / (hp * (hm + hp))
    D2 = D1 @ D1
    return D1, D2


def _radial_t_matrices(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    step = _uniform_log_step(r)
    if step is not None:
        return _uniform_fd4_matrices(r.size, step)
    return _nonuniform_t_matrices(r)


def radial_weights(r: np.ndarray) -> np.ndarray:
    """Spherical volume weights W_i = 4*pi*r_i^2*dr_i matching Gate 1 exactly."""
    r_arr = np.asarray(r, dtype=float)
    if r_arr.ndim != 1 or r_arr.size < 2 or np.any(r_arr <= 0.0) or np.any(np.diff(r_arr) <= 0.0):
        raise ValueError("radial grid r must be a positive, strictly increasing 1D array")
    step = _uniform_log_step(r_arr)
    if step is not None:
        dr = r_arr * step
        dr[0] *= 0.5
        dr[-1] *= 0.5
        return 4.0 * math.pi * r_arr * r_arr * dr
    w = np.empty_like(r_arr)
    w[0] = 0.5 * (r_arr[1] - r_arr[0])
    w[-1] = 0.5 * (r_arr[-1] - r_arr[-2])
    w[1:-1] = 0.5 * (r_arr[2:] - r_arr[:-2])
    return 4.0 * math.pi * r_arr * r_arr * w


def radial_integrate(f: np.ndarray, r: np.ndarray) -> float:
    """Integrate a 3D spherically symmetric scalar field f(r): int 4*pi*r^2 f(r) dr."""
    f_arr, r_arr = _validate_radial_inputs(f, r)
    W = radial_weights(r_arr)
    return float(np.sum(W * f_arr))


def radial_grad(f: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Radial derivative df/dr on Gate 1's logarithmic radial grid."""
    f_arr, r_arr = _validate_radial_inputs(f, r)
    D1, _ = _radial_t_matrices(r_arr)
    return (D1 @ f_arr) / r_arr


def radial_grad_adjoint(phi: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Exact discrete W-adjoint G_r^* phi = W^{-1} G_r^T (W phi) under radial_integrate.

    Satisfies radial_integrate(phi * radial_grad(f, r), r)
              == radial_integrate(radial_grad_adjoint(phi, r) * f, r)
    to machine precision (~1e-15), approaching -div(phi r_hat) in the continuum.
    """
    phi_arr, r_arr = _validate_radial_inputs(phi, r)
    W = radial_weights(r_arr)
    D1, _ = _radial_t_matrices(r_arr)
    return (D1.T @ ((W / r_arr) * phi_arr)) / W


def radial_divergence(flux: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Discrete spherical radial divergence matching -radial_grad_adjoint(flux, r)."""
    return -radial_grad_adjoint(flux, r)


def radial_laplacian(f: np.ndarray, r: np.ndarray) -> np.ndarray:
    """3D spherical Laplacian d^2f/dr^2 + (2/r) df/dr = (1/r^2)(d^2f/dt^2 + df/dt)."""
    f_arr, r_arr = _validate_radial_inputs(f, r)
    D1, D2 = _radial_t_matrices(r_arr)
    return (D2 @ f_arr + D1 @ f_arr) / (r_arr * r_arr)


def radial_laplacian_adjoint(phi: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Exact discrete W-adjoint L_r^* phi = W^{-1} L_r^T (W phi) under radial_integrate."""
    phi_arr, r_arr = _validate_radial_inputs(phi, r)
    W = radial_weights(r_arr)
    D1, D2 = _radial_t_matrices(r_arr)
    scaled = (W / (r_arr * r_arr)) * phi_arr
    return (D2.T @ scaled + D1.T @ scaled) / W


def radial_helmholtz_solve(
    rhs: np.ndarray,
    ell2: np.ndarray | float,
    r: np.ndarray,
) -> np.ndarray:
    """Solve (1 - div(ell^2 grad)) u = rhs on the 1D spherical radial grid.

    Uses the symmetric finite-volume discretization (W + L_rad(ell^2)) u = W * rhs,
    which is strictly self-adjoint with respect to `radial_weights(r)`:
        radial_integrate(w * radial_helmholtz_solve(rhs, ell2, r), r)
        == radial_integrate(radial_helmholtz_solve(w, ell2, r) * rhs, r).
    """
    rhs_arr, r_arr = _validate_radial_inputs(rhs, r)
    if np.ndim(ell2) == 0:
        ell2_val = float(ell2)
        if ell2_val < 0.0:
            raise ValueError("ell2 must be nonnegative")
        if ell2_val == 0.0:
            return rhs_arr.copy()
        ell2_arr = np.full_like(r_arr, ell2_val)
    else:
        ell2_arr, _ = _validate_radial_inputs(ell2, r_arr)
        if np.any(ell2_arr < 0.0):
            raise ValueError("ell2 must be nonnegative everywhere")
    W = radial_weights(r_arr)
    dr = np.diff(r_arr)
    rm = 0.5 * (r_arr[1:] + r_arr[:-1])
    geom = 4.0 * math.pi * rm * rm / dr
    cond = geom * 0.5 * (ell2_arr[:-1] + ell2_arr[1:])
    n = r_arr.size
    ab = np.zeros((3, n), dtype=float)
    diag = W.copy()
    diag[:-1] += cond
    diag[1:] += cond
    ab[1, :] = diag
    ab[0, 1:] = -cond
    ab[2, :-1] = -cond
    return solve_banded((1, 1), ab, W * rhs_arr, check_finite=False)


def radial_helmholtz_grad_dot(w: np.ndarray, u: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Exact discrete variation density (1/W) d<w, L_rad(ell^2) u>/d(ell^2_i).

    Approaches grad(w) . grad(u) = (dw/dr)(du/dr) in the continuum and gives the
    exact discrete adjoint term wrt spatially varying ell^2(r) under radial_integrate.
    """
    w_arr, r_arr = _validate_radial_inputs(w, r)
    u_arr, _ = _validate_radial_inputs(u, r_arr)
    W = radial_weights(r_arr)
    dr = np.diff(r_arr)
    rm = 0.5 * (r_arr[1:] + r_arr[:-1])
    geom = 4.0 * math.pi * rm * rm / dr
    face = 0.5 * geom * (w_arr[:-1] - w_arr[1:]) * (u_arr[:-1] - u_arr[1:])
    out = np.zeros_like(r_arr)
    out[:-1] += face
    out[1:] += face
    return out / W


# ---------------------------------------------------------------------------
# 3D grid operators (Gate 2/3 periodic FFT + Gate 0 non-periodic FD4)
# ---------------------------------------------------------------------------
def _parse_grid3d(
    f: Any,
    grid: Mapping[str, Any] | Sequence[float] | float,
    periodic_override: bool | None = None,
) -> tuple[np.ndarray, tuple[int, int, int], tuple[float, float, float], float, bool]:
    arr = np.asarray(f, dtype=float)
    if arr.ndim != 3:
        raise ValueError(f"3D grid field must have ndim == 3, got shape {arr.shape}")
    shape = (int(arr.shape[0]), int(arr.shape[1]), int(arr.shape[2]))
    if isinstance(grid, Mapping):
        if "shape" in grid and tuple(int(n) for n in grid["shape"]) != shape:
            raise ValueError(f"field shape {shape} does not match grid['shape']={grid['shape']}")
        raw_sp = grid.get("spacing", (1.0, 1.0, 1.0))
        if np.isscalar(raw_sp):
            spacing = (float(raw_sp), float(raw_sp), float(raw_sp))
        else:
            sp_list = tuple(float(v) for v in raw_sp)
            if len(sp_list) != 3:
                raise ValueError("grid['spacing'] must have length 3")
            spacing = (sp_list[0], sp_list[1], sp_list[2])
        dV = float(grid.get("volume_element", spacing[0] * spacing[1] * spacing[2]))
        periodic = bool(grid.get("periodic", True)) if periodic_override is None else bool(periodic_override)
    else:
        if np.isscalar(grid):
            h = float(grid)
            spacing = (h, h, h)
        else:
            sp_list = tuple(float(v) for v in grid)
            if len(sp_list) != 3:
                raise ValueError("spacing sequence must have length 3")
            spacing = (sp_list[0], sp_list[1], sp_list[2])
        dV = spacing[0] * spacing[1] * spacing[2]
        periodic = True if periodic_override is None else bool(periodic_override)
    if spacing[0] <= 0.0 or spacing[1] <= 0.0 or spacing[2] <= 0.0:
        raise ValueError("grid spacing must be strictly positive")
    return arr, shape, spacing, dV, periodic


def _periodic_k_vectors(
    shape: tuple[int, int, int],
    spacing: tuple[float, float, float],
) -> tuple[tuple[np.ndarray, np.ndarray, np.ndarray], np.ndarray]:
    key = (shape, tuple(round(h, 15) for h in spacing))
    cached = _K_CACHE.get(key)
    if cached is not None:
        return cached
    ks = []
    for axis, (n, h) in enumerate(zip(shape, spacing)):
        k = 2.0 * math.pi * np.fft.fftfreq(n, d=h)
        if n % 2 == 0:
            # Zero Nyquist frequency so first-derivative D_axis is strictly
            # real skew-symmetric and laplacian == div(grad) == -grad^T grad.
            k[n // 2] = 0.0
        reshape = [1, 1, 1]
        reshape[axis] = n
        kv = k.reshape(reshape)
        kv.setflags(write=False)
        ks.append(kv)
    k_tuple = (ks[0], ks[1], ks[2])
    k2 = ks[0] * ks[0] + ks[1] * ks[1] + ks[2] * ks[2]
    k2.setflags(write=False)
    _K_CACHE[key] = (k_tuple, k2)
    return k_tuple, k2


def _fd4_axis_d1(arr: np.ndarray, h: float, axis: int) -> np.ndarray:
    v = np.moveaxis(arr, axis, 0)
    n = v.shape[0]
    if n < 4:
        raise ValueError(f"non-periodic 3D grid axis {axis} needs at least 4 points, got {n}")
    out = np.empty_like(v)
    if n >= 5:
        out[2:-2] = (v[:-4] - 8.0 * v[1:-3] + 8.0 * v[3:-1] - v[4:]) / (12.0 * h)
        out[0] = (
            _FD4_D1_B0[0] * v[0]
            + _FD4_D1_B0[1] * v[1]
            + _FD4_D1_B0[2] * v[2]
            + _FD4_D1_B0[3] * v[3]
            + _FD4_D1_B0[4] * v[4]
        ) / h
        out[1] = (
            _FD4_D1_B1[0] * v[0]
            + _FD4_D1_B1[1] * v[1]
            + _FD4_D1_B1[2] * v[2]
            + _FD4_D1_B1[3] * v[3]
            + _FD4_D1_B1[4] * v[4]
        ) / h
        out[-2] = (
            _FD4_D1_BN2[0] * v[-5]
            + _FD4_D1_BN2[1] * v[-4]
            + _FD4_D1_BN2[2] * v[-3]
            + _FD4_D1_BN2[3] * v[-2]
            + _FD4_D1_BN2[4] * v[-1]
        ) / h
        out[-1] = (
            _FD4_D1_BN1[0] * v[-5]
            + _FD4_D1_BN1[1] * v[-4]
            + _FD4_D1_BN1[2] * v[-3]
            + _FD4_D1_BN1[3] * v[-2]
            + _FD4_D1_BN1[4] * v[-1]
        ) / h
    else:
        out[1:-1] = (v[2:] - v[:-2]) / (2.0 * h)
        out[0] = (-1.5 * v[0] + 2.0 * v[1] - 0.5 * v[2]) / h
        out[-1] = (0.5 * v[-3] - 2.0 * v[-2] + 1.5 * v[-1]) / h
    return np.moveaxis(out, 0, axis)


def _fd4_axis_d2(arr: np.ndarray, h: float, axis: int) -> np.ndarray:
    v = np.moveaxis(arr, axis, 0)
    n = v.shape[0]
    if n < 4:
        raise ValueError(f"non-periodic 3D grid axis {axis} needs at least 4 points, got {n}")
    out = np.empty_like(v)
    h2 = h * h
    if n >= 5:
        out[2:-2] = (
            -v[:-4] + 16.0 * v[1:-3] - 30.0 * v[2:-2] + 16.0 * v[3:-1] - v[4:]
        ) / (12.0 * h2)
        out[0] = (
            _FD4_D2_B0[0] * v[0]
            + _FD4_D2_B0[1] * v[1]
            + _FD4_D2_B0[2] * v[2]
            + _FD4_D2_B0[3] * v[3]
            + _FD4_D2_B0[4] * v[4]
        ) / h2
        out[1] = (
            _FD4_D2_B1[0] * v[0]
            + _FD4_D2_B1[1] * v[1]
            + _FD4_D2_B1[2] * v[2]
            + _FD4_D2_B1[3] * v[3]
            + _FD4_D2_B1[4] * v[4]
        ) / h2
        out[-2] = (
            _FD4_D2_BN2[0] * v[-5]
            + _FD4_D2_BN2[1] * v[-4]
            + _FD4_D2_BN2[2] * v[-3]
            + _FD4_D2_BN2[3] * v[-2]
            + _FD4_D2_BN2[4] * v[-1]
        ) / h2
        out[-1] = (
            _FD4_D2_BN1[0] * v[-5]
            + _FD4_D2_BN1[1] * v[-4]
            + _FD4_D2_BN1[2] * v[-3]
            + _FD4_D2_BN1[3] * v[-2]
            + _FD4_D2_BN1[4] * v[-1]
        ) / h2
    else:
        out[1:-1] = (v[2:] - 2.0 * v[1:-1] + v[:-2]) / h2
        out[0] = (2.0 * v[0] - 5.0 * v[1] + 4.0 * v[2] - v[3]) / h2
        out[-1] = (-v[-4] + 4.0 * v[-3] - 5.0 * v[-2] + 2.0 * v[-1]) / h2
    return np.moveaxis(out, 0, axis)


def grid3d_integrate(
    f: np.ndarray,
    grid: Mapping[str, Any] | Sequence[float] | float,
) -> float:
    """Integrate a 3D grid field: sum(f) * dV matching Gate 2/3 grid convention."""
    arr, _, _, dV, _ = _parse_grid3d(f, grid)
    return float(np.sum(arr) * dV)


def grid3d_grad(
    f: np.ndarray,
    grid: Mapping[str, Any] | Sequence[float] | float,
    *,
    periodic: bool | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute 3D gradient (df/dx, df/dy, df/dz).

    Uses exact spectral FFT differentiation on periodic grids (Gate 2/3 and
    Gate 0 periodic checks) and standardized 5-point 4th-order finite
    differences on non-periodic grids (Gate 0 box checks).
    """
    arr, shape, spacing, _, is_periodic = _parse_grid3d(f, grid, periodic)
    if is_periodic:
        ks, _ = _periodic_k_vectors(shape, spacing)
        hat = np.fft.fftn(arr)
        gx = np.fft.ifftn(1j * ks[0] * hat).real
        gy = np.fft.ifftn(1j * ks[1] * hat).real
        gz = np.fft.ifftn(1j * ks[2] * hat).real
        return gx, gy, gz
    return (
        _fd4_axis_d1(arr, spacing[0], 0),
        _fd4_axis_d1(arr, spacing[1], 1),
        _fd4_axis_d1(arr, spacing[2], 2),
    )


def grid3d_div(
    flux: Sequence[np.ndarray],
    grid: Mapping[str, Any] | Sequence[float] | float,
    *,
    periodic: bool | None = None,
) -> np.ndarray:
    """Compute 3D divergence d(fx)/dx + d(fy)/dy + d(fz)/dz.

    On periodic grids this is the exact negative discrete transpose (-grad^T)
    of `grid3d_grad`:
        grid3d_integrate(u * grid3d_div(flux, grid), grid)
        == -sum_a grid3d_integrate(grid3d_grad(u, grid)[a] * flux[a], grid).
    """
    if len(flux) != 3:
        raise ValueError("flux must be a 3-sequence (fx, fy, fz)")
    fx, shape, spacing, _, is_periodic = _parse_grid3d(flux[0], grid, periodic)
    fy = np.asarray(flux[1], dtype=float)
    fz = np.asarray(flux[2], dtype=float)
    if fy.shape != shape or fz.shape != shape:
        raise ValueError("all flux components must have the same 3D shape")
    if is_periodic:
        ks, _ = _periodic_k_vectors(shape, spacing)
        hat = (
            1j * ks[0] * np.fft.fftn(fx)
            + 1j * ks[1] * np.fft.fftn(fy)
            + 1j * ks[2] * np.fft.fftn(fz)
        )
        return np.fft.ifftn(hat).real
    return (
        _fd4_axis_d1(fx, spacing[0], 0)
        + _fd4_axis_d1(fy, spacing[1], 1)
        + _fd4_axis_d1(fz, spacing[2], 2)
    )


def grid3d_laplacian(
    f: np.ndarray,
    grid: Mapping[str, Any] | Sequence[float] | float,
    *,
    periodic: bool | None = None,
) -> np.ndarray:
    """Compute 3D Laplacian d^2f/dx^2 + d^2f/dy^2 + d^2f/dz^2.

    On periodic grids, equals `grid3d_div(grid3d_grad(f, grid), grid)` to
    machine precision (< 1e-15), preserving exact self-adjointness and exact
    discrete integration by parts with `grid3d_grad`.
    """
    arr, shape, spacing, _, is_periodic = _parse_grid3d(f, grid, periodic)
    if is_periodic:
        _, k2 = _periodic_k_vectors(shape, spacing)
        return np.fft.ifftn(-k2 * np.fft.fftn(arr)).real
    return (
        _fd4_axis_d2(arr, spacing[0], 0)
        + _fd4_axis_d2(arr, spacing[1], 1)
        + _fd4_axis_d2(arr, spacing[2], 2)
    )


def _apply_fv_neg_div_ell2_grad(
    u: np.ndarray,
    ell2: np.ndarray,
    spacing: tuple[float, float, float],
    periodic: bool,
) -> np.ndarray:
    out = np.zeros_like(u)
    for ax, h in enumerate(spacing):
        h2 = h * h
        if periodic:
            c = 0.5 * (ell2 + np.roll(ell2, -1, axis=ax)) / h2
            dif = u - np.roll(u, -1, axis=ax)
            out += c * dif - np.roll(c * dif, 1, axis=ax)
        else:
            lo = [slice(None)] * 3
            hi = [slice(None)] * 3
            lo[ax] = slice(None, -1)
            hi[ax] = slice(1, None)
            lo_t, hi_t = tuple(lo), tuple(hi)
            c = 0.5 * (ell2[lo_t] + ell2[hi_t]) / h2
            flux = c * (u[lo_t] - u[hi_t])
            out[lo_t] += flux
            out[hi_t] -= flux
    return out


def _fv_helmholtz_diag(
    ell2: np.ndarray,
    spacing: tuple[float, float, float],
    periodic: bool,
) -> np.ndarray:
    diag = np.ones_like(ell2)
    for ax, h in enumerate(spacing):
        h2 = h * h
        if periodic:
            c = 0.5 * (ell2 + np.roll(ell2, -1, axis=ax)) / h2
            diag += c + np.roll(c, 1, axis=ax)
        else:
            lo = [slice(None)] * 3
            hi = [slice(None)] * 3
            lo[ax] = slice(None, -1)
            hi[ax] = slice(1, None)
            lo_t, hi_t = tuple(lo), tuple(hi)
            c = 0.5 * (ell2[lo_t] + ell2[hi_t]) / h2
            diag[lo_t] += c
            diag[hi_t] += c
    return diag


def grid3d_helmholtz_solve(
    rhs: np.ndarray,
    ell2: np.ndarray | float,
    grid: Mapping[str, Any] | Sequence[float] | float,
    *,
    periodic: bool | None = None,
    tol: float = 1.0e-13,
    maxiter: int = 3000,
) -> np.ndarray:
    """Solve the self-adjoint screened Helmholtz PDE (1 - div(ell^2 grad)) u = rhs.

    - Constant scalar `ell2 >= 0` on a periodic 3D grid: exact 1-shot 3D FFT
      spectral inversion u_hat(k) = rhs_hat(k) / (1 + ell2 * |k|^2).
    - Spatially varying 3D `ell2(r) >= 0` or non-periodic 3D grid: exact
      symmetric finite-volume SPD solve via Jacobi-preconditioned Conjugate
      Gradient (decoupling identically across vacuum regions where ell2 == 0).
    """
    rhs_arr, shape, spacing, _, is_periodic = _parse_grid3d(rhs, grid, periodic)
    if float(np.max(np.abs(rhs_arr))) == 0.0:
        return np.zeros_like(rhs_arr)

    if np.ndim(ell2) == 0:
        ell2_val = float(ell2)
        if ell2_val < 0.0:
            raise ValueError("ell2 must be nonnegative")
        if ell2_val == 0.0:
            return rhs_arr.copy()
        if is_periodic:
            _, k2 = _periodic_k_vectors(shape, spacing)
            return np.fft.ifftn(np.fft.fftn(rhs_arr) / (1.0 + ell2_val * k2)).real
        ell2_arr = np.full_like(rhs_arr, ell2_val)
    else:
        ell2_arr = np.asarray(ell2, dtype=float)
        if ell2_arr.shape != shape:
            raise ValueError(f"ell2 shape {ell2_arr.shape} does not match rhs shape {shape}")
        if np.any(ell2_arr < 0.0):
            raise ValueError("ell2 must be nonnegative everywhere")
        if float(np.max(ell2_arr)) == 0.0:
            return rhs_arr.copy()

    inv_diag = 1.0 / _fv_helmholtz_diag(ell2_arr, spacing, is_periodic)
    x = inv_diag * rhs_arr
    r = rhs_arr - (x + _apply_fv_neg_div_ell2_grad(x, ell2_arr, spacing, is_periodic))
    bnorm = float(math.sqrt(float(np.sum(rhs_arr * rhs_arr))))
    if float(math.sqrt(float(np.sum(r * r)))) <= tol * bnorm:
        return x
    z = inv_diag * r
    p = z.copy()
    rz = float(np.sum(r * z))
    for _ in range(maxiter):
        Ap = p + _apply_fv_neg_div_ell2_grad(p, ell2_arr, spacing, is_periodic)
        pAp = float(np.sum(p * Ap))
        if pAp <= 0.0:
            break
        alpha = rz / pAp
        x += alpha * p
        r -= alpha * Ap
        if float(math.sqrt(float(np.sum(r * r)))) <= tol * bnorm:
            break
        z = inv_diag * r
        rz_new = float(np.sum(r * z))
        if rz <= 0.0:
            break
        p = z + (rz_new / rz) * p
        rz = rz_new
    return x


def grid3d_helmholtz_grad_dot(
    w: np.ndarray,
    u: np.ndarray,
    grid: Mapping[str, Any] | Sequence[float] | float,
    *,
    periodic: bool | None = None,
) -> np.ndarray:
    """Exact discrete variation density d<w, L_FV(ell^2) u>/d(ell^2_i) (per cell).

    Approaches grad(w) . grad(u) in the continuum and provides the exact
    discrete adjoint sensitivity wrt spatially varying ell^2(r) when paired
    with `grid3d_helmholtz_solve(rhs, ell2_array, grid)`.
    """
    w_arr, shape, spacing, _, is_periodic = _parse_grid3d(w, grid, periodic)
    u_arr = np.asarray(u, dtype=float)
    if u_arr.shape != shape:
        raise ValueError(f"u shape {u_arr.shape} does not match w shape {shape}")
    out = np.zeros_like(u_arr)
    for ax, h in enumerate(spacing):
        h2 = h * h
        if is_periodic:
            wf = (w_arr - np.roll(w_arr, -1, axis=ax)) * (u_arr - np.roll(u_arr, -1, axis=ax)) / h2
            out += 0.5 * wf + 0.5 * np.roll(wf, 1, axis=ax)
        else:
            lo = [slice(None)] * 3
            hi = [slice(None)] * 3
            lo[ax] = slice(None, -1)
            hi[ax] = slice(1, None)
            lo_t, hi_t = tuple(lo), tuple(hi)
            wf = (w_arr[lo_t] - w_arr[hi_t]) * (u_arr[lo_t] - u_arr[hi_t]) / h2
            out[lo_t] += 0.5 * wf
            out[hi_t] += 0.5 * wf
    return out


__all__ = [
    "grid3d_div",
    "grid3d_grad",
    "grid3d_helmholtz_grad_dot",
    "grid3d_helmholtz_solve",
    "grid3d_integrate",
    "grid3d_laplacian",
    "radial_divergence",
    "radial_grad",
    "radial_grad_adjoint",
    "radial_helmholtz_grad_dot",
    "radial_helmholtz_solve",
    "radial_integrate",
    "radial_laplacian",
    "radial_laplacian_adjoint",
    "radial_weights",
]
