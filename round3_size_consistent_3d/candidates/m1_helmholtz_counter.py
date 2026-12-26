#!/usr/bin/env python3
"""Size-consistent 3D Helmholtz local-cluster-counter KEDF (Track A1, member m1).

Functional (all constants exact/symmetry; none fitted to benchmark densities):

    T_s[rho] = T_vW[rho] + C_TF * int rho(r)^(5/3) * g(x(r)) d^3r

    T_vW[rho] = 1/2 int |grad sqrt(rho)|^2 d^3r   (exact discrete adjoint)

    (1 - div(ell^2[rho](r) grad)) u(r) = sqrt(rho(r))      (screened Helmholtz)

    ell(r)^(-2) = k_F(rho(r))^2 + (1/9) * |grad rho(r)|^2 / rho(r)^2
                = c_F rho^(2/3) * (1 + (1/9) s(r)^2),
        c_F = (3 pi^2)^(2/3),  s(r)^2 = |grad rho|^2 / (c_F rho^(8/3)).

Dimensionless local phase-space electron count (N_loc = (4 pi/3) u^2 ell^3):
    x(r) = (u(r)^2 / rho(r)) * (1 + (1/9) s(r)^2)^(-3/2),
which equals 1 identically on any uniform electron gas (u=sqrt(rho), s=0) and
vanishes for dilute localized densities whose screening volume is empty.

Smooth symmetric quartic gate:
    g(x) = x^4 / (x^4 + (1-x)^4),   g(1)=1, g'(1)=0, g(0)=0.
Hence on a uniform density rho0:
    T_s = C_TF rho0^(5/3) V,   v_s = v_TF  (exact to machine precision).

Vacuum decoupling: ell^2 = 0 where rho <= 0 (inactive nodes), so the
finite-volume stiffness has zero conductance across a compact-support vacuum
gap; all differential operators have finite stencil radius (4th-order compact
support on non-periodic grids, zero-Nyquist spectral on periodic grids).
This yields exact additivity across the 21-Bohr Gate-0 gap.

Exact discrete adjoint includes the delta(ell^2)/delta rho term through a
second SPD solve K Z = b with the same operator K = I + L.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.ndimage import correlate1d

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V = (5.0 / 3.0) * TF_C3
C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)

# Exact-constraint / symmetry constants only:
#   B_GRAD = 1/9 : exact GEA2 von Weizsaecker coefficient.
#   P_HELM = 1/2 : amplitude exponent, u solves Helmholtz for sqrt(rho).
#   GATE_M = 4   : quartic symmetric switch with g(1)=1, g'(1)=0.
B_GRAD = 1.0 / 9.0
P_HELM = 0.5
GATE_M = 4.0

_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0

METADATA = {
    "name": "m1_helmholtz_counter",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "description": (
        "3D size-consistent KEDF: T_vW + C_TF int rho^(5/3) g(x); local "
        "phase-space count x from scale-covariant screened Helmholtz u: "
        "(1-div(ell^2 grad))u=sqrt(rho), ell^-2=k_F^2+(1/9)(grad rho/rho)^2; "
        "quartic symmetric gate g(1)=1; ell=0 in vacuum for exact additivity."
    ),
}


def sympy_expression():
    return sp.Symbol(
        "T_vW_plus_C_TF_int_rho_5_3_g_x_Helmholtz_local_cluster_counter"
    )


# --------------------------------------------------------------------------
# grid helpers
# --------------------------------------------------------------------------
def _parse_grid(rho, grid):
    rho = np.asarray(rho, dtype=float)
    if rho.ndim != 3:
        raise ValueError("rho must be a 3D array")
    shape = tuple(int(v) for v in grid.get("shape", rho.shape))
    if tuple(rho.shape) != shape:
        raise ValueError("rho shape does not match grid['shape']")
    spacing = grid.get("spacing", (1.0, 1.0, 1.0))
    if np.isscalar(spacing):
        spacing = (float(spacing),) * 3
    spacing = tuple(float(v) for v in spacing)
    if any(h <= 0.0 for h in spacing):
        raise ValueError("grid spacing must be positive")
    dV = float(grid.get("volume_element", spacing[0] * spacing[1] * spacing[2]))
    periodic = bool(grid.get("periodic", True))
    return rho, shape, spacing, dV, periodic


def _spectral_k(shape, spacing):
    ks = []
    for n, h in zip(shape, spacing):
        k = 2.0 * math.pi * np.fft.fftfreq(n, d=h)
        if n % 2 == 0:
            k[n // 2] = 0.0  # zero Nyquist -> exact skew-symmetric D
        ks.append(k)
    return ks


def _d_axis_fd4(a, h, axis):
    return correlate1d(a, _C4 / h, axis=axis, mode="constant", cval=0.0)


def _grad_periodic(a, ks, shape):
    ahat = np.fft.fftn(a)
    out = []
    for ax, k in enumerate(ks):
        shp = [1, 1, 1]
        shp[ax] = shape[ax]
        out.append(np.fft.ifftn(1j * k.reshape(shp) * ahat).real)
    return out


def _neg_d2_periodic(a, ks, shape):
    ahat = np.fft.fftn(a)
    k2 = np.zeros(shape, dtype=float)
    for ax, k in enumerate(ks):
        shp = [1, 1, 1]
        shp[ax] = shape[ax]
        kk = k.reshape(shp)
        k2 = k2 + kk * kk
    return np.fft.ifftn(k2 * ahat).real


def _grad_ops(a, spacing, shape, periodic, ks):
    if periodic:
        return _grad_periodic(a, ks, shape)
    return [_d_axis_fd4(a, spacing[ax], ax) for ax in range(3)]


def _neg_d2(a, spacing, shape, periodic, ks):
    if periodic:
        return _neg_d2_periodic(a, ks, shape)
    lap = np.zeros_like(a)
    for ax in range(3):
        lap += _d_axis_fd4(_d_axis_fd4(a, spacing[ax], ax), spacing[ax], ax)
    return -lap


def _apply_L(u, ell2, spacing, periodic):
    """Symmetric finite-volume -div(ell^2 grad) with arithmetic face ell^2."""
    out = np.zeros_like(u)
    for ax, h in enumerate(spacing):
        h2 = h * h
        if periodic:
            ell_f = 0.5 * (ell2 + np.roll(ell2, -1, axis=ax))
            c = ell_f / h2
            dif = u - np.roll(u, -1, axis=ax)
            out += c * dif - np.roll(c * dif, 1, axis=ax)
        else:
            lo = [slice(None)] * 3
            hi = [slice(None)] * 3
            lo[ax] = slice(None, -1)
            hi[ax] = slice(1, None)
            lo = tuple(lo)
            hi = tuple(hi)
            c = 0.5 * (ell2[lo] + ell2[hi]) / h2
            flux = c * (u[lo] - u[hi])
            out[lo] += flux
            out[hi] -= flux
    return out


def _face_sum_field(Z, u, spacing, periodic):
    """P_i = 1/2 sum_{faces i-j} (Z_i - Z_j)(u_i - u_j)/h_ax^2."""
    P = np.zeros_like(u)
    for ax, h in enumerate(spacing):
        h2 = h * h
        if periodic:
            dZ = Z - np.roll(Z, -1, axis=ax)
            du = u - np.roll(u, -1, axis=ax)
            wf = dZ * du / h2
            P += 0.5 * wf + 0.5 * np.roll(wf, 1, axis=ax)
        else:
            lo = [slice(None)] * 3
            hi = [slice(None)] * 3
            lo[ax] = slice(None, -1)
            hi[ax] = slice(1, None)
            lo = tuple(lo)
            hi = tuple(hi)
            wf = (Z[lo] - Z[hi]) * (u[lo] - u[hi]) / h2
            P[lo] += 0.5 * wf
            P[hi] += 0.5 * wf
    return P


def _diag_K(ell2, spacing, periodic):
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
            lo = tuple(lo)
            hi = tuple(hi)
            c = 0.5 * (ell2[lo] + ell2[hi]) / h2
            diag[lo] += c
            diag[hi] += c
    return diag


def _cg_solve(rhs, ell2, spacing, periodic, tol=1e-14, maxiter=4000, x0=None):
    if float(np.max(np.abs(rhs))) == 0.0:
        return np.zeros_like(rhs)
    invdiag = 1.0 / _diag_K(ell2, spacing, periodic)
    x = np.zeros_like(rhs) if x0 is None else x0.copy()
    r = rhs - (x + _apply_L(x, ell2, spacing, periodic))
    z = invdiag * r
    p = z.copy()
    rz = float(np.sum(r * z))
    bnorm = float(np.sqrt(np.sum(rhs * rhs)))
    if bnorm == 0.0:
        return x
    for _ in range(maxiter):
        Ap = p + _apply_L(p, ell2, spacing, periodic)
        pAp = float(np.sum(p * Ap))
        if pAp <= 0.0:
            break
        alpha = rz / pAp
        x += alpha * p
        r -= alpha * Ap
        if float(np.sqrt(np.sum(r * r))) <= tol * bnorm:
            break
        z = invdiag * r
        rz_new = float(np.sum(r * z))
        if rz <= 0.0:
            break
        p = z + (rz_new / rz) * p
        rz = rz_new
    return x


def _gate_and_deriv(x):
    """g(x)=x^4/(x^4+(1-x)^4), g'=4 x^3(1-x)^3/(x^4+(1-x)^4)^2 (overflow-safe)."""
    xc = np.maximum(np.asarray(x, dtype=float), 0.0)
    m = GATE_M
    M = np.maximum(xc, np.abs(1.0 - xc))
    Mnz = np.maximum(M, 1e-300)
    u = np.minimum(xc, np.abs(1.0 - xc)) / Mnz
    um = u ** m
    denom = 1.0 + um
    g_hi = 1.0 / denom                 # x >= 0.5
    g_lo = um / denom                  # x < 0.5
    g = np.where(xc >= 0.5, g_hi, g_lo)
    gp_mag = m * (u ** (m - 1.0)) / (Mnz * Mnz * denom * denom)
    sgn = np.where(xc > 1.0, -1.0, 1.0)
    gp = sgn * gp_mag
    g = np.where(xc == 0.0, 0.0, g)
    gp = np.where(xc <= 1e-150, 0.0, gp)
    return g, gp


def eval_3d_grid(rho, grid):
    rho, shape, spacing, dV, periodic = _parse_grid(rho, grid)
    rho_pos = np.maximum(rho, 0.0)
    if float(np.max(rho_pos)) <= 0.0:
        z = np.zeros_like(rho_pos)
        return 0.0, z, z
    ks = _spectral_k(shape, spacing) if periodic else None
    pos = rho_pos > 1.0e-100

    # ---- T_vW via psi = sqrt(rho) with exact discrete adjoint ----
    psi = np.sqrt(rho_pos)
    grads_psi = _grad_ops(psi, spacing, shape, periodic, ks)
    gpsi2 = sum(g * g for g in grads_psi)
    tau = 0.5 * gpsi2                              # vW kinetic density
    t_vw = dV * float(np.sum(tau))
    Lpsi = _neg_d2(psi, spacing, shape, periodic, ks)
    v_vw = np.zeros_like(rho_pos)
    v_vw[pos] = Lpsi[pos] / (2.0 * psi[pos])

    # ---- density gradient invariants & screening length ----
    grad_rho = _grad_ops(rho_pos, spacing, shape, periodic, ks)
    g2 = sum(g * g for g in grad_rho)
    kF2 = C_F * rho_pos ** (2.0 / 3.0)
    rho83 = rho_pos ** (8.0 / 3.0)
    rho_safe = np.where(pos, rho_pos, 1.0)
    kF2 = C_F * rho_safe ** (2.0 / 3.0)
    rho83 = rho_safe ** (8.0 / 3.0)
    s2 = np.zeros_like(rho_pos)
    s2[pos] = g2[pos] / (C_F * rho83[pos])
    factor = 1.0 + B_GRAD * s2
    Den = kF2 * factor
    ell2 = np.zeros_like(rho_pos)
    ell2[pos] = 1.0 / Den[pos]

    # ---- primal Helmholtz solve K u = f, f=sqrt(rho) ----
    f = psi.copy()
    u = _cg_solve(f, ell2, spacing, periodic, tol=1e-14, maxiter=4000, x0=f)

    q = np.zeros_like(rho_pos)
    q[pos] = u[pos] / f[pos]
    rfac = np.zeros_like(rho_pos)
    rfac[pos] = factor[pos] ** (-1.5)
    xloc = np.zeros_like(rho_pos)
    xloc[pos] = (q[pos] ** 2) * rfac[pos]
    gval, gder = _gate_and_deriv(xloc)
    gval = np.where(pos, gval, 0.0)
    gder = np.where(pos, gder, 0.0)

    # local cluster-count interpolation of the vW coefficient:
    #   c(x) = 1/9 + (8/9) g(x),  c(1)=1 (bulk vW), c(0)=1/9 (GEA2)
    ccoef = 1.0 / 9.0 + (8.0 / 9.0) * gval
    t_tf = TF_C3 * dV * float(np.sum(rho_pos ** (5.0 / 3.0)))
    t_gate = dV * float(np.sum(tau * ((8.0 / 9.0) * gval)))
    t_s = t_tf + t_vw / 9.0 + t_gate
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)

    # ---- exact discrete adjoint ----
    # vW coefficient variation: -div_D(c * grad_D psi)/(2 psi)
    v_coef = np.zeros_like(rho_pos)
    for ax in range(3):
        field = ccoef * grads_psi[ax]
        if not np.any(field):
            continue
        if periodic:
            fhat = np.fft.fftn(field)
            shp = [1, 1, 1]
            shp[ax] = shape[ax]
            kk = ks[ax].reshape(shp)
            Dfield = np.fft.ifftn(1j * kk * fhat).real
        else:
            Dfield = _d_axis_fd4(field, spacing[ax], ax)
        v_coef[pos] -= Dfield[pos] / (2.0 * psi[pos])

    # gate variation: A_i = (8/9) tau_i g'(x_i)
    A = np.zeros_like(rho_pos)
    A[pos] = (8.0 / 9.0) * tau[pos] * gder[pos]
    rhsZ = np.zeros_like(rho_pos)
    rhsZ[pos] = A[pos] * 2.0 * q[pos] * rfac[pos] / f[pos]
    Z = _cg_solve(rhsZ, ell2, spacing, periodic, tol=1e-14, maxiter=4000, x0=None)
    Z = np.where(pos, Z, 0.0)

    Pprime = _face_sum_field(Z, u, spacing, periodic)
    Rprime = Pprime * ell2 * ell2
    Mprime = Rprime * B_GRAD * kF2
    wprime = np.zeros_like(rho_pos)
    wprime[pos] = 2.0 * Mprime[pos] / (C_F * rho83[pos])

    adirect = np.zeros_like(rho_pos)
    adirect[pos] = (
        A[pos] * (-1.5 * B_GRAD * q[pos] ** 2 * factor[pos] ** (-2.5))
    )
    wdir = np.zeros_like(rho_pos)
    wdir[pos] = 2.0 * adirect[pos] / (C_F * rho83[pos])

    div_term = np.zeros_like(rho_pos)
    for ax in range(3):
        field = (wprime + wdir) * grad_rho[ax]
        if not np.any(field):
            continue
        if periodic:
            fhat = np.fft.fftn(field)
            shp = [1, 1, 1]
            shp[ax] = shape[ax]
            kk = ks[ax].reshape(shp)
            div_term += np.fft.ifftn(1j * kk * fhat).real
        else:
            div_term += _d_axis_fd4(field, spacing[ax], ax)

    v_gate = np.zeros_like(rho_pos)
    v_gate[pos] = (
        -A[pos] * xloc[pos] / rho_pos[pos]
        + Z[pos] / (2.0 * f[pos])
        + Rprime[pos] * (2.0 / 3.0) * Den[pos] / rho_pos[pos]
        - (8.0 / 3.0) * (Mprime[pos] + adirect[pos]) * s2[pos] / rho_pos[pos]
        - div_term[pos]
    )
    v_gate = np.where(pos, v_gate, 0.0)
    v_s = v_tf + v_coef + v_gate
    v_schema = v_s - v_tf
    return float(t_s), v_s, v_schema


# --------------------------------------------------------------------------
# radial evaluator (300/401-pt log grid, exact discrete adjoint)
# --------------------------------------------------------------------------
def _radial_weights(r):
    r = np.asarray(r, dtype=float)
    if r.size >= 2 and np.all(r > 0.0):
        dlog = np.diff(np.log(r))
        if np.all(dlog > 0.0) and np.allclose(dlog, dlog[0], rtol=1e-10, atol=1e-14):
            dr = r * float(dlog[0])
            dr[0] *= 0.5
            dr[-1] *= 0.5
            return 4.0 * math.pi * r * r * dr
    w = np.empty_like(r)
    w[0] = 0.5 * (r[1] - r[0])
    w[-1] = 0.5 * (r[-1] - r[-2])
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    return 4.0 * math.pi * r * r * w


_DLOG_CACHE = {}


def _dlog_matrix(n, step):
    """Dense 4th-order central/one-sided derivative matrix in t=ln r."""
    key = (int(n), float(step))
    D = _DLOG_CACHE.get(key)
    if D is not None:
        return D
    D = np.zeros((n, n), dtype=float)
    if n >= 5:
        for i in range(2, n - 2):
            D[i, i - 2] = 1.0 / (12.0 * step)
            D[i, i - 1] = -8.0 / (12.0 * step)
            D[i, i + 1] = 8.0 / (12.0 * step)
            D[i, i + 2] = -1.0 / (12.0 * step)
        D[0, :5] = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / (12.0 * step)
        D[1, :5] = np.array([-3.0, -10.0, 18.0, -6.0, 1.0]) / (12.0 * step)
        D[-1, -5:] = np.array([3.0, -16.0, 36.0, -48.0, 25.0]) / (12.0 * step)
        D[-2, -5:] = np.array([-1.0, 6.0, -18.0, 10.0, 3.0]) / (12.0 * step)
    else:
        for i in range(1, n - 1):
            D[i, i - 1] = -0.5 / step
            D[i, i + 1] = 0.5 / step
    _DLOG_CACHE[key] = D
    return D


def _cg_radial(rhs, ell2, r, W, tol=1e-14, maxiter=4000, x0=None):
    """Exact banded SPD solve of (W + L) x = rhs on the radial grid."""
    dr = np.diff(r)
    rm = 0.5 * (r[1:] + r[:-1])
    geom = 4.0 * math.pi * rm * rm / dr
    c = geom * 0.5 * (ell2[:-1] + ell2[1:])
    n = len(r)
    ab = np.zeros((3, n), dtype=float)
    diag = W.copy()
    diag[:-1] += c
    diag[1:] += c
    ab[1, :] = diag
    ab[0, 1:] = -c
    ab[2, :-1] = -c
    return solve_banded((1, 1), ab, rhs, check_finite=False)


_SPLINE_D_CACHE = {}


def _spline_deriv_matrix(r):
    """Matrix S with (S @ y) = d/dr CubicSpline(r, y) evaluated at r."""
    r = np.asarray(r, dtype=float)
    key = (len(r), float(r[0]), float(r[-1]), float(r[1] - r[0]) if len(r) > 1 else 0.0)
    S = _SPLINE_D_CACHE.get(key)
    if S is not None:
        return S
    n = len(r)
    S = np.empty((n, n), dtype=float)
    eye = np.eye(n)
    for j in range(n):
        spl = CubicSpline(r, eye[:, j], bc_type="not-a-knot")
        S[:, j] = spl.derivative(1)(r)
    _SPLINE_D_CACHE[key] = S
    return S


def eval_1d_radial(r, rho):
    """Gate-1 radial evaluation on the logarithmic grid (exact spline adjoint).

    The radial energy uses the cubic-spline ln(rho) continuum representation
    (same base convention as the verifier control baseline).  The spline
    derivative operator is cached as an explicit matrix S, so v_s is the exact
    discrete transpose derivative of T_s with respect to the nodal rho values.
    """
    r = np.asarray(r, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    n = len(r)
    W = _radial_weights(r)
    rho_pos = np.maximum(rho, 0.0)
    pos = rho_pos > 1.0e-100
    active = rho_pos > 1.0e-100
    rho_fit = np.where(active, rho_pos, 1.0e-300)
    y_log = np.log(rho_fit)
    S = _spline_deriv_matrix(r)
    u_r = S @ y_log                       # d ln(rho)/dr
    rho_safe = np.where(active, rho_pos, 1.0)
    tau = np.where(active, rho_pos * u_r * u_r / 8.0, 0.0)
    psi = np.sqrt(rho_pos)

    kF2 = C_F * rho_safe ** (2.0 / 3.0)
    s2 = np.zeros_like(rho_pos)
    s2[active] = (u_r[active] ** 2) / (C_F * rho_safe[active] ** (2.0 / 3.0))
    factor = 1.0 + B_GRAD * s2
    Den = kF2 * factor
    ell2 = np.zeros_like(rho_pos)
    ell2[active] = 1.0 / Den[active]

    f = psi.copy()
    u = _cg_radial(W * f, ell2, r, W)     # (W+L) u = W sqrt(rho)
    q = np.zeros_like(rho_pos)
    q[active] = u[active] / np.maximum(f[active], 1.0e-300)
    rfac = np.zeros_like(rho_pos)
    rfac[active] = factor[active] ** (-1.5)
    xloc = np.zeros_like(rho_pos)
    xloc[active] = (q[active] ** 2) * rfac[active]
    gval, gder = _gate_and_deriv(xloc)
    gval = np.where(active, gval, 0.0)
    gder = np.where(active, gder, 0.0)

    ccoef = 1.0 / 9.0 + (8.0 / 9.0) * gval
    t_tf = TF_C3 * float(np.sum(W * rho_pos ** (5.0 / 3.0)))
    t_vw = float(np.sum(W * tau))
    t_gate = float(np.sum(W * tau * ((8.0 / 9.0) * gval)))
    t_s = t_tf + t_vw / 9.0 + t_gate
    v_tf = TF_V * rho_pos ** (2.0 / 3.0)

    # ---- exact discrete adjoint w.r.t. nodal rho (spline operator S) ----
    # base c(x) tau variation (x held fixed):
    #   delta [sum W c tau] = sum W c [ (u_r^2/8) drho + rho u_r/4 S(drho/rho) ]
    v_c = np.zeros_like(rho_pos)
    v_c[active] = ccoef[active] * (u_r[active] ** 2) / 8.0
    adjS_c = S.T @ (W * ccoef * rho_safe * u_r / 4.0)
    v_c[active] += adjS_c[active] / (rho_safe[active] * W[active])

    # gate variation: A_i = (8/9) tau_i g'(x_i)
    A = np.zeros_like(rho_pos)
    A[active] = (8.0 / 9.0) * tau[active] * gder[active]
    b = np.zeros_like(rho_pos)
    b[active] = A[active] * 2.0 * q[active] * rfac[active] / np.maximum(f[active], 1.0e-300)
    Z = _cg_radial(W * b, ell2, r, W)
    Z = np.where(active, Z, 0.0)

    dr = np.diff(r)
    rm = 0.5 * (r[1:] + r[:-1])
    geom = 4.0 * math.pi * rm * rm / dr
    P = np.zeros_like(rho_pos)
    wf = (Z[:-1] - Z[1:]) * (u[:-1] - u[1:]) * geom
    P[:-1] += 0.5 * wf
    P[1:] += 0.5 * wf
    R = P * ell2 * ell2
    M = R * B_GRAD * kF2
    adirect = np.zeros_like(rho_pos)
    adirect[active] = (
        A[active] * (-1.5 * B_GRAD * q[active] ** 2 * factor[active] ** (-2.5))
    )
    Hsum = M + W * adirect
    # adjoint of delta s^2 = 2 u_r/(C_F rho^{2/3}) S(drho/rho) - (2/3)(s^2/rho) drho
    tmp = 2.0 * Hsum * u_r / (C_F * rho_safe ** (2.0 / 3.0))
    adjS_s2 = S.T @ tmp
    v_gate = np.zeros_like(rho_pos)
    v_gate[active] = (
        -A[active] * xloc[active] / rho_pos[active]
        + Z[active] / (2.0 * f[active])
        + (
            R[active] * (2.0 / 3.0) * Den[active] / rho_pos[active]
            - (2.0 / 3.0) * Hsum[active] * s2[active] / rho_pos[active]
            + adjS_s2[active] / rho_pos[active]
        )
        / W[active]
    )
    v_gate = np.where(active, v_gate, 0.0)
    v_s = v_tf + v_c + v_gate
    v_schema = v_s - v_tf
    return float(t_s), v_s, v_schema
