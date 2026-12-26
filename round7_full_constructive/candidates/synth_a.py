#!/usr/bin/env python3
"""Response-invisible odds synthesis of quadratic Lindhard and filtered TF.

With w=|grad(sqrt(rho))|^2/2, t=C_TF*rho^(5/3), z0=w/t and
h=z0/(1+z0), the total functional is the homogeneous interpolation

  T_s=(1-h)*(T_vW+T_bulk)+h*(T_vW+T_BF).

T_bulk is the exact damped three-pole quadratic Lindhard functional.  T_BF
is the positive long-screen filtered-TF functional with a quartic gate.  At
UEG z0=h=0 and both Pauli energies equal T_TF.  For rho=rho0+eps*rho1,
z0 and h are O(eps^2), while the two channel energies differ only at O(eps^2).
Their interpolation term is therefore O(eps^4) and cannot contribute to the
quadratic energy.  Thus the complete bulk UEG/GEA2/GEA4/Lindhard
response, including K_hat(1)=-3/5 and the high-q limit, is unchanged.  Both
channels and h are degree-one homogeneous and vacuum decoupled.

Sources and screening use exact discrete q=G(log rho) chains.  The common
vW/BF energy uses the verifier's w=|G(sqrt(rho))|^2/2 convention; if c
multiplies delta*w, its exact contribution is G^*(c*G(sqrt(rho)))/(2*sqrt(rho)).
The crossover adjoint is included through lambda=(e_BF-e_bulk)*h'(z0),
delta*z0=delta*w/t-z0*delta*t/t.  The BF gate has F>0 and -80/81<=F'<=0,
so its direct vW coefficient has the analytic floor 1/81.  Positive parts of
U and B make the interpolated Pauli energy density nonnegative pointwise;
they are inactive in the Gate-0 UEG neighborhood and have exact masked
adjoints.  No parameter is
fitted to a benchmark: the pole constants come from exact response
constraints, beta=1/9 from GEA2, 120 from the BF GEA4 filter, Zc=9/8 from
the inverse GEA2 slope, and h is the parameter-free kinetic-ratio odds.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.special import gamma, gammainc, gammaincc

from verifier.operators import (
    grid3d_div,
    grid3d_grad,
    grid3d_helmholtz_grad_dot,
    grid3d_helmholtz_solve,
    grid3d_integrate,
    grid3d_laplacian,
    radial_grad,
    radial_grad_adjoint,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)
from verifier.schema import TF_C3, tf_potential, vw_potential_3d, vw_potential_radial

C_F = (3.0 * math.pi**2) ** (2.0 / 3.0)
A_D = 8.401082376196177493471159274520799
C1 = -9.814370156654914994514074322789937
C2 = 18.14816304600520199251019703250211
C3 = -7.333792889350286997996122709712177
BETA = 1.0 / 9.0
POW = 5.0 / 6.0
GAMMA = 3.0 * math.pi**2

GEA_A = 8.0 / 9.0
ELLIPTIC_B = 80.0 / 81.0
SCREEN_120 = 120.0
Z_CUTOFF = 9.0 / 8.0
DELTA = math.log(ELLIPTIC_B / GEA_A) ** 0.25
G4 = gamma(0.25) / 4.0
SPECIAL_X_CAP = 8.0
TAIL_FLOOR = 1.0e-30  # numerical identity-screening guard, not a physical scale
TAIL_REL_FLOOR = 1.0e-14  # radial potential roundoff guard, as in the BF Stage-1 repair

METADATA = {
    "name": "synth_a_lindhard_bf_positive_linear_odds",
    "empirical_parameters": [],
    "locality": "nonlocal",
    "claims_vP_nonnegative": False,
    "claims_vTF_excess_nonnegative": False,
    "description": (
        "Exact damped-three-pole Lindhard bulk interpolated to positive "
        "long-screen BF filtered TF by parameter-free linear kinetic-ratio "
        "odds; h=O(S), exact sqrt/log discrete adjoints and vacuum fallback."
    ),
}


def sympy_expression() -> str:
    return (
        "T_vW+(1-h(z0))*C_TF*Integral(f*positive_part(C1*u1+C2*u2+C3*u3))"
        "+h(z0)*Integral(positive_part(B)*quartic_gate(A/B)); "
        "f=rho^(5/6)*(1+3*pi^2*S^2)^(-1/4); "
        "u1=R_bulk*f; u2=R_bulk*u1; u3=R_bulk*u2; "
        "A=R_BF*w; B=R_BF*t; w=grad_sqrt_rho_sq/2; "
        "t=C_TF*rho^(5/3); z0=w/t; h=z0/(1+z0); "
        "response_invisible_odds_log_adjoint_synthesis"
    )


def _parts(rho):
    rho_p = np.maximum(np.asarray(rho, dtype=float), 0.0)
    active = rho_p > 0.0
    safe = np.where(active, rho_p, 1.0)
    return rho_p, active, safe


def _source(S):
    """phi=(1+3*pi^2*S^2)^(-1/4), evaluated without large-S overflow."""
    S = np.maximum(np.asarray(S, dtype=float), 0.0)
    small = S < 1.0e150
    logden = np.empty_like(S)
    if np.any(small):
        logden[small] = np.log1p(GAMMA * S[small] * S[small])
    if np.any(~small):
        logden[~small] = math.log(GAMMA) + 2.0 * np.log(S[~small])
    phi = np.exp(-0.25 * logden)
    ratio = np.empty_like(S)
    if np.any(small):
        ratio[small] = GAMMA * S[small] / (1.0 + GAMMA * S[small] * S[small])
    if np.any(~small):
        ratio[~small] = 1.0 / S[~small]
    return phi, -0.5 * phi * ratio


def _tail4(x):
    """Integral_x^infinity exp(-t^4) dt, stable for arbitrarily large |x|."""
    x = np.asarray(x, dtype=float)
    xc = np.clip(x, -SPECIAL_X_CAP, SPECIAL_X_CAP)
    x4 = xc * xc * xc * xc
    upper = G4 * gammaincc(0.25, x4)
    lower_plus_axis = G4 + G4 * gammainc(0.25, x4)
    return np.where(x >= 0.0, upper, lower_plus_axis)


K_SCREEN = ELLIPTIC_B * float(_tail4(np.array(-DELTA)))


def _gate(z):
    x = K_SCREEN * z - DELTA
    xc = np.clip(x, -SPECIAL_X_CAP, SPECIAL_X_CAP)
    f = (ELLIPTIC_B / K_SCREEN) * _tail4(x)
    fz = -ELLIPTIC_B * np.exp(-(xc * xc * xc * xc))
    return f, fz


def _bulk_fields(f, ell2, solve, grad_dot):
    u1 = solve(f, ell2)
    u2 = solve(u1, ell2)
    u3 = solve(u2, ell2)
    combined = C1 * u1 + C2 * u2 + C3 * u3
    sensitivity = (
        C1 * grad_dot(u1, u1)
        + 2.0 * C2 * grad_dot(u1, u2)
        + C3 * (2.0 * grad_dot(u1, u3) + grad_dot(u2, u2))
    )
    return f * combined, combined, ell2 * ell2 * sensitivity


def _positive_channels(rho, q2, w, solve, grad_dot):
    """Weighted channel adjoints; h is local and cannot leave the integrals."""
    kF2 = C_F * rho ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    t = TF_C3 * rho ** (5.0 / 3.0)
    t_safe = np.where(t > 0.0, t, 1.0)
    # log(z0) is finite even when rho^(2/3), t, or z0 itself under/overflows.
    logrho = np.log(rho)
    logw = np.where(w > 0.0, np.log(np.where(w > 0.0, w, 1.0)), -np.inf)
    logz = logw - (math.log(TF_C3) + (5.0 / 3.0) * logrho)
    az = np.abs(logz)
    small = np.log1p(np.exp(-az))
    h = np.exp(-np.logaddexp(0.0, -logz))
    # h=z0/(1+z0), hp=1/(1+z0)^2, evaluated without forming z0.
    loghp = -2.0 * (np.maximum(logz, 0.0) + small)
    hp = np.exp(loghp)
    logm = logz - math.log(Z_CUTOFF)
    screen_den_log = (
        2.0 * np.maximum(logm, 0.0) + np.log1p(np.exp(-2.0 * np.abs(logm)))
    )
    logkF2 = math.log(C_F) + (2.0 / 3.0) * logrho
    logell_bf = math.log(SCREEN_120) - logkF2 - screen_den_log
    ell_bf = np.exp(logell_bf)
    logt = math.log(TF_C3) + (5.0 / 3.0) * logrho
    log_chi = -np.logaddexp(0.0, -2.0 * logm)
    log_chi_over_z = logz - (2.0 * math.log(Z_CUTOFF) + screen_den_log)
    ell_w = -np.exp(math.log(2.0) + logell_bf + log_chi_over_z - logt)
    ell_t = np.exp(math.log(2.0) + logell_bf + log_chi - logt)
    compute = rho > TAIL_FLOOR
    h = np.where(compute, h, 0.0)
    hp = np.where(compute, hp, 0.0)
    ell_bf = np.where(compute, ell_bf, 0.0)
    ell_w = np.where(compute, ell_w, 0.0)
    ell_t = np.where(compute, ell_t, 0.0)

    # Bulk resolvents and the adjoint resolvents for output weight 1-h.
    den_bulk = A_D * (kF2 + BETA * q2 * (1.0 + S))
    ell_bulk = 1.0 / den_bulk
    f = rho ** POW * phi
    u1 = solve(f, ell_bulk)
    u2 = solve(u1, ell_bulk)
    u3 = solve(u2, ell_bulk)
    U = C1 * u1 + C2 * u2 + C3 * u3
    positive_bulk = U > 0.0
    e_bulk = TF_C3 * f * np.maximum(U, 0.0)
    g_bulk = (1.0 - h) * positive_bulk
    v1 = solve(g_bulk * f, ell_bulk)
    v2 = solve(v1, ell_bulk)
    v3 = solve(v2, ell_bulk)
    U_adj = C1 * v1 + C2 * v2 + C3 * v3
    M = TF_C3 * (g_bulk * U + U_adj)
    sensitivity = (
        C1 * grad_dot(v1, u1)
        + C2 * (grad_dot(v1, u2) + grad_dot(v2, u1))
        + C3 * (grad_dot(v1, u3) + grad_dot(v2, u2) + grad_dot(v3, u1))
    )
    H = TF_C3 * ell_bulk * ell_bulk * sensitivity
    direct_bulk = (
        M * f / rho * (POW - (2.0 / 3.0) * S * phip / phi)
        + H * A_D * (2.0 / 3.0) * (kF2 - BETA * q2 * S) / rho
    )
    flux_bulk = (
        M * f * phip / (2.0 * phi * kF2)
        + 2.0 * A_D * BETA * H * (1.0 + 2.0 * S)
    )

    # BF resolvents and their output-h-weighted adjoints.
    A = solve(w, ell_bf)
    B = solve(t, ell_bf)
    B_safe = np.where(B > 0.0, B, 1.0)
    z = np.where(B > 0.0, A / B_safe, 0.0)
    gate, gate_z = _gate(z)
    positive_b = B > 0.0
    e_bf = np.maximum(B, 0.0) * gate
    H_bf = solve(h * positive_b * gate_z, ell_bf)
    K_bf = solve(h * positive_b * (gate - gate_z * z), ell_bf)
    face = -grad_dot(H_bf, A) - grad_dot(K_bf, B)
    Cw = H_bf + face * ell_w
    Ct = K_bf + face * ell_t
    v_ell = -(2.0 / 3.0) * face * ell_bf / rho

    # The remaining product-rule term Delta(e)*delta(h).
    lam = (e_bf - e_bulk) * hp
    cross_w = lam / t_safe
    # hp*z0 = h*(1-h), without ever forming z0.
    cross_t = -(e_bf - e_bulk) * h * (1.0 - h) / t_safe
    return {
        "w": w,
        "e_bulk": e_bulk,
        "e_bf": e_bf,
        "h": h,
        "direct_bulk": direct_bulk,
        "flux_bulk": flux_bulk,
        "Cw": Cw,
        "Ct": Ct,
        "v_ell": v_ell,
        "cross_w": cross_w,
        "cross_t": cross_t,
    }

def _eval_1d_radial_uncached(r, rho):
    r = np.asarray(r, dtype=float)
    rho_p, active, safe = _parts(rho)
    if r.ndim != 1 or rho_p.shape != r.shape or r.size < 4:
        raise ValueError("r and rho must be matching 1D arrays with at least 4 points")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError("radial grid must be strictly increasing and positive")
    if not np.all(active):
        return _eval_radial_vacuum(r, rho_p, active, safe)

    q = radial_grad(np.log(safe), r)
    q2 = q * q
    psi = np.sqrt(rho_p)
    gpsi = radial_grad(psi, r)
    w = 0.5 * gpsi * gpsi
    solve = lambda x, e: radial_helmholtz_solve(x, e, r)
    gd = lambda a, b: radial_helmholtz_grad_dot(a, b, r)
    c = _positive_channels(rho_p, q2, w, solve, gd)

    def w_adjoint(coeff):
        return radial_grad_adjoint(coeff * gpsi, r) / (2.0 * psi)

    v_vw = w_adjoint(np.ones_like(rho_p))
    v_bulk = c["direct_bulk"] + radial_grad_adjoint(c["flux_bulk"] * q, r) / rho_p
    v_bf = w_adjoint(c["Cw"]) + c["Ct"] * tf_potential(rho_p) + c["v_ell"]
    v_cross = w_adjoint(c["cross_w"]) + c["cross_t"] * tf_potential(rho_p)
    h = c["h"]
    t_s = radial_integrate(c["w"] + (1.0 - h) * c["e_bulk"] + h * c["e_bf"], r)
    v_s = v_vw + v_bulk + v_bf + v_cross
    v_vw_std = vw_potential_radial(r, rho_p)
    tail_active = rho_p > TAIL_REL_FLOOR * float(np.max(rho_p))
    v_s = np.where(tail_active, v_s, v_vw_std)
    return (
        float(t_s), v_s, v_s - v_vw_std,
        v_s - tf_potential(rho_p),
    )



_RADIAL_CACHE = None


def eval_1d_radial(r, rho):
    """Memoize the verifier callback's exact repeat of the objective density."""
    global _RADIAL_CACHE
    r_arr = np.asarray(r, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    if _RADIAL_CACHE is not None:
        r0, rho0, result0 = _RADIAL_CACHE
        if r_arr.shape == r0.shape and rho_arr.shape == rho0.shape:
            if np.array_equal(r_arr, r0) and np.array_equal(rho_arr, rho0):
                return result0
    result = _eval_1d_radial_uncached(r_arr, rho_arr)
    _RADIAL_CACHE = (r_arr.copy(), rho_arr.copy(), result)
    return result

def eval_3d_grid(rho, grid: dict[str, Any]):
    rho_p, active, safe = _parts(rho)
    if rho_p.ndim != 3:
        raise ValueError("rho must be a 3D array")
    if tuple(rho_p.shape) != tuple(grid.get("shape", rho_p.shape)):
        raise ValueError("rho shape does not match grid['shape']")
    if not np.all(active):
        return _eval_3d_vacuum(rho_p, active, safe, grid)

    gq = grid3d_grad(np.log(safe), grid)
    q2 = sum(q * q for q in gq)
    psi = np.sqrt(rho_p)
    gp = grid3d_grad(psi, grid)
    w = 0.5 * sum(g * g for g in gp)
    solve = lambda x, e: grid3d_helmholtz_solve(x, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid)
    c = _positive_channels(rho_p, q2, w, solve, gd)

    def w_adjoint(coeff):
        flux = tuple(coeff * g for g in gp)
        return -grid3d_div(flux, grid) / (2.0 * psi)

    v_vw = w_adjoint(np.ones_like(rho_p))
    flux_bulk = tuple(c["flux_bulk"] * q for q in gq)
    v_bulk = c["direct_bulk"] - grid3d_div(flux_bulk, grid) / rho_p
    v_bf = w_adjoint(c["Cw"]) + c["Ct"] * tf_potential(rho_p) + c["v_ell"]
    v_cross = w_adjoint(c["cross_w"]) + c["cross_t"] * tf_potential(rho_p)
    h = c["h"]
    t_s = grid3d_integrate(c["w"] + (1.0 - h) * c["e_bulk"] + h * c["e_bf"], grid)
    v_s = v_vw + v_bulk + v_bf + v_cross
    return (
        float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid),
        v_s - tf_potential(rho_p),
    )


def _eval_radial_vacuum(r, rho_p, active, safe):
    """Vacuum-decoupled bulk fallback; the BF energy is exactly zero in vacuum."""
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    psi_r = radial_grad(psi, r)
    t_vw = radial_integrate(0.5 * psi_r * psi_r, r)
    v_vw = np.where(active, radial_grad_adjoint(psi_r, r) / (2.0 * psi_safe), 0.0)
    gr = radial_grad(rho_p, r)
    q2 = gr * gr / (safe * safe)
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    ell2 = np.where(active, 1.0 / (A_D * (kF2 + BETA * q2 * (1.0 + S))), 0.0)
    f = rho_p ** POW * phi
    solve = lambda x, e: radial_helmholtz_solve(x, e, r)
    gd = lambda a, b: radial_helmholtz_grad_dot(a, b, r)
    ed, U, H = _bulk_fields(f, ell2, solve, gd)
    t_p = TF_C3 * radial_integrate(ed, r)
    H *= TF_C3
    direct = (
        2.0 * TF_C3 * U * f / safe * (POW - (8.0 / 3.0) * S * phip / phi)
        + H * A_D * ((2.0 / 3.0) * kF2 - 2.0 * BETA * q2
                     - (14.0 / 3.0) * BETA * q2 * S) / safe
    )
    flux = (
        TF_C3 * U * f * phip / (phi * kF2 * safe * safe)
        + 2.0 * A_D * BETA * H * (1.0 + 2.0 * S) / (safe * safe)
    ) * gr
    v_p = np.where(active, direct + radial_grad_adjoint(flux, r), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_radial(r, rho_p), v_s - tf_potential(rho_p)


def _eval_3d_vacuum(rho_p, active, safe, grid):
    """Compact-support fallback with exact zero vacuum screening."""
    psi = np.sqrt(rho_p)
    psi_safe = np.where(active, psi, 1.0)
    gp = grid3d_grad(psi, grid)
    t_vw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    if bool(grid.get("periodic", True)):
        v_vw = np.where(active, -0.5 * grid3d_laplacian(psi, grid) / psi_safe, 0.0)
    else:
        v_vw = vw_potential_3d(rho_p, grid)
    gr = grid3d_grad(rho_p, grid)
    q2 = sum(g * g for g in gr) / (safe * safe)
    kF2 = C_F * safe ** (2.0 / 3.0)
    S = q2 / (4.0 * kF2)
    phi, phip = _source(S)
    ell2 = np.where(active, 1.0 / (A_D * (kF2 + BETA * q2 * (1.0 + S))), 0.0)
    f = rho_p ** POW * phi
    solve = lambda x, e: grid3d_helmholtz_solve(x, e, grid, tol=1.0e-13, maxiter=3000)
    gd = lambda a, b: grid3d_helmholtz_grad_dot(a, b, grid)
    ed, U, H = _bulk_fields(f, ell2, solve, gd)
    t_p = TF_C3 * grid3d_integrate(ed, grid)
    H *= TF_C3
    direct = (
        2.0 * TF_C3 * U * f / safe * (POW - (8.0 / 3.0) * S * phip / phi)
        + H * A_D * ((2.0 / 3.0) * kF2 - 2.0 * BETA * q2
                     - (14.0 / 3.0) * BETA * q2 * S) / safe
    )
    coeff = (
        TF_C3 * U * f * phip / (phi * kF2 * safe * safe)
        + 2.0 * A_D * BETA * H * (1.0 + 2.0 * S) / (safe * safe)
    )
    flux = tuple(coeff * g for g in gr)
    v_p = np.where(active, direct - grid3d_div(flux, grid), 0.0)
    t_s = t_vw + t_p
    v_s = v_vw + v_p
    return float(t_s), v_s, v_s - vw_potential_3d(rho_p, grid), v_s - tf_potential(rho_p)
