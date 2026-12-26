#!/usr/bin/env python3
"""Round-5 verification for the -kappa*Integral(ell^-5) VSP supremum.

Only train-free synthetic densities are used. All 3D differential, integration,
and Helmholtz operations come from verifier.operators. The script writes
vsp_verification.json beside itself and exits nonzero if a check fails.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import sympy as sp
from scipy.optimize import minimize, minimize_scalar

HERE = Path(__file__).resolve()
for parent in HERE.parents:
    if (parent / "verifier" / "operators.py").is_file():
        sys.path.insert(0, str(parent))
        break
else:
    raise RuntimeError("repository root containing verifier/operators.py not found")

from verifier.operators import (  # noqa: E402
    grid3d_grad,
    grid3d_helmholtz_grad_dot,
    grid3d_helmholtz_solve,
    grid3d_integrate,
)
from verifier.schema import TF_C3  # noqa: E402

M = sp.Rational(5, 3)
MF = 5.0 / 3.0
KAPPA = 1.0
RESULTS: list[dict] = []


def record(name: str, passed: bool, **data) -> None:
    RESULTS.append({"name": name, "status": "PASS" if passed else "FAIL", **data})


def grid_planar(n: int, L: float) -> dict:
    # Three transverse planes make this a genuine 3D grid, while all densities
    # and screening fields are independent of y,z for cheap reproducibility.
    h = L / n
    return {
        "shape": (n, 3, 3),
        "spacing": (h, h, h),
        "cell": (L, 3.0 * h, 3.0 * h),
        "periodic": True,
        "volume_element": h**3,
    }


def x_coordinates(n: int, L: float) -> np.ndarray:
    h = L / n
    return (np.arange(n, dtype=float) - n // 2) * h


def planar_profile(x: np.ndarray, grid: dict) -> np.ndarray:
    return np.broadcast_to(x[:, None, None], tuple(grid["shape"])).copy()


def compact_bump(X: np.ndarray, center: float, radius: float = 2.0) -> np.ndarray:
    s = (X - center) / radius
    s2 = s * s
    out = np.zeros_like(X)
    inside = s2 < 1.0
    out[inside] = np.exp(1.0 - 1.0 / (1.0 - s2[inside]))
    return out


def normalize_mass(rho: np.ndarray, grid: dict, mass: float) -> np.ndarray:
    return rho * (mass / grid3d_integrate(rho, grid))


def fields(rho: np.ndarray, ell2, grid: dict):
    u = grid3d_helmholtz_solve(rho, ell2, grid, tol=1.0e-12, maxiter=3000)
    rhs = MF * TF_C3 * np.maximum(u, 0.0) ** (2.0 / 3.0)
    w = grid3d_helmholtz_solve(rhs, ell2, grid, tol=1.0e-12, maxiter=3000)
    phi = TF_C3 * grid3d_integrate(np.maximum(u, 0.0) ** MF, grid)
    if np.ndim(ell2) == 0:
        cost = KAPPA * float(np.prod(grid["cell"])) * float(ell2) ** (-2.5)
        g = None
    else:
        cost = KAPPA * grid3d_integrate(np.asarray(ell2) ** (-2.5), grid)
        g = grid3d_helmholtz_grad_dot(w, u, grid)
    return u, w, phi, cost, g


def scalar_objective(z: float, rho: np.ndarray, grid: dict, details: bool = False):
    ell = math.exp(float(z))
    ell2 = ell * ell
    u, w, phi, cost, _ = fields(rho, ell2, grid)
    value = phi - cost
    if details:
        return value, {"ell": ell, "u": u, "w": w, "Phi": phi, "cost": cost}
    return value


def optimize_scalar(rho: np.ndarray, grid: dict, zmax: float = 12.0):
    opt = minimize_scalar(
        lambda z: -scalar_objective(z, rho, grid),
        bounds=(-10.0, zmax),
        method="bounded",
        options={"xatol": 2.0e-12, "maxiter": 300},
    )
    if not opt.success:
        raise RuntimeError(f"scalar optimization failed: {opt.message}")
    value, data = scalar_objective(opt.x, rho, grid, details=True)
    data.update({"log_ell": float(opt.x), "objective": value, "optimizer_success": True})
    return data


def symbolic_checks() -> None:
    lam, ell, rho, dV, kappa, C, a, V, k = sp.symbols(
        "lambda ell rho dV kappa C a V k", positive=True
    )
    q = sp.symbols("q", positive=True)
    cost_q = -kappa * q ** sp.Rational(-5, 2)
    d_cost_dq = sp.diff(cost_q, q)
    d_cost_dq_at_ell = sp.simplify(d_cost_dq.subs(q, ell**2))
    d_cost_dell = sp.simplify(d_cost_dq_at_ell * 2 * ell)
    record(
        "sympy_cost_chain_rule",
        sp.simplify(d_cost_dq_at_ell - 5 * kappa / (2 * ell**7)) == 0
        and sp.simplify(d_cost_dell - 5 * kappa / ell**6) == 0,
        d_cost_dq=str(d_cost_dq_at_ell),
        d_cost_dell=str(d_cost_dell),
    )
    ell_lam = ell / lam
    rho_lam = lam**3 * rho
    dV_lam = dV / lam**3
    ratios = {
        "u": sp.simplify(rho_lam / (lam**3 * rho)),
        "TF": sp.simplify((rho_lam ** M * dV_lam) / (lam**2 * rho**M * dV)),
        "ell_cost": sp.simplify((ell_lam**-5 * dV_lam) / (lam**2 * ell**-5 * dV)),
        "w": sp.simplify((rho_lam ** sp.Rational(2, 3)) / (lam**2 * rho ** sp.Rational(2, 3))),
    }
    record("sympy_lambda2_covariance", all(v == 1 for v in ratios.values()), ratios={k: str(v) for k, v in ratios.items()})

    # One nonzero Fourier mode, constant periodic ell. R_ell rho = rho0 +
    # a*cos(kx)/(1+ell^2*k^2). Integrating cos^2 gives the exact B below.
    rho0 = sp.symbols("rho0", positive=True)
    x_mode = sp.symbols("x_mode", real=True)
    period = 2 * sp.pi / k
    # Number of identical periods needed to fill V, times the integral over
    # one period of [a*cos(kx)/k^2]^2.
    integral_eta2 = sp.simplify(
        (V / period)
        * sp.integrate(a**2 * sp.cos(k * x_mode) ** 2 / k**4, (x_mode, 0, period))
    )
    B_derived = sp.simplify(
        sp.Rational(1, 2) * C * M * (M - 1) * rho0 ** (M - 2) * integral_eta2
    )
    B = 5 * C * V * a**2 * rho0 ** sp.Rational(-1, 3) / (18 * k**4)
    H = C * V * rho0 ** M
    J_large = H + B * ell**-4 - kappa * V * ell**-5
    derivative = sp.diff(J_large, ell)
    expected_derivative = -4 * B * ell**-5 + 5 * kappa * V * ell**-6
    record(
        "sympy_large_ell_asymptotics",
        sp.simplify(B_derived - B) == 0 and sp.simplify(derivative - expected_derivative) == 0,
        H=str(H),
        integral_eta2=str(integral_eta2),
        B_derived=str(B_derived),
        B=str(B),
        J=str(J_large),
        dJ_dell=str(derivative),
        interpretation="B>0 for a nonuniform mode; J>H for all sufficiently large finite ell, while uniform B=0 gives J=T_TF-kappa*V*ell^-5.",
    )

    x = sp.symbols("x", positive=True)
    cross_at_equal = sp.simplify((2 * x) ** M - 2 * x**M - (2**M - 2) * x**M)
    record("sympy_positive_cross_term", cross_at_equal == 0 and 2**MF - 2 > 0, equal_amplitudes_residual=str(cross_at_equal), factor_2_power_minus_2=2**MF - 2)


def smooth_periodic_checks() -> None:
    n, L = 40, 2.0 * math.pi
    grid = grid_planar(n, L)
    x = x_coordinates(n, L)
    X = planar_profile(x, grid)
    a = 0.18
    rho = 1.0 + a * np.cos(X)
    volume = float(np.prod(grid["cell"]))
    H = TF_C3 * volume
    B_exact = 5.0 * TF_C3 * volume * a * a / 18.0
    asymptotics = []
    for ell in (30.0, 100.0, 300.0):
        _, _, phi, cost, _ = fields(rho, ell * ell, grid)
        B_numeric = ell**4 * (phi - H)
        asymptotics.append({"ell": ell, "B_numeric": B_numeric, "B_exact": B_exact, "relative_error": abs(B_numeric - B_exact) / B_exact, "Phi_minus_H": phi - H, "cost": cost})
    record("numeric_large_ell_B", asymptotics[-1]["relative_error"] < 1.0e-4, trials=asymptotics)

    opt = optimize_scalar(rho, grid)
    z_uniform = (-2.0, 0.0, 2.0, 4.0, 8.0)
    uniform = np.ones_like(rho)
    uniform_J = [scalar_objective(z, uniform, grid) for z in z_uniform]
    ttf = TF_C3 * grid3d_integrate(uniform**MF, grid)
    uniform_limit_errors = [abs(j - (ttf - KAPPA * volume * math.exp(-5.0 * z))) for j, z in zip(uniform_J, z_uniform)]
    record(
        "numeric_finite_inhomogeneous_maximizer_and_UEG_nonattainment",
        opt["optimizer_success"] and opt["objective"] > H and all(np.diff(uniform_J) > 0) and max(uniform_limit_errors) < 1.0e-8,
        inhomogeneous={k: v for k, v in opt.items() if k not in ("u", "w")},
        H_large_ell=H,
        uniform_log_ell=list(z_uniform),
        uniform_objectives=uniform_J,
        uniform_TTF=ttf,
        uniform_limit_identity_max_abs_error=max(uniform_limit_errors),
        uniform_maximizer="not attained; ell -> infinity",
    )

    scaling = []
    for lam in (0.55, 1.37, 2.0):
        grid_l = grid_planar(n, L / lam)
        rho_l = lam**3 * rho
        opt_l = optimize_scalar(rho_l, grid_l)
        expected = lam**2 * opt["objective"]
        rel = abs(opt_l["objective"] - expected) / abs(expected)
        ell_ratio = opt_l["ell"] / opt["ell"]
        scaling.append({"lambda": lam, "E_scaled": opt_l["objective"], "lambda2_E": expected, "relative_error": rel, "ell_scaled_over_ell_base": ell_ratio, "expected_ell_ratio": 1.0 / lam})
    record("numeric_optimized_lambda2_scaling", max(t["relative_error"] for t in scaling) < 2.0e-9, trials=scaling)

    eta = 0.35 + 0.15 * np.cos(X) + 0.10 * np.cos(2.0 * X)
    eps = 2.0e-4

    def energy(t: float) -> float:
        return optimize_scalar(rho + t * eta, grid)["objective"]

    fd = (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)
    w = opt["w"]
    adj = grid3d_integrate(w * eta, grid)
    rel = abs(fd - adj) / max(abs(fd), abs(adj))
    record("numeric_danskin_nonzero_mean_derivative", rel < 2.0e-8, FD4=fd, adjoint_integral=adj, relative_error=rel, min_w=float(np.min(w)), epsilon=eps)

    # Full partial-derivative identity on the standardized variable-coefficient
    # finite-volume Helmholtz discretization.
    q0 = np.full_like(rho, opt["ell"] ** 2)
    u0, w0, phi0, cost0, g0 = fields(rho, q0, grid)
    J0 = phi0 - cost0
    drho = 0.04 * (0.35 + 0.15 * np.cos(X) + 0.10 * np.cos(2 * X))
    dq = 0.03 * q0 * (0.4 + 0.2 * np.cos(X) - 0.1 * np.cos(2 * X))
    ep = 1.0e-5

    def fixed_field_energy(sign: float) -> float:
        _, _, phi, cost, _ = fields(rho + sign * ep * drho, q0 + sign * ep * dq, grid)
        return phi - cost

    partial_fd = (fixed_field_energy(1.0) - fixed_field_energy(-1.0)) / (2.0 * ep)
    partial_adj = grid3d_integrate(w0 * drho + (-g0 + (5.0 * KAPPA / 2.0) * q0 ** (-3.5)) * dq, grid)
    partial_rel = abs(partial_fd - partial_adj) / max(abs(partial_fd), abs(partial_adj), 1.0e-30)
    record("numeric_full_field_adjoint_chain_rule", partial_rel < 2.0e-7, FD2=partial_fd, adjoint=partial_adj, relative_error=partial_rel, J0=J0)


def packet_checks() -> None:
    # Direct and wrapped periodic gaps are both 22 Bohr (>21); each mass is 1.2.
    n, L = 128, 52.0
    grid = grid_planar(n, L)
    x = x_coordinates(n, L)
    X = planar_profile(x, grid)
    A = normalize_mass(compact_bump(X, -13.0), grid, 1.2)
    B = normalize_mass(compact_bump(X, +13.0), grid, 1.2)
    AB = A + B
    opt_a = optimize_scalar(A, grid)
    opt_ab = optimize_scalar(AB, grid)
    ell_a = opt_a["ell"]
    value_trial, trial = scalar_objective(math.log(ell_a), AB, grid, details=True)
    u_a = opt_a["u"]
    u_b = trial["u"] - u_a
    cross_density = np.maximum(trial["u"], 0.0) ** MF - np.maximum(u_a, 0.0) ** MF - np.maximum(u_b, 0.0) ** MF
    cross = TF_C3 * grid3d_integrate(cross_density, grid)
    delta_lower = cross + KAPPA * float(np.prod(grid["cell"])) * ell_a**-5
    optimized_error = opt_ab["objective"] - 2.0 * opt_a["objective"]
    volume = float(np.prod(grid["cell"]))
    H_a = TF_C3 * 1.2**MF * volume ** (-2.0 / 3.0)
    H_ab = TF_C3 * 2.4**MF * volume ** (-2.0 / 3.0)
    H_error = H_ab - 2.0 * H_a
    H_error_formula = (2.0**MF - 2.0) * H_a
    record(
        "numeric_21Bohr_scalar_supremum_size_consistency_obstruction",
        delta_lower > 1.0e-8 and optimized_error >= delta_lower - 1.0e-8 and abs(H_error - H_error_formula) < 1.0e-10,
        vacuum_gap_Bohr=22.0,
        particle_mass_each=1.2,
        ell_A_star=ell_a,
        E_A_scalar=opt_a["objective"],
        E_AB_scalar=opt_ab["objective"],
        additivity_error_optimized=optimized_error,
        rigorous_positive_lower_bound=delta_lower,
        lower_bound_formula="J_AB(ell_A*)-2 E_A = C_TF*Integral[(u_A+u_B)^(5/3)-u_A^(5/3)-u_B^(5/3)] + kappa*V*ell_A*^(-5)",
        cross_energy=cross,
        min_u_A=float(np.min(u_a)),
        min_u_B=float(np.min(u_b)),
        min_cross_density_where_both_positive=float(np.min(cross_density[(u_a > 0) & (u_b > 0)])),
        large_ell_H_A=H_a,
        large_ell_H_AB=H_ab,
        large_ell_additivity_error=H_error,
        large_ell_factor_error=H_error_formula,
        interpretation="Adding exactly additive T_vW does not cancel this positive Pauli-envelope error.",
    )

    q = 1.0 + 0.2 * np.cos(2.0 * math.pi * X / L) + 0.1 * np.cos(4.0 * math.pi * X / L)
    u, w, _, _, _ = fields(AB, q, grid)
    ux, uy, uz = grid3d_grad(u, grid)
    wx, wy, wz = grid3d_grad(w, grid)
    mid = n // 2
    lhs = ux[mid] * wx[mid] + uy[mid] * wy[mid] + uz[mid] * wz[mid]
    ell_mid = np.sqrt(q[mid])
    rhs = (5.0 * KAPPA / 2.0) * ell_mid**-7
    max_abs_lhs = float(np.max(np.abs(lhs)))
    record(
        "numeric_vacuum_midplane_EL_contradiction",
        max_abs_lhs < 1.0e-10 and float(np.min(rhs)) > 0.0,
        midplane_x=0.0,
        max_abs_gradw_dot_gradu_at_midplane=max_abs_lhs,
        min_EL_RHS_at_midplane=float(np.min(rhs)),
        max_EL_RHS_at_midplane=float(np.max(rhs)),
        ell_midplane_range=[float(np.min(ell_mid)), float(np.max(ell_mid))],
        equation="0 = grad(w).grad(u) = (5*kappa/2)*ell^(-7) > 0 for every finite ell",
    )


def fixed_transverse_grid(n: int, L: float = 52.0) -> dict:
    """Planar 3D grid whose physical transverse cell is fixed under refinement."""
    h = L / n
    return {
        "shape": (n, 3, 3),
        "spacing": (h, 1.0, 1.0),
        "cell": (L, 3.0, 3.0),
        "periodic": True,
        "volume_element": h,
    }


def optimize_field(
    rho: np.ndarray,
    grid: dict,
    maxiter: int = 600,
    perturbation: int = 0,
    zmax: float = 10.0,
) -> dict:
    """Maximize the discrete variable-field objective with its exact adjoint."""
    n = grid["shape"][0]
    scalar = optimize_scalar(rho, grid)

    diagnostics = {}

    def fg(z: np.ndarray):
        qx = np.exp(2.0 * z)
        q = np.broadcast_to(qx[:, None, None], rho.shape)
        u, w, phi, cost, g = fields(rho, q, grid)
        value = phi - cost
        grad_cells = -2.0 * q * g + 5.0 * KAPPA * q ** (-2.5)
        grad = np.sum(grad_cells * grid["volume_element"], axis=(1, 2))
        mass_rho = grid3d_integrate(rho, grid)
        rhs = MF * TF_C3 * np.maximum(u, 0.0) ** (2.0 / 3.0)
        mass_rhs = grid3d_integrate(rhs, grid)
        diagnostics["u_mass_rel_error"] = abs(grid3d_integrate(u, grid) - mass_rho) / max(abs(mass_rho), 1.0e-30)
        diagnostics["w_mass_rel_error"] = abs(grid3d_integrate(w, grid) - mass_rhs) / max(abs(mass_rhs), 1.0e-30)
        return value, grad

    z0 = np.full(n, math.log(scalar["ell"]))
    if perturbation:
        # Deterministic reflection-odd initialization to probe for a
        # symmetry-broken branch rather than assuming one does not exist.
        x = x_coordinates(n, float(grid["cell"][0]))
        z0 = z0 + perturbation * (
            0.45 * np.sin(2.0 * math.pi * x / grid["cell"][0])
            + 0.25 * np.sin(6.0 * math.pi * x / grid["cell"][0])
        )
    trial, _ = fg(np.full(n, math.log(scalar["ell"])))
    opt = minimize(
        lambda z: (lambda a: (-a[0], -a[1]))(fg(z)),
        z0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(-6.0, zmax)] * n,
        options={"maxiter": maxiter, "ftol": 2.0e-14, "gtol": 1.0e-9, "maxls": 30},
    )
    value, grad = fg(opt.x)
    reflection_error = float(np.max(np.abs(opt.x - opt.x[(-np.arange(n)) % n])))
    return {
        "objective": value,
        "constant_FV_trial": trial,
        "spectral_scalar_objective": scalar["objective"],
        "iterations": int(opt.nit),
        "optimizer_success": bool(opt.success),
        "optimizer_message": str(opt.message),
        "gradient_inf": float(np.max(np.abs(grad))),
        "u_mass_rel_error": diagnostics["u_mass_rel_error"],
        "w_mass_rel_error": diagnostics["w_mass_rel_error"],
        "ell_midplane": float(np.exp(opt.x[n // 2])),
        "ell_min": float(np.exp(np.min(opt.x))),
        "ell_max": float(np.exp(np.max(opt.x))),
        "ell_argmax_x": float(x_coordinates(n, float(grid["cell"][0]))[int(np.argmax(opt.x))]),
        "reflection_log_ell_max_error": reflection_error,
    }


def full_field_checks() -> None:
    # Converged A, B and symmetric-AB local maxima, followed by unrestricted
    # reflection-odd restarts and a larger-bound continuation.
    n = 64
    grid = fixed_transverse_grid(n)
    X = planar_profile(x_coordinates(n, 52.0), grid)
    A = normalize_mass(compact_bump(X, -13.0), grid, 1.2)
    B = normalize_mass(compact_bump(X, 13.0), grid, 1.2)
    opt_a = optimize_field(A, grid)
    opt_b = optimize_field(B, grid)
    opt_ab = optimize_field(A + B, grid)
    asymmetric_restarts = [optimize_field(A + B, grid, perturbation=p) for p in (1, -1)]
    continuation = optimize_field(A + B, grid, maxiter=800, perturbation=1, zmax=14.0)
    symmetric_error = opt_ab["objective"] - opt_a["objective"] - opt_b["objective"]
    best_error = continuation["objective"] - opt_a["objective"] - opt_b["objective"]
    base_converged = all(o["optimizer_success"] for o in (opt_a, opt_b, opt_ab))
    boundary_sequences = [*asymmetric_restarts, continuation]
    record(
        "numeric_full_field_22Bohr_additivity_failure",
        base_converged
        and symmetric_error > 0.01
        and max(o["gradient_inf"] for o in (opt_a, opt_b, opt_ab)) < 1.0e-7
        and max(o["gradient_inf"] for o in boundary_sequences) < 1.0e-7
        and max(max(o["u_mass_rel_error"], o["w_mass_rel_error"]) for o in (opt_a, opt_b, opt_ab, *boundary_sequences)) < 1.0e-8
        and min(o["objective"] for o in asymmetric_restarts) > opt_ab["objective"] + 1.0e-3
        and min(o["ell_max"] for o in asymmetric_restarts) > 1.0e4
        and continuation["objective"] >= max(o["objective"] for o in asymmetric_restarts)
        and continuation["ell_max"] > 1.0e6,
        vacuum_gap_Bohr=22.0,
        grid_x_points=n,
        E_A=opt_a["objective"],
        E_B=opt_b["objective"],
        E_AB_best_boundary_sequence=continuation["objective"],
        additivity_error_best=best_error,
        symmetric_local_additivity_error=symmetric_error,
        A=opt_a,
        B=opt_b,
        symmetric_local_AB=opt_ab,
        asymmetric_AB_boundary_sequences=asymmetric_restarts,
        larger_bound_continuation=continuation,
        scope="A, B and symmetric AB are converged local maxima. Reflection-odd runs find higher boundary-seeking sequences with small adjoint gradients, not attained maxima; this is numerical evidence, not a continuum global-supremum proof.",
    )

    # The finite-volume face product is O(h^4) at a smooth midplane extremum,
    # rather than exactly zero as in the continuum.  Consequently a discrete
    # stationary field can have finite ell at the midplane.  Its growth under
    # refinement tests the predicted continuum degeneration.
    refinement = []
    for n in (32, 64, 128):
        grid_n = fixed_transverse_grid(n)
        Xn = planar_profile(x_coordinates(n, 52.0), grid_n)
        An = normalize_mass(compact_bump(Xn, -13.0), grid_n, 1.2)
        Bn = normalize_mass(compact_bump(Xn, 13.0), grid_n, 1.2)
        o = opt_ab if n == 64 else optimize_field(An + Bn, grid_n)
        refinement.append({
            "n_x": n,
            "h_x": 52.0 / n,
            "ell_midplane": o["ell_midplane"],
            "objective": o["objective"],
            "optimizer_success": o["optimizer_success"],
            "iterations": o["iterations"],
            "gradient_inf": o["gradient_inf"],
            "reflection_log_ell_max_error": o["reflection_log_ell_max_error"],
        })
    mids = [r["ell_midplane"] for r in refinement]
    record(
        "numeric_midplane_ell_growth_under_refinement",
        all(r["optimizer_success"] for r in refinement)
        and all(b > a for a, b in zip(mids, mids[1:]))
        and max(r["reflection_log_ell_max_error"] for r in refinement) < 1.0e-8,
        trials=refinement,
        interpretation="The regularized discrete ell_mid increases as h decreases, in agreement with the exact continuum EL non-attainment at a reflection-symmetric vacuum midplane.",
    )


def main() -> int:
    symbolic_checks()
    smooth_periodic_checks()
    packet_checks()
    full_field_checks()
    passed = sum(r["status"] == "PASS" for r in RESULTS)
    payload = {
        "schema": "round5_vsp_verification_1",
        "kappa": KAPPA,
        "TF_C3": TF_C3,
        "checks_passed": passed,
        "checks_total": len(RESULTS),
        "all_passed": passed == len(RESULTS),
        "blind_data_accessed": False,
        "results": RESULTS,
    }
    out = HERE.with_name("vsp_verification.json")
    out.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"checks_passed": passed, "checks_total": len(RESULTS), "all_passed": payload["all_passed"], "output": str(out)}, indent=2))
    for result in RESULTS:
        print(f"{result['status']:4s} {result['name']}")
    return 0 if payload["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
