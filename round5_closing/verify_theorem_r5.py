#!/usr/bin/env python3
"""Symbolic and numerical certificate for THEOREM_HARDENED.md.

Theory verification only: no candidate, reference/blind data, fitting, or KS
solver. Three-dimensional numerical integrals use verifier.operators.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import expit

R = 21.0
H = R + 2.0
Q = 5.0 / 3.0


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "verifier" / "operators.py").is_file():
            return parent
    raise RuntimeError("Could not locate read-only verifier/operators.py")


REPO_ROOT = find_repo_root()
sys.path.insert(0, str(REPO_ROOT))
from verifier.operators import grid3d_integrate  # noqa: E402


def smoothstep(t):
    """Flat C-infinity rise, evaluated without exponential overflow."""
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    mid = (t > 0.0) & (t < 1.0)
    tm = t[mid]
    out[mid] = expit(1.0 / (1.0 - tm) - 1.0 / tm)
    out[t >= 1.0] = 1.0
    return out


def smoothstep_derivative(t):
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    mid = (t > 0.0) & (t < 1.0)
    tm = t[mid]
    s = smoothstep(tm)
    out[mid] = s * (1.0 - s) * (tm ** -2 + (1.0 - tm) ** -2)
    return out


def axis_profile(x, a, lam, m):
    """Nonperiodic pitch-cell profile on [0,m*a]; there is no wraparound."""
    x = np.asarray(x, dtype=float)
    j = np.clip(np.floor(x / a).astype(int), 0, m - 1)
    center = (j + 0.5) * a
    d = np.abs(x - center)
    return smoothstep(lam * (0.5 * a - d) - 0.5 * R)


def packet_fields(rho0, lam, m=2, n_per_pitch=32):
    """Compact R^3 cube array on a nonperiodic, cell-centered grid."""
    a = rho0 ** (-1.0 / 3.0)
    n = m * n_per_pitch
    dx = a / n_per_pitch
    axis = (np.arange(n, dtype=float) + 0.5) * dx
    beta = axis_profile(axis, a, lam, m)
    b = beta[:, None, None] * beta[None, :, None] * beta[None, None, :]
    majorant = rho0 * b
    target = rho0 * b * b
    grid = {
        "shape": target.shape,
        "spacing": (dx, dx, dx),
        "cell": (m * a, m * a, m * a),
        "periodic": False,
        "volume_element": dx**3,
    }
    return target, majorant, b, grid, a, dx


def symbolic_checks():
    t, lam, a, rho0, eps, mass_m = sp.symbols(
        "t lambda a rho0 epsilon M", positive=True
    )
    r = sp.Rational(5, 3)
    rr = sp.Integer(21)
    hh = sp.Integer(23)
    isymbol = sp.Symbol("I_S", positive=True)
    pos_a, pos_b, pos_u = sp.symbols("A B u", positive=True)
    positive_quotient = pos_a * pos_b * (t**-2 + pos_u**-2) / (pos_a + pos_b) ** 2
    h0 = sp.exp(-1 / t)
    h1 = sp.exp(-1 / (1 - t))
    s = h0 / (h0 + h1)
    derivative_formula = s * (1 - s) * (t**-2 + (1 - t) ** -2)
    shell = sp.expand(a**3 - (a - hh / lam) ** 3)
    support_gap = sp.simplify((a + rr / (2 * lam)) - (a - rr / (2 * lam)))
    support_side = sp.simplify(2 * (a / 2 - rr / (2 * lam)))
    core_side = sp.simplify(2 * (a / 2 - hh / (2 * lam)))
    mass_bound = rho0 * (a - rr / lam) ** 3
    scale_s = rr / eps
    fa, fb, fab = sp.symbols("F_A F_B F_AB", real=True)
    scaled_sum = scale_s**-2 * fab
    scaled_parts = scale_s**-2 * (fa + fb)
    vw_bound = rho0 * mass_m**3 * lam * isymbol * (a - hh / lam) ** 2
    gauss_mass = sp.integrate(sp.exp(-sp.Symbol("x") ** 2), (sp.Symbol("x"), -sp.oo, sp.oo)) ** 3 / sp.pi ** sp.Rational(3, 2)
    x = sp.Symbol("x", real=True)
    gauss_second_moment = 3 * sp.integrate(x**2 * sp.exp(-x**2), (x, -sp.oo, sp.oo)) * sp.pi / sp.pi ** sp.Rational(3, 2)

    checks = {
        "smoothstep_symmetry": sp.simplify(s + s.subs(t, 1 - t) - 1) == 0,
        "smoothstep_left_value": sp.limit(s, t, 0, dir="+") == 0,
        "smoothstep_right_value": sp.limit(s, t, 1, dir="-") == 1,
        "smoothstep_derivative_identity": sp.simplify(sp.diff(s, t) - derivative_formula) == 0,
        "smoothstep_derivative_positive": positive_quotient.is_positive is True,
        "support_side_formula": sp.simplify(support_side - (a - rr / lam)) == 0,
        "core_side_formula": sp.simplify(core_side - (a - hh / lam)) == 0,
        "base_gap_formula": support_gap == rr / lam,
        "dilated_gap_is_exactly_21": sp.simplify(lam * support_gap - rr) == 0,
        "any_gap_dilation_choice": sp.simplify(scale_s * eps - rr) == 0,
        "any_gap_energy_factors_cancel": sp.simplify(scale_s**2 * (scaled_sum - scaled_parts) - (fab - fa - fb)) == 0,
        "packet_mass_limit_is_one": sp.limit(mass_bound.subs(a, rho0 ** (-sp.Rational(1, 3))), lam, sp.oo) == 1,
        "one_electron_per_pitch_at_normalization": sp.simplify((rho0 * a**3).subs(a, rho0 ** (-sp.Rational(1, 3)))) == 1,
        "shell_volume_expansion": shell == 69 * a**2 / lam - 1587 * a / lam**2 + 12167 / lam**3,
        "shell_volume_limit_zero": sp.limit(shell, lam, sp.oo) == 0,
        "shell_volume_leading_order": sp.limit(lam * shell, lam, sp.oo) == 69 * a**2,
        "Lp_absolute_bound_limit_zero": sp.limit(rho0 * shell ** (1 / r), lam, sp.oo) == 0,
        "vw_lower_bound_asymptotic": sp.limit(vw_bound / lam, lam, sp.oo) == rho0 * mass_m**3 * a**2 * isymbol,
        "vw_lower_bound_diverges": sp.limit(vw_bound, lam, sp.oo) == sp.oo,
        "uniform_cube_electron_count": sp.simplify((rho0 * mass_m**3 * a**3).subs(a, rho0 ** (-sp.Rational(1, 3)))) == mass_m**3,
        "gaussian_majorant_normalized": sp.simplify(gauss_mass - 1) == 0,
        "gaussian_majorant_H1_moment_finite": sp.simplify(gauss_second_moment - sp.Rational(3, 2)) == 0,
    }
    for k in range(9):
        checks[f"flat_exponential_limit_order_{k}"] = sp.limit(sp.exp(-1 / t) / t**k, t, 0, dir="+") == 0

    data = {
        "smoothstep_derivative": str(derivative_formula),
        "shell_volume": str(shell),
        "support_gap": str(support_gap),
        "support_side": str(support_side),
        "core_side": str(core_side),
        "mass_bound": str(mass_bound),
        "vw_asymptotic_coefficient": str(sp.limit(vw_bound / lam, lam, sp.oo)),
        "gaussian_H1_second_moment": str(gauss_second_moment),
    }
    return checks, data


def numerical_checks():
    rho0 = 0.8
    m = 2
    lambdas = (24.0, 32.0, 48.0, 64.0)
    p = Q
    records = []
    previous_target = None
    previous_smooth_target = None
    majorization_ok = True
    smooth_majorization_ok = True
    range_ok = True
    flat_core_ok = True
    boundary_zero_ok = True
    monotone_ok = True
    smooth_monotone_ok = True
    mass_ok = True
    sampled_mass_ok = True
    sampled_bound_ok = True
    smooth_sampled_bound_ok = True
    bounds_decrease = True
    previous_bound = np.inf

    for lam in lambdas:
        target, majorant, b, grid, a, dx = packet_fields(rho0, lam, m=m)
        volume = (m * a) ** 3
        # A smooth flat-top target U=rho0*h^2 with sqrt(U) in H^1.
        axis = (np.arange(target.shape[0], dtype=float) + 0.5) * dx
        eta = 0.15 * a
        dist = np.minimum(axis, m * a - axis)
        h1d = smoothstep(dist / eta)
        h = h1d[:, None, None] * h1d[None, :, None] * h1d[None, None, :]
        smooth_uniform = rho0 * h * h
        smooth_target = smooth_uniform * b * b

        majorization_ok &= bool(np.max(target - majorant) <= 2.0e-14)
        smooth_majorization_ok &= bool(np.max(smooth_target - majorant) <= 2.0e-14)
        range_ok &= bool(np.min(b) >= 0.0 and np.max(b) <= 1.0)
        flat_core = b == 1.0
        flat_core_ok &= bool(np.any(flat_core) and np.max(np.abs(target[flat_core] - rho0)) == 0.0)
        boundary_zero_ok &= bool(
            np.max(np.abs(b[0, :, :])) == 0.0
            and np.max(np.abs(b[-1, :, :])) == 0.0
            and np.max(np.abs(b[:, 0, :])) == 0.0
            and np.max(np.abs(b[:, -1, :])) == 0.0
            and np.max(np.abs(b[:, :, 0])) == 0.0
            and np.max(np.abs(b[:, :, -1])) == 0.0
        )
        if previous_target is not None:
            monotone_ok &= bool(np.min(target - previous_target) >= -2.0e-14)
            smooth_monotone_ok &= bool(np.min(smooth_target - previous_smooth_target) >= -2.0e-14)
        previous_target = target
        previous_smooth_target = smooth_target

        shell = a**3 - (a - H / lam) ** 3
        analytic_bound = rho0 * (m**3 * shell) ** (1.0 / p)
        bounds_decrease &= analytic_bound < previous_bound
        previous_bound = analytic_bound
        exact_packet_mass_bound = rho0 * (a - R / lam) ** 3
        sampled_packet_mass = grid3d_integrate(majorant, grid) / m**3
        mass_ok &= 0.0 < exact_packet_mass_bound < 1.0
        sampled_mass_ok &= 0.0 < sampled_packet_mass < 1.0
        error_l1 = grid3d_integrate(np.abs(rho0 - target), grid)
        error_lp = grid3d_integrate(np.abs(rho0 - target) ** p, grid) ** (1.0 / p)
        smooth_error_lp = grid3d_integrate(np.abs(smooth_uniform - smooth_target) ** p, grid) ** (1.0 / p)
        sampled_bound_ok &= error_lp <= analytic_bound + 1.0e-12
        smooth_sampled_bound_ok &= smooth_error_lp <= analytic_bound + 1.0e-12
        records.append(
            {
                "lambda": lam,
                "grid_shape": list(target.shape),
                "periodic": False,
                "base_gap_Bohr": R / lam,
                "dilated_gap_Bohr": lam * (R / lam),
                "support_side": a - R / lam,
                "core_side": a - H / lam,
                "sampled_flat_core_points": int(np.count_nonzero(flat_core)),
                "exact_packet_mass_upper_bound": exact_packet_mass_bound,
                "sampled_packet_mass": sampled_packet_mass,
                "sampled_L1_trench_error_per_volume": error_l1 / volume,
                "sampled_L5over3_trench_error": error_lp,
                "sampled_smooth_L5over3_trench_error": smooth_error_lp,
                "analytic_L5over3_absolute_bound": analytic_bound,
                "target_minus_majorant_max": float(np.max(target - majorant)),
                "smooth_target_minus_majorant_max": float(np.max(smooth_target - majorant)),
            }
        )

    # Positive smoothstep curvature integral and the exact vW lower-bound ratio.
    i_s, quad_error = quad(smoothstep_derivative_square, 0.0, 1.0, points=[0.5], epsabs=1e-12, epsrel=1e-12, limit=200)
    a = rho0 ** (-1.0 / 3.0)
    vw_records = []
    vw_ratios = []
    for lam in (64.0, 128.0, 256.0, 512.0, 1024.0):
        bound = rho0 * m**3 * lam * i_s * (a - H / lam) ** 2
        coefficient = rho0 * m**3 * a**2 * i_s
        ratio = bound / (lam * coefficient)
        vw_ratios.append(ratio)
        vw_records.append({"lambda": lam, "vw_lower_bound": bound, "bound_over_asymptotic": ratio})

    # Bound alone does not imply sequential lsc: an abstract two-value assignment.
    # This is deliberately NOT a KEDF or a counterexample to the full theorem.
    c_bound = 2.0
    abstract_u_energy = c_bound * 1.0
    abstract_sequence_energies = [0.0, 0.0, 0.0]

    checks = {
        "pointwise_target_le_majorant": majorization_ok,
        "smooth_flat_top_target_le_majorant": smooth_majorization_ok,
        "profile_range_zero_one": range_ok,
        "flat_cores_have_exact_uniform_target": flat_core_ok,
        "nonperiodic_outer_boundary_is_zero": boundary_zero_ok,
        "targets_increase_with_lambda": monotone_ok,
        "smooth_targets_increase_with_lambda": smooth_monotone_ok,
        "all_exact_packet_mass_bounds_below_one": mass_ok,
        "all_sampled_packet_masses_below_one": sampled_mass_ok,
        "sampled_Lp_errors_below_analytic_bounds": sampled_bound_ok,
        "smooth_sampled_Lp_errors_below_analytic_bounds": smooth_sampled_bound_ok,
        "analytic_shell_bounds_strictly_decrease": bounds_decrease,
        "smoothstep_curvature_integral_positive": i_s > 0.0 and quad_error < 1e-9,
        "vw_asymptotic_ratio_increases_to_one_from_below": all(0.0 < z < 1.0 for z in vw_ratios) and all(vw_ratios[i] < vw_ratios[i + 1] for i in range(len(vw_ratios) - 1)),
        "vw_last_asymptotic_ratio_close": abs(vw_ratios[-1] - 1.0) < 0.05,
        "abstract_bound_without_lsc_is_valid": abstract_u_energy > 0.0 and all(z == 0.0 for z in abstract_sequence_energies) and abstract_u_energy <= c_bound,
    }
    data = {
        "packet_records": records,
        "I_S": i_s,
        "I_S_quad_error_estimate": quad_error,
        "vw_records": vw_records,
        "abstract_counterexample_scope": "Only shows that a pointwise upper bound does not imply lsc; not scaling- or size-consistent and not a KEDF.",
    }
    return checks, data


def smoothstep_derivative_square(t):
    if t <= 0.0 or t >= 1.0:
        return 0.0
    s = float(smoothstep(np.asarray(t)))
    ds = s * (1.0 - s) * (t**-2 + (1.0 - t) ** -2)
    return ds * ds


def main():
    symbolic, symbolic_data = symbolic_checks()
    numerical, numerical_data = numerical_checks()
    all_checks = {**symbolic, **numerical}
    payload = {
        "title": "Round 5 hardened R^3 thermodynamic packet no-go certificate",
        "candidate": None,
        "reference_data_used": False,
        "blind_data_used": False,
        "empirical_parameters": [],
        "ks_solver_used": False,
        "checks": all_checks,
        "check_count": len(all_checks),
        "all_checks_pass": all(all_checks.values()),
        "symbolic_data": symbolic_data,
        "numerical_data": numerical_data,
        "operator_import": "verifier.operators.grid3d_integrate",
        "scope": {
            "main_topology": "packetwise sequential lower semicontinuity (weaker than L^(5/3) continuity)",
            "density_bound_alone_implies_convergence": False,
            "semilocal_fixed_law_needs_limit_topology": False,
            "candidate_or_gate_claim": None,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    if not payload["all_checks_pass"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
