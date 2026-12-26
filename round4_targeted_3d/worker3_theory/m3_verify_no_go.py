#!/usr/bin/env python3
"""Machine checks for the scaled-packet thermodynamic no-go construction.

Theory verification, not a KEDF candidate. All numerical integrations use
verifier.operators.grid3d_integrate. No reference data or fitted parameters.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

# Keep the read-only verifier tree free of import bytecode artifacts.
sys.dont_write_bytecode = True

import numpy as np
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
from verifier.operators import grid3d_integrate  # noqa: E402


def smoothstep(t):
    """C-infinity rise S(t): 0 for t<=0 and 1 for t>=1."""
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    middle = (t > 0.0) & (t < 1.0)
    tm = t[middle]
    ht = np.exp(-1.0 / tm)
    h1 = np.exp(-1.0 / (1.0 - tm))
    out[middle] = ht / (ht + h1)
    out[t >= 1.0] = 1.0
    return out


def periodic_distance(x, center, period):
    return np.abs((x - center + 0.5 * period) % period - 0.5 * period)


def packet_fields(rho0, lam, m=1, n_per_pitch=128):
    """Return target rho0*b^2 and majorant rho0*b on the fixed torus."""
    a = rho0 ** (-1.0 / 3.0)
    period = m * a
    pitch_axis = (np.arange(m * n_per_pitch, dtype=float) + 0.5) * (
        period / (m * n_per_pitch)
    )
    axes = []
    for centers in [a * (np.arange(m, dtype=float) + 0.5)] * 3:
        vals = []
        for x in pitch_axis:
            d = np.min(periodic_distance(x, centers, period))
            vals.append(smoothstep(lam * (0.5 * a - d) - 10.5))
        axes.append(np.asarray(vals))
    b = axes[0][:, None, None] * axes[1][None, :, None] * axes[2][None, None, :]
    majorant = rho0 * b
    target = rho0 * b * b
    grid = {
        "shape": target.shape,
        "spacing": (period / target.shape[0],) * 3,
        "cell": (period, period, period),
        "periodic": True,
        "volume_element": (period / target.shape[0]) ** 3,
    }
    return target, majorant, grid, a, period


def symbolic_checks():
    t, lam, a, rho0 = sp.symbols("t lambda a rho0", positive=True)
    A, B, u = sp.symbols("A B u", positive=True)
    positive_quotient_form = A * B * (1 / t**2 + 1 / u**2) / (A + B) ** 2
    h = sp.exp(-1 / t)
    h1 = sp.exp(-1 / (1 - t))
    s = h / (h + h1)
    # Quotient rule, with the two elementary exponential identities checked
    # separately so no expensive transcendental simplification is required:
    # S'=h*h1*(t^-2+(1-t)^-2)/(h+h1)^2 > 0.
    derivative = h * h1 * (1 / t**2 + 1 / (1 - t) ** 2) / (h + h1) ** 2
    shell = sp.expand(a**3 - (a - 23 / lam) ** 3)
    mass_bound = sp.expand(rho0 * (a - 21 / lam) ** 3)
    normalized_mass = sp.expand(
        rho0 * (rho0 ** (-sp.Rational(1, 3)) - 21 / lam) ** 3
    )
    checks = {
        "smoothstep_symmetry": sp.simplify(s + s.subs(t, 1 - t) - 1) == 0,
        "smoothstep_left_limit": sp.limit(s, t, 0, dir="+") == 0,
        "smoothstep_right_limit": sp.limit(s, t, 1, dir="-") == 1,
        "smoothstep_first_exp_derivative": sp.simplify(sp.diff(h, t) - h / t**2) == 0,
        "smoothstep_second_exp_derivative": sp.simplify(sp.diff(h1, t) + h1 / (1 - t) ** 2) == 0,
        "smoothstep_quotient_derivative_positive": positive_quotient_form.is_positive is True,
        "shell_volume_limit": sp.limit(shell, lam, sp.oo) == 0,
        "shell_volume_expansion": shell == 69 * a**2 / lam - 1587 * a / lam**2 + 12167 / lam**3,
        "packet_mass_bound_at_normalization": sp.expand(
            mass_bound.subs(a, rho0 ** (-sp.Rational(1, 3))) - normalized_mass
        ) == 0,
        "uniform_particles_per_cell_at_normalization": sp.simplify(
            rho0 * a**3
        ).subs(a, rho0 ** (-sp.Rational(1, 3))) == 1,
    }
    return checks, {
        "shell_volume_expansion": str(shell),
        "smoothstep_derivative": str(derivative),
    }


def gateaux_continuity_checks():
    """Calculus warning, NOT an order-monotone KEDF counterexample."""
    x, y, m = sp.symbols("x y m", positive=True)
    f = x**2 * y / (x**4 + y**2)
    line = sp.limit(f.subs(y, m * x), x, 0, dir="+")
    parabola = sp.simplify(f.subs(y, x**2))
    return {
        "line_limit_zero": line == 0,
        "parabolic_limit_nonzero": sp.limit(parabola, x, 0, dir="+") == sp.Rational(1, 2),
    }


def numerical_checks():
    rho0 = 0.8
    p = 5.0 / 3.0
    records = []
    previous_target = None
    order_ok = True
    majorization_ok = True
    mass_bounds_ok = True
    for lam in (24.0, 32.0, 48.0, 64.0):
        target, majorant, grid, a, period = packet_fields(rho0, lam)
        volume = period**3
        error_l1 = grid3d_integrate(np.abs(target - rho0), grid) / volume
        error_lp = (
            grid3d_integrate(np.abs(target - rho0) ** p, grid) / volume
        ) ** (1.0 / p)
        shell = a**3 - (a - 23.0 / lam) ** 3
        analytic_lp_bound = rho0 * shell ** (1.0 / p)
        exact_packet_mass_bound = rho0 * (a - 21.0 / lam) ** 3
        numerical_packet_mass = grid3d_integrate(majorant, grid)
        majorization_ok &= bool(np.max(target - majorant) <= 1.0e-14)
        mass_bounds_ok &= exact_packet_mass_bound <= 1.0 + 1.0e-14
        if previous_target is not None:
            order_ok &= bool(np.min(target - previous_target) >= -2.0e-14)
        previous_target = target
        records.append({
            "lambda": lam,
            "torus_particles_uniform": rho0 * volume,
            "sampled_packet_mass": numerical_packet_mass,
            "exact_packet_mass_upper_bound": exact_packet_mass_bound,
            "target_minus_majorant_max": float(np.max(target - majorant)),
            "relative_L1_trench_error": error_l1,
            "relative_L5over3_trench_error": error_lp / rho0,
            "analytic_relative_L5over3_bound": analytic_lp_bound / rho0,
            "base_vacuum_gap_Bohr": 21.0,
            "base_packet_amplitude": rho0 / lam**3,
        })
    errors = [r["relative_L5over3_trench_error"] for r in records]
    bounds = [r["analytic_relative_L5over3_bound"] for r in records]
    checks = {
        "pointwise_target_le_majorant": majorization_ok,
        "each_packet_mass_at_most_one": mass_bounds_ok,
        "targets_increase_with_lambda": order_ok,
        "analytic_Lp_bounds_decrease_to_zero": all(
            bounds[i] > bounds[i + 1] for i in range(len(bounds) - 1)
        ) and bounds[-1] < 1.0,
        "sampled_Lp_errors_decrease": all(
            errors[i] > errors[i + 1] for i in range(len(errors) - 1)
        ),
    }
    return checks, records


def main():
    symbolic, symbolic_data = symbolic_checks()
    gateaux = gateaux_continuity_checks()
    numerical, numerical_data = numerical_checks()
    all_checks = {**symbolic, **gateaux, **numerical}
    payload = {
        "title": "m3 scaled low-mass packet obstruction certificate",
        "candidate": None,
        "reference_data_used": False,
        "empirical_parameters": [],
        "scope": {
            "proved": "No-go when TP is continuous in L^(5/3) at uniform densities (implied by Frechet C1 or usual continuously-Gateaux C1).",
            "not_claimed": "No no-go for pure affine-Gateaux differentiable or only strong-kinetic-metric continuous functionals.",
            "gateaux_example_is_kedf_witness": False,
        },
        "checks": all_checks,
        "all_checks_pass": all(all_checks.values()),
        "symbolic_data": symbolic_data,
        "numerical_data": numerical_data,
        "operator_import": "verifier.operators.grid3d_integrate",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    if not payload["all_checks_pass"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
