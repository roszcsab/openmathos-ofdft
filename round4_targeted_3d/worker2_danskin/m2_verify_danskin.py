#!/usr/bin/env python3
"""Symbolic and standardized-operator checks for the localized Danskin obstruction."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from verifier.operators import (
    grid3d_grad,
    grid3d_helmholtz_solve,
    grid3d_integrate,
    grid3d_laplacian,
)
from verifier.schema import TF_C3, TF_V_PREFACTOR

CHECKS: list[dict] = []


def record(name: str, passed: bool, **data) -> None:
    CHECKS.append({"name": name, "status": "PASS" if passed else "FAIL", **data})
    if not passed:
        raise AssertionError(f"{name}: {data}")


def symbolic_checks() -> None:
    a, b, k2 = sp.symbols("a b k2", positive=True)
    identity = sp.simplify(
        (1 + a * k2) / (1 + b * k2)
        - (a / b + (1 - a / b) / (1 + b * k2))
    )
    record("resolvent_sandwich_Markov_identity", identity == 0, residual=str(identity))

    lam = sp.symbols("lambda", positive=True)
    # ell_lambda^-2 -> lambda^2 ell^-2, rho_lambda -> lambda^3 rho,
    # dV_lambda -> lambda^-3 dV.  Thus the local screening cost has degree 2.
    degree = sp.simplify(sp.log(lam**2 * lam**3 * lam**-3) / sp.log(lam))
    record("localized_screening_cost_scaling_degree", degree == 2, degree=str(degree))

    r, alpha = sp.symbols("r alpha", positive=True)
    rho = sp.exp(-(r**2))
    drho = sp.diff(rho, r)
    lap = sp.diff(rho, r, 2) + 2 * sp.diff(rho, r) / r
    vvW = sp.simplify(drho**2 / (8 * rho**2) - lap / (4 * rho))
    expected = sp.Rational(3, 2) - r**2 / 2
    record(
        "nonzero_vW_correction_has_negative_schema_vP",
        sp.simplify(vvW - expected) == 0 and vvW.subs(r, 2) < 0,
        vvW=str(vvW),
        value_at_r2=str(vvW.subs(r, 2)),
        coefficient_alpha=str(alpha),
    )

    nbar, volume, rho_max = sp.symbols("Nbar V rho_max", positive=True)
    mean = nbar / volume
    # E_limit=C_TF*N^(5/3)*V^(-2/3); partial E/partial N is v_TF(mean).
    energy = TF_C3 * nbar ** sp.Rational(5, 3) * volume ** sp.Rational(-2, 3)
    derivative = sp.simplify(sp.diff(energy, nbar))
    target = TF_V_PREFACTOR * mean ** sp.Rational(2, 3)
    record(
        "homogenized_limit_derivative",
        sp.simplify(derivative - target) == 0,
        derivative=str(derivative),
        schema_vP="v_TF(mean)-v_TF(rho), negative wherever rho>mean",
        rho_max=str(rho_max),
    )


def numerical_checks() -> dict:
    n = 64
    shape = (n, 4, 4)
    cell = (2.0 * math.pi, 1.0, 1.0)
    spacing = tuple(length / count for length, count in zip(cell, shape))
    grid = {
        "shape": shape,
        "spacing": spacing,
        "cell": cell,
        "periodic": True,
        "volume_element": math.prod(spacing),
    }
    x = (np.arange(n) - n // 2) * spacing[0]
    planar = 1.0 + 0.7 * np.cos(x) + 0.15 * np.cos(2.0 * x)
    rho = np.broadcast_to(planar[:, None, None], shape).copy()
    volume = math.prod(cell)
    mass = grid3d_integrate(rho, grid)
    mean = mass / volume
    tf_energy = grid3d_integrate(TF_C3 * rho ** (5.0 / 3.0), grid)
    expected_limit = TF_C3 * mass ** (5.0 / 3.0) * volume ** (-2.0 / 3.0)
    kappa = 1.0

    rows = []
    previous_objective = math.inf
    previous_phi = math.inf
    monotone_objective = True
    monotone_phi = True
    mass_error = 0.0
    for ell2 in (1.0e-4, 1.0e-2, 1.0, 1.0e2, 1.0e4, 1.0e8):
        u = grid3d_helmholtz_solve(rho, ell2, grid)
        phi = grid3d_integrate(TF_C3 * u ** (5.0 / 3.0), grid)
        cost = grid3d_integrate(kappa * rho / ell2, grid)
        objective = phi + cost
        mass_error = max(mass_error, abs(grid3d_integrate(u, grid) - mass))
        monotone_objective &= objective < previous_objective
        monotone_phi &= phi <= previous_phi + 2.0e-12 * max(1.0, abs(previous_phi))
        rows.append(
            {
                "ell2": ell2,
                "Phi": phi,
                "cost": cost,
                "objective": objective,
                "TF_minus_Phi": tf_energy - phi,
            }
        )
        previous_objective = objective
        previous_phi = phi

    record(
        "constant_screening_objective_decreases_to_infinite_ell_limit",
        monotone_objective and monotone_phi and mass_error < 2.0e-11,
        monotone_objective=monotone_objective,
        monotone_Phi=monotone_phi,
        mass_conservation_max_abs_error=mass_error,
        rows=rows,
    )
    record(
        "large_ell_energy_is_component_homogenization",
        abs(rows[-1]["objective"] - expected_limit) / expected_limit < 2.0e-8,
        numerical=rows[-1]["objective"],
        analytical_limit=expected_limit,
        relative_error=abs(rows[-1]["objective"] - expected_limit) / expected_limit,
    )
    record(
        "opposite_supremum_is_pinned_to_local_TF",
        all(row["TF_minus_Phi"] >= -2.0e-12 for row in rows),
        max_Phi_minus_TF=max(-row["TF_minus_Phi"] for row in rows),
        argument="Phi_ell<=Phi_0=T_TF; subtracting a nonnegative cost makes ell=0 the supremum",
    )

    constant_vs = TF_V_PREFACTOR * mean ** (2.0 / 3.0)
    local_tf_vs = TF_V_PREFACTOR * rho ** (2.0 / 3.0)
    vp_without_vw = constant_vs - local_tf_vs
    gx, gy, gz = grid3d_grad(rho, grid)
    lap = grid3d_laplacian(rho, grid)
    vvW = (gx * gx + gy * gy + gz * gz) / (8.0 * rho * rho) - lap / (4.0 * rho)
    vp_with_vw = vvW + vp_without_vw
    record(
        "physical_positivity_does_not_imply_schema_positivity",
        constant_vs > 0.0
        and float(np.min(vp_without_vw)) < 0.0
        and float(np.min(vp_with_vw)) < 0.0,
        physical_Pauli_derivative=constant_vs,
        min_schema_vP_without_vW=float(np.min(vp_without_vw)),
        min_schema_vP_with_vW=float(np.min(vp_with_vw)),
        max_density=float(np.max(rho)),
        mean_density=mean,
    )

    # Exact derivative of the collapsed limit on a strictly positive periodic box.
    eta = 0.3 + 0.1 * np.cos(x) + 0.05 * np.sin(2.0 * x)
    eta = np.broadcast_to(eta[:, None, None], shape).copy()

    def energy(direction: float) -> float:
        varied = rho + direction * eta
        varied_mass = grid3d_integrate(varied, grid)
        return TF_C3 * varied_mass ** (5.0 / 3.0) * volume ** (-2.0 / 3.0)

    eps = 2.0e-4
    fd = (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)
    integral = grid3d_integrate(constant_vs * eta, grid)
    record(
        "collapsed_limit_directional_derivative",
        abs(fd - integral) / max(abs(fd), abs(integral)) < 1.0e-11,
        fd4=fd,
        adjoint_integral=integral,
        relative_error=abs(fd - integral) / max(abs(fd), abs(integral)),
    )
    return {
        "grid_shape": shape,
        "mass": mass,
        "volume": volume,
        "TF_energy": tf_energy,
        "homogenized_energy": expected_limit,
        "rows": rows,
    }


def main() -> None:
    symbolic_checks()
    numerical = numerical_checks()
    output = {
        "all_checks": "PASS",
        "count": len(CHECKS),
        "checks": CHECKS,
        "numerical_summary": numerical,
        "blind_data_accessed": False,
    }
    destination = Path(__file__).with_name("m2_verification.json")
    destination.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"all_checks": output["all_checks"], "count": len(CHECKS), "checks": CHECKS}, indent=2))


if __name__ == "__main__":
    main()
