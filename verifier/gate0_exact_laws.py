#!/usr/bin/env python3
"""Gate 0: exact laws, symbolic identity, and adversarial v_P positivity.

All checks are binary blockers.  The checks run in the numbered order required
by the protocol:
  1. coordinate scaling
  2. size consistency
  3. functional derivative exactness (centered 4th-order directional FD)
  4. exact 3D Thomas-Fermi / uniform electron gas limit
  5. adversarial v_P infimum and positivity claim
"""
from __future__ import annotations

import argparse
import json
import math
import os
import traceback
from pathlib import Path
from typing import Any

import numpy as np

from schema import (
    TF_C3,
    call_1d_radial,
    call_3d_grid,
    load_and_validate,
)

TOL_SCALING = 1.0e-10
TOL_SIZE_CONSISTENCY = 1.0e-10
TOL_DERIVATIVE = 1.0e-10
TOL_UEG = 1.0e-10
TOL_POSITIVITY = 1.0e-10
# The UEG/TF limit is a thermodynamic-limit statement: every uniform box must
# hold N >> 2 particles, comfortably above particle-number gating thresholds.
MIN_UEG_PARTICLES = 100.0


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return str(obj)


def _write_result(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n")
    tmp.replace(path)


def _grid(shape, cell, periodic=True):
    shape = tuple(int(n) for n in shape)
    cell = tuple(float(v) for v in cell)
    spacing = tuple(L / n for L, n in zip(cell, shape))
    return {
        "shape": shape,
        "spacing": spacing,
        "cell": cell,
        "periodic": bool(periodic),
        "volume_element": float(spacing[0] * spacing[1] * spacing[2]),
    }


def _coords(grid):
    return tuple(
        (np.arange(n, dtype=float) - n // 2) * h
        for n, h in zip(grid["shape"], grid["spacing"])
    )


def check_coordinate_scaling(module) -> dict[str, Any]:
    """T_s[lambda^3 rho(lambda r)] = lambda^2 T_s[rho] on a periodic grid."""
    n = 16
    cell = (2.0 * math.pi, 2.0 * math.pi, 2.0 * math.pi)
    grid0 = _grid((n, n, n), cell, periodic=True)
    x, y, z = (np.arange(n) * (2.0 * math.pi / n) for _ in range(3))
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    rho = (
        1.0
        + 0.18 * np.cos(X) * np.cos(Y)
        + 0.12 * np.sin(X + 0.7) * np.cos(Z)
        + 0.08 * np.cos(2.0 * Y - Z)
    )
    if float(np.min(rho)) <= 0.0:
        raise RuntimeError("internal scaling density is not positive")
    ts0, _, _ = call_3d_grid(module, rho, grid0)
    trials = []
    worst = 0.0
    for lam in (0.55, 1.37, 2.0):
        grid_l = _grid((n, n, n), tuple(L / lam for L in cell), periodic=True)
        rho_l = (lam**3) * rho
        ts_l, _, _ = call_3d_grid(module, rho_l, grid_l)
        expected = lam**2 * ts0
        rel = abs(ts_l - expected) / max(abs(expected), 1.0e-30)
        worst = max(worst, rel)
        trials.append(
            {
                "lambda": lam,
                "T_scaled": ts_l,
                "lambda2_T_base": expected,
                "relative_error": rel,
            }
        )
    return {
        "status": "PASS" if worst < TOL_SCALING else "FAIL",
        "reason": None if worst < TOL_SCALING else "coordinate_scaling_mismatch",
        "tolerance": TOL_SCALING,
        "max_relative_error": worst,
        "T_base": ts0,
        "trials": trials,
    }


def _compact_bump(X, Y, Z, center, radius):
    dx = X - center[0]
    dy = Y - center[1]
    dz = Z - center[2]
    u = (dx * dx + dy * dy + dz * dz) / (radius * radius)
    out = np.zeros_like(u)
    inside = u < 1.0
    out[inside] = np.exp(1.0 - 1.0 / (1.0 - u[inside]))
    return out


def check_size_consistency(module) -> dict[str, Any]:
    """Two smooth compact bumps separated by >20 Bohr vacuum must be additive."""
    nx, ny, nz = 128, 28, 28
    h = 0.25
    Lx, Ly, Lz = nx * h, ny * h, nz * h
    grid = _grid((nx, ny, nz), (Lx, Ly, Lz), periodic=False)
    ax = tuple(
        (np.arange(n, dtype=float) - n // 2) * spacing
        for n, spacing in zip(grid["shape"], grid["spacing"])
    )
    X, Y, Z = np.meshgrid(*ax, indexing="ij")
    radius = 2.0
    center_a = (-12.5, 0.0, 0.0)
    center_b = (12.5, 0.0, 0.0)
    bump_a = _compact_bump(X, Y, Z, center_a, radius)
    bump_b = _compact_bump(X, Y, Z, center_b, radius)
    dV = grid["volume_element"]
    mass_a_shape = float(np.sum(bump_a)) * dV
    mass_b_shape = float(np.sum(bump_b)) * dV
    if mass_a_shape <= 0.0 or mass_b_shape <= 0.0:
        raise RuntimeError("compact bump discretization has zero mass")
    # Both separate pieces have N=1.2 (in the NTF control this is a=0), while
    # their union has N=2.4 and enters the gated bridge.  The TF+vW/9 control is
    # insensitive to this normalization and must remain additive.
    rho_a = bump_a * (1.2 / mass_a_shape)
    rho_b = bump_b * (1.2 / mass_b_shape)
    rho_ab = rho_a + rho_b
    ts_a, _, _ = call_3d_grid(module, rho_a, grid)
    ts_b, _, _ = call_3d_grid(module, rho_b, grid)
    ts_ab, _, _ = call_3d_grid(module, rho_ab, grid)
    addition_error = abs(ts_ab - (ts_a + ts_b))
    rel = addition_error / max(abs(ts_a) + abs(ts_b), 1.0, 1.0e-30)
    gap = abs(center_b[0] - center_a[0]) - 2.0 * radius
    geometry_ok = gap >= 20.0 - 1.0e-12 and gap > 4.0 * h
    passed = geometry_ok and addition_error < TOL_SIZE_CONSISTENCY
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": (
            None
            if passed
            else (
                "size_consistency_geometry_invalid"
                if not geometry_ok
                else "size_consistency_failure"
            )
        ),
        "tolerance_absolute": TOL_SIZE_CONSISTENCY,
        "required_minimum_gap_Bohr": 20.0,
        "T_A": ts_a,
        "T_B": ts_b,
        "T_AB": ts_ab,
        "T_A_plus_T_B": ts_a + ts_b,
        "absolute_error": addition_error,
        "relative_error": rel,
        "N_A": float(np.sum(rho_a)) * dV,
        "N_B": float(np.sum(rho_b)) * dV,
        "N_AB": float(np.sum(rho_ab)) * dV,
        "support_radius_Bohr": radius,
        "center_separation_Bohr": abs(center_b[0] - center_a[0]),
        "vacuum_gap_Bohr": gap,
        "cutoff_stencil_radius_Bohr": 4.0 * h,
        "separated_beyond_cutoff": gap > 4.0 * h,
    }


def check_functional_derivative(module) -> dict[str, Any]:
    """Centered 4th-order directional derivative must match integral(v_s eta)."""
    n = 16
    cell = (2.0 * math.pi, 2.0 * math.pi, 2.0 * math.pi)
    grid = _grid((n, n, n), cell, periodic=True)
    x, y, z = (np.arange(n) * (2.0 * math.pi / n) for _ in range(3))
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    rho = (
        1.0
        + 0.16 * np.cos(X) * np.cos(Y)
        + 0.10 * np.sin(Y) * np.cos(Z)
        + 0.06 * np.cos(2.0 * Z)
    )
    eta = (
        0.35
        + 0.15 * np.cos(X)
        + 0.10 * np.sin(Y + Z)
        + 0.05 * np.cos(X - 2.0 * Z)
    )
    dV = grid["volume_element"]
    eps = 2.0e-4

    def energy(scale):
        value, _, _ = call_3d_grid(module, rho + scale * eta, grid)
        return value

    _, v_s, _ = call_3d_grid(module, rho, grid)
    integral = float(np.sum(v_s * eta)) * dV
    # Standard centered five-point stencil, O(eps^4):
    fd = (
        -energy(2.0 * eps)
        + 8.0 * energy(eps)
        - 8.0 * energy(-eps)
        + energy(-2.0 * eps)
    ) / (12.0 * eps)
    denom = max(abs(fd), abs(integral), 1.0e-30)
    rel = abs(fd - integral) / denom
    passed = rel < TOL_DERIVATIVE
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": None if passed else "functional_derivative_mismatch",
        "tolerance_relative": TOL_DERIVATIVE,
        "epsilon": eps,
        "stencil": "centered_4th_order_5_point",
        "directional_derivative_FD4": fd,
        "integral_vs_eta": integral,
        "absolute_error": abs(fd - integral),
        "relative_error": rel,
        "eta_mean": float(np.mean(eta)),
        "variation_is_nonzero_mean": abs(float(np.mean(eta))) > 1.0e-6,
        "density_min_perturbed": float(np.min(rho)) - 2.0 * eps * float(np.max(np.abs(eta))),
    }


def check_ueg_tf(module) -> dict[str, Any]:
    """Exact 3D Thomas-Fermi limit on uniform periodic grids with N >> 2."""
    n = 10
    cell = (16.0, 16.0, 16.0)
    grid = _grid((n, n, n), cell, periodic=True)
    volume = float(np.prod(cell))
    trials = []
    worst_energy = 0.0
    worst_potential = 0.0
    worst_vp = 0.0
    min_particles = math.inf
    for rho0 in (0.05, 1.0, 7.0):
        particles = rho0 * volume
        min_particles = min(min_particles, particles)
        rho = np.full(grid["shape"], rho0, dtype=float)
        ts, vs, vp = call_3d_grid(module, rho, grid)
        expected_t = TF_C3 * rho0 ** (5.0 / 3.0) * volume
        expected_v = (5.0 / 3.0) * TF_C3 * rho0 ** (2.0 / 3.0)
        e_rel = abs(ts - expected_t) / max(abs(expected_t), 1.0e-30)
        v_rel = float(np.max(np.abs(vs - expected_v))) / max(abs(expected_v), 1.0e-30)
        vp_max = float(np.max(np.abs(vp)))
        worst_energy = max(worst_energy, e_rel)
        worst_potential = max(worst_potential, v_rel)
        worst_vp = max(worst_vp, vp_max)
        trials.append(
            {
                "rho0": rho0,
                "n_particles": particles,
                "T_candidate": ts,
                "T_TF_exact": expected_t,
                "energy_relative_error": e_rel,
                "potential_relative_error": v_rel,
                "max_abs_vP": vp_max,
            }
        )
    geometry_ok = min_particles >= MIN_UEG_PARTICLES
    passed = (
        geometry_ok
        and worst_energy < TOL_UEG
        and worst_potential < TOL_UEG
        and worst_vp < 1.0e-10
    )
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": (
            None
            if passed
            else (
                "ueg_box_particle_count_too_small"
                if not geometry_ok
                else "ueg_thomas_fermi_limit_mismatch"
            )
        ),
        "tolerance": TOL_UEG,
        "box_cell_Bohr": list(cell),
        "box_volume_Bohr3": volume,
        "min_particles": min_particles,
        "required_minimum_particles": MIN_UEG_PARTICLES,
        "max_energy_relative_error": worst_energy,
        "max_potential_relative_error": worst_potential,
        "max_abs_vP": worst_vp,
        "trials": trials,
    }


def _adversarial_eval(module, rho, grid, interior_margin=3):
    _, _, vp = call_3d_grid(module, rho, grid)
    # Exclude the outermost stencil layers from the reported sampled minimum.
    margin = interior_margin
    if margin > 0:
        core = vp[
            margin:-margin,
            margin:-margin,
            margin:-margin,
        ]
    else:
        core = vp
    idx = np.unravel_index(int(np.argmin(core)), core.shape)
    minimum = float(core[idx])
    return minimum, tuple(int(v + margin) for v in idx), vp


def check_adversarial_positivity(module, metadata: dict[str, Any]) -> dict[str, Any]:
    """Evaluate v_P infima on sharp, heavy-tail, and Round-1 adversaries."""
    cases = []

    # 1. Exact Round-1 adversary in the x-direction, smooth 3D extension
    #    rho(x,y,z) = A exp(x + 99*x^2/2 - x^4).  It is positive and integrable
    #    in x on the chosen local window; y,z are constant and interior.
    nx, ny, nz = 321, 5, 5
    Lx = 0.8
    grid_r1 = _grid((nx, ny, nz), (Lx, 0.4, 0.4), periodic=False)
    x = (np.arange(nx) - nx // 2) * grid_r1["spacing"][0]
    y = (np.arange(ny) - ny // 2) * grid_r1["spacing"][1]
    z = (np.arange(nz) - nz // 2) * grid_r1["spacing"][2]
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    phi = X + 0.5 * 99.0 * X * X - X**4
    rho_r1 = np.exp(phi)
    rho_r1 = np.broadcast_to(rho_r1, (nx, ny, nz)).copy()
    min_r1, idx_r1, _ = _adversarial_eval(module, rho_r1, grid_r1, interior_margin=2)
    cases.append(
        {
            "name": "round1_adversary",
            "formula": "rho(x,y,z)=exp(x+99*x^2/2-x^4), constant in y,z",
            "grid_shape": [nx, ny, nz],
            "finite_difference": "4th_order_central_nonperiodic",
            "inf_vP_sampled": min_r1,
            "abs_inf_vP": abs(min_r1),
            "log10_abs_inf_vP": math.log10(max(abs(min_r1), 1.0e-300)),
            "argmin_index": idx_r1,
            "at_min_nonnegative": bool(min_r1 >= -TOL_POSITIVITY),
        }
    )

    # 2. Sharp-curvature localized density with positive curvature at origin.
    n = 33
    L = 7.0
    grid_sharp = _grid((n, n, n), (L, L, L), periodic=False)
    ax = (np.arange(n) - n // 2) * grid_sharp["spacing"][0]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    rho_sharp = np.exp(2.0 * r2 - 0.25 * r2 * r2)
    min_sharp, idx_sharp, _ = _adversarial_eval(module, rho_sharp, grid_sharp)
    cases.append(
        {
            "name": "sharp_curvature",
            "formula": "rho=exp(2*r^2 - 0.25*r^4)",
            "grid_shape": [n, n, n],
            "finite_difference": "4th_order_central_nonperiodic",
            "inf_vP_sampled": min_sharp,
            "abs_inf_vP": abs(min_sharp),
            "log10_abs_inf_vP": math.log10(max(abs(min_sharp), 1.0e-300)),
            "argmin_index": idx_sharp,
            "at_min_nonnegative": bool(min_sharp >= -TOL_POSITIVITY),
        }
    )

    # 3. Heavy Gaussian tail: v_W becomes negative once r is large.
    n = 41
    h = 0.25
    L = n * h
    grid_tail = _grid((n, n, n), (L, L, L), periodic=False)
    ax = (np.arange(n) - n // 2) * h
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    rho_tail = np.exp(-r2)
    min_tail, idx_tail, _ = _adversarial_eval(module, rho_tail, grid_tail)
    cases.append(
        {
            "name": "heavy_tail",
            "formula": "rho=exp(-r^2)",
            "grid_shape": [n, n, n],
            "finite_difference": "4th_order_central_nonperiodic",
            "inf_vP_sampled": min_tail,
            "abs_inf_vP": abs(min_tail),
            "log10_abs_inf_vP": math.log10(max(abs(min_tail), 1.0e-300)),
            "argmin_index": idx_tail,
            "at_min_nonnegative": bool(min_tail >= -TOL_POSITIVITY),
        }
    )

    global_min = min(case["inf_vP_sampled"] for case in cases)
    claimed = bool(metadata.get("claims_vP_nonnegative", False))
    violated = global_min < -TOL_POSITIVITY
    passed = (not claimed) or (not violated)
    if passed:
        reason = None
    else:
        reason = "claimed_global_vP_nonnegative_but_inf_vP_negative"
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": reason,
        "positivity_tolerance": TOL_POSITIVITY,
        "global_positivity_claimed": claimed,
        "global_inf_vP_sampled": global_min,
        "global_inf_vP_abs": abs(global_min),
        "global_inf_vP_log10_abs": math.log10(max(abs(global_min), 1.0e-300)),
        "violates_global_positivity": violated,
        "cases": cases,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    payload: dict[str, Any] = {
        "gate": "gate0",
        "title": "Exact Laws & Symbolic Checks",
        "candidate_path": str(Path(args.candidate).resolve()),
        "round": args.round,
        "checks": [],
        "status": "FAIL",
    }
    try:
        module, info = load_and_validate(args.candidate)
        payload["metadata"] = info["metadata"]
        payload["symbolic"] = info["symbolic"]
        runners = [
            ("coordinate_scaling", lambda: check_coordinate_scaling(module)),
            ("size_consistency", lambda: check_size_consistency(module)),
            ("functional_derivative", lambda: check_functional_derivative(module)),
            ("ueg_thomas_fermi_limit", lambda: check_ueg_tf(module)),
            (
                "adversarial_positivity",
                lambda: check_adversarial_positivity(module, info["metadata"]),
            ),
        ]
        failed = False
        for name, runner in runners:
            if failed:
                payload["checks"].append({"name": name, "status": "NOT_RUN"})
                continue
            try:
                result = runner()
            except Exception as exc:
                result = {
                    "status": "FAIL",
                    "reason": f"exception:{type(exc).__name__}",
                    "error": str(exc),
                    "traceback_tail": traceback.format_exc().splitlines()[-6:],
                }
            result["name"] = name
            payload["checks"].append(result)
            if result["status"] != "PASS":
                failed = True
                payload["status"] = "FAIL"
                payload["reason"] = result.get("reason") or f"{name}_failed"
                payload["failed_check"] = name
        if not failed:
            payload["status"] = "PASS"
            payload["reason"] = None
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"schema_or_import_error:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-8:]
    _write_result(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
