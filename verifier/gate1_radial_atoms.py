#!/usr/bin/env python3
"""Gate 1: static radial evaluation and 3D spherical OFDFT SCF on atoms.

Closed-shell atoms are represented on a 300-point logarithmic radial grid.
The radial density is optimized variationally with fixed particle number
(softmax/log-density coordinates and L-BFGS-B).  The fixed electronic
environment is nuclear Coulomb attraction + Hartree + Dirac LDA exchange
(no fitted correlation parameters).  Frozen Kohn-Sham radial references are
optional read-only inputs; when present, the candidate must beat the
TF+(1/9)vW baseline on kinetic-energy and radial-density L2 error.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import traceback
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

from schema import call_1d_radial, load_and_validate

TRAIN_SYSTEMS = (
    ("He", 2, 2),
    ("Be", 4, 4),
    ("Ne", 10, 10),
)
BLIND_SYSTEMS = (
    ("Mg", 12, 12),
    ("Ar", 18, 18),
)

N_RADIAL = 300
R_MIN = 0.01
R_MAX = 25.0
MAXITER = 1500
FTOL = 1.0e-13
GTOL = 1.0e-8
MAX_ENERGY_INCREASE_TOL = 1.0e-8
NORM_TOL = 1.0e-8
GRADIENT_SCALED_TOL = 0.15

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
CX = (3.0 / math.pi) ** (1.0 / 3.0)


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return str(obj)


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n")
    tmp.replace(path)


def _load_reference_loader(split: str):
    path = Path(__file__).resolve().parents[1] / "reference_data" / split / "load_reference.py"
    if not path.is_file():
        return None
    spec = importlib.util.spec_from_file_location(f"reference_{split}_loader", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _radial_weights(r: np.ndarray) -> np.ndarray:
    """Spherical volume weights 4*pi*r^2*dr for radial integration.

    On a uniform logarithmic grid this reproduces the frozen `w_4pi_r2`
    quadrature (dr = r*d(log r), with half-cells at both endpoints).  A
    trapezoidal-in-r fallback is kept for non-logarithmic grids.
    """
    r = np.asarray(r, dtype=float)
    if r.size >= 2 and np.all(r > 0.0):
        dlog = np.diff(np.log(r))
        if np.all(dlog > 0.0) and np.allclose(
            dlog, dlog[0], rtol=1.0e-10, atol=1.0e-14
        ):
            dr = r * float(dlog[0])
            dr[0] *= 0.5
            dr[-1] *= 0.5
            return 4.0 * math.pi * r * r * dr
    w = np.empty_like(r)
    w[0] = 0.5 * (r[1] - r[0])
    w[-1] = 0.5 * (r[-1] - r[-2])
    w[1:-1] = 0.5 * (r[2:] - r[:-2])
    return 4.0 * math.pi * r * r * w


def _make_environment(r: np.ndarray, Z: float, N: float):
    W = _radial_weights(r)
    K = W[None, :] / np.maximum(r[:, None], r[None, :])
    v_ext = -Z / r
    return W, K, v_ext


def solve_atom(module, Z: float, N: float) -> dict[str, Any]:
    r = np.geomspace(R_MIN, R_MAX, N_RADIAL)
    W, K, v_ext = _make_environment(r, Z, N)
    # Hydrogenic-scale initial guess, normalized to N electrons.
    rho_init = np.exp(-0.5 * Z * r)
    rho_init *= N / float(np.sum(W * rho_init))
    z0 = np.log(rho_init)
    z0 -= z0[0]

    history: list[float] = []

    def evaluate(vars_):
        z = np.concatenate(([0.0], np.asarray(vars_, dtype=float)))
        shifted = z - float(np.max(z))
        expz = np.exp(shifted)
        # rho_j = N exp(z_j) / sum_k W_k exp(z_k)
        rho = N * expz / float(np.sum(W * expz))
        t_s, v_s, v_p, v_tf_excess = call_1d_radial(module, r, rho)
        v_h = K @ rho
        e_h = 0.5 * float(np.sum(W * rho * v_h))
        rho_pos = np.maximum(rho, 0.0)
        v_x = -CX * rho_pos ** (1.0 / 3.0)
        e_x = -0.75 * CX * float(np.sum(W * rho_pos ** (4.0 / 3.0)))
        e_ext = float(np.sum(W * rho * v_ext))
        v_eff = v_s + v_ext + v_h + v_x
        total = t_s + e_ext + e_h + e_x
        mu = float(np.sum(W * rho * v_eff)) / N
        grad = W[1:] * rho[1:] * (v_eff[1:] - mu)
        return {
            "T_s": t_s,
            "v_s": v_s,
            "v_P": v_p,
            "v_TF_excess": v_tf_excess,
            "E_total": total,
            "E_ext": e_ext,
            "E_H": e_h,
            "E_x": e_x,
            "v_H": v_h,
            "v_eff": v_eff,
            "mu": mu,
            "grad": grad,
            "rho": rho,
        }

    def objective(vars_):
        out = evaluate(vars_)
        return out["E_total"], out["grad"]

    def callback(vars_):
        history.append(float(evaluate(vars_)["E_total"]))

    result = minimize(
        objective,
        z0[1:],
        jac=True,
        method="L-BFGS-B",
        callback=callback,
        options={
            "maxiter": MAXITER,
            "maxfun": MAXITER + 100,
            "ftol": FTOL,
            "gtol": GTOL,
            "maxcor": 20,
            "maxls": 30,
        },
    )
    out = evaluate(result.x)
    rho = out["rho"]
    mu = out["mu"]
    residual = out["v_eff"] - mu
    W_pos = W
    rho_safe = np.maximum(rho, 0.0)
    weighted_residual = math.sqrt(
        max(float(np.sum(W_pos * rho_safe * residual * residual)), 0.0)
        / max(float(np.sum(W_pos * rho_safe)), 1.0e-300)
    )
    gradient_inf = float(np.max(np.abs(out["grad"])))
    gradient_scaled = gradient_inf / max(1.0, N)
    norm_error = abs(float(np.sum(W * rho)) - N)
    max_energy_increase = 0.0
    if len(history) > 1:
        diffs = np.diff(np.asarray(history, dtype=float))
        max_energy_increase = max(0.0, float(np.max(diffs)))
    finite = bool(
        math.isfinite(out["E_total"])
        and np.all(np.isfinite(rho))
        and np.all(np.isfinite(out["v_s"]))
        and np.all(np.isfinite(out["v_P"]))
        and np.all(np.isfinite(out["v_TF_excess"]))
    )
    converged = bool(
        finite
        and norm_error < NORM_TOL
        and max_energy_increase <= MAX_ENERGY_INCREASE_TOL
        and gradient_scaled <= GRADIENT_SCALED_TOL
        and (result.success or result.nit < MAXITER)
    )
    active = rho > 1.0e-6 * max(float(np.max(rho)), 1.0e-300)
    euler_l2 = float(np.sqrt(np.sum(W * residual * residual))) if finite else float("inf")
    euler_weighted_l2 = weighted_residual
    euler_max_active = float(np.max(np.abs(residual[active]))) if np.any(active) else 0.0
    return {
        "r": r,
        "W": W,
        "rho": rho,
        "metrics": {
            "Z": Z,
            "N_target": N,
            "N_integrated": float(np.sum(W * rho)),
            "normalization_error": norm_error,
            "iterations": int(result.nit),
            "function_evaluations": int(result.nfev),
            "optimizer_success": bool(result.success),
            "optimizer_message": str(result.message),
            "T_s": float(out["T_s"]),
            "E_total": float(out["E_total"]),
            "E_ext": float(out["E_ext"]),
            "E_H": float(out["E_H"]),
            "E_x": float(out["E_x"]),
            "mu": float(mu),
            "min_density": float(np.min(rho)),
            "max_density": float(np.max(rho)),
            "max_density_radius": float(r[np.argmax(rho)]),
            "min_vP": float(np.min(out["v_P"])),
            "max_vP": float(np.max(out["v_P"])),
            "min_vTF_excess": float(np.min(out["v_TF_excess"])),
            "max_vTF_excess": float(np.max(out["v_TF_excess"])),
            "max_energy_increase": max_energy_increase,
            "energy_history_length": len(history),
            "monotone_energy": bool(max_energy_increase <= MAX_ENERGY_INCREASE_TOL),
            "gradient_inf": gradient_inf,
            "gradient_scaled_inf": gradient_scaled,
            "euler_residual_L2_radial": euler_l2,
            "euler_residual_weighted_RMS": euler_weighted_l2,
            "euler_residual_max_active": euler_max_active,
            "finite": finite,
            "converged": converged,
        },
    }


def _log_interp_rho(r_from: np.ndarray, rho_from: np.ndarray, r_to: np.ndarray) -> np.ndarray:
    """Monotone log-r interpolation of a positive radial density."""
    floor = 1.0e-300
    rho_pos = np.maximum(rho_from, floor)
    return np.exp(
        np.interp(np.log(r_to), np.log(r_from), np.log(rho_pos))
    )


def _density_l2(r: np.ndarray, rho_a: np.ndarray, rho_b: np.ndarray) -> float:
    """||rho_a - rho_b||_L2 with spherical weight 4*pi*r^2*dr."""
    W = _radial_weights(r)
    return float(math.sqrt(max(float(np.sum(W * (rho_a - rho_b) ** 2)), 0.0)))


def _density_relative_l2(
    r: np.ndarray, rho_a: np.ndarray, rho_b: np.ndarray
) -> float:
    """Relative radial-density L2 error using spherical weight 4*pi*r^2*dr."""
    W = _radial_weights(r)
    num = math.sqrt(max(float(np.sum(W * (rho_a - rho_b) ** 2)), 0.0))
    den = math.sqrt(max(float(np.sum(W * rho_b ** 2)), 1.0e-30))
    return float(num / den)


def _radial_static_metrics(module, ref: dict[str, Any]) -> dict[str, Any]:
    r = ref["r"]
    rho = ref["rho_radial"]
    W = _radial_weights(r)
    t_s, v_s, v_p, v_tf_excess = call_1d_radial(module, r, rho)
    out = {
        "T_s_static": float(t_s),
        "T_ref": float(ref["T_ref"]),
        "abs_T_error": float(abs(t_s - ref["T_ref"])),
        "relative_T_error": float(
            abs(t_s - ref["T_ref"]) / max(abs(ref["T_ref"]), 1.0e-30)
        ),
        "min_vP": float(np.min(v_p)),
        "max_vP": float(np.max(v_p)),
        "min_vTF_excess": float(np.min(v_tf_excess)),
        "max_vTF_excess": float(np.max(v_tf_excess)),
    }
    if "v_s_ref" in ref:
        diff = v_s - ref["v_s_ref"]
        out["euler_potential_L2"] = float(math.sqrt(float(np.sum(W * diff * diff))))
        denom = math.sqrt(max(float(np.sum(W * ref["v_s_ref"] ** 2)), 1.0e-30))
        out["euler_potential_relative_L2"] = out["euler_potential_L2"] / denom
    return out


def _compare_to_baseline(candidate_result: dict[str, Any], baseline_result: dict[str, Any],
                         ref: dict[str, Any]) -> dict[str, Any]:
    r_ref = ref["r"]
    rho_ref = ref["rho_radial"]
    cand_rho = _log_interp_rho(candidate_result["r"], candidate_result["rho"], r_ref)
    base_rho = _log_interp_rho(baseline_result["r"], baseline_result["rho"], r_ref)
    cand_l2 = _density_l2(r_ref, cand_rho, rho_ref)
    base_l2 = _density_l2(r_ref, base_rho, rho_ref)
    cand_t_err = abs(candidate_result["metrics"]["T_s"] - ref["T_ref"])
    base_t_err = abs(baseline_result["metrics"]["T_s"] - ref["T_ref"])
    return {
        "kinetic_abs_error": float(cand_t_err),
        "baseline_kinetic_abs_error": float(base_t_err),
        "beats_baseline_kinetic": bool(cand_t_err < base_t_err),
        "density_L2_error": float(cand_l2),
        "baseline_density_L2_error": float(base_l2),
        "beats_baseline_density": bool(cand_l2 < base_l2),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--result-json", required=True)
    parser.add_argument("--round-dir", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    round_dir = Path(args.round_dir)
    payload: dict[str, Any] = {
        "gate": "gate1",
        "title": "3D Spherical Atoms on 1D Radial Grid",
        "round": args.round,
        "protocol": {
            "grid": f"{N_RADIAL}-point logarithmic radial grid",
            "r_min_Bohr": R_MIN,
            "r_max_Bohr": R_MAX,
            "scf_optimizer": "L-BFGS-B in fixed-N log-density coordinates",
            "scf_maxiter": MAXITER,
            "radial_quadrature": "4*pi*r^2*dr (log-grid dr weights; matches frozen w_4pi_r2)",
            "environment": "nuclear Coulomb + Hartree + Dirac LDA exchange (no fitted XC parameters)",
            "train_systems": [s[0] for s in TRAIN_SYSTEMS],
            "blind_systems_aggregate_only": len(BLIND_SYSTEMS),
        },
        "status": "FAIL",
    }
    try:
        module, info = load_and_validate(args.candidate)
        meta = info["metadata"]
        is_baseline = bool(meta.get("is_baseline_control", False))
        train_loader = _load_reference_loader("train")
        blind_loader = _load_reference_loader("blind")


        train_refs = {}
        blind_refs = {}
        for sym, _, _ in TRAIN_SYSTEMS:
            ref = train_loader.load_radial(sym) if train_loader is not None else None
            if ref is not None:
                train_refs[sym] = ref
        for sym, _, _ in BLIND_SYSTEMS:
            ref = blind_loader.load_radial(sym) if blind_loader is not None else None
            if ref is not None:
                blind_refs[sym] = ref
        has_any_ref = bool(train_refs or blind_refs)

        baseline_module = None
        if (train_refs or blind_refs) and not is_baseline:
            baseline_path = Path(__file__).resolve().parent / "controls" / "tf_vw9.py"
            baseline_module, _ = load_and_validate(baseline_path)

        train_payload: dict[str, Any] = {}
        train_ok = True
        for sym, Z, N in TRAIN_SYSTEMS:
            solved = solve_atom(module, Z, N)
            metrics = dict(solved["metrics"])
            entry: dict[str, Any] = {"scf": metrics}
            if sym in train_refs:
                ref = train_refs[sym]
                static = _radial_static_metrics(module, ref)
                entry["static_reference"] = static
                cand_rho_ref = _log_interp_rho(solved["r"], solved["rho"], ref["r"])
                entry["static_reference"]["scf_density_L2_error"] = _density_l2(
                    ref["r"], cand_rho_ref, ref["rho_radial"]
                )
                if baseline_module is not None:
                    base_solved = solve_atom(baseline_module, Z, N)
                    entry["baseline_comparison"] = _compare_to_baseline(
                        solved, base_solved, ref
                    )
                atom_ok = bool(metrics["converged"] and static["relative_T_error"] < 0.25)
                if baseline_module is not None:
                    comp = entry["baseline_comparison"]
                    atom_ok = atom_ok and comp["beats_baseline_kinetic"] and comp["beats_baseline_density"]
            else:
                # No frozen reference: perform a static evaluation on the
                # converged density so Gate 1 still reports full train data.
                t_s, v_s, v_p, v_tf_excess = call_1d_radial(
                    module, solved["r"], solved["rho"]
                )
                entry["static_self"] = {
                    "mode": "SCF_DENSITY_SELF",
                    "reason": "SKIPPED_NO_REF_DATA",
                    "T_s": float(t_s),
                    "min_vP": float(np.min(v_p)),
                    "max_vP": float(np.max(v_p)),
                    "min_vTF_excess": float(np.min(v_tf_excess)),
                    "max_vTF_excess": float(np.max(v_tf_excess)),
                }
                atom_ok = bool(metrics["converged"])
            entry["status"] = "PASS" if atom_ok else "FAIL"
            train_payload[sym] = entry
            train_ok = train_ok and atom_ok

        # Blind systems are evaluated internally, but only aggregate outcomes
        # are placed in the report/logs.
        blind_internal_ok = True
        blind_t_rel_errors: list[float] = []
        blind_density_rel_l2: list[float] = []
        for sym, Z, N in BLIND_SYSTEMS:
            solved = solve_atom(module, Z, N)
            blind_internal_ok = blind_internal_ok and bool(solved["metrics"]["converged"])
            if sym in blind_refs:
                ref = blind_refs[sym]
                static = _radial_static_metrics(module, ref)
                cand_rho_ref = _log_interp_rho(solved["r"], solved["rho"], ref["r"])
                blind_t_rel_errors.append(float(static["relative_T_error"]))
                blind_density_rel_l2.append(
                    _density_relative_l2(ref["r"], cand_rho_ref, ref["rho_radial"])
                )
                if baseline_module is not None:
                    base_solved = solve_atom(baseline_module, Z, N)
                    comp = _compare_to_baseline(solved, base_solved, ref)
                    blind_internal_ok = blind_internal_ok and bool(
                        comp["beats_baseline_kinetic"]
                        and comp["beats_baseline_density"]
                    )
            # No per-atom metrics or densities are stored for blind systems.

        global_ok = bool(train_ok and blind_internal_ok)
        ref_status = "LOADED" if has_any_ref else "SKIPPED_NO_REF_DATA"
        payload["reference_comparison"] = {
            "status": ref_status,
            "train_radial_files": len(train_refs),
            "blind_radial_files": len(blind_refs),
            "frozen_format_required": "reference_data/<split>/radial_<symbol>.npz",
            "improvement_criterion": "beat TF+(1/9)vW baseline in T_s and radial density L2 when references are present",
        }
        payload["train"] = {
            "status": "PASS" if train_ok else "FAIL",
            "systems": train_payload,
        }
        payload["blind"] = {
            "aggregate_status": "PASS" if blind_internal_ok else "FAIL",
            "systems_evaluated": len(BLIND_SYSTEMS),
            "mean_static_T_rel_error": (
                float(np.mean(blind_t_rel_errors)) if blind_t_rel_errors else None
            ),
            "mean_scf_density_rel_L2": (
                float(np.mean(blind_density_rel_l2)) if blind_density_rel_l2 else None
            ),
        }
        payload["baseline_control"] = is_baseline
        payload["verification_level"] = (
            "FROZEN_REFERENCE_COMPARISON" if has_any_ref else "SCF_ONLY_NO_REFERENCE_DATA"
        )
        payload["status"] = "PASS" if global_ok else "FAIL"
        payload["reason"] = None
        if not global_ok:
            payload["reason"] = "radial_scf_or_baseline_comparison_failed"

        if is_baseline:
            baseline_record = {
                "kind": "gate1_baseline",
                "round": args.round,
                "candidate": meta["name"],
                "protocol": payload["protocol"],
                "train": payload["train"],
                "blind_aggregate": payload["blind"],
                "reference_comparison": payload["reference_comparison"],
            }
            _write_json(round_dir / "gate1_baseline.json", baseline_record)
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate1_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]
    _write_json(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
