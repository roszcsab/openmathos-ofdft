#!/usr/bin/env python3
"""Gate 2: static post-Kohn-Sham evaluation on frozen 3D grids.

Zero self-consistent iterations are performed here.  Frozen `.npz` files are
read-only inputs.  If no grid reference files are present, the gate exits
cleanly with status SKIPPED_NO_REF_DATA.  Train diagnostics are reported in
full; blind diagnostics are aggregate-only.

Scoring uses only static T_s relative error against the frozen reference and
the TF+(1/9)vW baseline, together with finite/regular v_P diagnostics.  No
local Euler residual is formed: the periodic GTH-pseudopotential bundle does
not contain the external/nonlocal potential, so a pointwise kinetic potential
cannot be reconstructed from mu - v_H - v_xc.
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

from operators import grid3d_grad, grid3d_integrate
from schema import TF_C3, call_3d_grid, load_and_validate

TOL_VW_LOWER_BOUND = 1.0e-10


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


def _eval_tf_grid(rho: np.ndarray, dV: float) -> float:
    rho_pos = np.maximum(np.asarray(rho, dtype=float), 0.0)
    return float(TF_C3 * float(np.sum(rho_pos ** (5.0 / 3.0))) * dV)


def _eval_vw_grid(rho: np.ndarray, grid: dict[str, Any]) -> float:
    psi = np.sqrt(np.maximum(np.asarray(rho, dtype=float), 0.0))
    gx, gy, gz = grid3d_grad(psi, grid)
    return float(grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid))


def _vp_grad_l2(v_p: np.ndarray, grid: dict[str, Any]) -> float:
    gvx, gvy, gvz = grid3d_grad(np.asarray(v_p, dtype=float), grid)
    return math.sqrt(
        max(float(grid3d_integrate(gvx * gvx + gvy * gvy + gvz * gvz, grid)), 0.0)
    )


def _evaluate_reference(
    module,
    vw9_module,
    ref: dict[str, Any],
    is_baseline_control: bool,
) -> dict[str, Any]:
    rho = ref["rho"]
    dV = ref["volume_element"]
    grid = {
        "shape": ref["shape"],
        "spacing": ref["spacing"],
        "cell": ref["cell"],
        "periodic": ref["periodic"],
        "volume_element": dV,
    }
    t_c, v_c, vp_c, v_excess_c = call_3d_grid(module, rho, grid)
    t_tf = _eval_tf_grid(rho, dV)
    t_vw = _eval_vw_grid(rho, grid)
    t_vw9, v_vw9, vp_vw9, v_excess_vw9 = call_3d_grid(vw9_module, rho, grid)
    t_ref = float(ref["T_ref"])

    def rel(a, b):
        return abs(a - b) / max(abs(b), 1.0e-30)

    finite_check = bool(
        math.isfinite(t_c)
        and math.isfinite(t_tf)
        and math.isfinite(t_vw)
        and math.isfinite(t_vw9)
        and math.isfinite(t_ref)
        and np.all(np.isfinite(v_c))
        and np.all(np.isfinite(vp_c))
        and np.all(np.isfinite(v_excess_c))
        and np.all(np.isfinite(v_vw9))
        and np.all(np.isfinite(vp_vw9))
        and np.all(np.isfinite(v_excess_vw9))
    )
    min_vp = float(np.min(vp_c)) if finite_check else None
    max_vp = float(np.max(vp_c)) if finite_check else None
    min_v_excess = float(np.min(v_excess_c)) if finite_check else None
    max_v_excess = float(np.max(v_excess_c)) if finite_check else None
    vp_grad_l2 = _vp_grad_l2(vp_c, grid) if finite_check else None
    t_p = float(t_c - t_vw) if finite_check else float("-inf")
    satisfies_vw_lower_bound = bool(finite_check and t_p >= -TOL_VW_LOWER_BOUND)
    t_rel = rel(t_c, t_ref)
    tf_t_rel = rel(t_tf, t_ref)
    vw9_t_rel = rel(t_vw9, t_ref)
    beats_baseline = bool(t_rel < vw9_t_rel)
    passes_t_gate = bool(is_baseline_control or beats_baseline)
    passes_vw_gate = bool(is_baseline_control or satisfies_vw_lower_bound)
    passed = bool(finite_check and passes_t_gate and passes_vw_gate)

    if passed:
        reason = None
    elif not finite_check:
        reason = "vP_or_candidate_not_finite"
    elif not passes_vw_gate:
        reason = "vw_lower_bound_violated"
    else:
        reason = "does_not_beat_tf_vw9_baseline"

    return {
        "T_candidate": float(t_c),
        "T_ref": t_ref,
        "T_vW": float(t_vw),
        "T_P": t_p if finite_check else None,
        "satisfies_vw_lower_bound": satisfies_vw_lower_bound,
        "T_abs_error": float(abs(t_c - t_ref)),
        "T_relative_error": float(t_rel),
        "min_vP": min_vp,
        "max_vP": max_vp,
        "vP_grad_L2": vp_grad_l2,
        "min_vTF_excess": min_v_excess,
        "max_vTF_excess": max_v_excess,
        "finite_check": finite_check,
        "vP_diagnostic_policy": (
            "finite/regular and smoothness diagnostics (v_P = v_s - v_vW physical "
            "Pauli with vP_grad_L2; v_TF_excess = v_s - v_TF schema); no local Euler residual"
        ),
        "beats_tf_vw9_baseline": (
            None if is_baseline_control else beats_baseline
        ),
        "passes_T_gate": passes_t_gate,
        "passes_vw_lower_bound": passes_vw_gate,
        "baseline_control": bool(is_baseline_control),
        "baselines": {
            "TF": {
                "T_candidate": float(t_tf),
                "T_abs_error": float(abs(t_tf - t_ref)),
                "T_relative_error": float(tf_t_rel),
            },
            "TF_plus_vW_over_9": {
                "T_candidate": float(t_vw9),
                "T_abs_error": float(abs(t_vw9 - t_ref)),
                "T_relative_error": float(vw9_t_rel),
            },
        },
        "status": "PASS" if passed else "FAIL",
        "reason": reason,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    payload: dict[str, Any] = {
        "gate": "gate2",
        "title": "Frozen 3D Post-KS Evaluation",
        "round": args.round,
        "static_only": True,
        "scf_iterations": 0,
        "scoring": {
            "primary": "static T_s relative error vs frozen reference",
            "baseline_to_beat": "TF+(1/9)vW (verifier/controls/tf_vw9.py)",
            "vw_lower_bound": "T_P = T_s - T_vW >= -1e-10 on all reference densities (exempt for baseline_control)",
            "vP": (
                "finite/regular and smoothness diagnostics: physical v_P = v_s - v_vW "
                "(min_vP, max_vP, vP_grad_L2) and schema v_TF_excess = v_s - v_TF "
                "(min_vTF_excess, max_vTF_excess)"
            ),
        },
        "status": "SKIPPED_NO_REF_DATA",
    }
    try:
        module, info = load_and_validate(args.candidate)
        is_baseline = bool(info["metadata"].get("is_baseline_control", False))
        train_loader = _load_reference_loader("train")
        blind_loader = _load_reference_loader("blind")
        train_refs = train_loader.load_grid_all() if train_loader is not None else []
        blind_refs = blind_loader.load_grid_all() if blind_loader is not None else []
        payload["reference_files"] = {
            "train": len(train_refs),
            "blind": len(blind_refs),
        }
        if not train_refs and not blind_refs:
            payload["status"] = "SKIPPED_NO_REF_DATA"
            payload["reason"] = "no_grid_npz_files_populated"
            payload["message"] = (
                "Populate reference_data/{train,blind}/grid_*.npz offline to enable Gate 2."
            )
            _write_json(out_path, payload)
            return 0

        baseline_path = Path(__file__).resolve().parent / "controls" / "tf_vw9.py"
        vw9_module, _ = load_and_validate(baseline_path)
        train_out = {}
        train_ok = True
        all_tps: list[float] = []
        train_vw_violations: list[str] = []
        for ref in train_refs:
            key = str(ref["system"])
            metrics = _evaluate_reference(module, vw9_module, ref, is_baseline)
            train_out[key] = metrics
            train_ok = train_ok and metrics["status"] == "PASS"
            if metrics.get("T_P") is not None:
                all_tps.append(float(metrics["T_P"]))
            if not metrics.get("satisfies_vw_lower_bound", False):
                train_vw_violations.append(key)
        payload["train"] = {
            "status": "PASS" if train_ok else "FAIL",
            "systems": train_out,
        }

        # Blind split: aggregate only.  Never store per-system residuals,
        # blind system names, or pointwise values in the report.
        blind_ok = True
        blind_vw_ok = True
        blind_summary_rel = 0.0
        for ref in blind_refs:
            metrics = _evaluate_reference(module, vw9_module, ref, is_baseline)
            blind_ok = blind_ok and metrics["status"] == "PASS"
            blind_vw_ok = blind_vw_ok and bool(metrics.get("satisfies_vw_lower_bound", False))
            if metrics.get("T_P") is not None:
                all_tps.append(float(metrics["T_P"]))
            blind_summary_rel = max(blind_summary_rel, float(metrics["T_relative_error"]))
        if blind_refs:
            payload["blind"] = {
                "aggregate_status": "PASS" if blind_ok else "FAIL",
                "systems_evaluated": len(blind_refs),
                "summary_relative_error": float(blind_summary_rel),
                "satisfies_vw_lower_bound": bool(blind_vw_ok),
            }
        else:
            payload["blind"] = {
                "aggregate_status": "SKIPPED_NO_REF_DATA",
                "systems_evaluated": 0,
                "summary_relative_error": None,
                "satisfies_vw_lower_bound": None,
            }
        min_tp_all = float(min(all_tps)) if all_tps else None
        all_vw_ok = bool((not train_vw_violations) and blind_vw_ok)
        payload["min_T_P_over_systems"] = min_tp_all
        payload["vw_lower_bound"] = {
            "tolerance": TOL_VW_LOWER_BOUND,
            "min_T_P_over_systems": min_tp_all,
            "all_systems_satisfy": all_vw_ok,
            "violated": not all_vw_ok,
            "n_systems_checked": len(all_tps),
            "train_violations": train_vw_violations,
            "blind_violated": not blind_vw_ok,
            "baseline_control_exempt": is_baseline,
        }
        overall_ok = (
            bool(train_ok and (is_baseline or blind_vw_ok))
            if train_refs
            else blind_ok
        )
        payload["status"] = "PASS" if overall_ok else "FAIL"
        if overall_ok:
            payload["reason"] = None
        elif (not is_baseline) and (not all_vw_ok):
            payload["reason"] = "vw_lower_bound_violated"
        else:
            payload["reason"] = "static_reference_evaluation_failed"
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate2_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]
    _write_json(out_path, payload)
    return 0 if payload.get("status") in ("PASS", "SKIPPED_NO_REF_DATA") else 2


if __name__ == "__main__":
    raise SystemExit(main())
