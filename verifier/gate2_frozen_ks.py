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

from schema import TF_C3, call_3d_grid, load_and_validate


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
    t_vw9, v_vw9, vp_vw9, v_excess_vw9 = call_3d_grid(vw9_module, rho, grid)
    t_ref = float(ref["T_ref"])

    def rel(a, b):
        return abs(a - b) / max(abs(b), 1.0e-30)

    finite_check = bool(
        math.isfinite(t_c)
        and math.isfinite(t_tf)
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
    t_rel = rel(t_c, t_ref)
    tf_t_rel = rel(t_tf, t_ref)
    vw9_t_rel = rel(t_vw9, t_ref)
    beats_baseline = bool(t_rel < vw9_t_rel)
    passes_t_gate = bool(is_baseline_control or beats_baseline)
    passed = bool(finite_check and passes_t_gate)

    return {
        "T_candidate": float(t_c),
        "T_ref": t_ref,
        "T_abs_error": float(abs(t_c - t_ref)),
        "T_relative_error": float(t_rel),
        "min_vP": min_vp,
        "max_vP": max_vp,
        "min_vTF_excess": min_v_excess,
        "max_vTF_excess": max_v_excess,
        "finite_check": finite_check,
        "vP_diagnostic_policy": (
            "finite/regular diagnostics only (v_P = v_s - v_vW physical Pauli; "
            "v_TF_excess = v_s - v_TF schema); no local Euler residual"
        ),
        "beats_tf_vw9_baseline": (
            None if is_baseline_control else beats_baseline
        ),
        "passes_T_gate": passes_t_gate,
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
        "reason": (
            None
            if passed
            else (
                "vP_or_candidate_not_finite"
                if not finite_check
                else "does_not_beat_tf_vw9_baseline"
            )
        ),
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
            "vP": (
                "finite/regular diagnostics only: physical v_P = v_s - v_vW "
                "(min_vP, max_vP) and schema v_TF_excess = v_s - v_TF "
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
        for ref in train_refs:
            key = str(ref["system"])
            metrics = _evaluate_reference(module, vw9_module, ref, is_baseline)
            train_out[key] = metrics
            train_ok = train_ok and metrics["status"] == "PASS"
        payload["train"] = {
            "status": "PASS" if train_ok else "FAIL",
            "systems": train_out,
        }

        # Blind split: aggregate only.  Never store per-system residuals or
        # pointwise values in the report.
        blind_ok = True
        blind_summary_rel = 0.0
        for ref in blind_refs:
            metrics = _evaluate_reference(module, vw9_module, ref, is_baseline)
            blind_ok = blind_ok and metrics["status"] == "PASS"
            blind_summary_rel = max(blind_summary_rel, float(metrics["T_relative_error"]))
        if blind_refs:
            payload["blind"] = {
                "aggregate_status": "PASS" if blind_ok else "FAIL",
                "systems_evaluated": len(blind_refs),
                "summary_relative_error": float(blind_summary_rel),
            }
        else:
            payload["blind"] = {
                "aggregate_status": "SKIPPED_NO_REF_DATA",
                "systems_evaluated": 0,
                "summary_relative_error": None,
            }
        overall_ok = train_ok if train_refs else blind_ok
        payload["status"] = "PASS" if overall_ok else "FAIL"
        payload["reason"] = None if overall_ok else "static_reference_evaluation_failed"
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate2_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]
    _write_json(out_path, payload)
    return 0 if payload.get("status") in ("PASS", "SKIPPED_NO_REF_DATA") else 2


if __name__ == "__main__":
    raise SystemExit(main())
