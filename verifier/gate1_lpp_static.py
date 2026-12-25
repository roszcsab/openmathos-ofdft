#!/usr/bin/env python3
"""Gate 1 (solids_v3): frozen local-PP KS static evaluation & exact Euler residual.

Evaluates static T_s relative error, exact local Euler potential residual
||v_s + v_loc + v_H + v_xc - mu||_L2 (mean-shifted) and density-weighted RMS,
physical lower bound T_s >= T_vW (T_P >= -1e-10), and Pauli-potential
smoothness vP_grad_L2 across all train and blind equilibrium grids in
`reference_data_lpp/`.

Train diagnostics are reported in full; blind diagnostics are strictly
aggregate-only (no per-blind values or blind system names).
"""
from __future__ import annotations

import argparse
import math
import traceback
from pathlib import Path
from typing import Any

import numpy as np

from lpp_common import (
    BLIND_EQ_SYSTEMS,
    TOL_VW_LOWER_BOUND,
    TRAIN_EQ_SYSTEMS,
    eval_vw_3d,
    load_lpp_npz,
    vp_grad_l2,
    write_json_atomic,
)
from schema import call_3d_grid, load_and_validate


def _eval_static_system(module, vw9_module, rel_path: str) -> dict[str, Any]:
    data = load_lpp_npz(rel_path)
    rho = data["rho"]
    grid = data["grid"]
    dV = float(grid["volume_element"])
    N = float(data["N_elec"])
    t_ref = float(data["T_s"])

    t_c, v_s, v_p, v_ex = call_3d_grid(module, rho, grid)
    t_vw9, _, _, _ = call_3d_grid(vw9_module, rho, grid)
    t_vw = eval_vw_3d(rho, grid)

    finite_check = bool(
        math.isfinite(t_c)
        and math.isfinite(t_vw)
        and math.isfinite(t_vw9)
        and np.all(np.isfinite(v_s))
        and np.all(np.isfinite(v_p))
        and np.all(np.isfinite(v_ex))
    )

    t_rel = abs(t_c - t_ref) / max(abs(t_ref), 1.0e-30)
    vw9_t_rel = abs(t_vw9 - t_ref) / max(abs(t_ref), 1.0e-30)
    t_p = float(t_c - t_vw) if finite_check else float("-inf")
    satisfies_vw = bool(finite_check and t_p >= -TOL_VW_LOWER_BOUND)

    if finite_check:
        v_eff = v_s + data["v_loc"] + data["v_H"] + data["v_xc"]
        mu_mean = float(np.mean(v_eff))
        res_mean = v_eff - mu_mean
        euler_l2 = math.sqrt(max(float(np.sum(res_mean * res_mean) * dV), 0.0))

        rho_pos = np.maximum(rho, 0.0)
        mu_rho = float(np.sum(rho_pos * v_eff) * dV) / max(N, 1.0e-30)
        res_rho = v_eff - mu_rho
        euler_w_rms = math.sqrt(
            max(float(np.sum(rho_pos * res_rho * res_rho) * dV) / max(N, 1.0e-30), 0.0)
        )
        grad_l2 = vp_grad_l2(v_p, grid)
        smooth_finite = bool(math.isfinite(grad_l2) and math.isfinite(euler_l2))
    else:
        mu_mean = None
        mu_rho = None
        euler_l2 = None
        euler_w_rms = None
        grad_l2 = None
        smooth_finite = False

    finite_all = bool(finite_check and smooth_finite)
    return {
        "kind": data["kind"],
        "grid_shape": list(grid["shape"]),
        "N_elec": N,
        "n_atoms": int(data["n_atoms"]),
        "T_candidate": float(t_c),
        "T_ref": t_ref,
        "T_vW": float(t_vw),
        "T_P": float(t_p) if finite_all else None,
        "satisfies_vw_lower_bound": satisfies_vw,
        "T_abs_error": float(abs(t_c - t_ref)),
        "T_relative_error": float(t_rel),
        "tf_vw9_T_relative_error": float(vw9_t_rel),
        "euler_residual_L2": float(euler_l2) if euler_l2 is not None else None,
        "euler_residual_weighted_rms": float(euler_w_rms) if euler_w_rms is not None else None,
        "mu_eff_mean_Ha": float(mu_mean) if mu_mean is not None else None,
        "mu_rho_weighted_Ha": float(mu_rho) if mu_rho is not None else None,
        "mu_ref_Ha": float(data["mu"]),
        "vP_grad_L2": float(grad_l2) if grad_l2 is not None else None,
        "min_vP": float(np.min(v_p)) if finite_all else None,
        "max_vP": float(np.max(v_p)) if finite_all else None,
        "min_vTF_excess": float(np.min(v_ex)) if finite_all else None,
        "max_vTF_excess": float(np.max(v_ex)) if finite_all else None,
        "finite_check": finite_all,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)

    payload: dict[str, Any] = {
        "gate": "gate1",
        "suite": "solids_v3",
        "title": "Frozen Local-PP KS Static & Exact Euler Residual",
        "round": args.round,
        "static_only": True,
        "status": "FAIL",
    }
    try:
        module, info = load_and_validate(args.candidate)
        is_baseline = bool(info["metadata"].get("is_baseline_control", False))
        vw9_path = Path(__file__).resolve().parent / "controls" / "tf_vw9.py"
        vw9_module, _ = load_and_validate(vw9_path)

        train_systems: dict[str, Any] = {}
        train_t_rels: list[float] = []
        train_vw9_t_rels: list[float] = []
        train_euler_l2s: list[float] = []
        train_finite_all = True
        train_vw_violations: list[str] = []
        all_tps: list[float] = []

        for name, rel_path in TRAIN_EQ_SYSTEMS:
            m = _eval_static_system(module, vw9_module, rel_path)
            train_systems[name] = m
            train_t_rels.append(float(m["T_relative_error"]))
            train_vw9_t_rels.append(float(m["tf_vw9_T_relative_error"]))
            if m["euler_residual_L2"] is not None:
                train_euler_l2s.append(float(m["euler_residual_L2"]))
            if m["T_P"] is not None:
                all_tps.append(float(m["T_P"]))
            train_finite_all = train_finite_all and bool(m["finite_check"])
            if not m["satisfies_vw_lower_bound"]:
                train_vw_violations.append(name)

        train_mean_t_rel = float(np.mean(train_t_rels))
        train_vw9_mean_t_rel = float(np.mean(train_vw9_t_rels))
        train_beats_vw9 = bool(train_mean_t_rel < train_vw9_mean_t_rel)
        train_vw_ok = len(train_vw_violations) == 0

        # Blind split: evaluate internally, emit aggregate scalars ONLY.
        blind_t_rels: list[float] = []
        blind_vw9_t_rels: list[float] = []
        blind_euler_l2s: list[float] = []
        blind_finite_all = True
        blind_vw_ok = True
        for _, rel_path in BLIND_EQ_SYSTEMS:
            m = _eval_static_system(module, vw9_module, rel_path)
            blind_t_rels.append(float(m["T_relative_error"]))
            blind_vw9_t_rels.append(float(m["tf_vw9_T_relative_error"]))
            if m["euler_residual_L2"] is not None:
                blind_euler_l2s.append(float(m["euler_residual_L2"]))
            if m["T_P"] is not None:
                all_tps.append(float(m["T_P"]))
            blind_finite_all = blind_finite_all and bool(m["finite_check"])
            blind_vw_ok = blind_vw_ok and bool(m["satisfies_vw_lower_bound"])

        blind_mean_t_rel = float(np.mean(blind_t_rels))
        blind_vw9_mean_t_rel = float(np.mean(blind_vw9_t_rels))
        blind_beats_vw9 = bool(blind_mean_t_rel < blind_vw9_mean_t_rel)

        all_finite = bool(train_finite_all and blind_finite_all)
        all_vw_ok = bool(train_vw_ok and blind_vw_ok)
        min_tp = float(min(all_tps)) if all_tps else None

        if is_baseline:
            passed = all_finite
            train_status = "PASS" if train_finite_all else "FAIL"
            blind_status = "PASS" if blind_finite_all else "FAIL"
        else:
            train_ok = bool(train_finite_all and train_vw_ok and train_beats_vw9)
            blind_ok = bool(blind_finite_all and blind_vw_ok and blind_beats_vw9)
            passed = bool(train_ok and blind_ok)
            train_status = "PASS" if train_ok else "FAIL"
            blind_status = "PASS" if blind_ok else "FAIL"

        reasons: list[str] = []
        if not all_finite:
            reasons.append("nonfinite_potential_or_energy")
        if (not is_baseline) and (not all_vw_ok):
            reasons.append("vw_lower_bound_violated")
        if (not is_baseline) and (not (train_beats_vw9 and blind_beats_vw9)):
            reasons.append("does_not_beat_tf_vw9_mean_static_T")

        payload["baseline_control"] = is_baseline
        payload["min_T_P_over_systems"] = min_tp
        payload["vw_lower_bound"] = {
            "tolerance": TOL_VW_LOWER_BOUND,
            "min_T_P_over_systems": min_tp,
            "all_systems_satisfy": all_vw_ok,
            "violated": not all_vw_ok,
            "n_systems_checked": len(all_tps),
            "train_violations": train_vw_violations,
            "blind_violated": not blind_vw_ok,
            "baseline_control_exempt": is_baseline,
        }
        payload["train"] = {
            "status": train_status,
            "systems_evaluated": len(TRAIN_EQ_SYSTEMS),
            "mean_static_T_rel_error": train_mean_t_rel,
            "tf_vw9_mean_static_T_rel_error": train_vw9_mean_t_rel,
            "beats_tf_vw9_mean_static_T": None if is_baseline else train_beats_vw9,
            "mean_euler_residual_L2": float(np.mean(train_euler_l2s)) if train_euler_l2s else None,
            "finite_all": train_finite_all,
            "satisfies_vw_lower_bound": train_vw_ok,
            "systems": train_systems,
        }
        payload["blind"] = {
            "aggregate_status": blind_status,
            "systems_evaluated": len(BLIND_EQ_SYSTEMS),
            "mean_static_T_rel_error": blind_mean_t_rel,
            "tf_vw9_mean_static_T_rel_error": blind_vw9_mean_t_rel,
            "beats_tf_vw9_mean_static_T": None if is_baseline else blind_beats_vw9,
            "mean_euler_residual_L2": float(np.mean(blind_euler_l2s)) if blind_euler_l2s else None,
            "finite_all": blind_finite_all,
            "satisfies_vw_lower_bound": blind_vw_ok,
        }
        payload["status"] = "PASS" if passed else "FAIL"
        payload["reason"] = None if passed else (";".join(reasons) or "gate1_lpp_static_failed")
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate1_lpp_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]

    write_json_atomic(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
