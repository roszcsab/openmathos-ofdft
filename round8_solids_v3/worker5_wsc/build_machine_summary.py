#!/usr/bin/env python3
"""Extract permitted train and aggregate-blind metrics from machine reports."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NAMES = [
    "w5_hc_positive2sq",
    "w5_hc_purekf2sq",
    "w5_hc_purekf2",
    "w5_hc_floor2sq",
    "w5_wgc_cross",
    "w5_hc_symmetric",
    "w5_hc_positive2",
    "w5_hc_floor2sq_s4",
]


def check(g0, name):
    return next(c for c in g0["checks"] if c["name"] == name)


def main():
    out = {"suite": "solids_v3", "round": "round8", "candidates": {}}
    for name in NAMES:
        path = ROOT / "runs" / "round8" / f"{name}_report.json"
        p = json.loads(path.read_text())
        g0 = p["gates"]["gate0"]
        scaling = check(g0, "coordinate_scaling")
        size = check(g0, "size_consistency")
        fd = check(g0, "functional_derivative")
        lh = check(g0, "ueg_lindhard_response")
        g1 = p["gates"].get("gate1", {})
        g2 = p["gates"].get("gate2", {})
        train1 = {}
        for sysname, s in g1.get("train", {}).get("systems", {}).items():
            train1[sysname] = {k: s.get(k) for k in [
                "T_relative_error", "T_P", "satisfies_vw_lower_bound", "euler_residual_L2",
                "euler_residual_weighted_rms", "vP_grad_L2", "min_vP", "max_vP", "finite_check",
            ]}
        train2 = {}
        for sysname, s in g2.get("train", {}).get("systems", {}).items():
            train2[sysname] = {k: s.get(k) for k in [
                "status", "reason", "iterations", "converged", "monotone", "D0_percent",
                "dE_total_meV_per_atom", "abs_dE_total_meV_per_atom", "euler_residual_L2", "elapsed_seconds",
            ]}
        out["candidates"][name] = {
            "report": f"runs/round8/{name}_report.json",
            "overall_status": p.get("status"),
            "failed_gate": p.get("failed_gate"),
            "structural_sha256": p["symbolic"]["structural_sha256"],
            "empirical_parameters": p["metadata"]["empirical_parameters"],
            "operator_import_status": p["operator_import_check"]["status"],
            "gate0": {
                "status": g0["status"],
                "coordinate_scaling_max_relative_error": scaling["max_relative_error"],
                "size_consistency_absolute_error": size["absolute_error"],
                "functional_derivative_relative_error": fd["relative_error"],
                "lindhard_rel_L2_error": lh["lindhard_rel_L2_error"],
                "lindhard_low_q_rel_error": lh["lindhard_low_q_rel_error"],
                "lindhard_crossover_rel_error": lh["lindhard_crossover_rel_error"],
                "lindhard_high_q_rel_error": lh["lindhard_high_q_rel_error"],
                "min_Ks_over_TF": lh["min_Ks_over_TF"],
            },
            "gate1": {
                "status": g1.get("status"),
                "reason": g1.get("reason"),
                "min_T_P_over_systems": g1.get("min_T_P_over_systems"),
                "train_mean_static_T_rel_error": g1.get("train", {}).get("mean_static_T_rel_error"),
                "train_mean_euler_residual_L2": g1.get("train", {}).get("mean_euler_residual_L2"),
                "train_systems": train1,
                "blind": g1.get("blind"),
            },
            "gate2": {
                "status": g2.get("status"),
                "reason": g2.get("reason"),
                "train_mean_D0_percent": g2.get("train", {}).get("mean_D0_percent"),
                "train_mean_abs_dE_meV_per_atom": g2.get("train", {}).get("mean_abs_dE_meV_per_atom"),
                "train_all_converged": g2.get("train", {}).get("all_converged"),
                "train_all_monotone": g2.get("train", {}).get("all_monotone"),
                "train_systems": train2,
                "blind": g2.get("blind"),
            },
            "gate3_status": p["gates"].get("gate3", {}).get("status"),
        }
    dest = ROOT / "round8_solids_v3" / "worker5_wsc" / "machine_summary.json"
    dest.write_text(json.dumps(out, indent=2) + "\n")
    print(dest)


if __name__ == "__main__":
    main()
