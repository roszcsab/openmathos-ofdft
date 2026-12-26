#!/usr/bin/env python3
"""Extract permitted metrics from official Round-9 reports; blind aggregates only."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STEMS = [
    "w1_coercive_ratio_floor",
    "w1_coercive_purekf_ratio",
    "w1_coercive_q4_purekf",
    "w1_coercive_q4_singletmix",
    "w1_coercive_q4_convexmix",
    "w1_coercive_q4_rational",
    "w1_coercive_q4_filteredconvex",
]


def pick(d, keys):
    return {k: d.get(k) for k in keys}


out = {}
for stem in STEMS:
    path = ROOT / "runs/round9" / f"{stem}_report.json"
    d = json.loads(path.read_text())
    gates = d["gates"]
    g0 = gates["gate0"]
    item = {
        "report": str(path.relative_to(ROOT)),
        "overall_status": d.get("status"),
        "reason": d.get("reason"),
        "structural_sha256": d.get("symbolic", {}).get("structural_sha256"),
        "metadata": pick(d.get("metadata", {}) if "empirical_parameters" in d.get("metadata", {}) else g0.get("metadata", {}), [
            "name", "empirical_parameters", "locality", "claims_vP_nonnegative", "claims_vTF_excess_nonnegative"
        ]),
        "operator_import_status": d.get("operator_import_check", {}).get("status"),
        "gate_status": {g: gates.get(g, {}).get("status") for g in ("gate0", "gate1", "gate2", "gate3")},
        "elapsed_seconds_total": d.get("elapsed_seconds_total"),
    }
    for check in g0.get("checks", []):
        name = check.get("name")
        if name == "ueg_lindhard_response":
            item["lindhard"] = pick(check, [
                "status", "lindhard_rel_L2_error", "lindhard_pointwise_rms_rel_error",
                "lindhard_max_rel_error_eta_le_1", "lindhard_low_q_rel_error",
                "lindhard_crossover_rel_error", "lindhard_high_q_rel_error",
                "min_Ks_over_TF", "min_Ks_over_TF_highq_nyquist"
            ])
        elif name == "functional_derivative":
            item["fd4"] = pick(check, ["status", "relative_error", "absolute_error"])
        elif name == "coordinate_scaling":
            item["coordinate_scaling"] = pick(check, ["status", "max_relative_error"])
        elif name == "size_consistency":
            item["size_consistency"] = pick(check, ["status", "absolute_error", "relative_error"])
    if "train" in gates.get("gate1", {}):
        g1 = gates["gate1"]
        item["gate1_train"] = pick(g1["train"], [
            "status", "mean_static_T_rel_error", "mean_euler_residual_L2", "finite_all", "satisfies_vw_lower_bound"
        ])
        item["gate1_train_systems"] = {
            name: pick(s, ["T_relative_error", "euler_residual_L2", "vP_grad_L2", "T_P", "min_vP", "max_vP"])
            for name, s in g1["train"].get("systems", {}).items()
        }
        item["gate1_blind_aggregate"] = pick(g1["blind"], [
            "aggregate_status", "mean_static_T_rel_error", "mean_euler_residual_L2", "finite_all", "satisfies_vw_lower_bound"
        ])
        item["min_T_P_over_systems"] = g1.get("min_T_P_over_systems")
    if "train" in gates.get("gate2", {}):
        g2 = gates["gate2"]
        item["gate2_train"] = pick(g2["train"], [
            "status", "all_converged", "all_monotone", "mean_D0_percent", "mean_abs_dE_meV_per_atom",
            "total_elapsed_seconds", "max_elapsed_seconds"
        ])
        item["gate2_train_systems"] = {
            name: pick(s, ["status", "reason", "converged", "monotone", "iterations", "D0_percent",
                           "dE_total_meV_per_atom", "elapsed_seconds"])
            for name, s in g2["train"].get("systems", {}).items()
        }
        item["gate2_blind_aggregate"] = pick(g2["blind"], [
            "aggregate_status", "all_converged", "all_monotone", "mean_D0_percent", "mean_abs_dE_meV_per_atom",
            "total_elapsed_seconds", "max_elapsed_seconds"
        ])
        item["gate2_baseline_comparison"] = g2.get("baseline_comparison")
    out[stem] = item

path = ROOT / "round9_nonlocal_breakthrough/worker1_coercive/machine_summary_w1.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(path.relative_to(ROOT))
