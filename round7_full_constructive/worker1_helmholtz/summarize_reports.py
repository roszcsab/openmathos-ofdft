#!/usr/bin/env python3
"""Collect machine metrics, retaining only aggregate blind summaries."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NAMES = ["m1_damped3_bare", "m1_damped3_algebraic", "m1_damped3_decoupled", "m1_damped3_sech_tail"]
out = {"round": "round7", "worker": "m1", "blind_policy": "aggregate_summaries_only", "candidates": {}}
for name in NAMES:
    path = ROOT / f"runs/round7/{name}_report.json"
    p = json.loads(path.read_text())
    checks = {x["name"]: x for x in p["gates"]["gate0"]["checks"]}
    lr = checks["ueg_lindhard_response"]
    item = {
        "candidate": f"round7_full_constructive/candidates/{name}.py",
        "report": f"runs/round7/{name}_report.json",
        "structural_sha256": p["symbolic"]["structural_sha256"],
        "empirical_parameters": p["metadata"]["empirical_parameters"],
        "claims_vP_nonnegative": p["metadata"]["claims_vP_nonnegative"],
        "operator_import_check": p["operator_import_check"]["status"],
        "gate0": {
            "status": p["gates"]["gate0"]["status"],
            "scaling_max_relative_error": checks["coordinate_scaling"]["max_relative_error"],
            "size_consistency_absolute_error": checks["size_consistency"]["absolute_error"],
            "functional_derivative_relative_error": checks["functional_derivative"]["relative_error"],
            "lindhard_rel_L2_error": lr["lindhard_rel_L2_error"],
            "lindhard_low_q_rel_error": lr["lindhard_low_q_rel_error"],
            "lindhard_crossover_rel_error": lr["lindhard_crossover_rel_error"],
            "lindhard_high_q_rel_error": lr["lindhard_high_q_rel_error"],
            "min_Ks_over_TF": lr["min_Ks_over_TF"],
        },
        "gate1": {"status": p["gates"]["gate1"]["status"], "reason": p["gates"]["gate1"].get("reason")},
        "gate2": {"status": p["gates"]["gate2"]["status"], "reason": p["gates"]["gate2"].get("reason")},
        "gate3": p["gates"]["gate3"],
    }
    g1 = p["gates"]["gate1"]
    if g1.get("train"):
        item["gate1"]["min_T_P_over_systems"] = g1["min_T_P_over_systems"]
        item["gate1"]["train_mean_normalized_density"] = g1["train"]["mean_normalized_scf_density_error"]
        item["gate1"]["train_converged_all"] = g1["train"]["scf_converged_all"]
        item["gate1"]["train"] = {}
        for atom, e in g1["train"]["systems"].items():
            m = e["scf"]
            st = e["static_reference"]
            item["gate1"]["train"][atom] = {
                "converged": m["converged"], "iterations": m["iterations"],
                "monotone_energy": m["monotone_energy"], "T_s_scf": m["T_s"],
                "T_P_scf": m["T_P"], "scf_vP_total_variation": m["vP_total_variation"],
                "scf_min_vP": m["min_vP"], "scf_max_vP": m["max_vP"],
                "static_relative_T_error": st["relative_T_error"], "static_T_P": st["T_P"],
                "static_vP_total_variation": st["vP_total_variation"],
                "static_min_vP": st["min_vP"], "static_max_vP": st["max_vP"],
                "normalized_density_L2_ratio": e["baseline_comparison"]["normalized_density_L2_ratio"],
            }
        item["gate1"]["blind_aggregate"] = g1["blind"]
    g2 = p["gates"]["gate2"]
    if g2.get("train"):
        item["gate2"]["min_T_P_over_systems"] = g2["min_T_P_over_systems"]
        item["gate2"]["train"] = {}
        for system, e in g2["train"]["systems"].items():
            item["gate2"]["train"][system] = {
                "T_s": e["T_candidate"], "relative_T_error": e["T_relative_error"], "T_P": e["T_P"],
                "vP_grad_L2": e["vP_grad_L2"], "min_vP": e["min_vP"], "max_vP": e["max_vP"],
                "passes_T_gate": e["passes_T_gate"],
            }
        item["gate2"]["blind_aggregate"] = g2["blind"]
    out["candidates"][name] = item
path = Path(__file__).with_name("machine_summary.json")
path.write_text(json.dumps(out, indent=2)+"\n")
for name, item in out["candidates"].items():
    g0 = item["gate0"]
    print(name, "G0", g0["status"], "FD", g0["functional_derivative_relative_error"],
          "L2", g0["lindhard_rel_L2_error"], "G1", item["gate1"]["status"], "G2", item["gate2"]["status"])
    if "train" in item["gate1"]:
        print("  train density", item["gate1"]["train_mean_normalized_density"],
              "minTP", item["gate1"].get("min_T_P_over_systems"),
              "blind", item["gate1"].get("blind_aggregate"))
        for atom, e in item["gate1"]["train"].items():
            print(" ", atom, "conv", e["converged"], e["iterations"], "static", e["static_relative_T_error"],
                  "TV", e["static_vP_total_variation"], "density ratio", e["normalized_density_L2_ratio"])
    if "train" in item["gate2"]:
        for system, e in item["gate2"]["train"].items():
            print(" ", system, "static", e["relative_T_error"], "TP", e["T_P"],
                  "gradL2", e["vP_grad_L2"], "minvP", e["min_vP"])
        print("  blind", item["gate2"].get("blind_aggregate"))
print(path)
