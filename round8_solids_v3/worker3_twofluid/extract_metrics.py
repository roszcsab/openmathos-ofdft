#!/usr/bin/env python3
"""Extract report-only W3 metrics; blind fields are aggregate by construction."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STEMS = ("w3_twofluid_port", "w3_twofluid_s4", "w3_twofluid_qs4", "w3_twofluid_kinetic")
out = {}
for stem in STEMS:
    path = ROOT / "runs" / "round8" / f"{stem}_report.json"
    d = json.loads(path.read_text())
    checks = {c.get("name"): c for c in d["gates"]["gate0"].get("checks", [])}
    lin = checks["ueg_lindhard_response"]
    fd = checks["functional_derivative"]
    scale = checks["coordinate_scaling"]
    size = checks["size_consistency"]
    adv = checks["adversarial_positivity"]
    g1 = d["gates"]["gate1"]
    g2 = d["gates"]["gate2"]
    out[stem] = {
        "report": f"runs/round8/{stem}_report.json",
        "overall": d["status"],
        "reason": d.get("reason"),
        "structural_sha256": d["symbolic"]["structural_sha256"],
        "exact_sha256": d["symbolic"]["exact_sha256"],
        "empirical_parameters": d["metadata"]["empirical_parameters"],
        "operator_import_status": d["operator_import_check"]["status"],
        "reference_integrity": {"ok": d["reference_integrity"]["ok"], "files_checked": d["reference_integrity"]["files_checked"], "expected_files": d["reference_integrity"]["expected_files"]},
        "gate0": {
            "status": d["gates"]["gate0"]["status"],
            "scaling_max_relative_error": scale["max_relative_error"],
            "size_absolute_error": size["absolute_error"],
            "fd4_relative_error": fd["relative_error"],
            "lindhard_rel_L2": lin["lindhard_rel_L2_error"],
            "lindhard_low_q": lin["lindhard_low_q_rel_error"],
            "lindhard_crossover": lin["lindhard_crossover_rel_error"],
            "lindhard_high_q": lin["lindhard_high_q_rel_error"],
            "min_Ks_over_TF": lin["min_Ks_over_TF"],
            "adversarial_inf_vP": adv["global_inf_vP_sampled"],
            "adversarial_inf_vTF_excess": adv["global_inf_vTF_excess_sampled"],
        },
        "gate1": {
            "status": g1["status"], "reason": g1.get("reason"),
            "min_T_P": g1["min_T_P_over_systems"],
            "train_mean_static_T_rel_error": g1["train"]["mean_static_T_rel_error"],
            "train_mean_euler_residual_L2": g1["train"]["mean_euler_residual_L2"],
            "blind_aggregate": g1["blind"],
            "train_systems": {name: {k: s.get(k) for k in ("T_relative_error", "euler_residual_L2", "euler_residual_weighted_rms", "vP_grad_L2", "T_P", "min_vP", "max_vP", "finite_check")} for name, s in g1["train"]["systems"].items()},
        },
        "gate2": {
            "status": g2["status"], "reason": g2.get("reason"),
            "train_mean_D0_percent": g2["train"].get("mean_D0_percent"),
            "train_mean_abs_dE_meV_per_atom": g2["train"].get("mean_abs_dE_meV_per_atom"),
            "blind_aggregate": g2["blind"],
            "train_systems": {name: {k: s.get(k) for k in ("status", "reason", "converged", "monotone", "iterations", "dftpy_converged_flag", "D0_percent", "dE_total_meV_per_atom", "abs_dE_total_meV_per_atom", "max_energy_increase_Ha", "euler_residual_L2", "elapsed_seconds")} for name, s in g2["train"]["systems"].items()},
        },
        "gate3_status": d["gates"]["gate3"]["status"],
    }
out_path = Path(__file__).with_name("machine_summary.json")
out_path.write_text(json.dumps(out, indent=2)+"\n")
for stem, d in out.items():
    print("\n", stem, d["structural_sha256"], "G0/G1/G2", d["gate0"]["status"], d["gate1"]["status"], d["gate2"]["status"])
    print("G0", d["gate0"])
    print("G1 means", d["gate1"]["train_mean_static_T_rel_error"], d["gate1"]["blind_aggregate"]["mean_static_T_rel_error"], "Euler", d["gate1"]["train_mean_euler_residual_L2"], "minTP", d["gate1"]["min_T_P"])
    for n, s in d["gate1"]["train_systems"].items(): print(" G1", n, s)
    print("G2 means", d["gate2"]["train_mean_D0_percent"], d["gate2"]["train_mean_abs_dE_meV_per_atom"], "blind", d["gate2"]["blind_aggregate"])
    for n, s in d["gate2"]["train_systems"].items(): print(" G2", n, s)
