#!/usr/bin/env python3
"""Extract permitted train and aggregate-blind metrics from CLI machine reports."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "machine_summary.json"
FINAL = ["w2_jgm_relgap8", "w2_jgm_vw8", "w2_jgm_l2curv", "w2_gapless_base"]
WITHDRAWN = ["w2_jgm_firmscreen", "w2_jgm_vw8_capped", "w2_jgm_sech_gap4",
             "w2_jgm_relcurv", "w2_jgm_relgap4"]

def check(g0, name):
    return next(c for c in g0["checks"] if c["name"] == name)

def summarize(stem, detailed):
    path = ROOT / "runs/round8" / f"{stem}_report.json"
    d = json.loads(path.read_text())
    g0, g1, g2 = (d["gates"][x] for x in ("gate0", "gate1", "gate2"))
    lin, fd = check(g0, "ueg_lindhard_response"), check(g0, "functional_derivative")
    out = {
        "report": f"runs/round8/{stem}_report.json",
        "overall": d["status"], "reason": d.get("reason"),
        "empirical_parameters": g0["metadata"]["empirical_parameters"],
        "operator_import_check": d["metadata"]["operator_import_check"]["status"],
        "structural_sha256": g0["symbolic"]["structural_sha256"],
        "gate0": {"status": g0["status"],
                  "lindhard_rel_L2": lin["lindhard_rel_L2_error"],
                  "lindhard_low_q": lin["lindhard_low_q_rel_error"],
                  "lindhard_crossover": lin["lindhard_crossover_rel_error"],
                  "lindhard_high_q": lin["lindhard_high_q_rel_error"],
                  "min_Ks_over_TF": lin["min_Ks_over_TF"],
                  "fd4_relative_error": fd["relative_error"]},
        "gate1": {"status": g1["status"],
                  "train_mean_static_T_rel_error": g1["train"]["mean_static_T_rel_error"],
                  "train_mean_euler_residual_L2": g1["train"]["mean_euler_residual_L2"],
                  "blind_aggregate": g1["blind"]},
        "gate2": {"status": g2["status"],
                  "train_mean_D0_percent": g2["train"].get("mean_D0_percent"),
                  "train_mean_abs_dE_meV_per_atom": g2["train"].get("mean_abs_dE_meV_per_atom"),
                  "blind_aggregate": g2["blind"]},
    }
    if detailed:
        out["gate1"]["train_systems"] = {
            n: {k: s[k] for k in ("T_relative_error", "euler_residual_L2",
                                  "vP_grad_L2", "T_P", "satisfies_vw_lower_bound")}
            for n, s in g1["train"]["systems"].items()
        }
        out["gate2"]["train_systems"] = {
            n: {k: s.get(k) for k in ("status", "reason", "D0_percent",
                                      "abs_dE_total_meV_per_atom", "iterations",
                                      "converged", "monotone")}
            for n, s in g2["train"]["systems"].items()
        }
    return out

payload = {
    "scope": "Machine-report extraction only. Blind entries are aggregate scalars only.",
    "final": {s: summarize(s, True) for s in FINAL},
    "withdrawn": {s: summarize(s, False) for s in WITHDRAWN},
}
OUT.write_text(json.dumps(payload, indent=2) + "\n")
print(OUT)
