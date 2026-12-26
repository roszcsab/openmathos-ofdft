#!/usr/bin/env python3
"""Collect only allowed train fields and blind aggregate scalars for Worker 1."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STEMS = [
    "w1_twopole_tf_half",
    "w1_twopole_inversion_tail",
    "w1_twopole_singlet_tail",
    "w1_damped3_tf_half_sqrtvw",
]
out = {}
for stem in STEMS:
    report_path = ROOT / "runs" / "round8" / f"{stem}_report.json"
    r = json.loads(report_path.read_text())
    g0, g1, g2 = (r["gates"][k] for k in ("gate0", "gate1", "gate2"))
    checks = {c.get("name"): c for c in g0.get("checks", [])}
    fd = checks["functional_derivative"]
    lh = checks["ueg_lindhard_response"]
    out[stem] = {
        "report": str(report_path.relative_to(ROOT)),
        "overall_status": r["status"],
        "reason": r.get("reason"),
        "structural_sha256": r["symbolic"]["structural_sha256"],
        "exact_sha256": r["symbolic"]["exact_sha256"],
        "empirical_parameters": r["metadata"]["empirical_parameters"],
        "operator_import_status": r["operator_import_check"]["status"],
        "gate0": {
            "status": g0["status"],
            "fd4_relative_error": fd.get("relative_error"),
            "lindhard_rel_L2_error": lh.get("lindhard_rel_L2_error"),
            "min_Ks_over_TF": lh.get("min_Ks_over_TF"),
        },
        "gate1": {
            "status": g1["status"],
            "train": g1["train"],
            "blind_aggregate": g1["blind"],
            "min_T_P_over_systems": g1.get("min_T_P_over_systems"),
        },
        "gate2": {
            "status": g2["status"],
            "train": g2["train"],
            "blind_aggregate": g2["blind"],
        },
        "gate3": r["gates"]["gate3"],
    }
path = ROOT / "round8_solids_v3" / "worker1_multipole" / "machine_summary_w1.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(path.relative_to(ROOT))
for stem, r in out.items():
    print(stem, r["gate0"]["status"], r["gate1"]["status"], r["gate2"]["status"])
