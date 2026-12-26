#!/usr/bin/env python3
"""Read-only contract checks for Worker-4 final and withdrawn modules."""
from __future__ import annotations
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from verifier.schema import load_and_validate, check_operator_imports

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "contract_checks.json"
BASELINES = {
    "1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b",
    "b8424b128f6bceb4873ca7ac2b2b576ec88dae3d650eea8011c6951ea513344f",
    "2212d2a139dd9c03d088f7a714a770b643b891ec6b23fb5a75fd892d582c1346",
}
SUMMARY = json.loads((Path(__file__).resolve().parent / "machine_summary.json").read_text())
rows = []
for group in ("final", "withdrawn"):
    for item in SUMMARY[group]:
        path = ROOT / item["candidate"]
        module, info = load_and_validate(path)
        report = json.loads((ROOT / item["report"]).read_text())
        sha = info["symbolic"]["structural_sha256"]
        op = check_operator_imports(path)
        checks = {
            "file_exists": path.is_file(),
            "operator_status_OK": op["status"] == "OK",
            "empirical_parameters_empty": info["metadata"]["empirical_parameters"] == [],
            "both_positivity_claims_false": not info["metadata"]["claims_vP_nonnegative"] and not info["metadata"]["claims_vTF_excess_nonnegative"],
            "structural_sha_matches_report": sha == item["structural_sha256"],
            "not_baseline_structural_sha": sha not in BASELINES,
            "reference_integrity_OK": (
                report.get("reference_integrity", {}).get("ok") is True
                and report.get("reference_integrity", {}).get("files_checked") == 40
                and report.get("reference_integrity", {}).get("expected_files") == 40
                and report.get("reference_integrity", {}).get("errors") == []
            ),
            "gate3_not_run": "gate3" not in report.get("gates", {}) or report["gates"]["gate3"].get("status") == "NOT_RUN",
        }
        rows.append({
            "stem": item["stem"], "final": item["final"],
            "file_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "structural_sha256": sha, "operator_import_check": op,
            "checks": checks, "all_checks_pass": all(checks.values()),
        })
# Independent exact-response-derived relative-L2 constant used by the relgap channel.
etas = np.array([0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0])
def lindhard_F(e):
    if e == 1.0:
        return 0.5
    return 0.5 + (1.0 - e * e) / (4.0 * e) * math.log(abs((1.0 + e) / (1.0 - e)))
F = np.array([lindhard_F(float(e)) for e in etas])
x = etas**2
B = float(np.sum(F * x * (1.0 - F)) / np.sum(F * F * x * x))
payload = {
    "all_modules_pass": all(r["all_checks_pass"] for r in rows),
    "unique_structural_shas": len({r["structural_sha256"] for r in rows}) == len(rows),
    "modules": rows,
    "relative_l2_derivation": {
        "definition": "B=sum(F*x*(1-F))/sum(F^2*x^2), x=eta^2",
        "B": B, "a": math.sqrt((3.0 - B) / 0.9),
        "target_B": 1.6885144143956479,
        "absolute_difference": abs(B - 1.6885144143956479),
    },
}
OUT.write_text(json.dumps(payload, indent=2) + "\n")
print(json.dumps({"all_modules_pass": payload["all_modules_pass"], "unique_structural_shas": payload["unique_structural_shas"], "relative_l2_derivation": payload["relative_l2_derivation"]}, indent=2))
