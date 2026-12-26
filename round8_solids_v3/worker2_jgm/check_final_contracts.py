#!/usr/bin/env python3
"""Check final candidate imports, metadata, structural SHAs and report linkage."""
import json
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verifier.schema import check_operator_imports, load_and_validate

FINAL = ["w2_jgm_relgap8", "w2_jgm_vw8", "w2_jgm_l2curv", "w2_gapless_base"]
FORBIDDEN = {
    "1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b",
    "b8424b128f6bceb4873ca7ac2b2b576ec88dae3d650eea8011c6951ea513344f",
    "2212d2a139dd9c03d088f7a714a770b643b891ec6b23fb5a75fd892d582c1346",
}
out = {}
for stem in FINAL:
    path = ROOT / f"round8_solids_v3/candidates/{stem}.py"
    module, info = load_and_validate(path)
    report = json.loads((ROOT / f"runs/round8/{stem}_report.json").read_text())
    sha = info["symbolic"]["structural_sha256"]
    out[stem] = {
        "path_exists": path.is_file(),
        "operator_import_check": check_operator_imports(path)["status"],
        "empirical_parameters": info["metadata"]["empirical_parameters"],
        "claims_vP_nonnegative": info["metadata"]["claims_vP_nonnegative"],
        "claims_vTF_excess_nonnegative": info["metadata"]["claims_vTF_excess_nonnegative"],
        "structural_sha256": sha,
        "sha_matches_machine_report": sha == report["gates"]["gate0"]["symbolic"]["structural_sha256"],
        "forbidden_baseline_duplicate": sha in FORBIDDEN,
        "gate3_status": report["gates"]["gate3"]["status"],
    }
assert all(v["operator_import_check"] == "OK" for v in out.values())
assert all(v["empirical_parameters"] == [] for v in out.values())
assert all(not v["claims_vP_nonnegative"] and not v["claims_vTF_excess_nonnegative"] for v in out.values())
assert all(v["sha_matches_machine_report"] for v in out.values())
assert all(not v["forbidden_baseline_duplicate"] for v in out.values())
path = Path(__file__).resolve().parent / "contract_checks.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
