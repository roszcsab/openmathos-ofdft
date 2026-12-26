#!/usr/bin/env python3
"""Build summary_r3.csv strictly from machine-generated runs/round3 reports."""
import csv, glob, hashlib, json, os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORT_GLOB = str(ROOT / "runs/round3/*_report.json")

FIELDS = [
    "candidate", "report_path", "report_sha256", "candidate_path",
    "overall_status", "failed_gate", "reason", "metadata_name",
    "empirical_parameters", "n_empirical_parameters", "locality",
    "claims_vP_nonnegative", "is_baseline_control",
    "structural_sha256", "exact_sha256",
    "gate0_status", "gate0_scaling_max_rel_error",
    "gate0_size_consistency_abs_error", "gate0_functional_derivative_rel_error",
    "gate0_adversarial_inf_vP_schema", "gate0_adversarial_violates_claimed_positivity",
    "gate1_status", "gate1_verification_level",
    "gate1_train_status", "gate1_blind_aggregate_status",
    "gate1_blind_mean_static_T_rel_error", "gate1_blind_mean_scf_density_rel_L2",
    "He_converged", "He_static_rel_T_error", "He_scf_density_L2_error",
    "Be_converged", "Be_static_rel_T_error", "Be_scf_density_L2_error",
    "Ne_converged", "Ne_static_rel_T_error", "Ne_scf_density_L2_error",
    "gate2_status", "gate2_Al_fcc_4atom_rel_T_error",
    "gate2_H2_box_rel_T_error", "gate2_blind_summary_relative_error",
    "gate3_status", "gate3_reason_or_entries",
]

def get(d, *keys, default=""):
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            return default
        cur = cur[k]
    return cur

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

rows = []
for rp in sorted(glob.glob(REPORT_GLOB)):
    d = json.load(open(rp))
    rel_rp = str(Path(rp).resolve().relative_to(ROOT))
    stem = d["candidate"]["stem"]
    meta = d.get("metadata") or {}
    sym = d.get("symbolic") or {}
    g0 = get(d, "gates", "gate0", default={})
    g1 = get(d, "gates", "gate1", default={})
    g2 = get(d, "gates", "gate2", default={})
    g3 = get(d, "gates", "gate3", default={})
    checks = {c.get("name"): c for c in g0.get("checks", []) if isinstance(c, dict)}
    adv = checks.get("adversarial_positivity", {})
    # candidate path relative when possible
    cp = d.get("candidate", {}).get("path", "")
    row = {
        "candidate": stem,
        "report_path": rel_rp,
        "report_sha256": sha256_file(rp),
        "candidate_path": cp,
        "overall_status": d.get("status", ""),
        "failed_gate": d.get("failed_gate") or "",
        "reason": d.get("reason") or "",
        "metadata_name": meta.get("name", ""),
        "empirical_parameters": json.dumps(meta.get("empirical_parameters", [])),
        "n_empirical_parameters": meta.get("n_empirical_parameters", len(meta.get("empirical_parameters", []) or [])),
        "locality": meta.get("locality", ""),
        "claims_vP_nonnegative": meta.get("claims_vP_nonnegative", ""),
        "is_baseline_control": meta.get("is_baseline_control", False),
        "structural_sha256": sym.get("structural_sha256", ""),
        "exact_sha256": sym.get("exact_sha256", ""),
        "gate0_status": g0.get("status", ""),
        "gate0_scaling_max_rel_error": checks.get("coordinate_scaling", {}).get("max_relative_error", ""),
        "gate0_size_consistency_abs_error": checks.get("size_consistency", {}).get("absolute_error", ""),
        "gate0_functional_derivative_rel_error": checks.get("functional_derivative", {}).get("relative_error", ""),
        "gate0_adversarial_inf_vP_schema": adv.get("global_inf_vP_sampled", ""),
        "gate0_adversarial_violates_claimed_positivity": adv.get("violates_global_positivity", ""),
        "gate1_status": g1.get("status", ""),
        "gate1_verification_level": g1.get("verification_level", ""),
        "gate1_train_status": get(g1, "train", "status", default=""),
        "gate1_blind_aggregate_status": get(g1, "blind", "aggregate_status", default=""),
        "gate1_blind_mean_static_T_rel_error": get(g1, "blind", "mean_static_T_rel_error", default=""),
        "gate1_blind_mean_scf_density_rel_L2": get(g1, "blind", "mean_scf_density_rel_L2", default=""),
        "gate2_status": g2.get("status", ""),
        "gate2_Al_fcc_4atom_rel_T_error": get(g2, "train", "systems", "Al_fcc_4atom", "T_relative_error", default=""),
        "gate2_H2_box_rel_T_error": get(g2, "train", "systems", "H2_box", "T_relative_error", default=""),
        "gate2_blind_summary_relative_error": get(g2, "blind", "summary_relative_error", default=""),
        "gate3_status": g3.get("status", "") if g3 else "NOT_RUN",
        "gate3_reason_or_entries": g3.get("reason", "") if isinstance(g3, dict) else "",
    }
    for atom in ("He", "Be", "Ne"):
        sc = get(g1, "train", "systems", atom, "scf", default={})
        sr = get(g1, "train", "systems", atom, "static_reference", default={})
        row[f"{atom}_converged"] = sc.get("converged", "")
        row[f"{atom}_static_rel_T_error"] = sr.get("relative_T_error", "")
        row[f"{atom}_scf_density_L2_error"] = sr.get("scf_density_L2_error", "")
    rows.append(row)

out = ROOT / "round3_size_consistent_3d/summary_r3.csv"
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {out} with {len(rows)} rows")
