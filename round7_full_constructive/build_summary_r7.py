#!/usr/bin/env python3
"""Build summary_r7.csv strictly from machine-generated runs/round7 reports."""
import csv, glob, hashlib, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = [
    "candidate", "report_path", "report_sha256", "candidate_path", "candidate_file_sha256",
    "overall_status", "failed_gate", "reason", "metadata_name",
    "empirical_parameters", "n_empirical_parameters", "locality",
    "claims_vP_nonnegative", "claims_vTF_excess_nonnegative", "operator_import_status",
    "structural_sha256", "exact_sha256",
    "gate0_status", "gate0_scaling_max_rel_error", "gate0_size_consistency_abs_error",
    "gate0_functional_derivative_rel_error", "gate0_lindhard_rel_L2",
    "gate0_lindhard_low_q_err", "gate0_lindhard_crossover_err", "gate0_lindhard_high_q_err",
    "gate0_min_Ks_over_TF", "gate0_adversarial_inf_vP",
    "gate1_status", "gate1_reason", "gate1_train_status", "gate1_scf_converged_all",
    "gate1_passes_static_T_ceiling", "gate1_mean_normalized_scf_density_error",
    "gate1_beats_baseline_mean_density", "gate1_satisfies_vw_lower_bound",
    "gate1_min_T_P", "gate1_blind_aggregate_status",
    "gate1_blind_mean_static_T_rel_error", "gate1_blind_mean_scf_density_rel_L2",
    "He_converged", "He_iterations", "He_static_rel_T_error", "He_vP_TV_static",
    "He_vP_TV_scf", "He_normalized_density_ratio",
    "Be_converged", "Be_iterations", "Be_static_rel_T_error", "Be_vP_TV_static",
    "Be_vP_TV_scf", "Be_normalized_density_ratio",
    "Ne_converged", "Ne_iterations", "Ne_static_rel_T_error", "Ne_vP_TV_static",
    "Ne_vP_TV_scf", "Ne_normalized_density_ratio",
    "gate2_status", "gate2_diagnostic", "gate2_Al_rel_T_error", "gate2_Al_vP_grad_L2",
    "gate2_Al_min_vP", "gate2_H2_rel_T_error", "gate2_H2_vP_grad_L2", "gate2_H2_min_vP",
    "gate2_blind_summary_relative_error", "gate2_min_T_P",
    "gate3_status",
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
for rp in sorted(glob.glob(str(ROOT / "runs/round7/*_report.json"))):
    d = json.load(open(rp))
    stem = d["candidate"]["stem"]
    rel_rp = str(Path(rp).resolve().relative_to(ROOT))
    meta = d.get("metadata") or {}
    sym = d.get("symbolic") or {}
    g0 = d["gates"].get("gate0", {})
    g1 = d["gates"].get("gate1", {})
    g2 = d["gates"].get("gate2", {})
    g3 = d["gates"].get("gate3", {})
    checks = {c.get("name"): c for c in g0.get("checks", []) if isinstance(c, dict)}
    lind = checks.get("ueg_lindhard_response", {})
    adv = checks.get("adversarial_positivity", {})
    cp = d.get("candidate", {}).get("path", "")
    abs_cp = ROOT / cp
    if not abs_cp.is_file():
        alt = ROOT / "round7_full_constructive/candidates" / f"{stem}.py"
        if alt.is_file():
            abs_cp = alt
            cp = str(alt.relative_to(ROOT))
    row = {
        "candidate": stem,
        "report_path": rel_rp,
        "report_sha256": sha256_file(rp),
        "candidate_path": cp,
        "candidate_file_sha256": sha256_file(abs_cp) if abs_cp.is_file() else "",
        "overall_status": d.get("status", ""),
        "failed_gate": d.get("failed_gate") or "",
        "reason": d.get("reason") or "",
        "metadata_name": meta.get("name", ""),
        "empirical_parameters": json.dumps(meta.get("empirical_parameters", [])),
        "n_empirical_parameters": meta.get("n_empirical_parameters", len(meta.get("empirical_parameters", []) or [])),
        "locality": meta.get("locality", ""),
        "claims_vP_nonnegative": meta.get("claims_vP_nonnegative", ""),
        "claims_vTF_excess_nonnegative": meta.get("claims_vTF_excess_nonnegative", ""),
        "operator_import_status": get(meta, "operator_import_check", "status", default=get(d, "operator_import_check", "status", default="")),
        "structural_sha256": sym.get("structural_sha256", ""),
        "exact_sha256": sym.get("exact_sha256", ""),
        "gate0_status": g0.get("status", ""),
        "gate0_scaling_max_rel_error": checks.get("coordinate_scaling", {}).get("max_relative_error", ""),
        "gate0_size_consistency_abs_error": checks.get("size_consistency", {}).get("absolute_error", ""),
        "gate0_functional_derivative_rel_error": checks.get("functional_derivative", {}).get("relative_error", ""),
        "gate0_lindhard_rel_L2": lind.get("lindhard_rel_L2_error", ""),
        "gate0_lindhard_low_q_err": lind.get("lindhard_low_q_rel_error", ""),
        "gate0_lindhard_crossover_err": lind.get("lindhard_crossover_rel_error", ""),
        "gate0_lindhard_high_q_err": lind.get("lindhard_high_q_rel_error", ""),
        "gate0_min_Ks_over_TF": lind.get("min_Ks_over_TF", ""),
        "gate0_adversarial_inf_vP": adv.get("global_inf_vP_sampled", ""),
        "gate1_status": g1.get("status", ""),
        "gate1_reason": g1.get("reason", ""),
        "gate1_train_status": get(g1, "train", "status", default=""),
        "gate1_scf_converged_all": get(g1, "train", "scf_converged_all", default=""),
        "gate1_passes_static_T_ceiling": get(g1, "train", "passes_static_T_ceiling", default=""),
        "gate1_mean_normalized_scf_density_error": get(g1, "train", "mean_normalized_scf_density_error", default=""),
        "gate1_beats_baseline_mean_density": get(g1, "train", "beats_baseline_mean_density", default=""),
        "gate1_satisfies_vw_lower_bound": get(g1, "train", "satisfies_vw_lower_bound", default=""),
        "gate1_min_T_P": g1.get("min_T_P_over_systems", ""),
        "gate1_blind_aggregate_status": get(g1, "blind", "aggregate_status", default=""),
        "gate1_blind_mean_static_T_rel_error": get(g1, "blind", "mean_static_T_rel_error", default=""),
        "gate1_blind_mean_scf_density_rel_L2": get(g1, "blind", "mean_scf_density_rel_L2", default=""),
        "gate2_status": g2.get("status", ""),
        "gate2_diagnostic": g2.get("diagnostic", ""),
        "gate2_Al_rel_T_error": get(g2, "train", "systems", "Al_fcc_4atom", "T_relative_error", default=""),
        "gate2_Al_vP_grad_L2": get(g2, "train", "systems", "Al_fcc_4atom", "vP_grad_L2", default=""),
        "gate2_Al_min_vP": get(g2, "train", "systems", "Al_fcc_4atom", "min_vP", default=""),
        "gate2_H2_rel_T_error": get(g2, "train", "systems", "H2_box", "T_relative_error", default=""),
        "gate2_H2_vP_grad_L2": get(g2, "train", "systems", "H2_box", "vP_grad_L2", default=""),
        "gate2_H2_min_vP": get(g2, "train", "systems", "H2_box", "min_vP", default=""),
        "gate2_blind_summary_relative_error": get(g2, "blind", "summary_relative_error", default=""),
        "gate2_min_T_P": g2.get("min_T_P_over_systems", ""),
        "gate3_status": g3.get("status", "") if g3 else "NOT_RUN",
    }
    for atom in ("He", "Be", "Ne"):
        sc = get(g1, "train", "systems", atom, "scf", default={})
        sr = get(g1, "train", "systems", atom, "static_reference", default={})
        bc = get(g1, "train", "systems", atom, "baseline_comparison", default={})
        row[f"{atom}_converged"] = sc.get("converged", "")
        row[f"{atom}_iterations"] = sc.get("iterations", "")
        row[f"{atom}_static_rel_T_error"] = sr.get("relative_T_error", "")
        row[f"{atom}_vP_TV_static"] = sr.get("vP_total_variation", "")
        row[f"{atom}_vP_TV_scf"] = sc.get("vP_total_variation", "")
        row[f"{atom}_normalized_density_ratio"] = bc.get("normalized_density_L2_ratio", "")
    rows.append(row)

out = ROOT / "round7_full_constructive/summary_r7.csv"
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {out} with {len(rows)} rows")
