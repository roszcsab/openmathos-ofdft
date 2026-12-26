#!/usr/bin/env python3
"""Build summary_r9.csv strictly from machine-generated Verifier v3.1 reports.

Rows: every final candidate module in round9_nonlocal_breakthrough/candidates/*.py
(11 modules: 9 Stage-1 + synth_nl_a + synth_nl_b), plus tf_vw9 and lkt baseline
rows. Baseline response metrics are read from runs/verifier_v3_1_check reports;
baseline Gate-3 metrics are read from the frozen runs/solids_v3_setup reports
(recorded in gate3_source_report_path). Blind fields are aggregate-only scalars.
"""
from __future__ import annotations

import csv
import glob
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TRAIN_SYSTEMS = ("Al_fcc", "Al_bcc", "Si_diamond", "Al4_cluster_box")

FIELDS = [
    "candidate", "report_path", "report_sha256", "candidate_path", "candidate_file_sha256",
    "overall_status", "failed_gate", "reason", "metadata_name",
    "empirical_parameters", "n_empirical_parameters", "locality",
    "claims_vP_nonnegative", "claims_vTF_excess_nonnegative", "operator_import_status",
    "structural_sha256", "exact_sha256", "suite", "round", "elapsed_seconds_total",
    "gate0_status", "gate0_scaling_max_rel_error", "gate0_size_consistency_abs_error",
    "gate0_functional_derivative_rel_error", "gate0_lindhard_rel_L2",
    "gate0_lindhard_pointwise_rms_rel_error", "gate0_lindhard_max_rel_error_eta_le_1",
    "gate0_lindhard_low_q_err", "gate0_lindhard_crossover_err", "gate0_lindhard_high_q_err",
    "gate0_min_Ks_over_TF", "gate0_highq_nyquist_stable", "gate0_min_Ks_over_TF_highq_nyquist",
    "gate0_adversarial_inf_vP",
    "gate1_status", "gate1_reason", "gate1_train_status", "gate1_blind_status",
    "gate1_train_mean_static_T_rel_error", "gate1_blind_mean_static_T_rel_error",
    "gate1_train_mean_euler_residual_L2", "gate1_blind_mean_euler_residual_L2",
    "gate1_min_T_P", "gate1_vw_violated",
    "gate2_status", "gate2_reason", "gate2_train_status", "gate2_train_all_converged",
    "gate2_train_all_monotone", "gate2_train_mean_D0_percent",
    "gate2_train_mean_abs_dE_meV_per_atom", "gate2_blind_aggregate_status",
    "gate2_blind_all_converged", "gate2_blind_all_monotone",
    "gate2_blind_mean_D0_percent", "gate2_blind_mean_abs_dE_meV_per_atom",
    "gate2_blind_max_elapsed_seconds", "gate2_Al_phase_DeltaE_bcc_minus_fcc_meV_per_atom",
    "gate2_Al_phase_error_meV_per_atom",
    "gate3_status", "gate3_source_report_path", "gate3_budget_slot",
    "gate3_train_status", "gate3_train_mean_V0_rel_error_percent",
    "gate3_train_mean_B0_rel_error_percent",
    "gate3_train_mean_E0_abs_error_meV_per_atom", "gate3_blind_aggregate_status",
    "gate3_blind_all_converged", "gate3_blind_all_fits_valid",
    "gate3_blind_mean_V0_rel_error_percent", "gate3_blind_mean_B0_rel_error_percent",
    "gate3_blind_mean_E0_abs_error_meV_per_atom",
]
for sysname in TRAIN_SYSTEMS:
    FIELDS += [
        f"gate1_{sysname}_T_rel_error", f"gate1_{sysname}_euler_residual_L2",
        f"gate1_{sysname}_vP_grad_L2", f"gate1_{sysname}_T_P", f"gate1_{sysname}_min_vP",
        f"gate2_{sysname}_status", f"gate2_{sysname}_reason",
        f"gate2_{sysname}_D0_percent", f"gate2_{sysname}_signed_dE_meV_per_atom",
        f"gate2_{sysname}_abs_dE_meV_per_atom", f"gate2_{sysname}_iterations",
        f"gate2_{sysname}_converged", f"gate2_{sysname}_monotone",
        f"gate2_{sysname}_T_P_scf_Ha", f"gate2_{sysname}_euler_residual_L2",
        f"gate2_{sysname}_process_elapsed_s",
    ]
for eosname in ("Al_fcc", "Si_diamond"):
    FIELDS += [
        f"gate3_{eosname}_status", f"gate3_{eosname}_V0_rel_error_percent",
        f"gate3_{eosname}_B0_rel_error_percent",
        f"gate3_{eosname}_E0_abs_error_meV_per_atom",
        f"gate3_{eosname}_elapsed_s",
    ]


def get(d, *keys, default=""):
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            return default
        cur = cur[k]
    return cur


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def row_from_report(rp: Path, candidate_path_fallback: Path | None = None,
                    gate0_source: dict | None = None, gate3_source: dict | None = None) -> dict:
    d = json.loads(rp.read_text())
    g0d = gate0_source if gate0_source is not None else d
    g3d = gate3_source if gate3_source is not None else d
    stem = get(d, "candidate", "stem", default=rp.name.replace("_report.json", ""))
    meta = d.get("metadata") or {}
    sym = d.get("symbolic") or {}
    g0 = g0d.get("gates", {}).get("gate0", {})
    g1 = d.get("gates", {}).get("gate1", {})
    g2 = d.get("gates", {}).get("gate2", {})
    g3 = g3d.get("gates", {}).get("gate3", {})
    g3_primary = d.get("gates", {}).get("gate3", {})
    checks = {c.get("name"): c for c in g0.get("checks", []) if isinstance(c, dict)}
    lind = checks.get("ueg_lindhard_response", {})
    adv = checks.get("adversarial_positivity", {})
    cp = get(d, "candidate", "path", default="")
    abs_cp = (ROOT / cp) if cp else None
    if (abs_cp is None or not abs_cp.is_file()) and candidate_path_fallback is not None and candidate_path_fallback.is_file():
        abs_cp = candidate_path_fallback
        try:
            cp = str(abs_cp.resolve().relative_to(ROOT))
        except ValueError:
            cp = str(abs_cp)
    slot = get(g3_primary, "reservation", "slot", default="")
    gate3_status_value = g3.get("status", "") if gate3_source is not None else (g3_primary.get("status", "") if g3_primary else "NOT_RUN")
    row = {
        "candidate": stem,
        "report_path": str(rp.resolve().relative_to(ROOT)),
        "report_sha256": sha256_file(rp),
        "candidate_path": cp,
        "candidate_file_sha256": sha256_file(abs_cp) if abs_cp is not None and abs_cp.is_file() else "",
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
        "suite": d.get("suite", ""),
        "round": d.get("round", ""),
        "elapsed_seconds_total": d.get("elapsed_seconds_total", ""),
        "gate0_status": g0.get("status", ""),
        "gate0_scaling_max_rel_error": checks.get("coordinate_scaling", {}).get("max_relative_error", ""),
        "gate0_size_consistency_abs_error": checks.get("size_consistency", {}).get("absolute_error", ""),
        "gate0_functional_derivative_rel_error": checks.get("functional_derivative", {}).get("relative_error", ""),
        "gate0_lindhard_rel_L2": lind.get("lindhard_rel_L2_error", ""),
        "gate0_lindhard_pointwise_rms_rel_error": lind.get("lindhard_pointwise_rms_rel_error", ""),
        "gate0_lindhard_max_rel_error_eta_le_1": lind.get("lindhard_max_rel_error_eta_le_1", ""),
        "gate0_lindhard_low_q_err": lind.get("lindhard_low_q_rel_error", ""),
        "gate0_lindhard_crossover_err": lind.get("lindhard_crossover_rel_error", ""),
        "gate0_lindhard_high_q_err": lind.get("lindhard_high_q_rel_error", ""),
        "gate0_min_Ks_over_TF": lind.get("min_Ks_over_TF", ""),
        "gate0_highq_nyquist_stable": lind.get("highq_nyquist_stable", ""),
        "gate0_min_Ks_over_TF_highq_nyquist": lind.get("min_Ks_over_TF_highq_nyquist", ""),
        "gate0_adversarial_inf_vP": adv.get("global_inf_vP_sampled", ""),
        "gate1_status": g1.get("status", ""),
        "gate1_reason": g1.get("reason", ""),
        "gate1_train_status": get(g1, "train", "status", default=""),
        "gate1_blind_status": get(g1, "blind", "aggregate_status", default=""),
        "gate1_train_mean_static_T_rel_error": get(g1, "train", "mean_static_T_rel_error", default=""),
        "gate1_blind_mean_static_T_rel_error": get(g1, "blind", "mean_static_T_rel_error", default=""),
        "gate1_train_mean_euler_residual_L2": get(g1, "train", "mean_euler_residual_L2", default=""),
        "gate1_blind_mean_euler_residual_L2": get(g1, "blind", "mean_euler_residual_L2", default=""),
        "gate1_min_T_P": g1.get("min_T_P_over_systems", ""),
        "gate1_vw_violated": get(g1, "vw_lower_bound", "violated", default=""),
        "gate2_status": g2.get("status", ""),
        "gate2_reason": g2.get("reason", ""),
        "gate2_train_status": get(g2, "train", "status", default=""),
        "gate2_train_all_converged": get(g2, "train", "all_converged", default=""),
        "gate2_train_all_monotone": get(g2, "train", "all_monotone", default=""),
        "gate2_train_mean_D0_percent": get(g2, "train", "mean_D0_percent", default=""),
        "gate2_train_mean_abs_dE_meV_per_atom": get(g2, "train", "mean_abs_dE_meV_per_atom", default=""),
        "gate2_blind_aggregate_status": get(g2, "blind", "aggregate_status", default=""),
        "gate2_blind_all_converged": get(g2, "blind", "all_converged", default=""),
        "gate2_blind_all_monotone": get(g2, "blind", "all_monotone", default=""),
        "gate2_blind_mean_D0_percent": get(g2, "blind", "mean_D0_percent", default=""),
        "gate2_blind_mean_abs_dE_meV_per_atom": get(g2, "blind", "mean_abs_dE_meV_per_atom", default=""),
        "gate2_blind_max_elapsed_seconds": get(g2, "blind", "max_elapsed_seconds", default=""),
        "gate2_Al_phase_DeltaE_bcc_minus_fcc_meV_per_atom": get(g2, "train", "Al_phase_ordering", "DeltaE_bcc_minus_fcc_meV_per_atom", default=""),
        "gate2_Al_phase_error_meV_per_atom": get(g2, "train", "Al_phase_ordering", "error_meV_per_atom", default=""),
        "gate3_status": gate3_status_value,
        "gate3_source_report_path": (str(g3d.get("_source_path", rp.resolve().relative_to(ROOT))) if gate3_source is not None else str(rp.resolve().relative_to(ROOT))),
        "gate3_budget_slot": slot,
        "gate3_train_status": get(g3, "train", "status", default=""),
        "gate3_train_mean_V0_rel_error_percent": get(g3, "train", "mean_V0_rel_error_percent", default=""),
        "gate3_train_mean_B0_rel_error_percent": get(g3, "train", "mean_B0_rel_error_percent", default=""),
        "gate3_train_mean_E0_abs_error_meV_per_atom": get(g3, "train", "mean_E0_abs_error_meV_per_atom", default=""),
        "gate3_blind_aggregate_status": get(g3, "blind", "aggregate_status", default=""),
        "gate3_blind_all_converged": get(g3, "blind", "all_converged", default=""),
        "gate3_blind_all_fits_valid": get(g3, "blind", "all_fits_valid", default=""),
        "gate3_blind_mean_V0_rel_error_percent": get(g3, "blind", "mean_V0_rel_error_percent", default=""),
        "gate3_blind_mean_B0_rel_error_percent": get(g3, "blind", "mean_B0_rel_error_percent", default=""),
        "gate3_blind_mean_E0_abs_error_meV_per_atom": get(g3, "blind", "mean_E0_abs_error_meV_per_atom", default=""),
    }
    for sysname in TRAIN_SYSTEMS:
        row[f"gate1_{sysname}_T_rel_error"] = get(g1, "train", "systems", sysname, "T_relative_error", default="")
        row[f"gate1_{sysname}_euler_residual_L2"] = get(g1, "train", "systems", sysname, "euler_residual_L2", default="")
        row[f"gate1_{sysname}_vP_grad_L2"] = get(g1, "train", "systems", sysname, "vP_grad_L2", default="")
        row[f"gate1_{sysname}_T_P"] = get(g1, "train", "systems", sysname, "T_P", default="")
        row[f"gate1_{sysname}_min_vP"] = get(g1, "train", "systems", sysname, "min_vP", default="")
        row[f"gate2_{sysname}_status"] = get(g2, "train", "systems", sysname, "status", default="")
        row[f"gate2_{sysname}_reason"] = get(g2, "train", "systems", sysname, "reason", default="")
        row[f"gate2_{sysname}_D0_percent"] = get(g2, "train", "systems", sysname, "D0_percent", default="")
        row[f"gate2_{sysname}_signed_dE_meV_per_atom"] = get(g2, "train", "systems", sysname, "dE_total_meV_per_atom", default="")
        row[f"gate2_{sysname}_abs_dE_meV_per_atom"] = get(g2, "train", "systems", sysname, "abs_dE_total_meV_per_atom", default="")
        row[f"gate2_{sysname}_iterations"] = get(g2, "train", "systems", sysname, "iterations", default="")
        row[f"gate2_{sysname}_converged"] = get(g2, "train", "systems", sysname, "converged", default="")
        row[f"gate2_{sysname}_monotone"] = get(g2, "train", "systems", sysname, "monotone", default="")
        row[f"gate2_{sysname}_T_P_scf_Ha"] = get(g2, "train", "systems", sysname, "T_P_scf_Ha", default="")
        row[f"gate2_{sysname}_euler_residual_L2"] = get(g2, "train", "systems", sysname, "euler_residual_L2", default="")
        row[f"gate2_{sysname}_process_elapsed_s"] = get(g2, "train", "systems", sysname, "process", "elapsed_seconds", default="")
    for eosname in ("Al_fcc", "Si_diamond"):
        row[f"gate3_{eosname}_status"] = get(g3, "train", "systems", eosname, "status", default="")
        row[f"gate3_{eosname}_V0_rel_error_percent"] = get(g3, "train", "systems", eosname, "metrics", "V0_rel_error_percent", default="")
        row[f"gate3_{eosname}_B0_rel_error_percent"] = get(g3, "train", "systems", eosname, "metrics", "B0_rel_error_percent", default="")
        row[f"gate3_{eosname}_E0_abs_error_meV_per_atom"] = get(g3, "train", "systems", eosname, "metrics", "E0_abs_error_meV_per_atom", default="")
        row[f"gate3_{eosname}_elapsed_s"] = get(g3, "train", "systems", eosname, "elapsed_seconds", default="")
    return row


rows = []
for fp in sorted(glob.glob(str(ROOT / "round9_nonlocal_breakthrough/candidates/*.py"))):
    p = Path(fp)
    stem = p.stem
    rp = ROOT / "runs/round9" / f"{stem}_report.json"
    if not rp.is_file():
        raise SystemExit(f"missing report for {stem}: {rp}")
    rows.append(row_from_report(rp, candidate_path_fallback=p))

# Baseline rows: Gate0/1/2 response from v3.1 check; Gate3 metrics from frozen setup reports.
for ctrl in ("tf_vw9", "lkt"):
    rp31 = ROOT / "runs/verifier_v3_1_check" / f"{ctrl}_report.json"
    rp3 = ROOT / "runs/solids_v3_setup" / f"{ctrl}_report.json"
    d31 = json.loads(rp31.read_text())
    d3 = json.loads(rp3.read_text())
    d3["_source_path"] = str(rp3.resolve().relative_to(ROOT))
    rows.append(row_from_report(rp31, gate0_source=d31, gate3_source=d3))

out = ROOT / "round9_nonlocal_breakthrough/summary_r9.csv"
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {out} with {len(rows)} rows and {len(FIELDS)} columns")
