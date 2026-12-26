#!/usr/bin/env python3
"""Extract permitted Worker-4 metrics from official round8 JSON reports."""
from __future__ import annotations
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "machine_summary.json"
FINAL = (
    "w4_screened_ratio_mix",
    "w4_rational_ratio_mix",
    "w4_curv4_udenom_mix",
    "w4_relgap_udenom_mix",
)
WITHDRAWN = (
    "w4_screened_twopole",
    "w4_bulk_ablation",
    "w4_qscreen_mix",
    "w4_sqrtgate_udenom_mix",
)


def checks(g0):
    ans = {}
    for c in g0.get("checks", []):
        name = c.get("name")
        if name == "coordinate_scaling":
            ans[name] = {"status": c["status"], "max_relative_error": c["max_relative_error"]}
        elif name == "size_consistency":
            ans[name] = {"status": c["status"], "absolute_error": c["absolute_error"]}
        elif name == "functional_derivative":
            ans[name] = {"status": c["status"], "relative_error": c["relative_error"]}
        elif name == "potential_decomposition":
            ans[name] = {"status": c["status"], "grid_3d": c["grid_3d"], "radial_1d": c["radial_1d"]}
        elif name == "ueg_thomas_fermi_limit":
            ans[name] = {
                "status": c["status"],
                "max_energy_relative_error": c["max_energy_relative_error"],
                "max_potential_relative_error": c["max_potential_relative_error"],
                "max_abs_vTF_excess": c["max_abs_vTF_excess"],
            }
        elif name == "ueg_lindhard_response":
            ans[name] = {
                "status": c["status"],
                "lindhard_rel_L2_error": c["lindhard_rel_L2_error"],
                "lindhard_low_q_rel_error": c["lindhard_low_q_rel_error"],
                "lindhard_crossover_rel_error": c["lindhard_crossover_rel_error"],
                "lindhard_high_q_rel_error": c["lindhard_high_q_rel_error"],
                "min_Ks_over_TF": c["min_Ks_over_TF"],
            }
        elif name == "adversarial_positivity":
            ans[name] = {
                "status": c["status"],
                "global_inf_vP_sampled": c["global_inf_vP_sampled"],
                "global_inf_vTF_excess_sampled": c["global_inf_vTF_excess_sampled"],
            }
    return ans


def gate1(g):
    tr = g.get("train", {})
    systems = {}
    for name, s in tr.get("systems", {}).items():
        systems[name] = {k: s.get(k) for k in (
            "T_candidate", "T_ref", "T_relative_error", "T_P",
            "satisfies_vw_lower_bound", "euler_residual_L2",
            "euler_residual_weighted_rms", "vP_grad_L2", "min_vP",
            "max_vP", "min_vTF_excess", "max_vTF_excess", "finite_check",
        )}
    return {
        "status": g.get("status"), "reason": g.get("reason"),
        "min_T_P_over_systems": g.get("min_T_P_over_systems"),
        "train": {
            "status": tr.get("status"),
            "mean_static_T_rel_error": tr.get("mean_static_T_rel_error"),
            "mean_euler_residual_L2": tr.get("mean_euler_residual_L2"),
            "finite_all": tr.get("finite_all"),
            "satisfies_vw_lower_bound": tr.get("satisfies_vw_lower_bound"),
            "systems": systems,
        },
        "blind": g.get("blind"),
    }


def gate2(g):
    tr = g.get("train", {})
    systems = {}
    for name, s in tr.get("systems", {}).items():
        systems[name] = {k: s.get(k) for k in (
            "status", "reason", "iterations", "converged", "monotone",
            "max_energy_increase_Ha", "finite", "D0_percent",
            "dE_total_meV_per_atom", "abs_dE_total_meV_per_atom",
            "T_P_scf_Ha", "euler_residual_L2", "elapsed_seconds",
        )}
    return {
        "status": g.get("status"), "reason": g.get("reason"),
        "train": {
            "status": tr.get("status"), "all_converged": tr.get("all_converged"),
            "all_monotone": tr.get("all_monotone"),
            "mean_D0_percent": tr.get("mean_D0_percent"),
            "mean_abs_dE_meV_per_atom": tr.get("mean_abs_dE_meV_per_atom"),
            "Al_phase_ordering": tr.get("Al_phase_ordering"),
            "systems": systems,
        },
        "blind": g.get("blind"),
    }


def extract(stem, final):
    path = ROOT / "runs" / "round8" / f"{stem}_report.json"
    d = json.loads(path.read_text())
    gates = d.get("gates", {})
    where = "candidates" if final else "worker4_screened/withdrawn"
    return {
        "stem": stem, "final": final,
        "candidate": f"round8_solids_v3/{where}/{stem}.py",
        "report": f"runs/round8/{stem}_report.json",
        "status": d.get("status"), "reason": d.get("reason"),
        "elapsed_seconds_total": d.get("elapsed_seconds_total"),
        "metadata": d.get("metadata"),
        "structural_sha256": d.get("symbolic", {}).get("structural_sha256"),
        "operator_import_check": d.get("operator_import_check"),
        "gate0": {"status": gates.get("gate0", {}).get("status"), "checks": checks(gates.get("gate0", {}))},
        "gate1": gate1(gates.get("gate1", {})),
        "gate2": gate2(gates.get("gate2", {})),
        "gate3": gates.get("gate3", {"status": "NOT_RUN"}),
    }


payload = {
    "suite": "solids_v3", "round": "round8", "worker": "m4",
    "blind_policy": "aggregate scalars copied from official reports only",
    "final": [extract(s, True) for s in FINAL],
    "withdrawn": [extract(s, False) for s in WITHDRAWN],
}
OUT.write_text(json.dumps(payload, indent=2) + "\n")
print(OUT)
