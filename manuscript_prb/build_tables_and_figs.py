#!/usr/bin/env python3
"""Build manuscript tables and vector figures from frozen science and controlled timing.

Read-only inputs: verifier reports, reference manifests, archived results, and controlled timing.
Outputs are confined to manuscript_prb/{tables,figs,checks}.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript_prb"
TABLES = OUT / "tables"
FIGS = OUT / "figs"
CHECKS = OUT / "checks"
for directory in (TABLES, FIGS, CHECKS):
    directory.mkdir(parents=True, exist_ok=True)

RESULTS_PATH = ROOT / "external_validation_blps/results_blps.json"
TIMING_PATH = ROOT / "external_validation_blps/timing_controlled/prb_v1/summary.json"
MANIFEST_PATH = ROOT / "reference_data_blps/manifest.json"
SUMMARY_PATH = ROOT / "round9_nonlocal_breakthrough/summary_r9.csv"
SUMMARY_R8_PATH = ROOT / "round8_solids_v3/summary_r8.csv"
SUMMARY_R6_PATH = ROOT / "round6_constructive_3d/summary_r6.csv"
PROVENANCE_PATH = ROOT / "reference_data_blps/pseudopotentials/PROVENANCE.json"
GENERATOR_PATHS = {
    "BLPS KS generator": ROOT / "reference_generator_scripts/generate_blps_ks_references.py",
    "LPP KS generator": ROOT / "reference_generator_scripts/generate_lpp_ks_references.py",
    "Gate KS generator": ROOT / "reference_generator_scripts/generate_ks_references.py",
}
D = json.loads(RESULTS_PATH.read_text())
T = json.loads(TIMING_PATH.read_text())
MANIFEST = json.loads(MANIFEST_PATH.read_text())
PROVENANCE = json.loads(PROVENANCE_PATH.read_text())
HA_TO_MEV = 27211.386245988  # frozen validation runner conversion
RECPOT_HA_TO_EV = 27.2113834279111  # archived recpot-only conversion
SUMMARY = {row["candidate"]: row for row in csv.DictReader(SUMMARY_PATH.open())}
SUMMARY_R8 = {row["candidate"]: row for row in csv.DictReader(SUMMARY_R8_PATH.open())}
SUMMARY_R6 = {row["candidate"]: row for row in csv.DictReader(SUMMARY_R6_PATH.open())}
REPORT_PATHS = {
    "synth_nl_a": ROOT / "runs/round9/synth_nl_a_report.json",
    "w2_windowed_vw_reg": ROOT / "runs/round9/w2_windowed_vw_reg_report.json",
    "w1_coercive_q4_filteredconvex": ROOT / "runs/round9/w1_coercive_q4_filteredconvex_report.json",
    "tf_vw9": ROOT / "runs/verifier_v3_1_check/tf_vw9_report.json",
    "lkt": ROOT / "runs/verifier_v3_1_check/lkt_report.json",
    "synth_a": ROOT / "runs/round8/synth_a_report.json",
    "m3_lindhard_ratio10x93": ROOT / "runs/round6/m3_lindhard_ratio10x93_report.json",
}

FUNCTIONALS = [
    "synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex",
    "tf_vw9", "lkt", "synth_a", "WT", "LMGP", "MGP", "HC",
]
SHORT = {
    "synth_nl_a": "synth\\_nl\\_a",
    "w2_windowed_vw_reg": "w2",
    "w1_coercive_q4_filteredconvex": "w1",
    "tf_vw9": "TF+vW/9",
    "lkt": "LKT",
    "synth_a": "synth\\_a",
    "WT": "WT",
    "LMGP": "LMGP",
    "MGP": "MGP",
    "HC": "HC",
}
LABEL = {
    "synth_nl_a": "synth_nl_a",
    "w2_windowed_vw_reg": "w2",
    "w1_coercive_q4_filteredconvex": "w1",
    "tf_vw9": "TF+vW/9",
    "lkt": "LKT",
    "synth_a": "synth_a",
    "WT": "WT", "LMGP": "LMGP", "MGP": "MGP", "HC": "HC",
}
SYSTEMS = [
    "Al_fcc", "Al_bcc", "Li_bcc", "Mg_fcc", "Si_diamond", "Si_betaSn",
    "Al4_cluster_box", "Si2_dimer_box",
]
BULK = SYSTEMS[:6]
CLUSTERS = SYSTEMS[6:]
EOS_SYSTEMS = ["Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"]
SYS_LABEL = {
    "Al_fcc": "Al fcc", "Al_bcc": "Al bcc", "Li_bcc": "Li bcc",
    "Mg_fcc": "Mg fcc", "Si_diamond": "Si dia.", "Si_betaSn": "Si $\\beta$-Sn",
    "Al4_cluster_box": "Al$_4$ box", "Si2_dimer_box": "Si$_2$ box",
}
COLORS = {
    "reference": "#222222", "exact": "#222222",
    "synth_nl_a": "#0072B2", "w2_windowed_vw_reg": "#56B4E9",
    "w1_coercive_q4_filteredconvex": "#009E73", "tf_vw9": "#666666",
    "lkt": "#D55E00", "synth_a": "#CC79A7",
    "LMGP": "#F0E442", "MGP": "#E69F00", "HC": "#8C564B", "WT": "#4B0082",
    "m3_lindhard_ratio10x93": "#9467BD",
}
MARKERS = {
    "synth_nl_a": "o", "w2_windowed_vw_reg": "s",
    "w1_coercive_q4_filteredconvex": "^", "tf_vw9": "v",
    "lkt": "D", "synth_a": "P", "WT": "x", "LMGP": "h",
    "MGP": "*", "HC": "+",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write(path: Path, text: str) -> None:
    path.write_text(text.rstrip() + "\n")


def fnum(value, digits=3, signed=False):
    if value is None:
        return "--"
    if isinstance(value, str):
        return value
    if not math.isfinite(float(value)):
        return "--"
    return f"{float(value):+.{digits}f}" if signed else f"{float(value):.{digits}f}"


def timing_entry(kind, functional, system):
    return T["tasks"][kind].get(functional, {}).get(system)


def timing_stats_text(summary, digits=2):
    if summary["n"] == 0:
        return "--"
    return (rf"${fnum(summary['median_seconds'], digits)}\,"
            f"[{fnum(summary['min_seconds'], digits)},{fnum(summary['max_seconds'], digits)}]$")


def task_time_text(kind, functional, system):
    entry = timing_entry(kind, functional, system)
    if entry is None:
        return "--"
    if entry["any_timeout"]:
        return "TO"
    return timing_stats_text(entry["parent_wall_seconds"])


def aggregate_time_stats(functional, group, available=False):
    aggregate = T["aggregates"]["scf"].get(functional, {}).get(group)
    if aggregate is None:
        return {"n": 0, "values_seconds": [], "median_seconds": None,
                "min_seconds": None, "max_seconds": None,
                "spread_min_max_seconds": None, "mad_seconds": None}
    return aggregate["available" if available else "complete"]


def aggregate_time_text(functional, group="all_8", available=False):
    return timing_stats_text(aggregate_time_stats(functional, group, available))


def sci(value, digits=2):
    if value is None:
        return "--"
    if float(value) == 0.0:
        return "$0$"
    mantissa, exponent = f"{float(value):.{digits}e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def status_text(row):
    if row is None:
        return "not evaluated"
    status = row.get("status", "N/A")
    if status == "N/A":
        return "protocol exclusion"
    reason = str(row.get("reason") or "")
    if status == "PASS":
        return "converged"
    if status == "TIMEOUT" or "hard_timeout" in reason:
        return "120~s limit"
    if "flag_1" in reason:
        return "nonconverged (DFTpy flag 1)"
    return "nonconverged"


def outcome_text(row):
    status = row.get("status", "N/A")
    if status == "N/A":
        return "protocol exclusion"
    if status == "TIMEOUT":
        return "time limit"
    if status == "PASS":
        return "converged"
    return "nonconverged"


def reason_text(reason):
    text = str(reason or "--")
    if "hard_timeout_120" in text:
        return "120~s limit"
    if "dftpy_scf_not_converged_flag_1" in text:
        return "DFTpy flag 1"
    if "eos_scf_not_converged" in text:
        return "EOS point nonconverged"
    return text.replace("_", "\\_")


def eos_status_text(row):
    return "valid" if row.get("status") == "PASS" else "invalid"


def hashwrap(value: str) -> str:
    return "\\allowbreak ".join(value[i:i+16] for i in range(0, len(value), 16))


def table_environment(caption, label, columns, rows, notes=None, font="\\scriptsize"):
    out = ["\\begin{table*}[t]", "\\centering", font,
           f"\\caption{{{caption}}}", f"\\label{{{label}}}",
           f"\\begin{{tabular}}{{{columns}}}", "\\toprule"]
    out.extend(rows)
    out.extend(["\\bottomrule", "\\end{tabular}"])
    if notes:
        out.append(f"\\begin{{minipage}}{{0.98\\textwidth}}\\vspace{{2pt}}\\footnotesize {notes}\\end{{minipage}}")
    out.extend(["\\end{table*}", ""])
    return "\n".join(out)


# ---------- Integrity and analytical checks ----------
assert D["complete"] is True
assert D["task_coverage"]["expected"] == D["task_coverage"]["cached"] == 197
assert D["provenance"]["ok"] is True
assert D["provenance"]["protected_trees_and_candidates_unchanged"] is True
assert T["schema"] == "blps-controlled-timing-1.0"
assert T["protocol_complete"] is True and T["integration_ready"] is True
assert T.get("scope_coverage") is True and T.get("scope") in ("full", "scf_complete5")
assert T["protected_inputs_unchanged"] is True
assert T["dry_run"] is False and T.get("synthetic_test_only") is not True
assert T["execution"]["scientific_workers_at_once"] == 1
assert T["execution"]["concurrent_executor"] is False
assert T["execution"]["measured_rounds"] == 3 and T["execution"]["warmups_per_task"] == 1
assert T["dftpy_version"] == D["runner"]["dftpy_version"] == "2.2.0"
assert MANIFEST["gates_passed"] is True
assert MANIFEST["external"]["Al4_cluster_box"]["periodic_fft_box"] is True

input_hashes = {
    str(path.relative_to(ROOT)): sha256(path)
    for path in (RESULTS_PATH, TIMING_PATH, MANIFEST_PATH, SUMMARY_PATH, PROVENANCE_PATH, *GENERATOR_PATHS.values())
}
report_hashes = {}
report_provenance = {}
for name, report_path in REPORT_PATHS.items():
    report_hashes[name] = sha256(report_path)
    rel = str(report_path.relative_to(ROOT))
    if name in SUMMARY:
        ledger = SUMMARY[name]
        assert rel == ledger["report_path"]
        assert report_hashes[name] == ledger["report_sha256"]
        report_provenance[name] = {"ledger": str(SUMMARY_PATH.relative_to(ROOT)),
                                   "ledger_report_sha256": ledger["report_sha256"]}
    elif name == "synth_a":
        ledger = SUMMARY_R8[name]
        assert rel == ledger["report_path"]
        assert report_hashes[name] == ledger["report_sha256"]
        report_provenance[name] = {"ledger": str(SUMMARY_R8_PATH.relative_to(ROOT)),
                                   "ledger_report_sha256": ledger["report_sha256"]}
    else:
        # Round 6 ledgers the path and structural hash, but no report-file hash.
        ledger = SUMMARY_R6[name]
        report = json.loads(report_path.read_text())
        assert rel == ledger["report_json"]
        assert report["candidate"]["path"] == ledger["candidate_path"]
        assert report["symbolic"]["structural_sha256"] == ledger["structural_sha256"]
        report_provenance[name] = {"ledger": str(SUMMARY_R6_PATH.relative_to(ROOT)),
                                   "ledger_report_sha256": None,
                                   "ledger_structural_sha256": ledger["structural_sha256"],
                                   "note": "actual report SHA-256 recomputed; no Round-6 report-file hash is archived"}
printed_candidates = FUNCTIONALS[:3] + ["synth_a", "tf_vw9", "lkt"]
candidate_hashes = {}
for name in FUNCTIONALS:
    if name not in printed_candidates:
        continue
    info = D["provenance"]["candidates"][name]
    candidate_path = ROOT / info["path"]
    candidate_hashes[name] = sha256(candidate_path)
    assert candidate_hashes[name] == info["file_sha256"]
    if name in SUMMARY:
        assert candidate_hashes[name] == SUMMARY[name]["candidate_file_sha256"]
    if name in FUNCTIONALS[:3]:
        # Archived-record equality only. For w1 this comparison includes
        # symbolic digests of a helper string that differs from _core; it is
        # not semantic validation. See checks/W1_SYMBOLIC_PROVENANCE.md.
        assert D["provenance"]["candidates"][name]["matches_frozen_summary"] is True
runner_actual_hash = sha256(ROOT / D["runner"]["path"])
assert runner_actual_hash == D["runner"]["sha256"]
assert T["runner"]["sha256"] == runner_actual_hash
recpot_hashes = {}
for element, info in MANIFEST["pseudopotentials"].items():
    path = ROOT / "reference_data_blps" / info["file"]
    digest = sha256(path)
    assert digest == info["sha256"]
    recpot_hashes[element] = digest
generator_hashes = {label: sha256(path) for label, path in GENERATOR_PATHS.items()}
assert generator_hashes["BLPS KS generator"] == MANIFEST["generator_sha256"]

S = sp.symbols("S", positive=True)
window_argument = S**3 / (1 + S**2)**2
maximum = sp.simplify(window_argument.subs(S, sp.sqrt(3)))
assert sp.solve(sp.diff(window_argument, S), S) == [sp.sqrt(3)]
assert maximum == 3*sp.sqrt(3)/16
assert sp.simplify(sp.Rational(40, 27)*maximum - 5*sp.sqrt(3)/18) == 0
z = sp.symbols("z", real=True)
phi_mid = sp.Rational(1, 2) + z**3 - z**4/2
assert sp.simplify(phi_mid.subs(z, 1) - 1) == 0
assert sp.simplify(sp.diff(phi_mid, z).subs(z, 1) - 1) == 0
assert sp.simplify(sp.diff(phi_mid, z, 2).subs(z, 1)) == 0
analytical_checks = {
    "w2_max_S3_over_1_plus_S2_squared_at_S_sqrt3": str(maximum),
    "w2_tau_vW_over_tau_TF": "5*S/3",
    "w2_max_40_over_27_times_window_argument": "5*sqrt(3)/18 = 0.4811252243246881",
    "w2_pointwise_excess_over_tau_TF_min": "(1-5*sqrt(3)/9)/2 = 0.0188747756753119",
    "w2_T_s_minus_T_vW_strictly_positive": True,
    "singlet_floor_value_first_second_derivative_at_z1": [1, 1, 0],
}
write(CHECKS / "analytical_checks.json", json.dumps(analytical_checks, indent=2))
write(CHECKS / "input_integrity.json", json.dumps({
    "input_sha256": input_hashes,
    "round9_report_sha256": {name: report_hashes[name] for name in SUMMARY if name in report_hashes},
    "response_report_sha256": report_hashes,
    "response_report_provenance": report_provenance,
    "recpot_sha256": recpot_hashes,
    "generator_sha256": generator_hashes,
    "candidate_sha256": candidate_hashes,
    "runner_sha256_actual": runner_actual_hash,
    "controlled_timing": {"path": str(TIMING_PATH.relative_to(ROOT)),
                          "host": T["host"], "execution": T["execution"],
                          "dftpy_version": T["dftpy_version"]},
    "task_coverage": D["task_coverage"],
    "manifest_sha256_recorded": D["provenance"]["manifest_sha256"],
    "manifest_sha256_actual": sha256(MANIFEST_PATH),
    "reference_npz_checks": D["provenance"]["reference_npz_checks"],
}, indent=2))
assert sha256(MANIFEST_PATH) == D["provenance"]["manifest_sha256"]


# ---------- Response data ----------
RESPONSE = {}
for name, path in REPORT_PATHS.items():
    report = json.loads(path.read_text())
    check = next(c for c in report["gates"]["gate0"]["checks"] if c["name"] == "ueg_lindhard_response")
    RESPONSE[name] = check


def response_rows():
    names = ["synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex",
             "tf_vw9", "lkt", "synth_a", "m3_lindhard_ratio10x93"]
    header = ["Functional & " + " & ".join(f"$\\eta={eta:g}$" for eta in [0.1, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3]) + " \\\\",
              "\\midrule"]
    exact = RESPONSE["synth_nl_a"]["wavevectors"]
    rows = header + ["Exact Lindhard & " + " & ".join(fnum(w["Ks_exact_over_TF"], 4) for w in exact) + " \\\\"]
    for name in names:
        vals = [w["Ks_cand_over_TF"] for w in RESPONSE[name]["wavevectors"]]
        rows.append(f"{SHORT.get(name, 'crossover ratio')} & " + " & ".join(fnum(v, 4) for v in vals) + " \\\\")
    return rows


write(TABLES / "tab_response.tex", table_environment(
    "Finite-grid UEG response $K_s(\\eta)/K_{\\mathrm{TF}}$ read directly from exact-constraint machine reports. The three nonlocal modules share the same quadratic two-pole response; their higher-order corrections do not alter it.",
    "tab:response", "lrrrrrrrrrr", response_rows(),
    "These are ten finite-grid diagnostics at $\\rho_0=1$ and perturbation $10^{-4}$, not a continuum convergence proof. The crossover-ratio row uses the earlier response diagnostic; the other rows use the development records identified in Appendix~\\ref{app:repro}. ",
    font="\\tiny"))


# ---------- Static tables ----------
def static_metric(functional, systems, key):
    vals = [D["static"][functional][s].get(key) for s in systems if D["static"][functional].get(s)]
    vals = [v for v in vals if v is not None]
    return float(np.mean(vals)) if vals else None


static_summary_rows = [
    "Functional & Bulk static (\\%) & All-8 static (\\%) & All-8 Euler $L^2$ & Bulk $\\overline{G_P}$ & All-8 $\\overline{G_P}$ & Min $T_P$ (Ha) & vW coverage \\\\",
    "\\midrule",
]
for fun in FUNCTIONALS:
    agg = D["aggregates"]["static"][fun]
    bulk = agg["bulk_6"]
    all8 = agg["all_8"]
    min_tp_values = [x.get("T_P_Ha") for x in D["static"][fun].values() if x.get("T_P_Ha") is not None]
    min_tp = min(min_tp_values) if min_tp_values else None
    n_static = sum(1 for x in D['static'][fun].values() if x.get('T_relative_error_percent') is not None)
    coverage = f"{n_static}/8"
    static_summary_rows.append(
        f"{SHORT[fun]} & {fnum(bulk.get('mean_static_T_relative_error_percent'))} & "
        f"{fnum(all8.get('mean_static_T_relative_error_percent'))} & {fnum(all8.get('mean_euler_residual_L2'))} & "
        f"{fnum(static_metric(fun, BULK, 'vP_grad_L2'))} & {fnum(static_metric(fun, SYSTEMS, 'vP_grad_L2'))} & "
        f"{fnum(min_tp, 6)} & {coverage} \\\\"
    )
write(TABLES / "tab_static_summary.tex", table_environment(
    "Frozen-KS static kinetic-energy and potential diagnostics on the external BLPS grids. The gradient columns are unweighted means of the reported $G_P$ values (stored as \\texttt{vP\\_grad\\_L2}), recomputed here from per-system records.",
    "tab:static-summary", "lrrrrrrr", static_summary_rows,
    "Static $T_s$ errors are relative percentages. A mean is shown only for a complete aggregate already present in the result file; the vW coverage counts available evaluations, and `Min $T_P$' is the minimum over those evaluations. WT has no periodic-array evaluation by protocol. These static metrics are not self-consistent energy, equation-of-state curvature, or phase-stability metrics. Static $T_s$ errors also use archived densities under the mixed-occupation convention of Sec.~\\ref{sec:blps-protocol}; seven grids are smeared and diamond Si alone is zero-smearing. "))

static_system_rows = [
    "Functional & " + " & ".join(SYS_LABEL[s] for s in SYSTEMS) + " \\\\", "\\midrule"
]
for fun in FUNCTIONALS:
    cells = []
    for system in SYSTEMS:
        row = D["static"][fun].get(system)
        if not row or row.get("T_relative_error_percent") is None:
            cells.append("--")
        else:
            cells.append(f"{fnum(row['T_relative_error_percent'], 2)} / {fnum(row['vP_grad_L2'], 2)}")
    static_system_rows.append(f"{SHORT[fun]} & " + " & ".join(cells) + " \\\\")
write(TABLES / "tab_static_systems.tex", table_environment(
    "Per-system frozen-KS diagnostics: each cell is static $T_s$ relative error (\\%) / $G_P$.",
    "tab:static-systems", "lcccccccc", static_system_rows,
    "Dashes mark protocol exclusions for WT on both periodic arrays. $G_P=\\|\\nabla v_P\\|_2$ is the Pauli-potential gradient norm, stored as \\texttt{vP\\_grad\\_L2}.",
    font="\\tiny"))


# ---------- SCF tables ----------
scf_summary_rows = [
    "Functional & \\multicolumn{2}{c}{Bulk mean} & \\multicolumn{2}{c}{All-8 mean} & Converged & All-8 wall median [range] \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    "& $D_0$ (\\%) & $|\\Delta E|$ & $D_0$ (\\%) & $|\\Delta E|$ & bulk; all & (s) \\\\",
    "\\midrule",
]
for fun in FUNCTIONALS:
    agg = D["aggregates"]["scf"][fun]
    b, a = agg["bulk_6"], agg["all_8"]
    scf_summary_rows.append(
        f"{SHORT[fun]} & {fnum(b['mean_D0_percent'])} & {fnum(b['mean_abs_dE_meV_per_atom'],1)} & "
        f"{fnum(a['mean_D0_percent'])} & {fnum(a['mean_abs_dE_meV_per_atom'],1)} & "
        f"{b['converged_systems']}/6; {a['converged_systems']}/8 & {aggregate_time_text(fun)} \\\\"
    )
write(TABLES / "tab_scf_summary.tex", table_environment(
    "Equilibrium self-consistent BLPS results. Energy errors are in meV/atom. Means are reported only when every member of the group converged, preventing success-only aggregates from being mistaken for full coverage.",
    "tab:scf-summary", "lrrrrrr", scf_summary_rows,
    "Controlled wall entries give the median [minimum,maximum] over three rounds of the per-round all-8 arithmetic mean of fresh-process parent wall times for the five measured complete all-eight groups under the protocol of Sec.~\\ref{sec:executed-options}; -- marks groups not benchmarked. `Converged' counts DFTpy-converged, monotone, finite, normalized calculations. Finite values from nonconverged LMGP rows remain in the detailed table but are excluded from complete means. $D_0$ is density distance and $\\Delta E$ the total-energy difference per atom. Energy and density errors use the mixed-occupation convention of Sec.~\\ref{sec:blps-protocol}; seven systems are smeared and diamond Si alone is zero-smearing, so all-eight means are not matched-ensemble or converged zero-temperature errors."))

scf_detail_parts = []
for pair_start in range(0, len(FUNCTIONALS), 2):
    pair = FUNCTIONALS[pair_start:pair_start+2]
    rows = ["System & $D_0$ (\\%) & signed $\\Delta E$ & $|\\Delta E|$ & Iter. & Mono. & Wall median [range] (s) & Status \\\\", "\\midrule"]
    for fun in pair:
        rows.append(f"\\multicolumn{{8}}{{l}}{{\\textbf{{{SHORT[fun]}}}}} \\\\")
        for system in SYSTEMS:
            row = D["scf"][fun].get(system)
            if not row:
                rows.append(f"{SYS_LABEL[system]} & -- & -- & -- & -- & -- & -- & not evaluated \\\\")
                continue
            iterations = row.get("iterations")
            monotone = row.get("monotone")
            wall = task_time_text("scf", fun, system)
            rows.append(
                f"{SYS_LABEL[system]} & {fnum(row.get('D0_percent'))} & {fnum(row.get('dE_total_meV_per_atom'),3,True)} & "
                f"{fnum(row.get('abs_dE_total_meV_per_atom'),3)} & {iterations if iterations is not None else '--'} & "
                f"{('yes' if monotone else 'no') if monotone is not None else '--'} & {wall} & {status_text(row)} \\\\"
            )
        if fun != pair[-1]:
            rows.append("\\midrule")
    caption = (f"Detailed equilibrium SCF ledger for {SHORT[pair[0]]}" +
               (f" and {SHORT[pair[1]]}" if len(pair) > 1 else "") +
               ". Energies are meV/atom under the protocol's mixed-occupation stored-internal-energy convention. Protocol exclusions, nonconverged outcomes, and time limits are reported explicitly; finite nonconverged values are diagnostic only. Wall entries are fresh-process median [minimum,maximum] times over three measured rounds for measured systems; -- marks systems not benchmarked under the controlled protocol; TO marks right-censored timeouts. $D_0$ is density distance, $\\Delta E$ total-energy difference per atom, Iter. iterations, and Mono. monotonicity.")
    scf_detail_parts.append(table_environment(caption, f"tab:scf-detail-{pair_start//2+1}",
        "lrrrrrll", rows, font="\\scriptsize"))
write(TABLES / "tab_scf_details.tex", "\n".join(scf_detail_parts))

failure_rows = ["Kind & Functional & System & Outcome & Reason \\\\", "\\midrule"]
for fun in FUNCTIONALS:
    for system in SYSTEMS:
        row = D["scf"][fun].get(system)
        if row and row.get("status") != "PASS":
            reason = "bulk-only protocol" if row.get("status") == "N/A" else reason_text(row.get("reason") or row.get("status"))
            failure_rows.append(f"SCF & {SHORT[fun]} & {SYS_LABEL[system]} & {outcome_text(row)} & {reason} \\\\")
for fun in FUNCTIONALS:
    for system in EOS_SYSTEMS:
        eos = D["eos"][fun][system]
        for point in eos["points"]:
            if point.get("status") != "PASS":
                failure_rows.append(f"EOS & {SHORT[fun]} & {SYS_LABEL[system]} {point['system'].split('_')[-1]} & {outcome_text(point)} & {reason_text(point.get('reason') or point.get('status'))} \\\\")
write(TABLES / "tab_failures.tex", table_environment(
    "Complete equilibrium-SCF and EOS ledger of calculations not retained as converged. No unfinished or nonconverged calculation is counted in a complete-group mean.",
    "tab:failures", "lllll", failure_rows,
    "LMGP has one nonconverged point in each of the Al-fcc and diamond-Si EOS scans; consequently those two BM fits are invalid. The two WT protocol exclusions, all six equilibrium nonconvergence or time-limit outcomes, and both EOS-point nonconvergence outcomes are listed. Protocol exclusions are distinguished from attempted but unsuccessful calculations."))


# ---------- Phase table ----------
phase_rows = [
    "Functional & Al $\\Delta E_{\\text{bcc--fcc}}$ & KS Al $\\Delta F$ & Sign & Si $\\Delta E_{\\beta\\text{-Sn--CD}}$ & KS Si $\\Delta F$ & Sign \\\\",
    "\\midrule",
]
ref = D["phase_ordering"]["reference"]
phase_rows.append(
    f"BLPS KS reference & {fnum(ref['Al_bcc_minus_fcc']['dE_meV_per_atom'],3,True)} & {fnum(ref['Al_bcc_minus_fcc']['dF_meV_per_atom'],3,True)} & ref. & "
    f"{fnum(ref['Si_betaSn_minus_diamond']['dE_meV_per_atom'],3,True)} & {fnum(ref['Si_betaSn_minus_diamond']['dF_meV_per_atom'],3,True)} & ref. \\\\"
)
for fun in FUNCTIONALS:
    row = D["phase_ordering"]["functionals"][fun]
    al, si = row["Al_bcc_minus_fcc"], row["Si_betaSn_minus_diamond"]
    sign = lambda x: "incomplete" if x is None else ("yes" if x else "no")
    phase_rows.append(
        f"{SHORT[fun]} & {fnum(al['deltaE_meV_per_atom'],3,True)} & {fnum(al['reference_dF_meV_per_atom'],3,True)} & {sign(al['stability_sign_correct'])} & "
        f"{fnum(si['deltaE_meV_per_atom'],3,True)} & {fnum(si['reference_dF_meV_per_atom'],3,True)} & {sign(si['stability_sign_correct'])} \\\\"
    )
write(TABLES / "tab_phase.tex", table_environment(
    "Phase-energy ordering at the supplied geometries, in meV/atom. Positive $\\Delta E$ means fcc Al is more stable than bcc Al, and diamond Si more stable than Si $\\beta$-Sn.",
    "tab:phase", "lrrcrrc", phase_rows,
    "Reference energies follow the unmatched-temperature internal-energy convention of Sec.~\\ref{sec:blps-protocol}. Seven benchmark systems are smeared; diamond Si alone has fixed occupations and zero smearing. Al compares two smeared internal energies, whereas Si mixes zero-smearing diamond with smeared $\\beta$-Sn. Smeared $\\Delta F$ values are contextual only and are not used as the OF-DFT target; the archived \\texttt{stable\\_phase\\_at\\_0K} labels are not zero-$T$ evidence. LMGP is incomplete because required SCF calculations failed in each pair; this is not a protocol exclusion."))


# ---------- EOS and cross-metric tables ----------
def bm_energy(v, e0, v0, b0, bp):
    """Exact third-order BM expression used by the frozen validation runner."""
    ratio = (v0 / v) ** (2.0 / 3.0)
    eta = ratio - 1.0
    return e0 + (9.0 * v0 * b0 / 16.0) * (eta**3 * bp + eta**2 * (6.0 - 4.0 * ratio))


EOS_RMS_ADEQUACY_MEV_PER_ATOM = 1.0


def fit_assessment(row):
    """Review identity, numerical RMS adequacy, bracketing, and bounds."""
    result = {"accepted": False, "reasons": [], "v0_bracketed": False,
              "bound_active": False, "fit_rms_identity_pass": None,
              "fit_rms_recomputed_Ha": None,
              "fit_rms_recomputed_meV_per_atom": None,
              "fit_rms_adequacy_threshold_meV_per_atom": EOS_RMS_ADEQUACY_MEV_PER_ATOM,
              "adequacy_pass": None,
              "adequacy_reason": "not assessed: stored fit invalid or not fully converged"}
    if not (row.get("bm_fit_valid") is True and row.get("all_points_converged") is True):
        result["reasons"].append(row.get("reason") or "stored fit invalid")
        return result
    fit = row["bm_fit"]
    volumes = np.array([p["volume_bohr3"] for p in row["points"]], dtype=float)
    energies = np.array([p["E_total_Ha"] for p in row["points"]], dtype=float)
    predicted = bm_energy(volumes, fit["E0_Ha"], fit["V0_bohr3"], fit["B0_Ha_bohr3"], fit["B_prime"])
    rms = float(np.sqrt(np.mean((predicted - energies)**2)))
    rms_meV = rms * HA_TO_MEV / row["n_atoms"]
    result["fit_rms_identity_pass"] = bool(np.isclose(rms, fit["fit_rms_Ha"], rtol=2e-5, atol=2e-10))
    result["fit_rms_recomputed_Ha"] = rms
    result["fit_rms_recomputed_meV_per_atom"] = rms_meV
    result["adequacy_pass"] = bool(result["fit_rms_identity_pass"] and
                                  rms_meV <= EOS_RMS_ADEQUACY_MEV_PER_ATOM)
    result["adequacy_reason"] = (
        f"PASS: exact identity and RMS {rms_meV:.12g} <= {EOS_RMS_ADEQUACY_MEV_PER_ATOM:.1f} meV/atom"
        if result["adequacy_pass"] else
        f"FAIL: identity={result['fit_rms_identity_pass']}, RMS {rms_meV:.12g} > {EOS_RMS_ADEQUACY_MEV_PER_ATOM:.1f} meV/atom"
    )
    assert result["fit_rms_identity_pass"], (row["functional"], row["system"], rms, fit["fit_rms_Ha"])
    if not result["adequacy_pass"]:
        result["reasons"].append("RMS adequacy >1.0 meV/atom")
    vmin, vmax = float(volumes.min()), float(volumes.max())
    v0, b0, bp = fit["V0_bohr3"], fit["B0_Ha_bohr3"], fit["B_prime"]
    result["v0_bracketed"] = bool(vmin <= v0 <= vmax)
    if not result["v0_bracketed"]:
        result["reasons"].append("unbracketed V0")
    bound_reasons = []
    if np.isclose(v0, 0.4*vmin, rtol=2e-6, atol=1e-8):
        bound_reasons.append("V0 lower bound")
    if np.isclose(v0, 1.8*vmax, rtol=2e-6, atol=1e-8):
        bound_reasons.append("V0 upper bound")
    if np.isclose(b0, 1.0e-7, rtol=2e-6, atol=1e-12):
        bound_reasons.append("B0 lower bound")
    if np.isclose(b0, 2.0, rtol=2e-6, atol=1e-12):
        bound_reasons.append("B0 upper bound")
    if np.isclose(bp, 0.1, rtol=2e-6, atol=1e-10):
        bound_reasons.append("B' lower bound")
    if np.isclose(bp, 20.0, rtol=2e-6, atol=1e-10):
        bound_reasons.append("B' upper bound")
    result["bound_active"] = bool(bound_reasons)
    result["reasons"].extend(bound_reasons)
    result["accepted"] = not result["reasons"]
    return result


EOS_ASSESSMENTS = {}
for fun in FUNCTIONALS:
    for system in EOS_SYSTEMS:
        EOS_ASSESSMENTS[f"{fun}/{system}"] = fit_assessment(D["eos"][fun][system])
write(CHECKS / "bm_identity.json", json.dumps(EOS_ASSESSMENTS, indent=2))


def eos_valid(fun, system):
    return EOS_ASSESSMENTS[f"{fun}/{system}"]["accepted"]


def eos_mean(fun, key):
    if not all(eos_valid(fun, system) for system in EOS_SYSTEMS):
        return None
    return float(np.mean([D["eos"][fun][system]["metrics"][key] for system in EOS_SYSTEMS]))


def eos_mean_text(fun, key):
    value = eos_mean(fun, key)
    return fnum(value) if value is not None else "excluded"


def review_text(fun, system):
    assessment = EOS_ASSESSMENTS[f"{fun}/{system}"]
    if assessment["accepted"]:
        return "accepted"
    reasons = []
    for reason in assessment["reasons"]:
        if reason == "RMS adequacy >1.0 meV/atom":
            text = "RMS > 1.0"
        elif reason == "unbracketed V0":
            text = "unbracketed $V_0$"
        elif reason.startswith("V0 "):
            text = "$V_0$ bound"
        elif reason.startswith("B0 "):
            text = "$B_0$ bound"
        elif reason.startswith("B' "):
            text = "$B'$ bound"
        else:
            text = reason_text(reason)
        reasons.append(text)
    if not reasons:
        reasons = ["stored fit invalid"]
    return "rejected (" + "; ".join(reasons) + ")"


eos_rows = [
    "Functional & $V_0$ (bohr$^3$/atom) / err & $B_0$ (GPa) / err & $E_0$ signed (abs) err & Pts; fit review \\\\",
    "\\midrule",
]
for system in EOS_SYSTEMS:
    eos_rows.append(f"\\multicolumn{{5}}{{l}}{{\\textbf{{{SYS_LABEL[system]}}}}} \\\\")
    reference = D["eos"][FUNCTIONALS[0]][system]["reference"]
    nat = D["eos"][FUNCTIONALS[0]][system]["n_atoms"]
    eos_rows.append(
        f"BLPS KS reference & {fnum(reference['V0_bohr3']/nat,3)} (ref.) & {fnum(reference['B0_GPa'],3)} (ref.) & "
        f"{fnum(reference['E0_Ha']/nat,9)}~Ha/atom & 7/7 reference \\\\"
    )
    for fun in FUNCTIONALS:
        row = D["eos"][fun][system]
        met = row.get("metrics") or {}
        points = sum(1 for p in row["points"] if p.get("converged") is True)
        eos_rows.append(
            f"{SHORT[fun]} & {fnum(met.get('V0_per_atom_bohr3'),3)} / {fnum(met.get('V0_signed_error_percent'),3,True)}\\% & "
            f"{fnum(met.get('B0_GPa'),3)} / {fnum(met.get('B0_signed_error_percent'),3,True)}\\% & "
            f"{fnum(met.get('E0_signed_error_meV_per_atom'),3,True)} ({fnum(met.get('E0_abs_error_meV_per_atom'),3)}) & "
            f"{points}/7; {review_text(fun, system)} \\\\"
        )
    if system != EOS_SYSTEMS[-1]:
        eos_rows.append("\\midrule")
write(TABLES / "tab_eos.tex", table_environment(
    "Seven-point BM stored fits and independent fit review on the new-reference BLPS data. $E_0$ errors are in meV/atom; signed errors are followed by absolute errors in parentheses. Unbracketed, bound-active, or RMS-inadequate fits are diagnostic only.",
    "tab:eos", "lrrrr", eos_rows,
    "$V_0$ and $B_0$ entries show the fitted value followed by the signed percentage error relative to the BLPS KS fit. Exact per-curve RMS values in meV/atom, stored validity, and review flags are recorded in \\path{manuscript_prb/checks/bm_identity.json}. The declared numerical adequacy rule requires RMS at most 1.0~meV/atom; `RMS > 1.0' excludes that curve from derived aggregates. Rejected fits remain diagnostic only and are not accuracy certifications. The review also rejects unbracketed $V_0$ and active $V_0,B_0,B'$ bounds while preserving stored status separately. All fits use stored $E_{\\mathrm{tot}}$ under the unmatched-temperature convention of Sec.~\\ref{sec:blps-protocol}. Three EOS panels use smeared-metal references and diamond Si uses zero smearing; four-EOS aggregates mix these conventions and are not common-ensemble zero-temperature errors. EOS wall times are not reported under the controlled SCF timing protocol; archived EOS scheduling diagnostics are superseded and omitted.",
    font="\\tiny"))

cross_rows = [
    "Functional & Static all-8 (\\%) & Bulk $D_0$ (\\%) & All-8 $|\\Delta E|$ & EOS $V_0$ (\\%) & EOS $B_0$ (\\%) & EOS $E_0$ & Al/Si sign \\\\",
    "\\midrule",
]
for fun in FUNCTIONALS:
    agg = D["aggregates"]["scf"][fun]
    al = D["phase_ordering"]["functionals"][fun]["Al_bcc_minus_fcc"]["stability_sign_correct"]
    si = D["phase_ordering"]["functionals"][fun]["Si_betaSn_minus_diamond"]["stability_sign_correct"]
    sign = lambda x: ("incomplete" if fun == "LMGP" else "not evaluated") if x is None else ("yes" if x else "no")
    cross_rows.append(
        f"{SHORT[fun]} & {fnum(D['aggregates']['static'][fun]['all_8'].get('mean_static_T_relative_error_percent'))} & "
        f"{fnum(agg['bulk_6']['mean_D0_percent'])} & {fnum(agg['all_8']['mean_abs_dE_meV_per_atom'],3)} & "
        f"{eos_mean_text(fun,'V0_rel_error_percent')} & {eos_mean_text(fun,'B0_rel_error_percent')} & "
        f"{eos_mean_text(fun,'E0_abs_error_meV_per_atom')} & {sign(al)} / {sign(si)} \\\\"
    )
write(TABLES / "tab_cross_metric.tex", table_environment(
    "Cross-metric summary with complete-group means only. Static and equilibrium $|\\Delta E|$ entries and EOS $E_0$ entries are meV/atom where applicable; EOS $V_0/B_0$ entries are mean absolute percentage errors over all four curves.",
    "tab:cross", "lrrrrrrc", cross_rows,
    "An EOS aggregate is shown only when all four fits are converged, bracketed, free of active bounds, and have recomputed RMS at most 1.0~meV/atom; otherwise it is marked excluded. TF+vW/9, WT, MGP, and HC therefore receive no four-EOS mean because their diamond-Si fits fail this review; earlier synth\\_a fails the diamond-Si RMS rule, and LMGP lacks two valid curves. WT and HC also lack all-8 SCF aggregates. `incomplete' marks missing phase pairs from failed calculations; `not evaluated' is reserved for protocol exclusions. This table deliberately keeps frozen-KS, SCF, EOS, and phase metrics in separate columns. All columns use the mixed-occupation reference convention defined in the protocol; all-eight and four-EOS means are not matched-ensemble or converged zero-temperature errors.",
    font="\\tiny"))


# ---------- Gate-0 table ----------
gate0_rows = [
    "Functional & Scaling & Size (Ha) & FD4 & Lindhard $L^2$ & Pointwise RMS & Max err. $\\eta\\le1$ & Min Nyquist \\\\",
    "\\midrule",
]
for fun in ["synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex", "tf_vw9", "lkt", "synth_a"]:
    if fun in RESPONSE:
        check = RESPONSE[fun]
        scaling = next(c for c in json.loads(REPORT_PATHS[fun].read_text())["gates"]["gate0"]["checks"] if c["name"] == "coordinate_scaling")
        size = next(c for c in json.loads(REPORT_PATHS[fun].read_text())["gates"]["gate0"]["checks"] if c["name"] == "size_consistency")
        fd = next(c for c in json.loads(REPORT_PATHS[fun].read_text())["gates"]["gate0"]["checks"] if c["name"] == "functional_derivative")
        gate0_rows.append(
            f"{SHORT[fun]} & {sci(scaling['max_relative_error'])} & {sci(size['absolute_error'])} & {sci(fd['relative_error'])} & "
            f"{fnum(check['lindhard_rel_L2_error'],6)} & {fnum(check.get('lindhard_pointwise_rms_rel_error'),6)} & "
            f"{fnum(check.get('lindhard_max_rel_error_eta_le_1'),6)} & {fnum(check.get('min_Ks_over_TF_highq_nyquist'),6)} \\\\"
        )
write(TABLES / "tab_gate0.tex", table_environment(
    "Selected exact-law and response diagnostics from the development harness. These finite-grid checks are distinct from the analytical theorems in Sec.~\\ref{sec:obstructions}.",
    "tab:gate0", "lrrrrrrr", gate0_rows,
    "Scaling is maximum relative error, size is absolute energy-additivity error at a 21~bohr vacuum gap, and FD4 is the relative error of the centered fourth-order directional derivative. The last three response columns are absent for the earlier synth\\_a record and are shown as dashes.",
    font="\\tiny"))


# ---------- A1--A6 hypothesis-exit map ----------
axiom_rows = [
    "Module & A1 path positivity & A2 singlet $F=0$ & A3 size & A4 scaling & A5 TF & A6 packet topology \\\\",
    "\\midrule",
    "w2 & not claimed & ruled out by strict excess & finite checks only & finite checks only & finite checks only & not established \\\\",
    "w1 & not claimed & ruled out by strict excess & finite checks only & finite checks only & finite checks only & not established \\\\",
    "synth\\_nl\\_a & not claimed & not proved by bound & finite checks only & finite checks only & finite checks only & not established \\\\",
]
write(TABLES / "tab_axiom_exit.tex", table_environment(
    "Constructive-module exit map relative to the packet hypotheses A1--A6. These entries do not assert satisfaction of the full hypothesis package. A3--A5 report only the recorded finite-grid checks, not a thermodynamic packet proof. A1 is restricted to order-related affine paths on the specified positive cone; all modules additionally have masked-vacuum nondifferentiability.",
    "tab:axiom-exit", "lllllll", axiom_rows,
    "For w1 and w2, $T_P$ has a strictly positive lower bound for positive integrated $\\rho_+$, contradicting exact two-electron singlet vanishing. For synth\\_nl\\_a, the weaker bound does not decide singlet behavior. All three metadata records disclaim global potential positivity, and none supplies A6 or a general G\\^ateaux derivative at vacuum. A1--A6 are the hypotheses enumerated in Sec.~\\ref{sec:packet-theorem}.",
    font="\\tiny"))


# ---------- Provenance table ----------
prov_items = []
for fun in FUNCTIONALS[:3] + ["synth_a", "tf_vw9", "lkt"]:
    info = D["provenance"]["candidates"][fun]
    label = LABEL[fun]
    if fun == "w1_coercive_q4_filteredconvex":
        label += " (file bytes only)"
    prov_items.append((label, info["path"], info["file_sha256"]))
prov_items.extend([
    ("BLPS validation runner", D["runner"]["path"], D["runner"]["sha256"]),
    ("BLPS reference manifest", "reference_data_blps/manifest.json", D["provenance"]["manifest_sha256"]),
])
for element in ["Al", "Li", "Mg", "Si"]:
    info = MANIFEST["pseudopotentials"][element]
    prov_items.append((f"{element} reciprocal-space BLPS", f"reference_data_blps/{info['file']}", info["sha256"]))
for label, path in GENERATOR_PATHS.items():
    prov_items.append((label, str(path.relative_to(ROOT)), generator_hashes[label]))
prov_rows = ["Item & Frozen path & SHA-256 \\\\", "\\midrule"]
for item, path, digest in prov_items:
    prov_rows.append(f"{item.replace('_','\\_')} & \\path{{{path}}} & \\texttt{{{hashwrap(digest)}}} \\\\")
write(TABLES / "tab_provenance.tex", table_environment(
    "Frozen file-byte SHA-256 ledger. The build script recomputes the printed candidate-file, all seven response-report-file, manifest, runner-record, reciprocal-space pseudopotential, and generator-source hashes and refuses to continue on any available-ledger mismatch. These checks establish byte-identity and archived-record consistency, not semantic validation of symbolic expressions. The BLPS generator hash is checked against the BLPS manifest; the LPP and gate manifests name their generator files without recording source hashes, so those computed source hashes are not presented as manifest comparisons. Six reports have archived report-file hashes; one development-report ledger supplies only the report path and structural hash, so its recomputed file hash is recorded without claiming an archived report-hash comparison.",
    "tab:provenance", "p{0.15\\textwidth}p{0.37\\textwidth}p{0.38\\textwidth}", prov_rows,
    "The w1 row is file-byte identity only. Its archived exact/structural symbolic hashes are quarantined because the frozen helper's $Z$ differs from executed \\texttt{\\_core}; they are not canonical-identity or deduplication evidence (Appendix~\\ref{app:provenance-caveats}; \\path{manuscript_prb/checks/W1_SYMBOLIC_PROVENANCE.md}). The numerical \\texttt{\\_core} outputs are not declared wrong by this metadata mismatch alone. The Princeton BLPSLibrary commit is b3406622cd129478002ef16e53044e175321ad71; the byte-identical DFTpy \\path{examples/DATA} recpot mirror commit is 35e39032db3d839cd813dfdf84e18ae24e810a08. This mirror commit does not identify the package-source release. The runner and generator hashes are recomputed from the archived sources. Full upstream commit identifiers and conversion conventions are in the archived provenance file.",
    font="\\tiny"))


# ---------- Plot configuration ----------
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8.0,
    "axes.labelsize": 8.0, "axes.titlesize": 8.5,
    "legend.fontsize": 7.0, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.65, "lines.linewidth": 1.25,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.025,
})
PDF_META = {"Creator": "manuscript_prb/build_tables_and_figs.py", "CreationDate": None}


def save(fig, name):
    fig.savefig(FIGS / name, format="pdf", metadata=PDF_META)
    plt.close(fig)


# Fig. 1: response with low-eta inset.
fig, ax = plt.subplots(figsize=(7.15, 4.65), constrained_layout=True)
eta_dense = np.linspace(0.1, 3.0, 600)
f_lind = 0.5 + (1-eta_dense**2)/(4*eta_dense)*np.log(np.abs((1+eta_dense)/(1-eta_dense)))
ax.plot(eta_dense, 1/f_lind, color=COLORS["exact"], lw=1.7, label="Exact Lindhard")
for fun in ["tf_vw9", "lkt", "synth_a", "m3_lindhard_ratio10x93"]:
    waves = RESPONSE[fun]["wavevectors"]
    eta = [w["eta"] for w in waves]
    vals = [w["Ks_cand_over_TF"] for w in waves]
    style = "--" if fun == "synth_a" else "-."
    ax.plot(eta, vals, style, marker=MARKERS.get(fun, "o"), ms=3.6,
            color=COLORS[fun], label="crossover ratio" if fun.startswith("m3_") else LABEL[fun])
r9waves = RESPONSE["synth_nl_a"]["wavevectors"]
r9eta = [w["eta"] for w in r9waves]
r9values = [w["Ks_cand_over_TF"] for w in r9waves]
ax.plot(r9eta, r9values, color=COLORS["synth_nl_a"], lw=1.35, marker="s", ms=3.3,
        label="w1 / w2 / synth_nl_a (coincident)")
ax.axvline(1.0, color="#999999", lw=0.65, ls=":")
ax.set(xlim=(0.1, 3.0), ylim=(0, 28), xlabel="$\\eta=q/(2k_F)$", ylabel="$K_s(\\eta)/K_{\\mathrm{TF}}$")
ax.grid(alpha=0.18, lw=0.45)
ax.legend(loc="upper left", ncol=2, frameon=False, handlelength=2.5)
inset = ax.inset_axes([0.06, 0.29, 0.43, 0.36])
inset.plot(eta_dense, 1/f_lind, color=COLORS["exact"], lw=1.4)
for fun in ["tf_vw9", "lkt", "synth_a", "m3_lindhard_ratio10x93"]:
    waves = RESPONSE[fun]["wavevectors"]
    inset.plot([w["eta"] for w in waves], [w["Ks_cand_over_TF"] for w in waves],
               marker=MARKERS.get(fun, "o"), ms=2.7, lw=0.9, color=COLORS[fun],
               ls="--" if fun == "synth_a" else "-.")
inset.plot(r9eta, r9values, color=COLORS["synth_nl_a"], lw=1.2, marker="s", ms=2.7)
inset.set(xlim=(0.45, 1.05), ylim=(0.9, 4.0), xticks=[0.5, 0.75, 1.0])
inset.grid(alpha=0.16, lw=0.4)
inset.set_title("Near crossover", fontsize=7.2)
inset.annotate(f"machine two-pole: {r9values[4]:.6f} at $\\eta=1$\nexact: 2.000000", xy=(1.0, r9values[4]), xytext=(0.57, 3.52),
               arrowprops={"arrowstyle": "->", "lw": 0.6}, fontsize=6.5)
save(fig, "fig1_ueg_response.pdf")


# Fig. 2: annotated heatmaps for D0 and absolute energy error.
fig2_funcs = ["w1_coercive_q4_filteredconvex", "synth_nl_a", "lkt", "MGP", "WT", "HC", "LMGP"]
fig, axes = plt.subplots(2, 1, figsize=(7.15, 6.15), constrained_layout=True)
for ax, metric, title, cmap, vmax in [
    (axes[0], "D0_percent", "(a) Equilibrium SCF density error $D_0$ (%)", "viridis", 16.0),
    (axes[1], "abs_dE_total_meV_per_atom", "(b) Equilibrium SCF $|\\Delta E|$ (meV/atom; logarithmic color scale)", "magma", None),
]:
    matrix = np.full((len(fig2_funcs), len(SYSTEMS)), np.nan)
    for i, fun in enumerate(fig2_funcs):
        for j, system in enumerate(SYSTEMS):
            row = D["scf"][fun].get(system)
            if row and row.get(metric) is not None:
                matrix[i, j] = row[metric]
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.patches import Rectangle
    norm = Normalize(vmin=0, vmax=vmax) if metric == "D0_percent" else LogNorm(vmin=0.4, vmax=25000)
    cmap_obj = plt.get_cmap(cmap)
    for i in range(len(fig2_funcs)):
        for j in range(len(SYSTEMS)):
            value = matrix[i, j]
            face = cmap_obj(norm(value)) if np.isfinite(value) else (1.0, 1.0, 1.0, 1.0)
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, facecolor=face,
                                   edgecolor="white", linewidth=0.75))
    ax.set_xlim(-0.5, len(SYSTEMS) - 0.5)
    ax.set_ylim(len(fig2_funcs) - 0.5, -0.5)
    ax.set_xticks(range(len(SYSTEMS)), [SYS_LABEL[s] for s in SYSTEMS])
    ax.set_yticks(range(len(fig2_funcs)), [LABEL[f] for f in fig2_funcs])
    ax.set_title(title, loc="left")
    ax.tick_params(axis="x", rotation=25)
    for i, fun in enumerate(fig2_funcs):
        for j, system in enumerate(SYSTEMS):
            row = D["scf"][fun].get(system)
            value = matrix[i, j]
            if np.isnan(value):
                text = "N/A" if fun == "WT" and system in CLUSTERS else ("TO" if row and row.get("status") == "TIMEOUT" else "NC")
                ax.text(j, i, text, ha="center", va="center", color="#555555", fontsize=6.7)
            else:
                suffix = "" if row.get("status") == "PASS" else "$\\dagger$"
                if metric == "D0_percent":
                    text = f"{value:.2f}{suffix}"
                elif value < 1:
                    text = f"{value:.3f}{suffix}"
                elif value < 10:
                    text = f"{value:.1f}{suffix}"
                else:
                    text = f"{value:.0f}{suffix}"
                rgba = cmap_obj(norm(value))
                luminance = 0.2126*rgba[0] + 0.7152*rgba[1] + 0.0722*rgba[2]
                color = "#111111" if luminance > 0.55 else "white"
                ax.text(j, i, text, ha="center", va="center", color=color, fontsize=6.4)
    ax.tick_params(bottom=False, left=False)
    mappable = ScalarMappable(norm=norm, cmap=cmap_obj)
    mappable.set_array([])
    cbar = fig.colorbar(mappable, ax=ax, pad=0.015, fraction=0.025)
    cbar.solids.set_rasterized(False)
    cbar.ax.tick_params(labelsize=6.5)
fig.text(0.01, 0.002, "$\\dagger$ finite diagnostic value from a nonconverged SCF; N/A = not evaluated; TO = 120 s limit; NC = nonconverged without an energy/density result.", fontsize=6.6)
save(fig, "fig2_scf_metrics.pdf")


# Fig. 3: stored EOS points on common KS normalization, with no extrapolated curves.
fig3_funcs = ["reference", "synth_nl_a", "lkt", "WT", "HC"]
fig, axes = plt.subplots(2, 2, figsize=(7.15, 5.65), constrained_layout=True)
for ax, system in zip(axes.flat, EOS_SYSTEMS):
    ref_data = json.loads((ROOT / f"reference_data_blps/{system}_eos.json").read_text())
    v0_ref = ref_data["V0_per_atom_bohr3"]
    e0_ref = ref_data["E0_per_atom_Ha"]
    for fun in fig3_funcs:
        if fun == "reference":
            vol = np.array(ref_data["volumes_bohr3_per_atom"])
            energy = np.array(ref_data["energies_Ha_per_atom"])
            label, color, marker = "BLPS KS", COLORS["reference"], "o"
            accepted = True
        else:
            row = D["eos"][fun][system]
            nat = row["n_atoms"]
            vol = np.array([p["volume_bohr3"] for p in row["points"]])/nat
            energy = np.array([p["E_total_Ha"] for p in row["points"]])/nat
            label, color, marker = LABEL[fun], COLORS[fun], MARKERS[fun]
            accepted = EOS_ASSESSMENTS[f"{fun}/{system}"]["accepted"]
        order = np.argsort(vol)
        x = vol[order]/v0_ref
        y = (energy[order]-e0_ref)*HA_TO_MEV
        ax.plot(x, y, color=color, lw=1.0, ls="-" if accepted else ":",
                marker=marker, ms=4.0, markerfacecolor=color if accepted else "white",
                label=label if accepted else label+" (fit-review rejected)")
    ax.set_title(SYS_LABEL[system])
    ax.set(xlabel=r"$V/V_{0,\mathrm{KS}}$", ylabel=r"$E(V)-E_{0,\mathrm{KS}}$ (meV/atom)")
    ax.margins(x=0.035, y=0.08)
    ax.grid(alpha=0.18, lw=0.45)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside upper center", ncol=3, frameon=False, fontsize=6.5)
save(fig, "fig3_eos_curves.pdf")


# Fig. 4: complete means filled; available-only means open and explicitly marked.
fig4_funcs = FUNCTIONALS
fig, axes = plt.subplots(2, 2, figsize=(7.15, 6.5), constrained_layout=False)
fig.subplots_adjust(left=0.09, right=0.985, bottom=0.17, top=0.79, wspace=0.28, hspace=0.48)

def scf_point(fun, systems, metric):
    rows = [D["scf"][fun][s] for s in systems if D["scf"][fun].get(s)]
    usable = [r for r in rows if r.get("status") == "PASS" and r.get("converged") is True and r.get(metric) is not None]
    if not usable:
        return None
    y = float(np.mean([r[metric] for r in usable]))
    complete = len(usable) == len(systems) and all(r.get("status") == "PASS" for r in usable)
    group = "bulk_6" if systems == BULK else "periodic_array_2"
    timing = aggregate_time_stats(fun, group, available=not complete)
    if timing["n"] != 3:
        return None
    x = timing["median_seconds"]
    return x, y, complete, timing["min_seconds"], timing["max_seconds"]

panels = [
    (axes[0, 0], BULK, "D0_percent", "(a) Bulk: $D_0$ vs wall time", "$D_0$ (%)", False),
    (axes[0, 1], CLUSTERS, "D0_percent", "(b) Periodic-array boxes: $D_0$ vs wall time", "$D_0$ (%)", False),
    (axes[1, 0], BULK, "abs_dE_total_meV_per_atom", "(c) Bulk: $|\\Delta E|$ vs wall time", "$|\\Delta E|$ (meV/atom)", True),
    (axes[1, 1], CLUSTERS, "abs_dE_total_meV_per_atom", "(d) Periodic-array boxes: $|\\Delta E|$ vs wall time", "$|\\Delta E|$ (meV/atom)", True),
]
for ax, systems, metric, title, ylabel, logy in panels:
    for fun in fig4_funcs:
        point = scf_point(fun, systems, metric)
        if point is None:
            continue
        x, y, complete, xmin, xmax = point
        ax.errorbar(x, y, xerr=[[x-xmin], [xmax-x]], marker=MARKERS[fun], ms=6.0,
                    ls="none", capsize=2.5, elinewidth=0.8, color=COLORS[fun],
                    markerfacecolor=COLORS[fun] if complete else "white", markeredgewidth=1.3,
                    label=f"{LABEL[fun]}" + ("" if complete else " (converged-only; incomplete)"))
    from matplotlib.ticker import LogLocator, NullLocator
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10.0, numticks=3))
    ax.xaxis.set_minor_locator(NullLocator())
    if logy:
        ax.set_yscale("log")
    ax.set(xlabel="Median fresh-process wall time per evaluated system (s)", ylabel=ylabel)
    ax.set_title(title, loc="left")
    ax.grid(alpha=0.2, lw=0.45, which="both")
axes[0, 1].text(0.03, 0.97, "WT: not evaluated; HC and LMGP: both periodic-array SCFs timed out",
                transform=axes[0, 1].transAxes, va="top", fontsize=6.5,
                bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "#999999", "lw": 0.5})
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.985), ncol=4, frameon=False, fontsize=6.5)
fig.text(0.09, 0.035, "Filled markers: complete group means. Open markers: means over converged available systems, not complete-group means\n(LMGP bulk 4/6 only).", fontsize=6.8, ha="left", va="bottom", linespacing=1.6)
save(fig, "fig4_accuracy_time.pdf")


# Machine-readable output ledger.
outputs = {}
for path in sorted(list(TABLES.glob("*.tex")) + list(FIGS.glob("*.pdf"))):
    outputs[str(path.relative_to(ROOT))] = {"sha256": sha256(path), "bytes": path.stat().st_size}
write(CHECKS / "output_ledger.json", json.dumps(outputs, indent=2))
print(f"Built {len(list(TABLES.glob('*.tex')))} table fragments and {len(list(FIGS.glob('*.pdf')))} vector figures.")
print(f"Coverage: {D['task_coverage']['cached']}/{D['task_coverage']['expected']} cached tasks; protected trees unchanged in source record.")
print("Analytical w2 bound: max (40/27) S^3/(1+S^2)^2 = 5 sqrt(3)/18; excess remains strictly positive.")
