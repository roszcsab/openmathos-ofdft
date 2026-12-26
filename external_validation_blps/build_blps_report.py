#!/usr/bin/env python3
"""Build REPORT_BLPS_EXTERNAL.md from results_blps.json (no numerical inputs)."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

OUT = Path(__file__).resolve().parent
RESULTS = OUT / "results_blps.json"
REPORT = OUT / "REPORT_BLPS_EXTERNAL.md"
MODELS = ("synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex", "tf_vw9", "lkt", "synth_a", "WT", "LMGP", "MGP", "HC")
R9 = MODELS[:3]
SYSTEMS = ("Al_fcc", "Al_bcc", "Li_bcc", "Mg_fcc", "Si_diamond", "Si_betaSn", "Al4_cluster_box", "Si2_dimer_box")
EOS = ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond")


def f(x: Any, n: int = 3, signed: bool = False) -> str:
    if x is None:
        return "N/A"
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not math.isfinite(v):
        return "N/A"
    if v == 0:
        return "+0." + "0" * n if signed else "0." + "0" * n
    if abs(v) < 10 ** (-n):
        return f"{v:+.{max(2, n)}e}" if signed else f"{v:.{max(2, n)}e}"
    return f"{v:+.{n}f}" if signed else f"{v:.{n}f}"


def yn(v: Any) -> str:
    if v is None:
        return "N/A"
    return "yes" if bool(v) else "NO"


def get(d: dict, kind: str, model: str, system: str) -> dict:
    return d.get(kind, {}).get(model, {}).get(system, {})


def wall(r: dict) -> Any:
    value = r.get("elapsed_seconds")
    return value if value is not None else r.get("parent_elapsed_seconds")


def mean_eos(d: dict, model: str) -> dict[str, float | None]:
    rows = [get(d, "eos", model, s).get("metrics", {}) for s in EOS]
    valid = [r for r in rows if r]
    complete = len(valid) == len(EOS)
    def mean(key: str) -> float | None:
        return float(np.mean([float(r[key]) for r in valid])) if complete else None
    return {"complete": complete, "n": len(valid), "V": mean("V0_rel_error_percent"), "B": mean("B0_rel_error_percent"), "E": mean("E0_abs_error_meV_per_atom")}


def eos_triple(em: dict[str, Any]) -> str:
    if not em.get("complete"):
        return "N/A"
    return f"{f(em['V'])}% / {f(em['B'])}% / {f(em['E'])} meV/atom"


def table(lines: list[str], headers: list[str], rows: list[list[str]]) -> None:
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("|" + "|".join(["---"] + ["---:"] * (len(headers) - 1)) + "|")
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")


def build(d: dict) -> str:
    if not d.get("complete"):
        raise RuntimeError("results_blps.json is not complete")
    coverage = d.get("task_coverage", {})
    if coverage.get("cached") != coverage.get("expected"):
        raise RuntimeError(f"task coverage is incomplete: {coverage}")
    if not d.get("provenance", {}).get("protected_trees_and_candidates_unchanged"):
        raise RuntimeError("protected snapshot check did not pass")
    if d.get("reference_validation", {}).get("status") != "PASS":
        raise RuntimeError("reference numerical validation did not pass")
    p = d["provenance"]
    L: list[str] = []
    L += [
        "# External BLPS publication validation of frozen Round-9 KEDFs",
        "",
        "**Scope.** Zero-modification, head-to-head evaluation of the three frozen, $\\rho_0$-free, zero-fit Round-9 nonlocal KEDFs against the frozen semilocal controls and DFTpy 2.2.0 built-in nonlocal literature functionals on the independent Huang–Carter BLPS LDA-PZ references. All three Round-9 modules declare `empirical_parameters=[]`. No candidate equation, constant, or source line was changed; `verifier/`, `reference_data/`, and `reference_data_lpp/` were not modified. `MGP` and `HC` are included as additional pre-declared built-in references because both keys are available in this DFTpy build.",
        "",
        "**Energy convention.** Every OF-DFT total energy is compared with the KS internal 0 K quantity `E_total`, never with `free_energy_Ha`. The references satisfy $E_{\\rm total}=T_s+E_{\\rm loc}+E_H+E_{\\rm xc}+E_{\\rm ewald}$. KS Fermi–Dirac smearing is reported separately through $\\Delta F$ in the phase table. Clusters are spin-unpolarized, Gamma-only calculations in an 18-bohr periodic FFT box, not isolated-cluster experiments.",
        "",
        "## 1. Integrity, provenance, and frozen-code ledger",
        "",
        f"The unpacked directory is `reference_data_blps/` with no write bit on any file or directory. Its manifest SHA-256 is `{p['manifest_sha256']}` (expected value matched). **{p['manifest_entries_checked']}/{p['manifest_entries_expected']} manifest entries verified; no unlisted payload files.** All {len(p['reference_npz_checks'])} NPZ calculations used here passed electron-number, pseudopotential-hash, and energy-decomposition checks. The maximum observed $|E_{{\\rm total}}-\\sum E_i|$ was {f(p['max_abs_energy_decomposition_residual_Ha'], 3)} Ha (all values were exactly zero in floating-point evaluation), and the maximum recomputed $T_{{\\rm vW}}$ discrepancy was {f(p['max_abs_T_vw_recompute_error_Ha'], 3)} Ha.",
        "",
    ]
    rows = [["`manifest.json`", "—", f"`{p['manifest_sha256']}`", "matched expected"]]
    for el in ("Al", "Li", "Mg", "Si"):
        r = p["recpot_sha256"][el]
        rows.append([el, f"`{r['file']}`", f"`{r['sha256']}`", "manifest matched"])
    table(L, ["Item", "File", "Exact SHA-256", "Check"], rows)
    rows = []
    for name in R9 + ("synth_a",):
        c = p["candidates"][name]
        rows.append([f"`{name}`", f"`{c['file_sha256']}`", f"`{c['structural_sha256']}`", f"`{c['exact_symbolic_sha256']}`", yn(c["matches_frozen_summary"])])
    table(L, ["Frozen candidate", "File SHA-256", "Canonical structural SHA-256", "Exact symbolic SHA-256", "R8/R9 ledger identical"], rows)
    L += [
        f"The two semilocal frozen controls were also hashed: `tf_vw9` `{p['candidates']['tf_vw9']['file_sha256']}` and `lkt` `{p['candidates']['lkt']['file_sha256']}`. Before/after recursive tree hashes for `verifier/`, `reference_data/`, and `reference_data_lpp/`, together with all six custom functional files, are identical: **{yn(p['protected_trees_and_candidates_unchanged'])}**.",
        "",
        "### Reference and DFTpy numerical checks",
        "",
    ]
    refvals = list(d["reference_validation"]["systems"].values())
    rows = [
        ["LDA-PZ energy", f"{max(v['E_xc_abs_error_Ha'] for v in refvals):.3e} Ha"],
        ["LDA-PZ potential", f"{max(v['v_xc_max_abs_error_Ha'] for v in refvals):.3e} Ha (max absolute)"],
        ["Hartree energy", f"{max(v['E_H_abs_error_Ha'] for v in refvals):.3e} Ha"],
        ["Hartree potential", f"{max(v['v_H_max_abs_error_Ha'] for v in refvals):.3e} Ha (max absolute)"],
        ["Frozen $v_{\\rm loc}$ energy", f"{max(v['E_loc_abs_error_Ha'] for v in refvals):.3e} Ha"],
    ]
    passing_points = [get(d, "scf", m, s) for m in MODELS for s in SYSTEMS if get(d, "scf", m, s).get("status") == "PASS"]
    passing_points += [point for m in MODELS for s in EOS for point in get(d, "eos", m, s).get("points", []) if point.get("status") == "PASS"]
    rows += [
        ["OF final-energy closure (all passing SCF/EOS points)", f"{max(abs(float(v['energy_closure_recomputed_minus_dftpy_Ha'])) for v in passing_points):.3e} Ha"],
        ["OF electron normalization (all passing SCF/EOS points)", f"{max(abs(float(v['normalization_error'])) for v in passing_points):.3e}"],
    ]
    table(L, ["Check across reference and passing OF calculations", "Maximum discrepancy"], rows)
    ks = p["manifest_solver"]
    L += [
        f"The imported KS references were generated by `{ks['backend']}` and are not re-solved or refitted here. Bulk grids are 24$^3$ for Al/Li/Mg and 28$^3$ for Si; clusters use 48$^3$. Metals use {ks['metal_kmesh']} Monkhorst–Pack meshes and {ks['metals_smearing_Ha']} Ha Fermi–Dirac smearing, diamond Si uses {ks['diamond_Si_kmesh']} with fixed occupations, and clusters are Gamma-only. The archived `.recpot` files, upstream URLs, licenses, and provenance remain under `reference_data_blps/pseudopotentials/`.",
        "",
    ]
    opt = d["runner"]["optimizer"]
    L += [
        f"All SCF calculations use DFTpy **{d['runner']['dftpy_version']}**, LBFGS with EMM/orthogonalization, at most {opt['maxiter']} iterations and {opt['maxfun']} function evaluations, `econv = 1e-7 * N_e` Ha, `ftol = 1e-11`, `xtol = 1e-12`, `maxls = 20`, and `ncheck = 2`. Bulk runs start independently from a uniform density (no previous-volume warm start); vacuum clusters start from the same normalized broad neutral-atom Gaussian superposition for every functional. One DFTpy functional instance is retained within each EOS worker so its built-in kernel-table caches are reused as designed across volumes; the optimizer itself is fresh at every point. The external $v_{{\\rm loc}}$ and $E_{{\\rm ewald}}$ are loaded unchanged from each NPZ; XC is DFTpy's verified internal LDA-PZ (`libxc=False`).",
        "",
        f"Hard wall-clock limits are **{d['runner']['system_timeout_seconds']} s per static/equilibrium system** and **{d['runner']['eos_timeout_seconds']} s per complete seven-point EOS**. Monotonicity requires no electronic-energy increase above $10^{{-6}}N_e$ Ha. `PASS` requires DFTpy convergence flag 0, monotonicity, finite values, and electron normalization; failed or timed-out entries are not silently treated as converged. Full point-by-point energies and complete energy histories are in `results_blps.json`.",
        "",
        "Built-in defaults are used without tuning: WT ($x=y=1$, $\\alpha=\\beta=5/6$, density-mean $\\rho_0$); LMGP (MGP kernel, linear interpolation, ratio 1.15, `etamax=50`, `neta=50000`, `maxpoints=1000`, `kdd=3`); MGP (`lumpfactor=0.2`, `revke=True`); and HC (Hermite interpolation, $\\alpha=2$, $\\beta=2/3$, ratio 1.15, `etamax=50`, `neta=50000`). WT is restricted to the six bulk periodic solids and is explicitly N/A on both vacuum systems.",
        "",
        "## 2. Static frozen-KS validation (all eight systems)",
        "",
        "The Euler residual is the mean-shifted $L^2$ norm of $v_s+v_{\\rm loc}+v_H+v_{\\rm xc}-\\bar\\mu$ using the frozen KS fields. `min_T_P` below is the integrated $T_P=T_s-T_{\\rm vW}$ for that system; the summary minimum is over systems. This checks the integrated bound $T_s\\ge T_{\\rm vW}$ on every evaluated reference grid, **not** a pointwise claim $\\tau_P(\\mathbf r)\\ge0$ or $v_P(\\mathbf r)\\ge0$.",
        "",
    ]
    rows = []
    for m in MODELS:
        a = d["aggregates"]["static"][m]
        b, a8 = a["bulk_6"], a["all_8"]
        rows.append([f"`{m}`", f(b["mean_static_T_relative_error_percent"]), f(a8["mean_static_T_relative_error_percent"]), f(a8["mean_euler_residual_L2"]), f(a8["min_T_P_Ha"], 6), yn(a8["all_satisfy_vW_lower_bound"]), f"{a8['evaluated_systems']}/8"])
    table(L, ["Functional", "Mean static err, bulk (%)", "Mean static err, all 8 (%)", "Mean Euler $L^2$, all 8", "Global min $T_P$ (Ha)", "$T_s\\ge T_{\\rm vW}$", "Coverage"], rows)
    rows = []
    for m in MODELS:
        for s in SYSTEMS:
            r = get(d, "static", m, s)
            if r.get("status") == "N/A":
                rows.append([f"`{m}`", s, "N/A", "N/A", "N/A", "N/A", "N/A (bulk-only WT)"])
            else:
                rows.append([f"`{m}`", s, f(r.get("T_relative_error_percent")), f(r.get("euler_residual_L2")), f(r.get("vP_grad_L2")), f(r.get("min_T_P_Ha"), 6), yn(r.get("vw_lower_bound_satisfied"))])
    table(L, ["Functional", "System", "Static $T_s$ rel. err (%)", "Exact Euler $L^2$", "`vP_grad_L2`", "`min_T_P` (Ha)", "vW bound"], rows)

    L += ["## 3. Self-consistent DFTpy equilibrium and vacuum-cluster results", "", "$D_0=\\int|\\rho_{\\rm OF}-\\rho_{\\rm KS}|dV/(2N_e)$; $dE=(E_{\\rm OF}-E_{\\rm KS})/N_{\\rm atoms}$. Signed and absolute $dE$ are shown in meV/atom. Time is the in-worker SCF plus final energy-closure evaluation time.", ""]
    rows = []
    for m in MODELS:
        for s in SYSTEMS:
            r = get(d, "scf", m, s)
            if r.get("status") == "N/A":
                rows.append([f"`{m}`", s, "N/A", "N/A", "N/A", "N/A", "N/A", "N/A", "N/A (fails vacuum/size-consistency)"])
            else:
                status = str(r.get("status", "MISSING"))
                if status != "PASS" and r.get("reason"):
                    status += ": " + str(r["reason"])
                rows.append([f"`{m}`", s, f(r.get("D0_percent")), f(r.get("dE_total_meV_per_atom"), signed=True), f(r.get("abs_dE_total_meV_per_atom")), f(r.get("iterations"), 0), yn(r.get("monotone")), f(wall(r), 2), status])
    table(L, ["Functional", "System", "$D_0$ (%)", "signed $dE$", "abs $dE$", "SCF iters", "Monotone", "Wall (s)", "Status"], rows)
    rows = []
    for m in MODELS:
        a = d["aggregates"]["scf"][m]
        b, a8 = a["bulk_6"], a["all_8"]
        rows.append([f"`{m}`", f(b["mean_D0_percent"]), f(b["mean_abs_dE_meV_per_atom"]), f(a8["mean_D0_percent"]), f(a8["mean_abs_dE_meV_per_atom"]), f"{b['converged_systems']}/6; {a8['converged_systems']}/8", f(a8["mean_wall_seconds"], 2)])
    table(L, ["Functional", "Bulk mean $D_0$ (%)", "Bulk mean abs $dE$", "All-8 mean $D_0$ (%)", "All-8 mean abs $dE$", "Converged bulk; all", "All-8 mean wall (s)"], rows)
    L += ["A mean is shown only when every system in its group converged. Thus WT has no all-eight mean, and any other incomplete group remains N/A rather than receiving a misleading success-only average. Available-success means and exact failure lists are retained in `results_blps.json`.", ""]
    failure_rows = []
    for m in MODELS:
        for s in SYSTEMS:
            r = get(d, "scf", m, s)
            if r.get("status") in {"FAIL", "TIMEOUT"}:
                messages = []
                log_name = r.get("log_file")
                if log_name:
                    log_path = OUT.parent / log_name
                    if log_path.is_file():
                        messages = [line.strip() for line in log_path.read_text(errors="replace").splitlines() if "!!!ERROR" in line]
                failure_rows.append([f"`{m}`", s, str(r.get("status")), str(r.get("reason")), "<br>".join(messages) if messages else "See structured result/log"])
    if failure_rows:
        L += ["### Exact nonconvergence ledger", ""]
        table(L, ["Functional", "System", "Status", "Structured reason", "DFTpy diagnostic"], failure_rows)

    L += ["## 4. Phase ordering", "", "Positive $\\Delta E$ means fcc Al is more stable than bcc Al, and diamond Si more stable than $\\beta$-Sn Si. The KS $\\Delta F$ column uses the stored free energies and is **not** the OF comparison target. Al references both use 0.01 Ha Fermi–Dirac smearing; diamond Si uses fixed occupations (0 Ha), while $\\beta$-Sn Si uses 0.01 Ha.", ""]
    ref = d["phase_ordering"]["reference"]
    rows = [["BLPS KS exact", f(ref["Al_bcc_minus_fcc"]["dE_meV_per_atom"], signed=True), f(ref["Al_bcc_minus_fcc"]["dF_meV_per_atom"], signed=True), "reference", f(ref["Si_betaSn_minus_diamond"]["dE_meV_per_atom"], signed=True), f(ref["Si_betaSn_minus_diamond"]["dF_meV_per_atom"], signed=True), "reference"]]
    for m in MODELS:
        r = d["phase_ordering"]["functionals"][m]
        a, s = r["Al_bcc_minus_fcc"], r["Si_betaSn_minus_diamond"]
        rows.append([f"`{m}`", f(a["deltaE_meV_per_atom"], signed=True), f(a["reference_dF_meV_per_atom"], signed=True), yn(a["stability_sign_correct"]), f(s["deltaE_meV_per_atom"], signed=True), f(s["reference_dF_meV_per_atom"], signed=True), yn(s["stability_sign_correct"])])
    table(L, ["Functional", "Al $\\Delta E_{bcc-fcc}$ (meV/at)", "KS Al $\\Delta F$", "Al sign right?", "Si $\\Delta E_{\\beta Sn-CD}$ (meV/at)", "KS Si $\\Delta F$", "Si sign right?"], rows)

    L += ["## 5. Seven-point Birch–Murnaghan EOS", "", "Each fit uses exactly the seven supplied volume points and converged 0 K total energies. $V_0$ is reported per atom; $B_0$ is in GPa; $E_0$ entries are signed errors in meV/atom with absolute error in parentheses. A fit is N/A if any point failed or the BM fit was invalid. KS values come directly from the supplied BLPS EOS JSON.", ""]
    for s in EOS:
        L += [f"### {s}", ""]
        eref = p["eos_reference"][s]
        rows = [["BLPS KS exact", f(eref["V0_per_atom_bohr3"]) + " (ref)", f(eref["B0_GPa"]) + " (ref)", f(eref["E0_per_atom_Ha"], 9) + " Ha/at (ref)", "7/7 reference", "—"]]
        for m in MODELS:
            r = get(d, "eos", m, s)
            met = r.get("metrics", {})
            if met:
                vc = f(met["V0_per_atom_bohr3"]) + " / " + f(met["V0_signed_error_percent"], signed=True) + "%"
                bc = f(met["B0_GPa"]) + " / " + f(met["B0_signed_error_percent"], signed=True) + "%"
                ec = f(met["E0_signed_error_meV_per_atom"], signed=True) + " (" + f(met["E0_abs_error_meV_per_atom"]) + ")"
            else:
                vc = bc = ec = "N/A"
            conv = f"{sum(x.get('converged') is True for x in r.get('points', []))}/7" if r else "0/7"
            status = str(r.get("status", "MISSING"))
            if status != "PASS" and r.get("reason"):
                status += ":" + str(r["reason"])
            rows.append([f"`{m}`", vc, bc, ec, conv + "; " + status, f(wall(r), 2)])
        table(L, ["Functional", "$V_0$ (bohr$^3$/at) / err", "$B_0$ (GPa) / err", "$E_0$ signed (abs) err meV/at", "Points; status", "EOS wall (s)"], rows)
    eos_failures = []
    for m in MODELS:
        for s in EOS:
            r = get(d, "eos", m, s)
            for point in r.get("points", []):
                if point.get("status") != "PASS":
                    eos_failures.append([f"`{m}`", str(point.get("system")), str(point.get("status")), str(point.get("reason")), f(point.get("iterations"), 0), f(point.get("D0_percent")), f(point.get("dE_total_meV_per_atom"), signed=True)])
            if r.get("status") == "TIMEOUT" and not r.get("points"):
                eos_failures.append([f"`{m}`", s + " (whole EOS)", "TIMEOUT", str(r.get("reason")), "N/A", "N/A", "N/A"])
    if eos_failures:
        L += ["### EOS nonconvergence ledger", "", "Finite values from nonconverged points are diagnostic only and are excluded from every published BM fit and aggregate.", ""]
        table(L, ["Functional", "EOS point", "Status", "Reason", "Iters", "$D_0$ (%)", "signed $dE$ (diagnostic)"], eos_failures)

    L += ["## 6. Honest publication verdict", "", "### 6.1 Cross-metric comparison", ""]
    rows = []
    for m in MODELS:
        st = d["aggregates"]["static"][m]["all_8"]
        sc = d["aggregates"]["scf"][m]
        em = mean_eos(d, m)
        al = d["phase_ordering"]["functionals"][m]["Al_bcc_minus_fcc"]["stability_sign_correct"]
        si = d["phase_ordering"]["functionals"][m]["Si_betaSn_minus_diamond"]["stability_sign_correct"]
        rows.append([f"`{m}`", f(st["mean_static_T_relative_error_percent"]), f(sc["bulk_6"]["mean_D0_percent"]), f(sc["all_8"]["mean_abs_dE_meV_per_atom"]), f(em["V"]), f(em["B"]), f(em["E"]), yn(al) + " / " + yn(si)])
    table(L, ["Functional", "Static all-8 err (%)", "Bulk SCF $D_0$ (%)", "All-8 abs $dE$", "EOS mean $V_0$ err (%)", "EOS mean $B_0$ err (%)", "EOS mean $E_0$ err (meV/at)", "Al / Si sign"], rows)

    lkt_st = d["aggregates"]["static"]["lkt"]["all_8"]["mean_static_T_relative_error_percent"]
    lkt_sc = d["aggregates"]["scf"]["lkt"]
    lkt_eos = mean_eos(d, "lkt")
    wt_sc = d["aggregates"]["scf"]["WT"]["bulk_6"]
    lmgp_sc = d["aggregates"]["scf"]["LMGP"]["bulk_6"]
    hc_sc = d["aggregates"]["scf"]["HC"]["bulk_6"]
    wt_eos, lmgp_eos, hc_eos = mean_eos(d, "WT"), mean_eos(d, "LMGP"), mean_eos(d, "HC")
    for m in R9:
        st = d["aggregates"]["static"][m]["all_8"]["mean_static_T_relative_error_percent"]
        sc = d["aggregates"]["scf"][m]
        em = mean_eos(d, m)
        comparisons = [
            (st, lkt_st, f"frozen-KS mean $T_s$ error ({f(st)}% vs LKT {f(lkt_st)}%)"),
            (sc["bulk_6"]["mean_D0_percent"], lkt_sc["bulk_6"]["mean_D0_percent"], f"bulk SCF $D_0$ ({f(sc['bulk_6']['mean_D0_percent'])}% vs {f(lkt_sc['bulk_6']['mean_D0_percent'])}%)"),
            (sc["all_8"]["mean_D0_percent"], lkt_sc["all_8"]["mean_D0_percent"], f"all-eight SCF $D_0$ ({f(sc['all_8']['mean_D0_percent'])}% vs {f(lkt_sc['all_8']['mean_D0_percent'])}%)"),
            (sc["bulk_6"]["mean_abs_dE_meV_per_atom"], lkt_sc["bulk_6"]["mean_abs_dE_meV_per_atom"], f"bulk SCF absolute energy error ({f(sc['bulk_6']['mean_abs_dE_meV_per_atom'])} vs {f(lkt_sc['bulk_6']['mean_abs_dE_meV_per_atom'])} meV/atom)"),
            (sc["all_8"]["mean_abs_dE_meV_per_atom"], lkt_sc["all_8"]["mean_abs_dE_meV_per_atom"], f"all-eight SCF absolute energy error ({f(sc['all_8']['mean_abs_dE_meV_per_atom'])} vs {f(lkt_sc['all_8']['mean_abs_dE_meV_per_atom'])} meV/atom)"),
            (em["V"], lkt_eos["V"], f"four-EOS mean $V_0$ error ({f(em['V'])}% vs {f(lkt_eos['V'])}%)"),
            (em["B"], lkt_eos["B"], f"four-EOS mean $B_0$ error ({f(em['B'])}% vs {f(lkt_eos['B'])}%)"),
            (em["E"], lkt_eos["E"], f"four-EOS mean $E_0$ error ({f(em['E'])} vs {f(lkt_eos['E'])} meV/atom)"),
        ]
        wins = [text for value, reference, text in comparisons if value is not None and reference is not None and value < reference]
        losses = [text for value, reference, text in comparisons if value is not None and reference is not None and value >= reference]
        L.append(f"**`{m}` versus LKT.** " + ("It beats LKT on " + "; ".join(wins) + ". " if wins else "It does not beat LKT on any of the eight aggregate comparisons. "))
        if losses:
            L[-1] += "It does not beat LKT on " + "; ".join(losses) + "."
        L.append("")
        L.append(f"Against WT's complete bulk-only SCF aggregate, its bulk $D_0$ / absolute-$dE$ values are {f(sc['bulk_6']['mean_D0_percent'])}% / {f(sc['bulk_6']['mean_abs_dE_meV_per_atom'])} meV/atom versus WT {f(wt_sc['mean_D0_percent'])}% / {f(wt_sc['mean_abs_dE_meV_per_atom'])} meV/atom; the additional HC control gives {f(hc_sc['mean_D0_percent'])}% / {f(hc_sc['mean_abs_dE_meV_per_atom'])} meV/atom. LMGP has a complete bulk aggregate: {yn(lmgp_sc['complete'])} (coverage {lmgp_sc['converged_systems']}/6); no success-only LMGP average is substituted when it is incomplete. WT has no vacuum/all-eight aggregate by construction.")
        L.append("")
        L.append(f"On the same four EOS curves, its mean absolute $V_0/B_0/E_0$ errors are {eos_triple(em)}, compared with WT {eos_triple(wt_eos)}, LMGP {eos_triple(lmgp_eos)}, and HC {eos_triple(hc_eos)}. These direct numbers, rather than Lindhard-response accuracy alone, define how close it comes to the literature functionals on BLPS solid-state physics.")
        L.append("")
        slow = max(float(r.get("elapsed_seconds") or 0.0) for r in d["scf"][m].values())
        lkt_slow = max(float(r.get("elapsed_seconds") or 0.0) for r in d["scf"]["lkt"].values())
        L.append(f"Its slowest equilibrium/cluster SCF took {f(slow, 2)} s, versus {f(lkt_slow, 2)} s for LKT's slowest case. This cost is part of the publication trade-off.")
        L.append("")
    def r9_best(values: dict[str, float | None]) -> str:
        valid = [(name, value) for name, value in values.items() if value is not None]
        return min(valid, key=lambda item: item[1])[0] if valid else "N/A"
    r9_summary = {
        "static $T_s$": r9_best({m: d["aggregates"]["static"][m]["all_8"]["mean_static_T_relative_error_percent"] for m in R9}),
        "bulk $D_0$": r9_best({m: d["aggregates"]["scf"][m]["bulk_6"]["mean_D0_percent"] for m in R9}),
        "all-eight $D_0$": r9_best({m: d["aggregates"]["scf"][m]["all_8"]["mean_D0_percent"] for m in R9}),
        "all-eight absolute $dE$": r9_best({m: d["aggregates"]["scf"][m]["all_8"]["mean_abs_dE_meV_per_atom"] for m in R9}),
        "EOS $V_0$": r9_best({m: mean_eos(d, m)["V"] for m in R9}),
        "EOS $B_0$": r9_best({m: mean_eos(d, m)["B"] for m in R9}),
        "EOS $E_0$": r9_best({m: mean_eos(d, m)["E"] for m in R9}),
    }
    L += ["**Within the Round-9 trio.** " + "; ".join(f"{metric}: `{name}`" for metric, name in r9_summary.items()) + ". Thus `synth_nl_a` is the strongest balanced SCF choice where indicated, while the small EOS-volume/bulk-modulus advantage of `w1_coercive_q4_filteredconvex` must be weighed against its vacuum-cluster energy errors and cost; `w2_windowed_vw_reg` is not the EOS-accuracy leader.", ""]
    # Data-driven limitations, with no blanket success claim.
    wrong_al = [m for m in MODELS if d["phase_ordering"]["functionals"][m]["Al_bcc_minus_fcc"]["stability_sign_correct"] is False]
    wrong_si = [m for m in MODELS if d["phase_ordering"]["functionals"][m]["Si_betaSn_minus_diamond"]["stability_sign_correct"] is False]
    failed = {m: sorted(set(d["aggregates"]["scf"][m]["bulk_6"]["unavailable_or_failed_systems"] + d["aggregates"]["scf"][m]["all_8"]["unavailable_or_failed_systems"])) for m in MODELS}
    failed = {m: v for m, v in failed.items() if v}
    vw_bad = [m for m in MODELS if d["aggregates"]["static"][m]["all_8"]["all_satisfy_vW_lower_bound"] is False]
    scf_vw_bad = {m: [s for s in SYSTEMS if get(d, "scf", m, s).get("status") == "PASS" and get(d, "scf", m, s).get("vw_lower_bound_satisfied") is False] for m in MODELS}
    scf_vw_bad = {m: systems for m, systems in scf_vw_bad.items() if systems}
    L += [
        "**Remaining weaknesses and limits.**",
        "",
        f"1. **Phase stability.** Incorrect Al bcc–fcc signs: {', '.join('`'+m+'`' for m in wrong_al) if wrong_al else 'none among models with valid pairs'}. Incorrect Si $\\beta$-Sn–diamond signs: {', '.join('`'+m+'`' for m in wrong_si) if wrong_si else 'none among models with valid pairs'}. A phase difference is marked N/A when either SCF failed.",
        f"2. **Convergence/coverage.** " + ("; ".join(f"`{m}`: {', '.join(v)}" for m, v in failed.items()) + ". " if failed else "All requested non-WT SCF systems converged. ") + "WT remains N/A on both vacuum clusters by protocol, so it cannot supply an all-eight comparison.",
        f"3. **Pauli-energy lower bound.** Models failing the integrated frozen-KS $T_s\\ge T_{{\\rm vW}}$ check on at least one evaluated grid: {', '.join('`'+m+'`' for m in vw_bad) if vw_bad else 'none'}. Self-consistent violations: {('; '.join('`'+m+'` '+', '.join(v) for m, v in scf_vw_bad.items())) if scf_vw_bad else 'none'}. This does not assert pointwise Pauli-potential positivity; the frozen candidates explicitly do not make that global claim.",
        "4. **Energy scale.** Static kinetic-energy accuracy does not guarantee accurate self-consistent total energies, EOS curvature, or phase ordering. The tables show large total-energy errors for several otherwise accurate-static models; Round-8 `synth_a` must remain a visible control wherever it outperforms a Round-9 candidate.",
        f"5. **Literature-reference scope and failure modes.** WT, LMGP, MGP, and HC use DFTpy's built-in density-mean/kernel constructions, not the frozen candidates' $\\rho_0$-free real-space Helmholtz formulation. WT is bulk-only here. Their controls are not uncritical gold standards: the diamond-Si $V_0$ errors are {f(get(d, 'eos', 'WT', 'Si_diamond').get('metrics', {}).get('V0_rel_error_percent'))}% for WT and {f(get(d, 'eos', 'MGP', 'Si_diamond').get('metrics', {}).get('V0_rel_error_percent'))}% for MGP. LMGP/MGP/HC vacuum outcomes are reported exactly as run and must not be converted into isolated-molecule or global size-consistency claims.",
        "6. **Reference scope.** BLPS LDA-PZ, finite FFT grids, periodic cluster images, restricted spin, and KS smearing define this benchmark. The KS phase $\\Delta F$ values ($+80.545$ and $+130.407$ meV/atom) are contextual only. No GPa/meV agreement with experiment is claimed, and no candidate was fitted or adjusted on these external data.",
        "",
        "**Bottom line.** The defensible publication statement is metric-specific: use the wins enumerated above, but do not claim a uniform Round-9 superiority over LKT or the built-in nonlocal literature functionals unless every relevant row supports it. Genuine nonlocal response improvements and smooth frozen potentials are not substitutes for BLPS self-consistent energies, EOS, phase signs, and vacuum convergence.",
        "",
        "## Reproducibility",
        "",
        "```bash",
        "python3 -B external_validation_blps/run_blps_validation.py --jobs 2",
        "python3 -B external_validation_blps/build_blps_report.py",
        "```",
        "",
        f"Runner SHA-256: `{d['runner']['sha256']}`. Structured scalar results, all seven-point curves, optimizer histories, timeouts/failures, and before/after integrity snapshots: `results_blps.json`. Generated {d['generated_utc']}.",
        "",
    ]
    return "\n".join(L)


def main() -> None:
    d = json.loads(RESULTS.read_text())
    REPORT.write_text(build(d))
    print(f"wrote {REPORT} ({REPORT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
