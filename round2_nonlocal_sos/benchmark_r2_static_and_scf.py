#!/usr/bin/env python3
"""Static HO benchmark and undamped projected-Newton SCF for Round-2 NTF.

Run: python3 benchmark_r2_static_and_scf.py
Writes diagnostics_r2.csv, scf_iterations_r2.csv,
      scf_grid_convergence_r2.csv, summary_r2.json, benchmark_summary_r2.md.
"""
from __future__ import annotations

import csv
import json
import platform
from math import pi, sqrt
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import simpson

from ntf_r2 import (CF, coefficient, coefficient_derivative, ho_density,
                    scf_metrics, scf_newton, static_ntf, tf_scf_density)

SR4 = {
    2: {"T": 0.9823817580566898, "error": 0.4823817580566898,
        "residual": 1.305074809553613, "min_vp": 3.620453397896036e-33,
        "TV": 3.124165734716005},
    4: {"T": 2.634361780888616, "error": 0.6343617808886162,
        "residual": 1.5206651838208036, "min_vp": 6.762340256483518e-33,
        "TV": 5.086459026493433},
    6: {"T": 5.235752210743588, "error": 0.7357522107435877,
        "residual": 1.6781399419447298, "min_vp": 1.593084224389514e-32,
        "TV": 6.735894176605906},
}

FIELDS = [
    "method", "N", "role", "exact_T", "a", "a_prime", "T_static",
    "static_abs_T_error", "static_residual_sector_L2",
    "static_residual_full_L2", "static_chain_constant",
    "static_min_vP_sector_domain", "static_min_vP_full_domain",
    "static_min_vP_full_core", "static_TV_vP_core", "scf_iterations",
    "scf_final_gradient_L2", "scf_final_gradient_inf",
    "scf_normalization_error", "scf_min_density", "scf_T",
    "scf_abs_T_error", "scf_total_energy", "scf_abs_total_energy_error",
    "scf_density_L2", "scf_mu_sector", "scf_mu_full",
    "scf_max_energy_increase", "scf_max_residual_increase",
    "counterexample_vP_at_0", "counterexample_global_inf_vP",
]


def blank_row(method, N, role):
    row = {key: "" for key in FIELDS}
    row.update(method=method, N=N, role=role)
    if isinstance(N, (int, float)):
        row["exact_T"] = N**2 / 8.0
    return row


def tf_static(N):
    x = np.linspace(-14, 14, 5601)
    rho, _, _ = ho_density(N, x)
    ttf = CF * simpson(rho**3, x=x)
    xr = np.linspace(-6, 6, 6001)
    rr, _, _ = ho_density(N, xr)
    residual = 3 * CF * rr**2 + xr**2 / 2 - (N - 1) / 2
    return ttf, sqrt(float(simpson(residual**2, x=xr)))


rows = []
static_data = {}
scf_data = {}
scf_results = {}

for N in (2, 4, 6, 8, 10):
    role = "benchmark" if N <= 6 else "held_out_static"
    s = static_ntf(N)
    static_data[str(N)] = s
    row = blank_row("NTF", N, role)
    for key in ("a", "a_prime"):
        row[key] = s["ap" if key == "a_prime" else key]
    row.update(T_static=s["T_static"], static_abs_T_error=s["abs_T_error"],
               static_residual_sector_L2=s["residual_sector_L2"],
               static_residual_full_L2=s["residual_full_L2"],
               static_chain_constant=s["chain_constant"],
               static_min_vP_sector_domain=s["min_vP_sector_domain"],
               static_min_vP_full_domain=s["min_vP_full_domain"],
               static_min_vP_full_core=s["min_vP_full_core"],
               static_TV_vP_core=s["TV_vP_core"])
    rows.append(row)

    ttf, residual = tf_static(N)
    tfrow = blank_row("TF", N, role)
    tfrow.update(T_static=ttf, static_abs_T_error=abs(ttf - N**2 / 8.0),
                 static_residual_sector_L2=residual,
                 static_residual_full_L2=residual)
    rows.append(tfrow)
    if N <= 6:
        sr = SR4[N]
        srrow = blank_row("SR4_Round1", N, role)
        srrow.update(T_static=sr["T"], static_abs_T_error=sr["error"],
                     static_residual_sector_L2=sr["residual"],
                     static_residual_full_L2=sr["residual"],
                     static_min_vP_full_core=sr["min_vp"],
                     static_TV_vP_core=sr["TV"])
        rows.append(srrow)

# Main SCF protocol and two coarser grids for a discretization check.
for N in (2, 4, 6):
    result = scf_newton(N, h=0.005, sigma=1.5)
    scf_results[N] = result
    m = scf_metrics(result)
    scf_data[str(N)] = m
    row = next(r for r in rows if r["method"] == "NTF" and r["N"] == N)
    row.update(scf_iterations=m["iterations"],
               scf_final_gradient_L2=m["final_gradient_L2"],
               scf_final_gradient_inf=m["final_gradient_inf"],
               scf_normalization_error=m["normalization_error"],
               scf_min_density=m["min_density"], scf_T=m["T_scf"],
               scf_abs_T_error=m["abs_T_error"],
               scf_total_energy=m["total_energy"],
               scf_abs_total_energy_error=m["abs_total_energy_error"],
               scf_density_L2=m["density_L2"], scf_mu_sector=m["mu_sector"],
               scf_mu_full=m["mu_full"],
               scf_max_energy_increase=m["max_energy_increase"],
               scf_max_residual_increase=m["max_residual_increase"])

    # Analytic plain-TF SCF: mu=N/2, rho=2/pi sqrt(N-x^2).
    tfrow = next(r for r in rows if r["method"] == "TF" and r["N"] == N)
    tf_rho = tf_scf_density(N, result.x)
    exact_rho, _, _ = ho_density(N, result.x)
    h = result.x[1] - result.x[0]
    tf_density_l2 = sqrt(h * float(np.sum((tf_rho - exact_rho)**2)))
    tfrow.update(scf_iterations="closed_form", scf_T=N**2 / 8.0,
                 scf_abs_T_error=0.0, scf_total_energy=N**2 / 4.0,
                 scf_abs_total_energy_error=0.0,
                 scf_density_L2=tf_density_l2, scf_mu_sector=N / 2.0,
                 scf_mu_full=N / 2.0, scf_min_density=0.0)

    # Accuracy and stability assertions for the requested benchmark.
    assert static_data[str(N)]["abs_T_error"] < abs(ttf - N**2 / 8.0)
    assert static_data[str(N)]["abs_T_error"] < SR4[N]["error"]
    assert static_data[str(N)]["residual_sector_L2"] < SR4[N]["residual"]
    assert static_data[str(N)]["min_vP_full_domain"] >= 0.0
    assert m["final_gradient_L2"] < 1e-10
    assert abs(m["normalization_error"]) < 1e-10
    assert m["max_energy_increase"] < 1e-8
    assert m["max_residual_increase"] < 1e-8
    assert m["density_L2"] < tf_density_l2

# Append explicit adversarial/sharp-curvature counterexample rows when the
# verification script has been run (it writes verification_r2.json).
verification_path = Path(__file__).resolve().parent / "verification_r2.json"
if verification_path.exists():
    vdata = json.loads(verification_path.read_text())
    adv = vdata.get("round1_adversarial")
    if adv:
        ar = blank_row("NTF", "adversarial", "round1_counterexample")
        ar["exact_T"] = ""
        ar["a"] = 1.0
        ar["static_min_vP_sector_domain"] = adv["sector_vP_at_0"]
        ar["static_min_vP_full_domain"] = "10^(%.12f)" % adv["full_vP_infimum_log10"]
        ar["static_min_vP_full_core"] = "10^(%.12f)" % adv["full_vP_at_0_log10"]
        ar["counterexample_vP_at_0"] = "10^(%.12f)" % adv["full_vP_at_0_log10"]
        ar["counterexample_global_inf_vP"] = "10^(%.12f)" % adv["full_vP_infimum_log10"]
        rows.append(ar)
    for sh in vdata.get("sharp_maximum_checks", []):
        sr = blank_row("NTF", sh["N"], "sharp_curvature_counterexample")
        sr["a"] = coefficient(float(sh["N"]))
        sr["a_prime"] = coefficient_derivative(float(sh["N"]))
        sr["static_min_vP_sector_domain"] = sh["sector_vP_at_0"]
        sr["static_min_vP_full_domain"] = sh["full_vP_infimum"]
        sr["static_min_vP_full_core"] = sh["full_vP_infimum"]
        sr["counterexample_vP_at_0"] = sh["full_vP_at_0"]
        sr["counterexample_global_inf_vP"] = sh["full_vP_infimum"]
        rows.append(sr)

with open("diagnostics_r2.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=FIELDS)
    writer.writeheader()
    writer.writerows(rows)

with open("scf_iterations_r2.csv", "w", newline="") as f:
    fields = ["N", "h"] + list(scf_results[2].history[0].keys())
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for N, result in scf_results.items():
        for entry in result.history:
            writer.writerow({"N": N, "h": 0.005, **entry})

grid_rows = []
for N in (2, 4, 6):
    for h in (0.02, 0.01, 0.005):
        result = scf_results[N] if h == 0.005 else scf_newton(N, h=h, sigma=1.5)
        m = scf_metrics(result)
        grid_rows.append({"N": N, "h": h, **m})
        assert m["final_gradient_L2"] < 1e-10
with open("scf_grid_convergence_r2.csv", "w", newline="") as f:
    fields = ["N", "h"] + [k for k in grid_rows[0] if k not in ("N", "h")]
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(grid_rows)

protocol = {
    "static_energy_grid": "[-14,14], h=0.005, Simpson",
    "static_residual_grid": "[-6,6], h=0.002, L2=sqrt(integral residual^2 dx)",
    "TV_grid": "[-4,4], h=0.002, TV=integral |d v_P/dx| dx",
    "SCF_grid": "[-12,12], interior Dirichlet grid, h=0.005",
    "SCF_initial_guess": "normalized Gaussian amplitude, sigma=1.5",
    "SCF_algorithm": "full-step projected Newton-KKT, step=1, no line search/mixing/damping",
    "SCF_tolerance": "amplitude KKT gradient L2 < 1e-10 and |int rho-N| < 1e-10",
    "SCF_density_norm": "sqrt(h*sum((rho-rho_exact)^2)) on [-12,12]",
    "TF_SCF": "closed-form semiclassical TF density, not an iterative run",
    "SR4_SCF": "not run",
}
summary = {"protocol": protocol, "static_NTF": static_data,
           "SCF_NTF": scf_data, "SR4_Round1": SR4,
           "versions": {"python": platform.python_version(),
                        "numpy": np.__version__, "scipy": scipy.__version__}}
with open("summary_r2.json", "w") as f:
    json.dump(summary, f, indent=2, sort_keys=True)

# Concise auto-generated tables used by REPORT_R2.md.
with open("benchmark_summary_r2.md", "w") as f:
    f.write("# Auto-generated NTF benchmark summary\n\n")
    f.write("## Static benchmark\n\n")
    f.write("| N | NTF T | NTF error | TF error | SR4 error | sector residual | full residual | min full vP | TV(vP) |\n")
    f.write("|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for N in (2, 4, 6):
        s, m = static_data[str(N)], tf_static(N)
        f.write("| %d | %.12f | %.12g | %.12g | %.12g | %.12g | %.12g | %.12g | %.12g |\n" %
                (N, s["T_static"], s["abs_T_error"], abs(m[0] - N**2 / 8),
                 SR4[N]["error"], s["residual_sector_L2"],
                 s["residual_full_L2"], s["min_vP_full_domain"], s["TV_vP_core"]))
    f.write("\n## Held-out static checks\n\n| N | NTF error | TF error |\n|---:|---:|---:|\n")
    for N in (8, 10):
        m = tf_static(N)
        f.write("| %d | %.12g | %.12g |\n" %
                (N, static_data[str(N)]["abs_T_error"], abs(m[0] - N**2 / 8)))
    f.write("\n## SCF (h=0.005)\n\n")
    f.write("| N | iterations | gradient L2 | T_s | kinetic error | total E | total error | density L2 | TF density L2 | max energy rise | max residual rise |\n")
    f.write("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for N in (2, 4, 6):
        m = scf_data[str(N)]
        tfrow = next(r for r in rows if r["method"] == "TF" and r["N"] == N)
        f.write("| %d | %d | %.6g | %.12f | %.12g | %.12f | %.12g | %.12g | %.12g | %.3g | %.3g |\n" %
                (N, m["iterations"], m["final_gradient_L2"], m["T_scf"],
                 m["abs_T_error"], m["total_energy"], m["abs_total_energy_error"],
                 m["density_L2"], tfrow["scf_density_L2"],
                 m["max_energy_increase"], m["max_residual_increase"]))

print("ALL STATIC AND SCF ASSERTIONS PASSED")
print(open("benchmark_summary_r2.md").read())
