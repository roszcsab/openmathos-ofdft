#!/usr/bin/env python3
"""Reproducible Round-4 worker-1 adjoint, report, and train-shell checks."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = next(p for p in Path(__file__).resolve().parents
            if (p / "verifier" / "operators.py").is_file())
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "verifier"))
import gate1_radial_atoms as gate1  # noqa: E402
from schema import load_and_validate  # noqa: E402
from verifier.operators import radial_integrate  # noqa: E402

NAMES = ("m1_logradial", "m1_softswitch", "m1_gea2_quartic")


def radial_adjoint(module) -> dict[str, float]:
    r = np.geomspace(0.02, 8.0, 180)
    rho = 0.4 * np.exp(-0.5 * r) * (1.0 + 0.1 * np.sin(r) + 0.05 * np.cos(2.0 * r))
    eta = 0.2 + 0.07 * np.cos(0.7 * r) + 0.03 * np.exp(-r)
    # 5.5e-5 balances FD4 truncation and roundoff for this smooth train-free
    # test; it gives both absolute and relative errors below 1e-10 for all three.
    eps = 5.5e-5

    def energy(a):
        return float(module.eval_1d_radial(r, rho + a * eta)[0])

    _, vs, _ = module.eval_1d_radial(r, rho)
    fd = (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)
    exact = radial_integrate(vs * eta, r)
    return {"fd4": float(fd), "adjoint_integral": float(exact),
            "absolute_error": float(abs(fd - exact)),
            "relative_error": float(abs(fd - exact) / max(abs(fd), abs(exact), 1e-300))}


def peaks(r, rho):
    n = 4 * np.pi * r * r * rho
    ids, props = find_peaks(n, prominence=1e-8 * float(np.max(n)))
    return [{"r": float(r[i]), "n": float(n[i]), "prominence": float(p)}
            for i, p in zip(ids, props["prominences"])]


def report_summary(name):
    d = json.loads((ROOT / f"runs/round4/{name}_report.json").read_text())
    checks = {c["name"]: c for c in d["gates"]["gate0"]["checks"]}
    g1, g2 = d["gates"]["gate1"], d["gates"]["gate2"]
    return {
        "overall": d["status"], "operator_import": d["operator_import_check"]["status"],
        "structural_sha256": d["symbolic"]["structural_sha256"],
        "empirical_parameters": d["metadata"]["empirical_parameters"],
        "gate0": {
            "status": d["gates"]["gate0"]["status"],
            "scaling_max_rel": checks["coordinate_scaling"]["max_relative_error"],
            "size_abs": checks["size_consistency"]["absolute_error"],
            "derivative_rel": checks["functional_derivative"]["relative_error"],
            "ueg_energy_max_rel": checks["ueg_thomas_fermi_limit"]["max_energy_relative_error"],
            "ueg_potential_max_rel": checks["ueg_thomas_fermi_limit"]["max_potential_relative_error"],
            "adversarial_inf_vP": checks["adversarial_positivity"]["global_inf_vP_sampled"],
        },
        "gate1": {"status": g1["status"], "blind_aggregate": g1["blind"], "train": g1["train"]["systems"]},
        "gate2": {"status": g2["status"], "train": g2["train"], "blind": g2["blind"]},
    }


def main():
    out = {"adjoint_synthetic_nonzero_mean": {}, "train_shells": {}, "machine_summaries": {}}
    for name in NAMES:
        path = ROOT / f"round4_targeted_3d/candidates/{name}.py"
        module, _ = load_and_validate(path)
        adj = radial_adjoint(module)
        out["adjoint_synthetic_nonzero_mean"][name] = adj
        print("ADJOINT", name, json.dumps(adj))
        out["machine_summaries"][name] = report_summary(name)
        out["train_shells"][name] = {}
        for sym, Z, N in gate1.TRAIN_SYSTEMS[1:]:  # Be and Ne only; never blind densities.
            solved = gate1.solve_atom(module, Z, N)
            p = peaks(solved["r"], solved["rho"])
            out["train_shells"][name][sym] = {"peaks": p, "scf": solved["metrics"]}
            print("SHELLS", name, sym, json.dumps(p))
    loader = gate1._load_reference_loader("train")
    out["train_reference_shells"] = {}
    for sym, _, _ in gate1.TRAIN_SYSTEMS[1:]:
        ref = loader.load_radial(sym)
        out["train_reference_shells"][sym] = peaks(ref["r"], ref["rho_radial"])
        print("REFERENCE_SHELLS", sym, json.dumps(out["train_reference_shells"][sym]))
    Path(__file__).with_name("worker1_verification.json").write_text(
        json.dumps(out, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
