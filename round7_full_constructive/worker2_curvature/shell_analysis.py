#!/usr/bin/env python3
"""Train-only Be/Ne radial-shell maxima; not a verifier evaluation."""
from __future__ import annotations
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "verifier"))
from verifier.gate1_radial_atoms import solve_atom


def load(name):
    path = ROOT / "round7_full_constructive/candidates" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def peaks(r, rho):
    y = 4.0 * np.pi * r * r * rho
    interior = np.arange(r.size)[8:-8]
    ii, props = find_peaks(y[8:-8], prominence=1.0e-6 * float(np.max(y[8:-8])))
    ii = ii + 8
    return [
        {"r_Bohr": float(r[i]), "four_pi_r2_rho": float(y[i]),
         "prominence": float(props["prominences"][j])}
        for j, i in enumerate(ii[:50])
    ]


def main():
    out = {"scope": "train Be/Ne only; 300-point SCF from the same standardized radial solver",
           "peak_rule": "interior [8:-8], prominence >= 1e-6*interior max",
           "reference": {}, "candidates": {}}
    for atom, Z in (("Be", 4), ("Ne", 10)):
        d = np.load(ROOT / f"reference_data/train/gate1_{atom}.npz")
        out["reference"][atom] = peaks(d["r"], d["rho"])
    for name in ("m2_qcurv_filtered_tf", "m2_longscreen_quartic_filtered_tf"):
        mod = load(name)
        out["candidates"][name] = {}
        for atom, Z, N in (("Be", 4, 4), ("Ne", 10, 10)):
            result = solve_atom(mod, Z, N)
            out["candidates"][name][atom] = {
                "converged": result["metrics"]["converged"],
                "iterations": result["metrics"]["iterations"],
                "peaks": peaks(result["r"], result["rho"]),
            }
            print(name, atom, out["candidates"][name][atom])
    path = Path(__file__).with_name("shell_analysis.json")
    path.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
