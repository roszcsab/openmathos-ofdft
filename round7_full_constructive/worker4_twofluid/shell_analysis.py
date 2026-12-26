#!/usr/bin/env python3
"""Train-only Be/Ne radial shell diagnostics for retained m4 candidates."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "verifier"))
import gate1_radial_atoms as gate1


def load_candidate(path):
    spec = importlib.util.spec_from_file_location("candidate_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def peaks(r, rho):
    n = 4.0 * np.pi * r * r * rho
    ids, props = find_peaks(n, prominence=1.0e-6 * max(float(np.max(n)), 1.0e-300))
    out = []
    for j, i in enumerate(ids):
        out.append({
            "r": float(r[i]),
            "height": float(n[i]),
            "prominence": float(props["prominences"][j]),
            "prominence_over_main": float(props["prominences"][j] / max(np.max(n), 1.0e-300)),
        })
    return out


def main():
    loader = gate1._load_reference_loader("train")
    output = {"split": "train_only", "systems": ["Be", "Ne"], "candidates": {}}
    for filename in ["m4_twofluid_lindhard.py", "m4_twofluid_curvature.py"]:
        module = load_candidate(HERE / filename)
        entry = {"candidate": filename, "systems": {}}
        for sym, z, n_elec in [("Be", 4, 4), ("Ne", 10, 10)]:
            solved = gate1.solve_atom(module, z, n_elec)
            ref = loader.load_radial(sym)
            entry["systems"][sym] = {
                "scf_converged": solved["metrics"]["converged"],
                "iterations": solved["metrics"]["iterations"],
                "gradient_scaled_inf": solved["metrics"]["gradient_scaled_inf"],
                "T_s_scf": solved["metrics"]["T_s"],
                "T_P_scf": solved["metrics"]["T_P"],
                "vP_total_variation": solved["metrics"]["vP_total_variation"],
                "scf_peaks": peaks(solved["r"], solved["rho"]),
                "reference_peaks": peaks(ref["r"], ref["rho_radial"]),
                "interpretation": "UNCONVERGED_SCF_DIAGNOSTIC" if not solved["metrics"]["converged"] else "CONVERGED_SCF_DIAGNOSTIC",
            }
        output["candidates"][module.METADATA["name"]] = entry
    (HERE / "shell_analysis.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
