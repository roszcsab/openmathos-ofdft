#!/usr/bin/env python3
"""Train-only Be/Ne radial SCF shell diagnostic for Worker 5."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "verifier"))
sys.path.insert(0, str(ROOT))
from verifier.schema import load_and_validate
from verifier import gate1_radial_atoms as g1
from verifier.operators import radial_grad

CANDIDATES = {
    "m5_ratio_erfc": ROOT / "round7_full_constructive/candidates/m5_ratio_erfc.py",
    "m5_ratio_critical": ROOT / "round7_full_constructive/candidates/m5_ratio_critical.py",
}


def diagnose(r, rho):
    radial_number = 4.0 * np.pi * r * r * rho
    peaks, _ = find_peaks(
        radial_number,
        prominence=1.0e-4 * max(float(np.max(radial_number)), 1.0e-300),
    )
    d1 = radial_grad(radial_number, r)
    d2 = radial_grad(d1, r)
    mask = (r > 0.03) & (r < 3.0)
    inflections = []
    for i in range(len(r) - 1):
        if mask[i] and mask[i + 1] and d2[i] * d2[i + 1] < 0.0:
            inflections.append(float(r[i]))
    return {
        "peaks_radius_height": [
            [float(r[i]), float(radial_number[i])] for i in peaks
        ],
        "inflections_Bohr": inflections,
    }


train_loader = g1._load_reference_loader("train")
out = {}
for symbol, z, n in [("Be", 4.0, 4.0), ("Ne", 10.0, 10.0)]:
    ref = train_loader.load_radial(symbol)
    out[symbol] = {
        "KS_reference": diagnose(
            np.asarray(ref["r"]), np.asarray(ref["rho_radial"])
        )
    }
    for name, path in CANDIDATES.items():
        module, _ = load_and_validate(path)
        solved = g1.solve_atom(module, z, n)
        entry = diagnose(solved["r"], solved["rho"])
        entry.update(
            iterations=solved["metrics"]["iterations"],
            converged=solved["metrics"]["converged"],
            gradient_inf=solved["metrics"]["gradient_inf"],
        )
        out[symbol][name] = entry

path = Path(__file__).with_name("shell_analysis.json")
path.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
