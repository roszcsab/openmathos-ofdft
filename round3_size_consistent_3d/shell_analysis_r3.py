#!/usr/bin/env python3
"""Train-only radial shell diagnostic: n(r)=4*pi*r^2*rho_SCF(r) on Be and Ne."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verifier"))
from schema import load_and_validate
import gate1_radial_atoms as g1

candidates = {
    "tf_vw9_baseline": ROOT / "verifier/controls/tf_vw9.py",
    "m2_y_b025m7": ROOT / "round3_size_consistent_3d/candidates/m2_y_b025m7.py",
    "m8_boundary_gea2": ROOT / "round3_size_consistent_3d/candidates/m8_boundary_gea2.py",
}
train_loader = g1._load_reference_loader("train")
out = {}

def peaks_and_inflections(r, rho):
    n = 4.0 * np.pi * r * r * rho
    # local maxima (positive height)
    pk, props = find_peaks(n, prominence=1e-4 * max(float(np.max(n)), 1e-300))
    peak_list = [[float(r[i]), float(n[i])] for i in pk]
    # inflections of n via second derivative sign changes on a broad interior range
    dn = np.gradient(n, r)
    d2 = np.gradient(dn, r)
    mask = (r > 0.03) & (r < 3.0)
    idx = np.where(mask[:-1] & mask[1:])[0]
    infl = []
    for i in idx:
        if d2[i] * d2[i+1] < 0:
            infl.append(float(r[i]))
    return n, peak_list, infl

for sym, Z, N in [("Be", 4, 4), ("Ne", 10, 10)]:
    ref = train_loader.load_radial(sym)
    n_ref, pk_ref, inf_ref = peaks_and_inflections(np.asarray(ref["r"]), np.asarray(ref["rho_radial"]))
    out[sym] = {"KS_reference": {"peaks_radius_height": pk_ref, "inflections_Bohr": inf_ref}}
    for name, path in candidates.items():
        mod, _ = load_and_validate(path)
        solved = g1.solve_atom(mod, float(Z), float(N))
        n_c, pk_c, inf_c = peaks_and_inflections(solved["r"], solved["rho"])
        out[sym][name] = {
            "peaks_radius_height": pk_c,
            "inflections_Bohr": inf_c,
            "iterations": solved["metrics"]["iterations"],
            "converged": solved["metrics"]["converged"],
        }

path = Path(__file__).with_name("shell_analysis_r3.json")
path.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
