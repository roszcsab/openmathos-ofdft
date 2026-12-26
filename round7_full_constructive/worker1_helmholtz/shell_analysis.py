#!/usr/bin/env python3
"""Train-only converged Be/Ne shell analysis for m1_damped3_algebraic."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from verifier.gate1_radial_atoms import solve_atom
from verifier.operators import radial_grad
from verifier.schema import load_and_validate

ROOT = Path(__file__).resolve().parents[2]
CANDIDATE = ROOT / "round7_full_constructive/candidates/m1_damped3_algebraic.py"
REPORT = ROOT / "runs/round7/m1_damped3_algebraic_report.json"


def train_loader():
    path = ROOT / "reference_data/train/load_reference.py"
    spec = importlib.util.spec_from_file_location("worker1_train_reference", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def structure(r, rho):
    n = 4.0 * np.pi * r * r * rho
    peaks, props = find_peaks(n, prominence=1.0e-4 * float(np.max(n)))
    second = radial_grad(radial_grad(n, r), r)
    domain = (r > 0.03) & (r < 3.0)
    sign_changes = np.flatnonzero(domain[:-1] & domain[1:] & (second[:-1] * second[1:] < 0.0))
    return {
        "peak_count": int(peaks.size),
        "peak_r": [float(r[i]) for i in peaks],
        "peak_heights": [float(n[i]) for i in peaks],
        "peak_prominences": [float(x) for x in props["prominences"]],
        "inflection_r": [float(0.5 * (r[i] + r[i + 1])) for i in sign_changes],
    }


def main():
    module, info = load_and_validate(CANDIDATE)
    refs = train_loader()
    output = {
        "candidate": str(CANDIDATE.relative_to(ROOT)),
        "structural_sha256": info["symbolic"]["structural_sha256"],
        "machine_report": str(REPORT.relative_to(ROOT)),
        "split": "train_only",
        "systems": {},
    }
    for atom, Z, N in [("Be", 4.0, 4.0), ("Ne", 10.0, 10.0)]:
        solved = solve_atom(module, Z, N)
        if not solved["metrics"]["converged"]:
            raise RuntimeError(f"{atom} did not converge; refusing to label its profile physical")
        candidate_structure = structure(solved["r"], solved["rho"])
        ref = refs.load_radial(atom)
        reference_structure = structure(ref["r"], ref["rho_radial"])
        output["systems"][atom] = {
            "scf_converged": True,
            "iterations": solved["metrics"]["iterations"],
            "monotone_energy": solved["metrics"]["monotone_energy"],
            "candidate": candidate_structure,
            "KS_reference": reference_structure,
        }
    path = Path(__file__).with_name("m1_shell_analysis.json")
    path.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
