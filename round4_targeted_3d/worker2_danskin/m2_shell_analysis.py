#!/usr/bin/env python3
"""Train-only Be/Ne shell diagnostic for the collapsed TF witness."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "verifier"))
from verifier.gate1_radial_atoms import _load_reference_loader, solve_atom
from verifier.operators import radial_integrate
from verifier.schema import load_and_validate

CANDIDATE = Path(__file__).with_name("m2_danskin_tf_collapse.py")


def shell_peaks(r: np.ndarray, rho: np.ndarray) -> dict:
    n = 4.0 * np.pi * r * r * rho
    indices, _ = find_peaks(
        n, prominence=1.0e-4 * max(float(np.max(n)), 1.0e-300)
    )
    return {
        "peaks_radius_height": [[float(r[i]), float(n[i])] for i in indices],
        "integrated_density": radial_integrate(rho, r),
    }


def main() -> None:
    module, _ = load_and_validate(CANDIDATE)
    loader = _load_reference_loader("train")
    output = {"split": "train", "candidate": CANDIDATE.name, "systems": {}}
    for symbol, z, number in (("Be", 4.0, 4.0), ("Ne", 10.0, 10.0)):
        reference = loader.load_radial(symbol)
        solved = solve_atom(module, z, number)
        output["systems"][symbol] = {
            "KS_reference": shell_peaks(
                np.asarray(reference["r"]), np.asarray(reference["rho_radial"])
            ),
            "candidate": shell_peaks(solved["r"], solved["rho"]),
            "scf": {
                "converged": bool(solved["metrics"]["converged"]),
                "optimizer_success": bool(solved["metrics"]["optimizer_success"]),
                "monotone_energy": bool(solved["metrics"]["monotone_energy"]),
                "iterations": int(solved["metrics"]["iterations"]),
            },
        }
    destination = Path(__file__).with_name("m2_shell_analysis.json")
    destination.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
