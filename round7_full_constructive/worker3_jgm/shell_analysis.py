#!/usr/bin/env python3
"""Train-only Be/Ne radial shell diagnostics for the two best worker-3 KEDFs."""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "verifier"))
sys.path.insert(0, str(ROOT))
from gate1_radial_atoms import solve_atom  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "train_reference_loader", ROOT / "reference_data" / "train" / "load_reference.py"
)
refs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(refs)


def load_candidate(stem: str):
    path = HERE / f"{stem}.py"
    spec = importlib.util.spec_from_file_location(stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def peaks(r: np.ndarray, rho: np.ndarray) -> list[dict[str, float]]:
    y = 4.0 * np.pi * r * r * rho
    indices, props = find_peaks(y, prominence=1.0e-4 * float(np.max(y)))
    return [
        {"r_Bohr": float(r[i]), "height_4pi_r2_rho": float(y[i]),
         "prominence": float(props["prominences"][j])}
        for j, i in enumerate(indices)
    ]


out = {"scope": "train Be/Ne only", "candidates": {}}
for atom, Z, N in (("Be", 4.0, 4.0), ("Ne", 10.0, 10.0)):
    ref = refs.load_radial(atom)
    out.setdefault("reference", {})[atom] = peaks(ref["r"], ref["rho_radial"])

for stem in ("worker3_jgm_q4", "worker3_jgm_odds8"):
    module = load_candidate(stem)
    entry = {}
    for atom, Z, N in (("Be", 4.0, 4.0), ("Ne", 10.0, 10.0)):
        solved = solve_atom(module, Z, N)
        metrics = solved["metrics"]
        entry[atom] = {
            "converged": bool(metrics["converged"]),
            "iterations": int(metrics["iterations"]),
            "peaks": peaks(solved["r"], solved["rho"]),
            "T_s": float(metrics["T_s"]),
            "T_P": float(metrics["T_P"]),
        }
        print(stem, atom, entry[atom], flush=True)
    out["candidates"][stem] = entry

path = HERE / "shell_analysis.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(path)
