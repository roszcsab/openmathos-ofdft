#!/usr/bin/env python3
"""Independent smooth radial and train-grid directional adjoint checks."""
import importlib.util
import json
import math
from pathlib import Path

import numpy as np

from verifier.lpp_common import load_lpp_npz
from verifier.operators import grid3d_integrate, radial_integrate

ROOT = Path(__file__).resolve().parents[2]
CANDIDATES = [
    "w5_hc_positive2sq",
    "w5_hc_purekf2sq",
    "w5_hc_purekf2",
    "w5_hc_floor2sq",
]


def load(name):
    path = ROOT / "round8_solids_v3" / "candidates" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"check_{name}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fd4(energy, eps):
    return (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)


def record(fd, integral):
    return {
        "directional_derivative_FD4": float(fd),
        "integral_vs_eta": float(integral),
        "absolute_error": float(abs(fd - integral)),
        "relative_error": float(abs(fd - integral) / max(abs(fd), abs(integral), 1e-30)),
    }


def radial_check(module):
    r = np.geomspace(0.01, 25.0, 300)
    rho = 1.0 + 0.5 * np.exp(-0.5 * r * r) + 0.1 * np.exp(-r)
    eta = 0.2 + 0.07 * np.exp(-0.2 * r * r) + 0.03 * np.sin(0.4 * r)
    eps = 2e-4
    _, vs, _, _ = module.eval_1d_radial(r, rho)
    integral = radial_integrate(vs * eta, r)
    fd = fd4(lambda s: module.eval_1d_radial(r, rho + s * eta)[0], eps)
    return record(fd, integral)


def grid_check(module, rel_path):
    data = load_lpp_npz(rel_path)
    rho = data["rho"]
    grid = data["grid"]
    shape = grid["shape"]
    axes = [2 * math.pi * np.arange(n) / n for n in shape]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    scale = float(np.mean(rho))
    eta = scale * (0.3 + 0.1 * np.cos(X) + 0.05 * np.sin(Y + Z))
    eps = 2e-4
    _, vs, _, _ = module.eval_3d_grid(rho, grid)
    integral = grid3d_integrate(vs * eta, grid)
    fd = fd4(lambda s: module.eval_3d_grid(rho + s * eta, grid)[0], eps)
    return record(fd, integral)


def main():
    out = {"scope": "synthetic radial and train-only smooth directional checks", "candidates": {}}
    for name in CANDIDATES:
        module = load(name)
        entry = {"radial": radial_check(module), "train_grids": {}}
        for system, rel in [("Al_fcc", "train/Al_fcc_eq.npz"), ("Si_diamond", "train/Si_diamond_eq.npz")]:
            entry["train_grids"][system] = grid_check(module, rel)
        out["candidates"][name] = entry
        print(name, json.dumps(entry), flush=True)
    path = ROOT / "round8_solids_v3" / "worker5_wsc" / "adjoint_checks.json"
    path.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
