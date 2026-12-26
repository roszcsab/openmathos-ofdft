#!/usr/bin/env python3
"""Train-uniform Al_fcc response scan, including the spectral Nyquist mode."""
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from verifier.lpp_common import load_lpp_npz

ROOT = Path(__file__).resolve().parents[2]
NAMES = ["w5_hc_symmetric", "w5_hc_positive2sq", "w5_hc_floor2sq"]


def load(name):
    path = ROOT / "round8_solids_v3" / "worker5_wsc" / "prototypes" / f"{name}.py"
    if not path.exists():
        path = ROOT / "round8_solids_v3" / "candidates" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"mode_{name}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    data = load_lpp_npz("train/Al_fcc_eq.npz")
    grid = data["grid"]
    n = grid["shape"][0]
    length = grid["cell"][0]
    h = grid["spacing"][0]
    dv = grid["volume_element"]
    rho0 = data["N_elec"] / data["volume_bohr3"]
    kf = (3 * math.pi**2 * rho0) ** (1 / 3)
    ktf = math.pi**2 / kf
    x = np.arange(n) * h
    out = {"system": "Al_fcc train uniform initial guess", "rho0": rho0, "candidates": {}}
    for name in NAMES:
        module = load(name)
        rows = []
        for mode in range(1, n // 2 + 1):
            q = 2 * math.pi * mode / length
            cos = np.broadcast_to(np.cos(q * x)[:, None, None], grid["shape"])
            eps = 1e-4 * rho0
            _, vp, _, _ = module.eval_3d_grid(rho0 + eps * cos, grid)
            _, vm, _, _ = module.eval_3d_grid(rho0 - eps * cos, grid)
            ks = np.sum((vp - vm) * cos) * dv / (eps * length**3)
            rows.append({"mode": mode, "eta": q / (2 * kf), "Ks_over_TF": ks / ktf})
        out["candidates"][name] = {
            "min_Ks_over_TF": min(r["Ks_over_TF"] for r in rows),
            "nyquist_Ks_over_TF": rows[-1]["Ks_over_TF"],
            "modes": rows,
        }
        print(name, out["candidates"][name]["min_Ks_over_TF"], rows[-1], flush=True)
    (ROOT / "round8_solids_v3" / "worker5_wsc" / "mode_stability.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
