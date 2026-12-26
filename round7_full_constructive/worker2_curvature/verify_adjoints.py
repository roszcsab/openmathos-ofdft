#!/usr/bin/env python3
"""Independent radial FD4 and train effective-vW diagnostics for worker 2."""
from __future__ import annotations
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from verifier.operators import (
    radial_grad,
    radial_helmholtz_grad_dot,
    radial_helmholtz_solve,
    radial_integrate,
)

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).with_name("adjoint_checks.json")


def load(name):
    path = ROOT / "round7_full_constructive/candidates" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fd4(mod, r, rho, eta, eps=2.0e-5):
    def energy(scale):
        return mod.eval_1d_radial(r, rho + scale * eta)[0]
    fd = (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)
    _, vs, _, _ = mod.eval_1d_radial(r, rho)
    exact = radial_integrate(vs * eta, r)
    return {
        "epsilon": eps,
        "directional_FD4": fd,
        "integral_vs_eta": exact,
        "absolute_error": abs(fd - exact),
        "relative_error": abs(fd - exact) / max(abs(fd), abs(exact), 1e-300),
    }


def cw_values(mod, name, r, rho):
    psi = np.sqrt(rho)
    gp = radial_grad(psi, r)
    solve = lambda x, ell: radial_helmholtz_solve(x, ell, r)
    gd = lambda x, y: radial_helmholtz_grad_dot(x, y, r)
    if name == "m2_qcurv_filtered_tf":
        gu = radial_grad(np.log(np.maximum(rho, 1e-300)), r)
        rp, active, compute, rs, ps, w, t, at, ell = mod._fields(rho, gp * gp, gu * gu)
        _, cw, _, _, _, _, _ = mod._adjoint(rp, active, compute, rs, w, t, at, ell, solve, gd)
    else:
        rp, active, compute, rs, ps, w, t, ts, z0, ell = mod._fields(rho, gp * gp)
        _, cw, _, _, _ = mod._adjoint(rp, compute, rs, w, t, ts, z0, ell, solve, gd)
    interior = cw[(r > 0.02) & (r < 12.0)]
    return {"min_Cw": float(np.min(interior)), "max_Cw": float(np.max(interior)),
            "strictly_positive": bool(np.min(interior) > 0.0)}


def main():
    r = np.geomspace(0.01, 25.0, 300)
    x = np.log(r / 0.01)
    rho = np.exp(-0.09 * r) * (1.0 + 0.15 * np.sin(0.35 * x) ** 2 + 0.08 * np.cos(0.21 * x) ** 2)
    eta = np.exp(-0.08 * r) * (0.3 + 0.1 * np.sin(0.27 * x) + 0.05 * np.cos(0.41 * x))
    result = {"scope": "synthetic radial FD4; train-only static Cw", "candidates": {}}
    for name in ("m2_qcurv_filtered_tf", "m2_longscreen_quartic_filtered_tf"):
        mod = load(name)
        entry = {"FD4": fd4(mod, r, rho, eta), "train_Cw": {}}
        for atom in ("He", "Be", "Ne"):
            d = np.load(ROOT / f"reference_data/train/gate1_{atom}.npz")
            entry["train_Cw"][atom] = cw_values(mod, name, d["r"], d["rho"])
        result["candidates"][name] = entry
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
