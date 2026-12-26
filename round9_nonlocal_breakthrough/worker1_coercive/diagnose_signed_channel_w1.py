#!/usr/bin/env python3
"""Train-only signed-channel diagnostics; no SCF and no blind data access."""
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "verifier"))
from verifier.lpp_common import TRAIN_EQ_SYSTEMS, load_lpp_npz
from verifier.operators import grid3d_grad, grid3d_helmholtz_solve, grid3d_integrate

path = ROOT / "round9_nonlocal_breakthrough/candidates/w1_coercive_ratio_floor.py"
spec = importlib.util.spec_from_file_location("w1diag", path)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def fields(rho, grid):
    rho = np.maximum(rho, 0.0)
    active = rho > 0.0
    safe = np.where(active, rho, 1.0)
    gl = grid3d_grad(np.log(safe), grid)
    G = sum(g * g for g in gl)
    kf2 = m.C_KF2 * safe ** (2.0 / 3.0)
    us = []
    for a in (m.A1, m.A2):
        ell = np.where(active, 1.0 / (a * (kf2 + m.BETA * G)), 0.0)
        us.append(np.maximum(grid3d_helmholtz_solve(rho, ell, grid, tol=1.0e-13, maxiter=3000), 0.0))
    u1, u2 = us
    signed = m.TF_C3 * (2.0 * u1 ** (5.0 / 3.0) - u2 ** (5.0 / 3.0))
    ratio = np.where(active & (u1 > 0.0), u2 / np.where(u1 > 0.0, u1, 1.0), 0.0)
    return {
        "minimum_density": float(np.min(rho)),
        "min_signed_eA_over_CTF": float(np.min(signed / m.TF_C3)),
        "negative_points": int(np.sum(signed < 0.0)),
        "negative_eA_integral_Ha": float(grid3d_integrate(np.minimum(signed, 0.0), grid)),
        "max_u2_over_u1": float(np.max(ratio)),
        "negativity_threshold_u2_over_u1": 2.0 ** (3.0 / 5.0),
    }


out = {"train_reference": {}, "Al_fcc_positive_periodic_cosine_perturbations": [], "Al_fcc_positive_periodic_gaussian_perturbations": []}
for name, rel in TRAIN_EQ_SYSTEMS:
    data = load_lpp_npz(rel)
    out["train_reference"][name] = fields(data["rho"], data["grid"])

rel = dict(TRAIN_EQ_SYSTEMS)["Al_fcc"]
data = load_lpp_npz(rel)
grid = data["grid"]
shape = grid["shape"]
cell = grid["cell"]
axes = [2.0 * math.pi * np.arange(n) / n for n in shape]
X, Y, Z = np.meshgrid(*axes, indexing="ij")
mode = np.cos(X) * np.cos(Y) * np.cos(Z)
reference_mean = float(np.mean(data["rho"]))
for amplitude in (0.50, 0.90, 0.98):
    rho = reference_mean * (1.0 + amplitude * mode)
    item = {"amplitude": amplitude, **fields(rho, grid)}
    out["Al_fcc_positive_periodic_cosine_perturbations"].append(item)

# A sharper positive periodic crystal perturbation exposes the low-density
# interstitial/tail channel that a single smooth cosine does not reach.
coords = [np.arange(n) * (L / n) for n, L in zip(shape, cell)]
Xb, Yb, Zb = np.meshgrid(*coords, indexing="ij")
centre = tuple(L / 2.0 for L in cell)
for sigma in (1.5, 1.0):
    background = 1.0e-8
    r2 = np.zeros(shape)
    for A, L, c in ((Xb, cell[0], centre[0]), (Yb, cell[1], centre[1]), (Zb, cell[2], centre[2])):
        delta = (A - c + L / 2.0) % L - L / 2.0
        r2 += delta * delta
    rho = background + np.exp(-0.5 * r2 / (sigma * sigma))
    rho *= reference_mean / float(np.mean(rho))
    out["Al_fcc_positive_periodic_gaussian_perturbations"].append({
        "sigma_Bohr": sigma, "background_before_normalization": background,
        "renormalized_to_reference_mean": True, **fields(rho, grid)
    })

path = ROOT / "round9_nonlocal_breakthrough/worker1_coercive/signed_channel_diagnostic_w1.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
