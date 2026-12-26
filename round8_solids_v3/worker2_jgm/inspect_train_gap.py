#!/usr/bin/env python3
"""Train-only gap-coordinate diagnostics; never opens blind reference data."""
import importlib.util
import math
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from verifier.operators import grid3d_grad, grid3d_helmholtz_solve, grid3d_integrate
from verifier.schema import TF_C3

spec = importlib.util.spec_from_file_location(
    "w2cand", ROOT / "round8_solids_v3/candidates/w2_jgm_firmscreen.py"
)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

for rel in [
    "train/Al_fcc_eq.npz",
    "train/Al_bcc.npz",
    "train/Si_diamond_eq.npz",
    "train/Al4_cluster_box.npz",
]:
    with np.load(ROOT / "reference_data_lpp" / rel, allow_pickle=False) as d:
        rho = np.asarray(d["rho"], dtype=float)
        lengths = tuple(float(v) for v in np.diag(d["cell_bohr"]))
        grid = {
            "shape": rho.shape,
            "spacing": tuple(L / n for L, n in zip(lengths, rho.shape)),
            "cell": lengths,
            "periodic": bool(d["periodic"]),
            "volume_element": float(d["dV"]),
        }
        rho_p, active, safe = mod._parts(rho)
        grad_log = grid3d_grad(np.log(safe), grid)
        G2 = sum(g * g for g in grad_log)
        kF2 = mod.C_F * safe ** (2.0 / 3.0)
        S = G2 / (4.0 * kF2)
        ellg = np.where(active, 1.0 / (mod.GAP_B * kF2 + G2), 0.0)
        z = grid3d_helmholtz_solve(rho_p, ellg, grid)
        zpos = active & (z > 0.0)
        zsafe = np.where(zpos, z, 1.0)
        q = np.where(zpos, 1.0 - rho_p / zsafe, 0.0)
        h, _, _ = mod._gap_source(S, q)
        gammaD = -np.log(np.maximum(h, 1.0e-300))
        t = TF_C3 * rho_p ** (5.0 / 3.0)
        weights = rho_p * float(grid["volume_element"])
        weights /= weights.sum()
        order = np.argsort(gammaD.ravel())
        cw = np.cumsum(weights.ravel()[order])
        qs = []
        for level in [0.1, 0.5, 0.9, 0.99]:
            qs.append(float(gammaD.ravel()[order[np.searchsorted(cw, level)]]))
        print(rel)
        print("  gammaD density-weighted q10/q50/q90/q99:", qs,
              "max", float(gammaD.max()))
        print("  h density-weighted mean/min/max:", float((weights*h).sum()),
              float(h.min()), float(h.max()))
        print("  S density-weighted mean/max:", float((weights*S).sum()), float(S.max()))
        print("  q density-weighted mean/min/max:", float((weights*q).sum()),
              float(q.min()), float(q.max()))
        print("  local TF energy:", grid3d_integrate(t, grid))
