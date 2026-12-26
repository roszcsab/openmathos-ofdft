#!/usr/bin/env python3
"""Train-only static mechanism diagnostics; no blind files and no SCF."""
import importlib.util
import sys
import time
from pathlib import Path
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

systems = sys.argv[1:] or ["train/Al_fcc_eq.npz", "train/Al_bcc.npz", "train/Si_diamond_eq.npz"]
for rel in systems:
    with np.load(ROOT / "reference_data_lpp" / rel, allow_pickle=False) as d:
        rho = np.asarray(d["rho"], dtype=float)
        tref = float(d["T_s"])
        lengths = tuple(float(v) for v in np.diag(d["cell_bohr"]))
        grid = {"shape": rho.shape,
                "spacing": tuple(L / n for L, n in zip(lengths, rho.shape)),
                "cell": lengths, "periodic": bool(d["periodic"]),
                "volume_element": float(d["dV"])}
    rho_p, active, safe = mod._parts(rho)
    gl = grid3d_grad(np.log(safe), grid)
    G2 = sum(g * g for g in gl)
    kF2 = mod.C_F * safe ** (2.0 / 3.0)
    S = G2 / (4.0 * kF2)
    ellg = np.where(active, 1.0 / (mod.GAP_B * kF2 + G2), 0.0)
    z = grid3d_helmholtz_solve(rho_p, ellg, grid)
    zpos = active & (z > 0.0)
    zsafe = np.where(zpos, z, 1.0)
    q = np.where(zpos, 1.0 - rho_p / zsafe, 0.0)
    h_exp, _, _ = mod._gap_source(S, q)
    gammaD = -np.log(np.maximum(h_exp, 1.0e-300))
    gp = grid3d_grad(np.sqrt(rho_p), grid)
    tvw = grid3d_integrate(0.5 * sum(g * g for g in gp), grid)
    print(rel, "T_vW", tvw, "T_ref", tref, flush=True)
    for env in ["none", "q4", "eighth"]:
        if env == "none":
            h = np.ones_like(rho_p)
        elif env == "q4":
            h = (1.0 + gammaD) ** (-0.25)
        else:
            h = (1.0 + gammaD) ** (-0.125)
        source = rho_p * h
        for denkind in ["old", "firm"]:
            es = []
            t0 = time.monotonic()
            for a in [mod.A1, mod.A2]:
                if denkind == "old":
                    den = a * (kF2 + mod.BETA * G2 * (1.0 + S))
                else:
                    den = a * (kF2 + mod.BETA * G2 / (1.0 + S))
                ell2 = np.where(active, 1.0 / den, 0.0)
                u = grid3d_helmholtz_solve(source, ell2, grid, tol=1.0e-13, maxiter=3000)
                es.append(TF_C3 * grid3d_integrate(np.maximum(u, 0.0) ** (5.0/3.0), grid))
            ts = tvw + 2.0 * es[0] - es[1]
            print("  ", env, denkind, "T_s", ts, "rel", abs(ts-tref)/tref,
                  "seconds", time.monotonic()-t0, flush=True)
