#!/usr/bin/env python3
"""Train-only static gapped-envelope diagnostics; no blind data or SCF."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verifier.operators import grid3d_grad, grid3d_integrate
from verifier.schema import TF_C3

CS2 = (3.0 * np.pi**2) ** (2.0 / 3.0)
A_CROSS = np.sqrt(20.0) / 3.0
A_GEA2 = np.sqrt(80.0 / 27.0)
GAMMA = 3.0 * np.pi**2
A_L2 = 1.207147963684261

for rel in ["train/Al_fcc_eq.npz", "train/Al_bcc.npz", "train/Si_diamond_eq.npz", "train/Al4_cluster_box.npz"]:
    with np.load(ROOT / "reference_data_lpp" / rel, allow_pickle=False) as d:
        rho = np.maximum(np.asarray(d["rho"], dtype=float), 0.0)
        tref = float(d["T_s"])
        lengths = tuple(float(v) for v in np.diag(d["cell_bohr"]))
        grid = {"shape": rho.shape, "spacing": tuple(L/n for L,n in zip(lengths,rho.shape)),
                "cell": lengths, "periodic": bool(d["periodic"]), "volume_element": float(d["dV"])}
    psi = np.sqrt(rho)
    gp = grid3d_grad(psi, grid)
    g2 = sum(g*g for g in gp)
    tvw = grid3d_integrate(0.5*g2, grid)
    t = TF_C3*rho**(5.0/3.0)
    p = np.where(rho > 0.0, g2/(CS2*np.where(rho > 0.0, rho, 1.0)**(5.0/3.0)), 0.0)
    print(rel, "ref", tref, flush=True)
    variants = {
        "cross": 1.0/np.cosh(A_CROSS*np.sqrt(p)),
        "gea2": 1.0/np.cosh(A_GEA2*np.sqrt(p)),
        "cross_gap8": 1.0/(np.cosh(A_CROSS*np.sqrt(p))*(1.0+GAMMA*p*p)**0.125),
        "cross_gap4": 1.0/(np.cosh(A_CROSS*np.sqrt(p))*(1.0+GAMMA*p*p)**0.25),
        "l2": 1.0/np.cosh(A_L2*np.sqrt(p)),
        "l2_gap8": 1.0/(np.cosh(A_L2*np.sqrt(p))*(1.0+GAMMA*p*p)**0.125),
        "l2_gap4": 1.0/(np.cosh(A_L2*np.sqrt(p))*(1.0+GAMMA*p*p)**0.25),
    }
    for name,f in variants.items():
        ts = tvw + grid3d_integrate(t*f, grid)
        print("  ", name, ts, abs(ts-tref)/tref, flush=True)
