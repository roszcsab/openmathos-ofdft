#!/usr/bin/env python3
"""Synthetic-only FD4 checks; no reference or blind densities are read."""
import json
from pathlib import Path

import numpy as np

from verifier.operators import radial_grad, radial_integrate
from verifier.schema import load_and_validate

ROOT = Path(__file__).resolve().parents[2]
module, _ = load_and_validate(ROOT / "round7_full_constructive/candidates/m1_damped3_algebraic.py")

n = 10
L = 2*np.pi
h = L/n
grid = {"shape": (n, n, n), "spacing": (h, h, h), "cell": (L, L, L),
        "periodic": True, "volume_element": h**3}
x = np.arange(n)*h
X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
rho = 1 + .15*np.cos(X)*np.cos(Y) + .08*np.sin(Z+Y)
eta = .3 + .1*np.cos(X) + .07*np.sin(Y+Z)
eps = 2e-4

def energy3(values):
    return module.eval_3d_grid(values, grid)[0]

fd3 = (-energy3(rho+2*eps*eta) + 8*energy3(rho+eps*eta)
       - 8*energy3(rho-eps*eta) + energy3(rho-2*eps*eta))/(12*eps)
_, vs, _, _ = module.eval_3d_grid(rho, grid)
int3 = float(np.sum(vs*eta)*h**3)

r = np.geomspace(.03, 8, 100)
rho_r = np.exp(-r)*(1+.1*np.sin(r)**2)
dr = .2*np.exp(-.7*r)*(1+.2*np.cos(r))
assert np.min(rho_r-2*eps*dr) > 0

def vw_energy(values):
    return radial_integrate(.5*radial_grad(np.sqrt(values), r)**2, r)

def pauli_energy(values):
    return module.eval_1d_radial(r, values)[0] - vw_energy(values)

fdr = (-pauli_energy(rho_r+2*eps*dr) + 8*pauli_energy(rho_r+eps*dr)
       - 8*pauli_energy(rho_r-eps*dr) + pauli_energy(rho_r-2*eps*dr))/(12*eps)
_, _, vp, _ = module.eval_1d_radial(r, rho_r)
intr = radial_integrate(vp*dr, r)
result = {
    "density_source": "synthetic_only",
    "epsilon": eps,
    "periodic_total_vs_FD4": fd3,
    "periodic_total_vs_integral": int3,
    "periodic_total_relative_error": abs(fd3-int3)/max(abs(fd3), abs(int3)),
    "radial_Pauli_FD4": fdr,
    "radial_Pauli_integral": intr,
    "radial_Pauli_relative_error": abs(fdr-intr)/max(abs(fdr), abs(intr)),
}
assert result["periodic_total_relative_error"] < 1e-10
assert result["radial_Pauli_relative_error"] < 1e-10
Path(__file__).with_name("adjoint_check.json").write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps(result, indent=2))
