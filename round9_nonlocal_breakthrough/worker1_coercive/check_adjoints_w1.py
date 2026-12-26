#!/usr/bin/env python3
"""Independent finite-contrast periodic and radial adjoint checks (no gate calls)."""
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verifier.operators import radial_integrate

CANDIDATE = ROOT / "round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py"
spec = importlib.util.spec_from_file_location("w1_filtered", CANDIDATE)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def fd4(energy, eps):
    return (-energy(2.0 * eps) + 8.0 * energy(eps)
            - 8.0 * energy(-eps) + energy(-2.0 * eps)) / (12.0 * eps)


n = 12
L = 2.0 * math.pi
h = L / n
grid = {"shape": (n, n, n), "spacing": (h, h, h), "cell": (L, L, L),
        "periodic": True, "volume_element": h**3}
x = np.arange(n) * h
X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
rho = 1.0 + 0.55 * np.cos(X) * np.cos(Y) + 0.25 * np.sin(Y + Z) + 0.12 * np.cos(2.0 * Z)
eta = 0.31 + 0.25 * np.cos(X) + 0.17 * np.sin(Y + Z) + 0.08 * np.cos(X - 2.0 * Z)
eps = 2.0e-4
_, vs, _, _ = module.eval_3d_grid(rho, grid)
exact3 = float(np.sum(vs * eta) * h**3)
fd3 = float(fd4(lambda t: module.eval_3d_grid(rho + t * eta, grid)[0], eps))

r = np.exp(np.linspace(math.log(1.0e-3), math.log(15.0), 140))
rho1 = np.exp(-r) * (1.0 + 0.2 * np.exp(-r)) + 0.05 * np.exp(-2.0 * r)
eta1 = np.exp(-r) * (0.4 + 0.1 * np.cos(0.7 * r)) + 0.03 * np.exp(-2.0 * r)
_, vs1, _, _ = module.eval_1d_radial(r, rho1)
exact1 = float(radial_integrate(vs1 * eta1, r))
eps1 = 1.0e-3
fd1 = float(fd4(lambda t: module.eval_1d_radial(r, rho1 + t * eta1)[0], eps1))

result = {
    "candidate": str(CANDIDATE.relative_to(ROOT)),
    "periodic_epsilon": eps,
    "radial_epsilon": eps1,
    "periodic_finite_contrast": {
        "directional_derivative_FD4": fd3,
        "integral_vs_eta": exact3,
        "relative_error": abs(fd3 - exact3) / abs(exact3),
    },
    "radial_positive_tail": {
        "directional_derivative_FD4": fd1,
        "integral_vs_eta": exact1,
        "relative_error": abs(fd1 - exact1) / abs(exact1),
    },
}
out = ROOT / "round9_nonlocal_breakthrough/worker1_coercive/adjoint_checks_w1.json"
out.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
