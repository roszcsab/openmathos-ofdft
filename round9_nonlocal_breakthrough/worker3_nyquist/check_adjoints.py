#!/usr/bin/env python3
"""Independent smooth-radial FD4 adjoint checks for final Worker-3 modules."""
import json
from pathlib import Path

import numpy as np
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from verifier.operators import radial_integrate
from verifier.schema import load_and_validate

CANDIDATES = ROOT / "round9_nonlocal_breakthrough" / "candidates"
OUT = Path(__file__).with_name("adjoint_checks.json")
NAMES = (
    "w3_pos2sq_floor16",
    "w3_pos2sq_floor16_singlet",
    "w3_pos2sq_floor16_floor35",
    "w3_pos2sq_floor16_convex",
)

r = np.geomspace(0.01, 25.0, 300)
rho = np.exp(-0.2 * r * r) + 0.3 * np.exp(-0.05 * (r - 3.0) ** 2) + 0.01
eta = 0.2 * np.exp(-0.1 * r * r) + 0.03 * np.exp(-0.2 * (r - 5.0) ** 2)
eps = 2.0e-4
results = {}
for name in NAMES:
    module, info = load_and_validate(CANDIDATES / f"{name}.py")

    def energy(scale):
        return module.eval_1d_radial(r, rho + scale * eta)[0]

    _, vs, _, _ = module.eval_1d_radial(r, rho)
    fd4 = (-energy(2 * eps) + 8 * energy(eps) - 8 * energy(-eps) + energy(-2 * eps)) / (12 * eps)
    integral = radial_integrate(vs * eta, r)
    rel = abs(fd4 - integral) / max(abs(fd4), abs(integral), 1.0e-30)
    results[name] = {
        "radial_fd4_relative_error": rel,
        "radial_fd4": fd4,
        "integral_vs_eta": integral,
        "passes_1e-10": bool(rel < 1.0e-10),
        "structural_sha256": info["symbolic"]["structural_sha256"],
        "operator_import_status": __import__("verifier.schema", fromlist=["check_operator_imports"]).check_operator_imports(CANDIDATES / f"{name}.py")["status"],
    }
OUT.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
