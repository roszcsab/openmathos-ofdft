#!/usr/bin/env python3
"""Independent synthetic FD4 checks of worker-3 total functional derivatives."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
from verifier.operators import grid3d_integrate, radial_integrate

HERE = Path(__file__).resolve().parent


def load(stem):
    spec = importlib.util.spec_from_file_location(stem, HERE / f"{stem}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check3d(module):
    n = 8
    L = 8.0
    h = L / n
    grid = {"shape": (n, n, n), "spacing": (h, h, h), "cell": (L, L, L),
            "periodic": True, "volume_element": h**3}
    x = np.arange(n) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    k = 2.0 * np.pi / L
    rho = 1.0 + 0.12 * np.cos(k * X) + 0.07 * np.sin(2 * k * Y) + 0.04 * np.cos(3 * k * Z)
    eta = 0.03 + 0.08 * np.sin(2 * k * X) + 0.06 * np.cos(k * Y) - 0.03 * np.sin(k * Z)
    _, vs, _, _ = module.eval_3d_grid(rho, grid)
    integral = grid3d_integrate(vs * eta, grid)
    eps = 2.0e-4
    def energy(a):
        return module.eval_3d_grid(rho + a * eta, grid)[0]
    fd = (energy(-2 * eps) - 8 * energy(-eps) + 8 * energy(eps) - energy(2 * eps)) / (12 * eps)
    return {"FD4": fd, "integral_vs_eta": integral,
            "relative_error": abs(fd - integral) / max(abs(fd), abs(integral), 1.0e-30)}


def checkradial(module):
    r = np.geomspace(0.01, 8.0, 120)
    rho = np.exp(-r) * (1.0 + 0.2 * np.exp(-2.0 * r))
    eta = 0.2 * r * np.exp(-r)
    _, vs, _, _ = module.eval_1d_radial(r, rho)
    integral = radial_integrate(vs * eta, r)
    eps = 1.0e-4
    def energy(a):
        return module.eval_1d_radial(r, rho + a * eta)[0]
    fd = (energy(-2 * eps) - 8 * energy(-eps) + 8 * energy(eps) - energy(2 * eps)) / (12 * eps)
    return {"FD4": fd, "integral_vs_eta": integral,
            "relative_error": abs(fd - integral) / max(abs(fd), abs(integral), 1.0e-30)}


out = {}
for stem in ("worker3_jgm_q4", "worker3_jgm_exp", "worker3_jgm_odds8"):
    module = load(stem)
    out[stem] = {"periodic_3d": check3d(module), "log_radial": checkradial(module)}
    print(stem, out[stem], flush=True)
(HERE / "adjoint_check.json").write_text(json.dumps(out, indent=2) + "\n")
