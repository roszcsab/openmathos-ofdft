#!/usr/bin/env python3
"""m8: report both inf(v_s - v_vW) [physical Pauli potential] and
inf(v_s - v_TF) [schema v_P] for the D2 boundary candidate on the three
Gate-0 adversarial densities, using the exact same grids/formulas as
verifier/gate0_exact_laws.py (read-only reproduction for diagnostics)."""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
CANDS = [
    REPO / "round3_size_consistent_3d" / "candidates" / "m8_boundary_gea2.py",
    REPO / "round3_size_consistent_3d" / "candidates" / "m8_boundary_quartic.py",
]

_C4 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / 12.0


def _d_axis(v, h, axis):
    from scipy.ndimage import correlate1d
    return correlate1d(v, _C4 / h, axis=axis, mode="constant", cval=0.0)


def v_vw_nonperiodic(rho, grid):
    rho_pos = np.maximum(np.asarray(rho, float), 0.0)
    psi = np.sqrt(rho_pos)
    sp = grid["spacing"]
    Apsi = -(
        _d_axis(_d_axis(psi, sp[0], 0), sp[0], 0)
        + _d_axis(_d_axis(psi, sp[1], 1), sp[1], 1)
        + _d_axis(_d_axis(psi, sp[2], 2), sp[2], 2)
    )
    safe = np.where(psi > 0.0, psi, 1.0)
    return np.where(psi > 0.0, Apsi / (2.0 * safe), 0.0)


def load_mod(path):
    spec = importlib.util.spec_from_file_location("cand", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def grid(shape, cell, periodic):
    shape = tuple(int(n) for n in shape)
    cell = tuple(float(v) for v in cell)
    spacing = tuple(L / n for L, n in zip(cell, shape))
    return {
        "shape": shape,
        "spacing": spacing,
        "cell": cell,
        "periodic": periodic,
        "volume_element": float(spacing[0] * spacing[1] * spacing[2]),
    }


def min_core(a, margin):
    core = a[margin:-margin, margin:-margin, margin:-margin]
    idx = np.unravel_index(int(np.argmin(core)), core.shape)
    return float(core[idx]), tuple(int(v + margin) for v in idx)


def main():
    all_out = {}
    for cand_path in CANDS:
        mod = load_mod(cand_path)
        out = {}
        # 1. Round-1 adversary
        nx, ny, nz = 321, 5, 5
        g1 = grid((nx, ny, nz), (0.8, 0.4, 0.4), False)
        x = (np.arange(nx) - nx // 2) * g1["spacing"][0]
        y = (np.arange(ny) - ny // 2) * g1["spacing"][1]
        z = (np.arange(nz) - nz // 2) * g1["spacing"][2]
        X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
        rho1 = np.broadcast_to(np.exp(X + 0.5 * 99.0 * X * X - X ** 4), (nx, ny, nz)).copy()
        _, vs1, vp1 = mod.eval_3d_grid(rho1, g1)
        vphys1 = vs1 - v_vw_nonperiodic(rho1, g1)
        out["round1_adversary"] = {
            "inf_vs_minus_vTF": min_core(vp1, 2)[0],
            "inf_vs_minus_vvW": min_core(vphys1, 2)[0],
        }
        # 2. sharp curvature
        n, L = 33, 7.0
        g2 = grid((n, n, n), (L, L, L), False)
        ax = (np.arange(n) - n // 2) * g2["spacing"][0]
        X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
        r2 = X * X + Y * Y + Z * Z
        rho2 = np.exp(2.0 * r2 - 0.25 * r2 * r2)
        _, vs2, vp2 = mod.eval_3d_grid(rho2, g2)
        vphys2 = vs2 - v_vw_nonperiodic(rho2, g2)
        out["sharp_curvature"] = {
            "inf_vs_minus_vTF": min_core(vp2, 3)[0],
            "inf_vs_minus_vvW": min_core(vphys2, 3)[0],
        }
        # 3. heavy tail
        n, h = 41, 0.25
        g3 = grid((n, n, n), (n * h, n * h, n * h), False)
        ax = (np.arange(n) - n // 2) * h
        X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
        r2 = X * X + Y * Y + Z * Z
        rho3 = np.exp(-r2)
        _, vs3, vp3 = mod.eval_3d_grid(rho3, g3)
        vphys3 = vs3 - v_vw_nonperiodic(rho3, g3)
        out["heavy_tail"] = {
            "inf_vs_minus_vTF": min_core(vp3, 3)[0],
            "inf_vs_minus_vvW": min_core(vphys3, 3)[0],
        }
        out["global"] = {
            "inf_vs_minus_vTF": min(out[k]["inf_vs_minus_vTF"] for k in out),
            "inf_vs_minus_vvW": min(out[k]["inf_vs_minus_vvW"] for k in out),
        }
        all_out[cand_path.name] = out
    print(json.dumps(all_out, indent=2))


if __name__ == "__main__":
    main()
