#!/usr/bin/env python3
"""Gate 3: periodic 3D OFDFT SCF through DFTpy.

This gate is invoked only by evaluate_candidate.py with --allow-gate3 after
Gates 0-2 pass and a persistent budget slot has been reserved.  One invocation
executes one periodic cell with the hard protocol cap maxiter=200.  The parent
enforces the 60 s per-cell timeout and 4 GB address-space limit.
"""
from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import os
import traceback
from pathlib import Path
from typing import Any

import numpy as np

from schema import call_3d_grid, load_and_validate

MAX_OPTIMIZER_ITERATIONS = 200

CELLS = {
    "jellium": {
        "L": 6.0,
        "nr": (10, 10, 10),
        "N": 6.0,
        "external_amplitude": 0.0,
        "description": "periodic jellium, uniform positive background, perturbed initial density",
    },
    "periodic_cosine": {
        "L": 6.0,
        "nr": (12, 12, 12),
        "N": 6.0,
        "external_amplitude": 0.03,
        "description": "periodic jellium + weak smooth cosine external potential",
    },
}


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    tmp.replace(path)


def run_cell(module, metadata: dict[str, Any], cell_name: str) -> dict[str, Any]:
    if cell_name not in CELLS:
        raise ValueError(f"unknown Gate-3 cell {cell_name!r}")
    cfg = CELLS[cell_name]
    try:
        import dftpy  # noqa: F401
        from dftpy.field import DirectField
        from dftpy.functional import ExternalPotential, Functional, TotalFunctional
        from dftpy.functional.abstract_functional import AbstractFunctional
        from dftpy.functional.functional_output import FunctionalOutput
        from dftpy.grid import DirectGrid
        from dftpy.optimization import Optimization
    except Exception as exc:
        return {
            "status": "FAIL",
            "reason": "dftpy_import_failed",
            "error": f"{type(exc).__name__}: {exc}",
            "install_hint": "pip install dftpy (requires numpy, scipy, ase, xmltodict)",
        }

    class CandidateKEDF(AbstractFunctional):
        def __init__(self):
            self.name = str(metadata.get("name", "candidate"))[:48]
            self.type = "KEDF"

        def compute(self, rho, calcType={"E", "V"}, **kwargs):
            arr = np.asarray(rho, dtype=float)
            grid_obj = rho.grid
            lattice = np.asarray(grid_obj.lattice, dtype=float)
            shape = tuple(int(n) for n in arr.shape)
            spacings = []
            lengths = []
            for i in range(3):
                a = lattice[:, i]
                length = float(np.linalg.norm(a))
                lengths.append(length)
                spacings.append(length / shape[i])
            dV = float(spacings[0] * spacings[1] * spacings[2])
            grid_dict = {
                "shape": shape,
                "spacing": tuple(spacings),
                "cell": tuple(lengths),
                "periodic": True,
                "volume_element": dV,
            }
            t_s, v_s, v_p, v_tf_excess = call_3d_grid(module, arr, grid_dict)
            # Always supply energy so TotalFunctional can sum terms even when
            # DFTpy asks for a potential-only evaluation.
            out = FunctionalOutput(name=self.name, energy=float(t_s))
            if "V" in calcType:
                out.potential = DirectField(
                    grid=grid_obj, griddata_3d=np.asarray(v_s, dtype=float)
                )
            return out

    L = float(cfg["L"])
    nr = tuple(cfg["nr"])
    N = float(cfg["N"])
    lattice = np.eye(3, dtype=float) * L
    grid = DirectGrid(lattice=lattice, nr=nr)
    volume = float(grid.volume)
    x = np.asarray(grid.r[0])
    y = np.asarray(grid.r[1])
    z = np.asarray(grid.r[2])
    amp = float(cfg["external_amplitude"])
    wave = np.cos(2.0 * math.pi * x / L) + np.cos(2.0 * math.pi * y / L) + np.cos(2.0 * math.pi * z / L)

    mean_rho = N / volume
    rho_guess_arr = mean_rho * (1.0 + 0.02 * wave)
    rho_guess_arr *= N / float(np.sum(rho_guess_arr) * grid.dV)
    rho_guess = DirectField(grid=grid, griddata_3d=rho_guess_arr)

    ke = CandidateKEDF()
    hartree = Functional(type="HARTREE")
    xc = Functional(type="XC", name="LDA", libxc=False)
    func_dict = {
        "KineticEnergyFunctional": ke,
        "HARTREE": hartree,
        "XCFunctional": xc,
    }
    if abs(amp) > 0.0:
        ext_field = DirectField(grid=grid, griddata_3d=amp * wave)
        func_dict["ExternalPotential"] = ExternalPotential(v=ext_field)
    total = TotalFunctional(**func_dict)

    options = {
        "maxiter": MAX_OPTIMIZER_ITERATIONS,
        "maxfun": MAX_OPTIMIZER_ITERATIONS,
        "econv": 1.0e-7 * N,
        "ftol": 1.0e-11,
        "xtol": 1.0e-12,
        "maxls": 20,
        "ncheck": 2,
        "algorithm": "EMM",
        "vector": "Orthogonalization",
    }
    opt = Optimization(
        EnergyEvaluator=total,
        optimization_options=options,
        optimization_method="CG-HS",
    )
    rho_final = opt.optimize_rho(guess_rho=rho_guess)
    final_arr = np.asarray(rho_final, dtype=float)
    final_energy = float(opt.functional.energy)
    mu = float(opt.mu)
    pot = np.asarray(opt.functional.potential, dtype=float)
    residual = (pot - mu) * np.sqrt(np.maximum(final_arr, 0.0))
    residual_l2 = math.sqrt(max(float(np.sum(residual * residual) * grid.dV), 0.0))
    norm_err = abs(float(rho_final.integral()) - N)
    finite = bool(
        math.isfinite(final_energy)
        and np.all(np.isfinite(final_arr))
        and np.all(np.isfinite(pot))
    )
    converged = bool(opt.converged == 0)
    passed = bool(finite and converged and norm_err < 1.0e-6 * max(1.0, N))
    try:
        dftpy_version = importlib.metadata.version("dftpy")
    except Exception:
        dftpy_version = "unknown"
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": None if passed else (
            "dftpy_scf_failed" if not converged else "dftpy_result_invalid"
        ),
        "cell": cell_name,
        "cell_description": cfg["description"],
        "dftpy_version": dftpy_version,
        "grid_shape": list(nr),
        "volume_Bohr3": volume,
        "N_target": N,
        "N_final": float(rho_final.integral()),
        "normalization_error": norm_err,
        "optimizer": "DFTpy Optimization CG-HS",
        "optimizer_maxiter": MAX_OPTIMIZER_ITERATIONS,
        "dftpy_converged_flag": int(opt.converged),
        "converged": converged,
        "optimizer_iteration_ceiling_enforced": MAX_OPTIMIZER_ITERATIONS,
        "total_energy_Ha": final_energy,
        "mu_Ha": mu,
        "euler_residual_L2": residual_l2,
        "finite": finite,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--cell", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    payload: dict[str, Any] = {
        "gate": "gate3",
        "title": "3D Periodic OFDFT SCF via DFTpy",
        "round": args.round,
        "cell": args.cell,
        "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
        "status": "FAIL",
    }
    try:
        module, info = load_and_validate(args.candidate)
        payload.update(run_cell(module, info["metadata"], args.cell))
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate3_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]
    _write_json(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
