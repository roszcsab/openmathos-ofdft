#!/usr/bin/env python3
"""Gate 3 worker (solids_v3): single-system 7-point DFTpy 2.2.0 Birch-Murnaghan EOS.

Invoked by `evaluate_candidate.py --suite solids_v3 --allow-gate3` once per EOS
system (train: Al_fcc, Si_diamond; blind: Li_bcc, Mg_fcc) under a hard 180 s/EOS
timeout, 4 GB RAM cap, and maxiter=200 per volume point.  The parent script
stores train curves in full and blind EOS errors strictly as aggregates.
"""
from __future__ import annotations

import argparse
import time
import traceback
from pathlib import Path
from typing import Any

from lpp_common import (
    ALL_EOS_SYSTEM_MAP,
    HA_TO_MEV,
    MAX_OPTIMIZER_ITERATIONS,
    fit_birch_murnaghan,
    load_lpp_eos,
    load_lpp_npz,
    run_dftpy_scf,
    write_json_atomic,
)
from schema import load_and_validate


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--eos", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    t0 = time.monotonic()

    payload: dict[str, Any] = {
        "gate": "gate3",
        "suite": "solids_v3",
        "round": args.round,
        "eos": args.eos,
        "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
        "status": "FAIL",
    }
    try:
        if args.eos not in ALL_EOS_SYSTEM_MAP:
            raise ValueError(f"unknown solids_v3 EOS system {args.eos!r}")
        split, eos_rel = ALL_EOS_SYSTEM_MAP[args.eos]
        eos_ref = load_lpp_eos(eos_rel)
        module, info = load_and_validate(args.candidate)

        n_atoms = int(eos_ref["n_atoms"])
        v0_ref = float(eos_ref["V0_bohr3"])
        b0_ref = float(eos_ref["B0_GPa"])
        e0_ref = float(eos_ref["E0_Ha"])

        volumes: list[float] = []
        energies: list[float] = []
        points_out: list[dict[str, Any]] = []
        all_converged = True

        for pt in eos_ref["point_files"]:
            rel_npz = str(pt["file"])
            data = load_lpp_npz(rel_npz)
            scf = run_dftpy_scf(
                module,
                info["metadata"],
                data,
                maxiter=MAX_OPTIMIZER_ITERATIONS,
                method="LBFGS",
            )
            pt_conv = bool(scf.get("converged", False))
            all_converged = all_converged and pt_conv
            vol = float(data["volume_bohr3"])
            e_tot = scf.get("E_total_Ha")
            volumes.append(vol)
            energies.append(float(e_tot) if e_tot is not None else float("nan"))
            points_out.append(
                {
                    "system_name": data["system_name"],
                    "volume_bohr3": vol,
                    "E_total_Ha": e_tot,
                    "E_total_ref_Ha": float(data["E_total"]),
                    "dE_meV_per_atom": scf.get("dE_total_meV_per_atom"),
                    "D0_percent": scf.get("D0_percent"),
                    "iterations": scf.get("iterations"),
                    "converged": pt_conv,
                    "monotone": scf.get("monotone"),
                    "reason": scf.get("reason"),
                }
            )

        bm = fit_birch_murnaghan(volumes, energies) if all_converged else {
            "valid": False,
            "reason": "eos_points_not_all_converged",
        }
        fit_valid = bool(bm.get("valid", False))
        passed = bool(all_converged and fit_valid)

        if fit_valid:
            v0_cand = float(bm["V0_bohr3"])
            b0_cand = float(bm["B0_GPa"])
            e0_cand = float(bm["E0_Ha"])
            v0_signed_pct = 100.0 * (v0_cand - v0_ref) / v0_ref
            b0_signed_pct = 100.0 * (b0_cand - b0_ref) / b0_ref
            e0_signed_mev = ((e0_cand - e0_ref) / n_atoms) * HA_TO_MEV
            metrics = {
                "V0_bohr3": v0_cand,
                "V0_ref_bohr3": v0_ref,
                "V0_per_atom_bohr3": v0_cand / n_atoms,
                "V0_signed_error_percent": v0_signed_pct,
                "V0_rel_error_percent": abs(v0_signed_pct),
                "B0_GPa": b0_cand,
                "B0_ref_GPa": b0_ref,
                "B0_signed_error_percent": b0_signed_pct,
                "B0_rel_error_percent": abs(b0_signed_pct),
                "B_prime": float(bm["B_prime"]),
                "B_prime_ref": float(eos_ref["B0_prime"]),
                "E0_Ha": e0_cand,
                "E0_ref_Ha": e0_ref,
                "E0_per_atom_Ha": e0_cand / n_atoms,
                "E0_signed_error_meV_per_atom": e0_signed_mev,
                "E0_abs_error_meV_per_atom": abs(e0_signed_mev),
                "fit_rms_Ha": float(bm["fit_rms_Ha"]),
            }
        else:
            metrics = {}

        payload.update(
            {
                "split": split,
                "n_atoms": n_atoms,
                "n_points": len(points_out),
                "all_points_converged": all_converged,
                "bm_fit_valid": fit_valid,
                "bm_fit": bm,
                "metrics": metrics,
                "points": points_out,
                "elapsed_seconds": round(time.monotonic() - t0, 4),
                "status": "PASS" if passed else "FAIL",
                "reason": (
                    None
                    if passed
                    else (
                        "eos_scf_not_converged"
                        if not all_converged
                        else (bm.get("reason") or "bm_fit_failed")
                    )
                ),
            }
        )
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate3_lpp_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]

    write_json_atomic(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
