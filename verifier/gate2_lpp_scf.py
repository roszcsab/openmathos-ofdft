#!/usr/bin/env python3
"""Gate 2 worker (solids_v3): single-system 3D DFTpy 2.2.0 equilibrium SCF.

Invoked by `evaluate_candidate.py --suite solids_v3` once per equilibrium system
with a hard 60 s timeout, 4 GB RAM cap, and maxiter=200.  The parent script
aggregates train results in full and blind results strictly as aggregates
(never storing per-blind numbers or blind names in reports).
"""
from __future__ import annotations

import argparse
import traceback
from pathlib import Path
from typing import Any

from lpp_common import (
    ALL_EQ_SYSTEM_MAP,
    MAX_OPTIMIZER_ITERATIONS,
    load_lpp_npz,
    run_dftpy_scf,
    write_json_atomic,
)
from schema import load_and_validate


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)

    payload: dict[str, Any] = {
        "gate": "gate2",
        "suite": "solids_v3",
        "round": args.round,
        "system": args.system,
        "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
        "status": "FAIL",
    }
    try:
        if args.system not in ALL_EQ_SYSTEM_MAP:
            raise ValueError(f"unknown solids_v3 equilibrium system {args.system!r}")
        split, rel_path = ALL_EQ_SYSTEM_MAP[args.system]
        module, info = load_and_validate(args.candidate)
        data = load_lpp_npz(rel_path)
        res = run_dftpy_scf(
            module,
            info["metadata"],
            data,
            maxiter=MAX_OPTIMIZER_ITERATIONS,
            method="LBFGS",
        )
        res["split"] = split
        payload.update(res)
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"gate2_lpp_exception:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-10:]

    write_json_atomic(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
