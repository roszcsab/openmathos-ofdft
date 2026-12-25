#!/usr/bin/env python3
"""Single CLI entry point for strict sequential 4-gate KEDF evaluation.

Usage:
    python3 verifier/evaluate_candidate.py <candidate.py> --round <id> [--suite legacy_atoms|solids_v3] [--allow-gate3]

Each gate runs in its own subprocess with a hard wall-clock timeout and address
space cap.  Gate 0 failure immediately halts the funnel before Gate 1 and Gate 2.
Whenever Gate 0 passes, Gate 2 still runs diagnostically even if Gate 1 fails
(marked `PASS (diagnostic_after_gate1_fail)` or `FAIL (diagnostic_after_gate1_fail)`),
while `overall` remains `FAIL` if either Gate 1 or Gate 2 fails and Gate 3
strictly requires Gate 0 PASS, Gate 1 PASS, and Gate 2 PASS.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
import re
import resource
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
VERIFIER_DIR = Path(__file__).resolve().parent
for _p in (str(VERIFIER_DIR), str(REPO_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from verifier.lpp_common import (  # noqa: E402
    BLIND_EOS_SYSTEMS,
    BLIND_EQ_SYSTEMS,
    HA_TO_MEV,
    MAX_OPTIMIZER_ITERATIONS,
    TRAIN_EOS_SYSTEMS,
    TRAIN_EQ_SYSTEMS,
    load_baselines_solids_v3,
    verify_lpp_reference_integrity,
)
from verifier.schema import SCHEMA_VERSION, check_operator_imports  # noqa: E402

RUNS_ROOT = REPO_ROOT / "runs"
VERIFIER_VERSION = "3.1"
ALLOWED_SUITES = ("legacy_atoms", "solids_v3")

GATE_SPECS = {
    "gate0": {"script": "gate0_exact_laws.py", "timeout_s": 15, "ram_gb": 2},
    "gate1": {"script": "gate1_radial_atoms.py", "timeout_s": 20, "ram_gb": 2},
    "gate2": {"script": "gate2_frozen_ks.py", "timeout_s": 30, "ram_gb": 4},
    "gate3": {"script": "gate3_ofdft_scf.py", "timeout_s": 60, "ram_gb": 4},
}
SOLIDS_V3_GATE_SPECS = {
    "gate0": {"script": "gate0_exact_laws.py", "timeout_s": 20, "ram_gb": 2},
    "gate1": {"script": "gate1_lpp_static.py", "timeout_s": 30, "ram_gb": 4},
    "gate2": {"script": "gate2_lpp_scf.py", "timeout_s": 60, "ram_gb": 4},
    "gate3": {"script": "gate3_lpp_eos.py", "timeout_s": 180, "ram_gb": 4},
}
GATE3_MAX_UNIQUE = 3
GATE3_CELLS = ("periodic_cosine", "jellium")


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _json_default(obj):
    if isinstance(obj, Path):
        return str(obj)
    return str(obj)


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n")
    tmp.replace(path)


def _safe_round_id(value: str) -> str:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,79}", value):
        raise ValueError(
            "round id must match [A-Za-z0-9][A-Za-z0-9._-]{0,79} (no path separators)"
        )
    return value


def _initialize_budget_ledger(round_dir: Path, round_id: str) -> None:
    round_dir.mkdir(parents=True, exist_ok=True)
    ledger = round_dir / "gate3_budget.json"
    lock_path = round_dir / ".gate3_budget.lock"
    with open(lock_path, "a+", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        if not ledger.is_file():
            _atomic_write_json(
                ledger,
                {
                    "round": round_id,
                    "max_unique_evaluations": GATE3_MAX_UNIQUE,
                    "max_optimizer_iterations_per_cell": 200,
                    "timeout_seconds_per_cell": 60,
                    "ram_cap_gb": 4,
                    "dedup_rule": "SHA-256 of canonical symbolic expression with numeric constants ignored",
                    "entries": [],
                },
            )
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


def _read_json(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _verify_reference_integrity() -> dict[str, Any]:
    """Verify every frozen reference .npz against reference_data/manifest.json.

    The manifest is the read-only integrity root for the dataset.  Any missing
    file, changed byte, malformed manifest entry, or unlisted .npz under
    reference_data/{train,blind} fails the evaluation before any gate runs.
    """
    ref_dir = REPO_ROOT / "reference_data"
    manifest_path = ref_dir / "manifest.json"
    result: dict[str, Any] = {
        "ok": False,
        "manifest": "reference_data/manifest.json",
        "files_checked": 0,
        "errors": [],
    }
    if not manifest_path.is_file():
        result["errors"].append("manifest_missing")
        return result
    try:
        manifest = json.loads(manifest_path.read_text())
    except Exception as exc:
        result["errors"].append(f"manifest_unreadable:{type(exc).__name__}:{exc}")
        return result
    result["manifest_sha256"] = _sha256_file(manifest_path)
    sha_map = manifest.get("sha256") if isinstance(manifest, dict) else None
    if not isinstance(sha_map, dict) or not sha_map:
        result["errors"].append("manifest_sha256_map_missing_or_empty")
        return result

    listed: set[str] = set()
    file_results: list[dict[str, Any]] = []
    for rel, expected in sorted(sha_map.items()):
        if not isinstance(rel, str) or not isinstance(expected, str):
            result["errors"].append(f"manifest_entry_malformed:{rel!r}")
            continue
        rel_path = Path(rel)
        if rel_path.is_absolute() or ".." in rel_path.parts:
            result["errors"].append(f"manifest_path_unsafe:{rel}")
            continue
        rel_posix = rel_path.as_posix()
        listed.add(rel_posix)
        file_path = ref_dir / rel_path
        if not file_path.is_file():
            result["errors"].append(f"missing_reference_file:{rel}")
            file_results.append({"path": rel, "status": "MISSING"})
            continue
        actual = _sha256_file(file_path)
        if actual != expected:
            result["errors"].append(f"sha256_mismatch:{rel}")
            file_results.append(
                {
                    "path": rel,
                    "status": "MISMATCH",
                    "expected_sha256": expected,
                    "actual_sha256": actual,
                }
            )
        else:
            result["files_checked"] += 1
            file_results.append(
                {"path": rel, "status": "OK", "sha256": actual}
            )

    for split in ("train", "blind"):
        split_dir = ref_dir / split
        if not split_dir.is_dir():
            result["errors"].append(f"missing_reference_split:{split}")
            continue
        for npz in sorted(split_dir.glob("*.npz")):
            rel_posix = npz.relative_to(ref_dir).as_posix()
            if rel_posix not in listed:
                result["errors"].append(f"unlisted_reference_file:{rel_posix}")

    result["files"] = file_results
    result["expected_files"] = len(sha_map)
    result["ok"] = not result["errors"]
    return result


def _reserve_gate3_slot(round_dir: Path, round_id: str, fingerprint: str,
                         exact_fingerprint: str, candidate_stem: str,
                         metadata: dict[str, Any] | None) -> dict[str, Any]:
    ledger_path = round_dir / "gate3_budget.json"
    lock_path = round_dir / ".gate3_budget.lock"
    _initialize_budget_ledger(round_dir, round_id)
    with open(lock_path, "a+", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        ledger = _read_json(ledger_path) or {
            "round": round_id,
            "max_unique_evaluations": GATE3_MAX_UNIQUE,
            "entries": [],
        }
        entries = list(ledger.get("entries", []))
        for index, entry in enumerate(entries):
            if entry.get("structural_sha256") == fingerprint:
                result = {
                    "granted": False,
                    "reason": "duplicate_structural_fingerprint",
                    "existing_index": index,
                    "existing_candidate": entry.get("candidate"),
                    "existing_status": entry.get("status"),
                    "budget_used": len(entries),
                    "budget_max": GATE3_MAX_UNIQUE,
                }
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
                return result
        if len(entries) >= GATE3_MAX_UNIQUE:
            result = {
                "granted": False,
                "reason": "gate3_budget_exhausted",
                "budget_used": len(entries),
                "budget_max": GATE3_MAX_UNIQUE,
            }
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
            return result
        entry = {
            "slot": len(entries) + 1,
            "structural_sha256": fingerprint,
            "exact_sha256": exact_fingerprint,
            "candidate": candidate_stem,
            "candidate_name": (metadata or {}).get("name"),
            "locality": (metadata or {}).get("locality"),
            "reserved_at": _utc_now(),
            "status": "reserved",
            "cells": {},
        }
        entries.append(entry)
        ledger["entries"] = entries
        _atomic_write_json(ledger_path, ledger)
        result = {
            "granted": True,
            "slot": entry["slot"],
            "budget_used": len(entries),
            "budget_max": GATE3_MAX_UNIQUE,
            "structural_sha256": fingerprint,
        }
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
        return result


def _update_gate3_slot(round_dir: Path, ledger_path: Path, fingerprint: str,
                       updates: dict[str, Any]) -> dict[str, Any] | None:
    lock_path = round_dir / ".gate3_budget.lock"
    with open(lock_path, "a+", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        ledger = _read_json(ledger_path)
        if not ledger:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
            return None
        for entry in ledger.get("entries", []):
            if entry.get("structural_sha256") == fingerprint:
                entry.update(updates)
                _atomic_write_json(ledger_path, ledger)
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
                return dict(entry)
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
        return None


def _limit_resources(ram_gb: int):
    cap_bytes = int(ram_gb * 1024**3)

    def preexec():
        # Hard address-space ceiling for the gate subprocess.
        resource.setrlimit(resource.RLIMIT_AS, (cap_bytes, cap_bytes))

    return preexec


def _run_gate_subprocess(script_name: str, extra_args: list[str], timeout_s: int,
                         ram_gb: int, result_path: Path) -> dict[str, Any]:
    script_path = VERIFIER_DIR / script_name
    cmd = [
        sys.executable,
        str(script_path),
        *extra_args,
        "--result-json",
        str(result_path),
    ]
    env = os.environ.copy()
    existing_py_path = env.get("PYTHONPATH", "")
    py_path_parts = [str(REPO_ROOT), str(VERIFIER_DIR)]
    if existing_py_path:
        py_path_parts.append(existing_py_path)
    env.update(
        {
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
            "PYTHONPATH": os.pathsep.join(py_path_parts),
        }
    )
    start = time.monotonic()
    timed_out = False
    stdout = ""
    stderr = ""
    returncode = None
    try:
        proc = subprocess.Popen(
            cmd,
            cwd=str(REPO_ROOT),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            start_new_session=True,
            preexec_fn=_limit_resources(ram_gb),
        )
        try:
            stdout, stderr = proc.communicate(timeout=timeout_s)
            returncode = proc.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            stdout, stderr = proc.communicate()
            returncode = proc.returncode
    except Exception as exc:
        stderr = f"{type(exc).__name__}: {exc}"
        returncode = -1
    elapsed = time.monotonic() - start
    gate_result = _read_json(result_path)
    try:
        if result_path.exists():
            result_path.unlink()
    except OSError:
        pass
    process_info = {
        "exit_code": returncode,
        "timed_out": timed_out,
        "elapsed_seconds": round(elapsed, 6),
        "timeout_seconds": timeout_s,
        "ram_cap_gb": ram_gb,
    }
    if timed_out:
        gate_result = {
            "gate": script_name.replace("_", "-").split("-")[0],
            "status": "FAIL",
            "reason": "gate_timeout",
            "timeout_seconds": timeout_s,
            "stderr_tail": stderr.splitlines()[-10:],
        }
    elif gate_result is None:
        gate_result = {
            "status": "FAIL",
            "reason": "gate_process_failed_without_result",
            "exit_code": returncode,
            "stdout_tail": stdout.splitlines()[-10:],
            "stderr_tail": stderr.splitlines()[-10:],
            "ram_cap_gb": ram_gb,
        }
    gate_result["process"] = process_info
    return gate_result


def _gate_passed(gate_name: str, payload: dict[str, Any]) -> bool:
    status = payload.get("status")
    if gate_name in ("gate0", "gate1"):
        return status == "PASS"
    if gate_name == "gate2":
        return status in ("PASS", "SKIPPED_NO_REF_DATA")
    if gate_name == "gate3":
        return status == "PASS"
    return False


def _fmt_num(val: Any, spec: str = ".6g") -> str:
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return format(val, spec)
    return str(val)


def _print_solids_v3_summary(report: dict[str, Any]) -> None:
    gate1 = report["gates"].get("gate1", {})
    if isinstance(gate1.get("train"), dict):
        for sysname, entry in gate1["train"].get("systems", {}).items():
            print(
                f"  gate1 train {sysname}: "
                f"T={_fmt_num(entry.get('T_candidate'), '.10g')} "
                f"T_ref={_fmt_num(entry.get('T_ref'), '.10g')} "
                f"rel_err={_fmt_num(entry.get('T_relative_error'))} "
                f"T_P={_fmt_num(entry.get('T_P'))} "
                f"euler_L2={_fmt_num(entry.get('euler_residual_L2'))} "
                f"vP_grad_L2={_fmt_num(entry.get('vP_grad_L2'))}"
            )
        vw1 = gate1.get("vw_lower_bound", {})
        print(
            f"  gate1 summary: train_mean_T_rel={_fmt_num(gate1['train'].get('mean_static_T_rel_error'))} "
            f"blind_mean_T_rel={_fmt_num(gate1.get('blind', {}).get('mean_static_T_rel_error'))} "
            f"min_T_P={_fmt_num(vw1.get('min_T_P_over_systems'))} "
            f"vw_violated={vw1.get('violated')}"
        )

    gate2 = report["gates"].get("gate2", {})
    if isinstance(gate2.get("train"), dict):
        for sysname, entry in gate2["train"].get("systems", {}).items():
            t_sys = (entry.get("process") or {}).get("elapsed_seconds")
            print(
                f"  gate2 train {sysname}: {entry.get('status')} "
                f"dE={_fmt_num(entry.get('dE_total_meV_per_atom'))} meV/at "
                f"D0={_fmt_num(entry.get('D0_percent'))}% "
                f"iters={entry.get('iterations')} "
                f"mono={entry.get('monotone')} "
                f"t={_fmt_num(t_sys, '.2f')}s"
            )
        al_ph = gate2["train"].get("Al_phase_ordering")
        if isinstance(al_ph, dict):
            print(
                f"  gate2 Al_bcc-fcc: {_fmt_num(al_ph.get('DeltaE_bcc_minus_fcc_meV_per_atom'))} meV/at "
                f"(ref={_fmt_num(al_ph.get('ref_DeltaE_bcc_minus_fcc_meV_per_atom'))} meV/at)"
            )
        tr = gate2["train"]
        bl = gate2.get("blind", {})
        print(
            f"  gate2 summary: train_mean_D0={_fmt_num(tr.get('mean_D0_percent'))}% "
            f"train_mean_|dE|={_fmt_num(tr.get('mean_abs_dE_meV_per_atom'))} meV/at | "
            f"blind_mean_D0={_fmt_num(bl.get('mean_D0_percent'))}% "
            f"blind_mean_|dE|={_fmt_num(bl.get('mean_abs_dE_meV_per_atom'))} meV/at "
            f"blind_conv={bl.get('all_converged')} "
            f"blind_max_t={_fmt_num(bl.get('max_elapsed_seconds'), '.2f')}s"
        )

    gate3 = report["gates"].get("gate3", {})
    if isinstance(gate3.get("train"), dict):
        for eos_name, entry in gate3["train"].get("systems", {}).items():
            m = entry.get("metrics", {}) or {}
            print(
                f"  gate3 train {eos_name}: {entry.get('status')} "
                f"V0_err={_fmt_num(m.get('V0_rel_error_percent'))}% "
                f"B0={_fmt_num(m.get('B0_GPa'))} GPa (err={_fmt_num(m.get('B0_rel_error_percent'))}%) "
                f"E0_err={_fmt_num(m.get('E0_abs_error_meV_per_atom'))} meV/at"
            )
        bl3 = gate3.get("blind", {})
        if isinstance(bl3, dict) and bl3.get("systems_evaluated"):
            print(
                f"  gate3 blind: aggregate={bl3.get('aggregate_status')} "
                f"systems={bl3.get('systems_evaluated')} "
                f"mean_V0_err={_fmt_num(bl3.get('mean_V0_rel_error_percent'))}% "
                f"mean_B0_err={_fmt_num(bl3.get('mean_B0_rel_error_percent'))}% "
                f"mean_E0_err={_fmt_num(bl3.get('mean_E0_abs_error_meV_per_atom'))} meV/at"
            )


def _print_summary(report: dict[str, Any], report_rel: str) -> None:
    print("KEDF VERIFIER")
    print(f"candidate: {report['candidate']['path']}")
    print(f"round: {report['round']}")
    if report.get("suite"):
        print(f"suite: {report['suite']}")
    integrity = report.get("reference_integrity")
    if isinstance(integrity, dict):
        if integrity.get("ok"):
            print(
                f"reference_integrity: OK "
                f"({integrity.get('files_checked', 0)}/{integrity.get('expected_files', 0)} files)"
            )
        else:
            print(f"reference_integrity: FAIL ({';'.join(integrity.get('errors', []))})")
    op_check = report.get("operator_import_check")
    if isinstance(op_check, dict):
        op_status = op_check.get("status", "UNKNOWN")
        op_detail = op_check.get("exempt_reason") or op_check.get("warning")
        op_suffix = f" ({op_detail})" if op_detail else ""
        print(f"operator_import_check: {op_status}{op_suffix}")
    for name in ("gate0", "gate1", "gate2", "gate3"):
        payload = report["gates"][name]
        status = payload.get("status", "NOT_RUN")
        if payload.get("diagnostic"):
            print(f"{name}: {status}")
        else:
            reason = payload.get("reason")
            suffix = f" ({reason})" if reason and status != "PASS" else ""
            print(f"{name}: {status}{suffix}")
    gate0 = report["gates"].get("gate0", {})
    if isinstance(gate0.get("checks"), list):
        for chk in gate0["checks"]:
            if isinstance(chk, dict) and chk.get("name") == "ueg_lindhard_response" and chk.get("status") != "NOT_RUN":
                print(
                    f"  gate0 lindhard: {chk.get('status')} "
                    f"rel_L2={_fmt_num(chk.get('lindhard_rel_L2_error'))} "
                    f"pt_rms={_fmt_num(chk.get('lindhard_pointwise_rms_rel_error'))} "
                    f"max_eta<=1={_fmt_num(chk.get('lindhard_max_rel_error_eta_le_1'))} "
                    f"low_q={_fmt_num(chk.get('lindhard_low_q_rel_error'))} "
                    f"crossover={_fmt_num(chk.get('lindhard_crossover_rel_error'))} "
                    f"high_q={_fmt_num(chk.get('lindhard_high_q_rel_error'))} "
                    f"min_Ks_over_TF={_fmt_num(chk.get('min_Ks_over_TF'))} "
                    f"min_highq_nyq={_fmt_num(chk.get('min_Ks_over_TF_highq_nyquist'))}"
                )
    if report.get("suite") == "solids_v3":
        _print_solids_v3_summary(report)
    else:
        gate1 = report["gates"].get("gate1", {})
        if isinstance(gate1.get("train"), dict):
            for symbol, entry in gate1["train"].get("systems", {}).items():
                static = entry.get("static_reference", {})
                if static:
                    print(
                        f"  gate1 train {symbol}: {entry.get('status')} "
                        f"T_static={_fmt_num(static.get('T_s_static'), '.12g')} "
                        f"T_ref={_fmt_num(static.get('T_ref'), '.12g')} "
                        f"abs_err={_fmt_num(static.get('abs_T_error'))} "
                        f"rel_err={_fmt_num(static.get('relative_T_error'))} "
                        f"T_P={_fmt_num(static.get('T_P'))} "
                        f"vP_TV={_fmt_num(static.get('vP_total_variation'))} "
                        f"euler_rel_L2={_fmt_num(static.get('euler_potential_relative_L2'))} "
                        f"density_L2={_fmt_num(static.get('scf_density_L2_error'))}"
                    )
            vw1 = gate1.get("vw_lower_bound", {})
            train_mean_norm = gate1["train"].get("mean_normalized_scf_density_error")
            if vw1:
                norm_part = (
                    f" mean_norm_train_density={_fmt_num(train_mean_norm)}"
                    if train_mean_norm is not None
                    else ""
                )
                print(
                    f"  gate1 checks: min_T_P_over_systems={_fmt_num(vw1.get('min_T_P_over_systems'))} "
                    f"vw_violated={vw1.get('violated')}{norm_part}"
                )
            blind = gate1.get("blind", {})
            print(
                f"  gate1 blind: aggregate={blind.get('aggregate_status')} "
                f"systems={blind.get('systems_evaluated')} "
                f"mean_static_T_rel_error={blind.get('mean_static_T_rel_error')} "
                f"mean_scf_density_rel_L2={blind.get('mean_scf_density_rel_L2')}"
            )
        gate2 = report["gates"].get("gate2", {})
        if isinstance(gate2.get("train"), dict):
            for system, entry in gate2["train"].get("systems", {}).items():
                print(
                    f"  gate2 train {system}: {entry.get('status')} "
                    f"T={_fmt_num(entry.get('T_candidate'), '.12g')} "
                    f"T_ref={_fmt_num(entry.get('T_ref'), '.12g')} "
                    f"abs_err={_fmt_num(entry.get('T_abs_error'))} "
                    f"rel_err={_fmt_num(entry.get('T_relative_error'))} "
                    f"T_P={_fmt_num(entry.get('T_P'))} "
                    f"vP_grad_L2={_fmt_num(entry.get('vP_grad_L2'))} "
                    f"min_vP={entry.get('min_vP')} "
                    f"min_vTF_excess={entry.get('min_vTF_excess')} "
                    f"finite_check={entry.get('finite_check')} "
                    f"passes_T_gate={entry.get('passes_T_gate')} "
                    f"baseline_control={entry.get('baseline_control')}"
                )
            vw2 = gate2.get("vw_lower_bound", {})
            if vw2:
                print(
                    f"  gate2 checks: min_T_P_over_systems={_fmt_num(vw2.get('min_T_P_over_systems'))} "
                    f"vw_violated={vw2.get('violated')}"
                )
            blind = gate2.get("blind", {})
            print(
                f"  gate2 blind: aggregate={blind.get('aggregate_status')} "
                f"systems={blind.get('systems_evaluated')} "
                f"summary_relative_error={blind.get('summary_relative_error')}"
            )
    overall = report["status"]
    if report.get("failed_gate"):
        print(f"overall: {overall} (failed_gate={report['failed_gate']}, reason={report.get('reason')})")
    else:
        print(f"overall: {overall}")
    print(f"report: {report_rel}")


def _run_solids_v3_gate2_raw(
    candidate_abs: Path,
    candidate_stem: str,
    round_id: str,
    round_dir: Path,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Run solids_v3 Gate 2 DFTpy SCF per system in isolated 60s/4GB subprocesses."""
    spec = SOLIDS_V3_GATE_SPECS["gate2"]
    common = ["--candidate", str(candidate_abs), "--round", round_id]
    train_out: dict[str, Any] = {}
    for name, _ in TRAIN_EQ_SYSTEMS:
        tmp = round_dir / f".result_gate2_{candidate_stem}_{name}.json"
        train_out[name] = _run_gate_subprocess(
            spec["script"],
            list(common) + ["--system", name],
            spec["timeout_s"],
            spec["ram_gb"],
            tmp,
        )
    blind_raw: list[dict[str, Any]] = []
    for idx, (name, _) in enumerate(BLIND_EQ_SYSTEMS):
        tmp = round_dir / f".result_gate2_{candidate_stem}_blind{idx}.json"
        blind_raw.append(
            _run_gate_subprocess(
                spec["script"],
                list(common) + ["--system", name],
                spec["timeout_s"],
                spec["ram_gb"],
                tmp,
            )
        )
    return train_out, blind_raw


def _summarize_solids_v3_gate2_metrics(
    train_out: dict[str, Any], blind_raw: list[dict[str, Any]]
) -> dict[str, Any]:
    train_conv = all(bool(v.get("converged", False)) for v in train_out.values())
    train_mono = all(bool(v.get("monotone", False)) for v in train_out.values())
    train_d0s = [float(v["D0_percent"]) for v in train_out.values() if v.get("D0_percent") is not None]
    train_des = [
        float(v["abs_dE_total_meV_per_atom"])
        for v in train_out.values()
        if v.get("abs_dE_total_meV_per_atom") is not None
    ]
    train_mean_d0 = (sum(train_d0s) / len(train_d0s)) if len(train_d0s) == len(train_out) else None
    train_mean_de = (sum(train_des) / len(train_des)) if len(train_des) == len(train_out) else None

    blind_conv = all(bool(v.get("converged", False)) for v in blind_raw)
    blind_mono = all(bool(v.get("monotone", False)) for v in blind_raw)
    blind_d0s = [float(v["D0_percent"]) for v in blind_raw if v.get("D0_percent") is not None]
    blind_des = [
        float(v["abs_dE_total_meV_per_atom"])
        for v in blind_raw
        if v.get("abs_dE_total_meV_per_atom") is not None
    ]
    blind_mean_d0 = (sum(blind_d0s) / len(blind_d0s)) if len(blind_d0s) == len(blind_raw) else None
    blind_mean_de = (sum(blind_des) / len(blind_des)) if len(blind_des) == len(blind_raw) else None

    train_ts = [
        float((v.get("process") or {})["elapsed_seconds"])
        for v in train_out.values()
        if isinstance(v.get("process"), dict) and v["process"].get("elapsed_seconds") is not None
    ]
    blind_ts = [
        float((v.get("process") or {})["elapsed_seconds"])
        for v in blind_raw
        if isinstance(v.get("process"), dict) and v["process"].get("elapsed_seconds") is not None
    ]

    return {
        "train_all_converged": train_conv,
        "train_all_monotone": train_mono,
        "train_mean_D0_percent": train_mean_d0,
        "train_mean_abs_dE_meV_per_atom": train_mean_de,
        "train_total_elapsed_seconds": round(sum(train_ts), 6) if train_ts else None,
        "train_max_elapsed_seconds": round(max(train_ts), 6) if train_ts else None,
        "blind_all_converged": blind_conv,
        "blind_all_monotone": blind_mono,
        "blind_mean_D0_percent": blind_mean_d0,
        "blind_mean_abs_dE_meV_per_atom": blind_mean_de,
        "blind_total_elapsed_seconds": round(sum(blind_ts), 6) if blind_ts else None,
        "blind_max_elapsed_seconds": round(max(blind_ts), 6) if blind_ts else None,
    }


def _get_solids_v3_gate2_baselines(round_id: str, round_dir: Path) -> dict[str, Any]:
    """Load frozen Gate 2 baselines (`tf_vw9`, `lkt`) or evaluate live if absent."""
    frozen = load_baselines_solids_v3()
    if isinstance(frozen, dict):
        g2b = frozen.get("gate2_baselines")
        if isinstance(g2b, dict) and "tf_vw9" in g2b and "lkt" in g2b:
            return g2b

    out: dict[str, Any] = {}
    for key, fname in (("tf_vw9", "tf_vw9.py"), ("lkt", "lkt.py")):
        ctrl_path = (VERIFIER_DIR / "controls" / fname).resolve()
        tr, bl = _run_solids_v3_gate2_raw(ctrl_path, f"_base_{key}", round_id, round_dir)
        out[key] = _summarize_solids_v3_gate2_metrics(tr, bl)
    return out


def _run_solids_v3_gate2(
    candidate_abs: Path,
    candidate_stem: str,
    round_id: str,
    round_dir: Path,
    is_baseline: bool,
) -> dict[str, Any]:
    spec = SOLIDS_V3_GATE_SPECS["gate2"]
    train_out, blind_raw = _run_solids_v3_gate2_raw(
        candidate_abs, candidate_stem, round_id, round_dir
    )
    summary = _summarize_solids_v3_gate2_metrics(train_out, blind_raw)

    # Al bcc - fcc phase ordering from train systems
    al_phase = None
    al_fcc = train_out.get("Al_fcc", {})
    al_bcc = train_out.get("Al_bcc", {})
    if (
        al_fcc.get("E_total_per_atom_Ha") is not None
        and al_bcc.get("E_total_per_atom_Ha") is not None
    ):
        de_ha = float(al_bcc["E_total_per_atom_Ha"]) - float(al_fcc["E_total_per_atom_Ha"])
        ref_ha = float(al_bcc["E_total_ref_per_atom_Ha"]) - float(al_fcc["E_total_ref_per_atom_Ha"])
        al_phase = {
            "DeltaE_bcc_minus_fcc_Ha_per_atom": de_ha,
            "DeltaE_bcc_minus_fcc_meV_per_atom": de_ha * HA_TO_MEV,
            "ref_DeltaE_bcc_minus_fcc_Ha_per_atom": ref_ha,
            "ref_DeltaE_bcc_minus_fcc_meV_per_atom": ref_ha * HA_TO_MEV,
            "error_meV_per_atom": (de_ha - ref_ha) * HA_TO_MEV,
            "abs_error_meV_per_atom": abs(de_ha - ref_ha) * HA_TO_MEV,
        }

    all_conv = bool(summary["train_all_converged"] and summary["blind_all_converged"])
    all_mono = bool(summary["train_all_monotone"] and summary["blind_all_monotone"])

    baseline_cmp: dict[str, Any] = {}
    beats_all = True
    if not is_baseline:
        baselines = _get_solids_v3_gate2_baselines(round_id, round_dir)
        for bname in ("tf_vw9", "lkt"):
            b = baselines[bname]
            tr_d0_ok = (
                summary["train_mean_D0_percent"] is not None
                and b.get("train_mean_D0_percent") is not None
                and float(summary["train_mean_D0_percent"]) < float(b["train_mean_D0_percent"])
            )
            bl_d0_ok = (
                summary["blind_mean_D0_percent"] is not None
                and b.get("blind_mean_D0_percent") is not None
                and float(summary["blind_mean_D0_percent"]) < float(b["blind_mean_D0_percent"])
            )
            tr_de_ok = (
                summary["train_mean_abs_dE_meV_per_atom"] is not None
                and b.get("train_mean_abs_dE_meV_per_atom") is not None
                and float(summary["train_mean_abs_dE_meV_per_atom"])
                < float(b["train_mean_abs_dE_meV_per_atom"])
            )
            bl_de_ok = (
                summary["blind_mean_abs_dE_meV_per_atom"] is not None
                and b.get("blind_mean_abs_dE_meV_per_atom") is not None
                and float(summary["blind_mean_abs_dE_meV_per_atom"])
                < float(b["blind_mean_abs_dE_meV_per_atom"])
            )
            b_ok = bool(tr_d0_ok and bl_d0_ok and tr_de_ok and bl_de_ok)
            beats_all = beats_all and b_ok
            baseline_cmp[bname] = {
                "baseline_train_mean_D0_percent": b.get("train_mean_D0_percent"),
                "baseline_blind_mean_D0_percent": b.get("blind_mean_D0_percent"),
                "baseline_train_mean_abs_dE_meV_per_atom": b.get("train_mean_abs_dE_meV_per_atom"),
                "baseline_blind_mean_abs_dE_meV_per_atom": b.get("blind_mean_abs_dE_meV_per_atom"),
                "beats_train_D0": tr_d0_ok,
                "beats_blind_D0": bl_d0_ok,
                "beats_train_dE": tr_de_ok,
                "beats_blind_dE": bl_de_ok,
                "beats_all": b_ok,
            }

    passed = bool(all_conv and all_mono and (is_baseline or beats_all))
    reasons: list[str] = []
    if not all_conv:
        reasons.append("dftpy_scf_not_converged")
    if not all_mono:
        reasons.append("dftpy_scf_nonmonotone")
    if (not is_baseline) and (not beats_all):
        reasons.append("does_not_beat_tf_vw9_and_lkt_scf_baselines")

    train_status = "PASS" if (summary["train_all_converged"] and summary["train_all_monotone"]) else "FAIL"
    blind_status = "PASS" if (summary["blind_all_converged"] and summary["blind_all_monotone"]) else "FAIL"
    if not is_baseline and baseline_cmp:
        if not all(c["beats_train_D0"] and c["beats_train_dE"] for c in baseline_cmp.values()):
            train_status = "FAIL"
        if not all(c["beats_blind_D0"] and c["beats_blind_dE"] for c in baseline_cmp.values()):
            blind_status = "FAIL"

    return {
        "gate": "gate2",
        "suite": "solids_v3",
        "title": "Full 3D DFTpy 2.2.0 Equilibrium SCF & Vacuum-Cluster Stability",
        "round": round_id,
        "baseline_control": is_baseline,
        "limits": {
            "timeout_seconds_per_system": spec["timeout_s"],
            "ram_cap_gb": spec["ram_gb"],
            "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
        },
        "train": {
            "status": train_status,
            "systems_evaluated": len(TRAIN_EQ_SYSTEMS),
            "all_converged": summary["train_all_converged"],
            "all_monotone": summary["train_all_monotone"],
            "mean_D0_percent": summary["train_mean_D0_percent"],
            "mean_abs_dE_meV_per_atom": summary["train_mean_abs_dE_meV_per_atom"],
            "total_elapsed_seconds": summary["train_total_elapsed_seconds"],
            "max_elapsed_seconds": summary["train_max_elapsed_seconds"],
            "Al_phase_ordering": al_phase,
            "systems": train_out,
        },
        "blind": {
            "aggregate_status": blind_status,
            "systems_evaluated": len(BLIND_EQ_SYSTEMS),
            "all_converged": summary["blind_all_converged"],
            "all_monotone": summary["blind_all_monotone"],
            "mean_D0_percent": summary["blind_mean_D0_percent"],
            "mean_abs_dE_meV_per_atom": summary["blind_mean_abs_dE_meV_per_atom"],
            "total_elapsed_seconds": summary["blind_total_elapsed_seconds"],
            "max_elapsed_seconds": summary["blind_max_elapsed_seconds"],
        },
        "baseline_comparison": baseline_cmp if not is_baseline else None,
        "status": "PASS" if passed else "FAIL",
        "reason": None if passed else (";".join(reasons) or "gate2_lpp_scf_failed"),
    }


def _run_solids_v3_gate3(
    candidate_abs: Path,
    candidate_stem: str,
    round_id: str,
    round_dir: Path,
    reservation: dict[str, Any],
) -> dict[str, Any]:
    spec = SOLIDS_V3_GATE_SPECS["gate3"]
    common = ["--candidate", str(candidate_abs), "--round", round_id]
    train_eos: dict[str, Any] = {}
    train_ok = True
    for eos_name, _ in TRAIN_EOS_SYSTEMS:
        tmp = round_dir / f".result_gate3_{candidate_stem}_{eos_name}.json"
        res = _run_gate_subprocess(
            spec["script"],
            list(common) + ["--eos", eos_name],
            spec["timeout_s"],
            spec["ram_gb"],
            tmp,
        )
        train_eos[eos_name] = res
        train_ok = train_ok and (res.get("status") == "PASS")

    # Blind EOS: run per-EOS in isolated 180s subprocesses, store strictly aggregate scalars.
    blind_v0_errs: list[float] = []
    blind_b0_errs: list[float] = []
    blind_e0_errs: list[float] = []
    blind_all_conv = True
    blind_all_fit = True
    blind_ok = True
    for idx, (eos_name, _) in enumerate(BLIND_EOS_SYSTEMS):
        tmp = round_dir / f".result_gate3_{candidate_stem}_blind{idx}.json"
        res = _run_gate_subprocess(
            spec["script"],
            list(common) + ["--eos", eos_name],
            spec["timeout_s"],
            spec["ram_gb"],
            tmp,
        )
        blind_ok = blind_ok and (res.get("status") == "PASS")
        blind_all_conv = blind_all_conv and bool(res.get("all_points_converged", False))
        blind_all_fit = blind_all_fit and bool(res.get("bm_fit_valid", False))
        m = res.get("metrics") or {}
        if m.get("V0_rel_error_percent") is not None:
            blind_v0_errs.append(float(m["V0_rel_error_percent"]))
        if m.get("B0_rel_error_percent") is not None:
            blind_b0_errs.append(float(m["B0_rel_error_percent"]))
        if m.get("E0_abs_error_meV_per_atom") is not None:
            blind_e0_errs.append(float(m["E0_abs_error_meV_per_atom"]))

    train_v0_errs = [
        float(v["metrics"]["V0_rel_error_percent"])
        for v in train_eos.values()
        if isinstance(v.get("metrics"), dict) and v["metrics"].get("V0_rel_error_percent") is not None
    ]
    train_b0_errs = [
        float(v["metrics"]["B0_rel_error_percent"])
        for v in train_eos.values()
        if isinstance(v.get("metrics"), dict) and v["metrics"].get("B0_rel_error_percent") is not None
    ]
    train_e0_errs = [
        float(v["metrics"]["E0_abs_error_meV_per_atom"])
        for v in train_eos.values()
        if isinstance(v.get("metrics"), dict) and v["metrics"].get("E0_abs_error_meV_per_atom") is not None
    ]

    passed = bool(train_ok and blind_ok)
    return {
        "gate": "gate3",
        "suite": "solids_v3",
        "title": "Full DFTpy 2.2.0 Birch-Murnaghan EOS Suite",
        "round": round_id,
        "status": "PASS" if passed else "FAIL",
        "reason": None if passed else "eos_scf_or_bm_fit_failed",
        "reservation": reservation,
        "limits": {
            "timeout_seconds_per_eos": spec["timeout_s"],
            "ram_cap_gb": spec["ram_gb"],
            "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
        },
        "train": {
            "status": "PASS" if train_ok else "FAIL",
            "systems_evaluated": len(TRAIN_EOS_SYSTEMS),
            "mean_V0_rel_error_percent": (
                sum(train_v0_errs) / len(train_v0_errs)
                if len(train_v0_errs) == len(TRAIN_EOS_SYSTEMS)
                else None
            ),
            "mean_B0_rel_error_percent": (
                sum(train_b0_errs) / len(train_b0_errs)
                if len(train_b0_errs) == len(TRAIN_EOS_SYSTEMS)
                else None
            ),
            "mean_E0_abs_error_meV_per_atom": (
                sum(train_e0_errs) / len(train_e0_errs)
                if len(train_e0_errs) == len(TRAIN_EOS_SYSTEMS)
                else None
            ),
            "systems": train_eos,
        },
        "blind": {
            "aggregate_status": "PASS" if blind_ok else "FAIL",
            "systems_evaluated": len(BLIND_EOS_SYSTEMS),
            "all_converged": blind_all_conv,
            "all_fits_valid": blind_all_fit,
            "mean_V0_rel_error_percent": (
                sum(blind_v0_errs) / len(blind_v0_errs)
                if len(blind_v0_errs) == len(BLIND_EOS_SYSTEMS)
                else None
            ),
            "mean_B0_rel_error_percent": (
                sum(blind_b0_errs) / len(blind_b0_errs)
                if len(blind_b0_errs) == len(BLIND_EOS_SYSTEMS)
                else None
            ),
            "mean_E0_abs_error_meV_per_atom": (
                sum(blind_e0_errs) / len(blind_e0_errs)
                if len(blind_e0_errs) == len(BLIND_EOS_SYSTEMS)
                else None
            ),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Strict sequential 4-gate KEDF evaluator")
    parser.add_argument("candidate", help="path to candidate Python module")
    parser.add_argument("--round", required=True, help="Ultramath round identifier")
    parser.add_argument(
        "--suite",
        choices=ALLOWED_SUITES,
        default="legacy_atoms",
        help="evaluation suite: legacy_atoms (Rounds 1-7 all-electron) or solids_v3 (LPP solids & clusters)",
    )
    parser.add_argument(
        "--allow-gate3",
        action="store_true",
        help="allow Gate 3 after Gates 0-2 pass and budget reservation succeeds",
    )
    args = parser.parse_args()
    suite = str(args.suite)
    specs = SOLIDS_V3_GATE_SPECS if suite == "solids_v3" else GATE_SPECS

    run_started = _utc_now()
    t0 = time.monotonic()
    try:
        round_id = _safe_round_id(args.round)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    candidate_abs = Path(args.candidate).resolve()
    if not candidate_abs.is_file():
        print(f"ERROR: candidate file not found: {args.candidate}", file=sys.stderr)
        return 2
    candidate_stem = candidate_abs.stem
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", candidate_stem):
        candidate_stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", candidate_stem)
    round_dir = RUNS_ROOT / round_id
    round_dir.mkdir(parents=True, exist_ok=True)
    _initialize_budget_ledger(round_dir, round_id)
    report_path = round_dir / f"{candidate_stem}_report.json"
    try:
        candidate_display = str(candidate_abs.relative_to(REPO_ROOT))
    except ValueError:
        candidate_display = str(args.candidate)

    report: dict[str, Any] = {
        "verifier_version": VERIFIER_VERSION,
        "schema_version": SCHEMA_VERSION,
        "suite": suite,
        "round": round_id,
        "candidate": {
            "path": candidate_display,
            "absolute_path": str(candidate_abs),
            "stem": candidate_stem,
        },
        "cli": {
            "argv": sys.argv,
            "suite": suite,
            "allow_gate3": bool(args.allow_gate3),
        },
        "run_started_at_utc": run_started,
        "status": "FAIL",
        "failed_gate": None,
        "reason": None,
        "gates": {},
    }

    common_args = ["--candidate", str(candidate_abs), "--round", round_id]
    gate_order = ["gate0", "gate1", "gate2"]
    failed_at = None

    # Hard integrity blocker: verify the frozen reference dataset before any
    # candidate code or gate subprocess is allowed to run.
    integrity = (
        verify_lpp_reference_integrity()
        if suite == "solids_v3"
        else _verify_reference_integrity()
    )
    report["reference_integrity"] = integrity
    if not integrity["ok"]:
        failed_at = "reference_integrity"
        report["failed_gate"] = "reference_integrity"
        report["reason"] = "reference_data_integrity_failure"

    # Lightweight static AST check verifying standardized operator imports
    # from `verifier.operators` (exempting legacy `verifier/controls/`).
    operator_check = check_operator_imports(candidate_abs)
    report["operator_import_check"] = operator_check

    gate0_passed = False
    gate1_passed = False
    gate2_passed = False
    is_baseline_candidate = False

    for gate_name in gate_order:
        # Diagnostic Gate 2 rule: whenever Gate 0 passes, Gate 2 still runs
        # diagnostically even if Gate 1 failed.  Gate 0 failure (or reference
        # integrity failure) halts immediately before Gate 1 and Gate 2.
        diagnostic_gate2 = (
            gate_name == "gate2" and gate0_passed and failed_at == "gate1"
        )
        if failed_at is not None and not diagnostic_gate2:
            report["gates"][gate_name] = {
                "status": "NOT_RUN",
                "reason": "halted_by_failed_gate",
            }
            continue
        spec = specs[gate_name]
        if suite == "solids_v3" and gate_name == "gate2":
            payload = _run_solids_v3_gate2(
                candidate_abs, candidate_stem, round_id, round_dir, is_baseline_candidate
            )
        else:
            tmp_path = round_dir / f".result_{gate_name}_{candidate_stem}.json"
            extra = list(common_args)
            if suite == "legacy_atoms" and gate_name == "gate1":
                extra += ["--round-dir", str(round_dir)]
            payload = _run_gate_subprocess(
                spec["script"], extra, spec["timeout_s"], spec["ram_gb"], tmp_path
            )
            # Under solids_v3, operator_import_check compliance is a hard Gate 0 blocker.
            if (
                suite == "solids_v3"
                and gate_name == "gate0"
                and payload.get("status") == "PASS"
                and not operator_check.get("compliant", False)
            ):
                payload["status"] = "FAIL"
                payload["failed_check"] = "operator_import_check"
                payload["reason"] = "operator_import_check_failed"
                payload.setdefault("checks", []).append(
                    {
                        "name": "operator_import_check",
                        "status": "FAIL",
                        "reason": operator_check.get("status"),
                        "warning": operator_check.get("warning"),
                    }
                )

        passed = _gate_passed(gate_name, payload)
        if gate_name == "gate0":
            gate0_passed = passed
            g0_meta = payload.get("metadata") or {}
            is_baseline_candidate = bool(g0_meta.get("is_baseline_control", False))
        elif gate_name == "gate1":
            gate1_passed = passed
        elif gate_name == "gate2":
            gate2_passed = passed and not diagnostic_gate2

        if diagnostic_gate2:
            raw_status = str(payload.get("status", "FAIL"))
            payload["raw_status"] = raw_status
            payload["diagnostic"] = True
            payload["diagnostic_mode"] = "diagnostic_after_gate1_fail"
            if raw_status in ("PASS", "FAIL", "SKIPPED_NO_REF_DATA"):
                payload["status"] = f"{raw_status} (diagnostic_after_gate1_fail)"
            else:
                payload["status"] = "FAIL (diagnostic_after_gate1_fail)"

        report["gates"][gate_name] = payload
        if not passed and failed_at is None:
            failed_at = gate_name
            report["failed_gate"] = gate_name
            report["reason"] = payload.get("reason") or f"{gate_name}_failed"

    meta = {}
    symbolic = {}
    if isinstance(report["gates"].get("gate0"), dict):
        meta = dict(report["gates"]["gate0"].get("metadata", {}) or {})
        symbolic = report["gates"]["gate0"].get("symbolic", {}) or {}
    meta["operator_import_check"] = operator_check
    report["metadata"] = meta
    report["symbolic"] = symbolic

    gates_012_passed = bool(
        gate0_passed and gate1_passed and gate2_passed and failed_at is None
    )

    if gates_012_passed and not args.allow_gate3:
        report["gates"]["gate3"] = {
            "status": "SKIPPED_DISABLED",
            "reason": "allow_gate3_not_passed",
            "budget_used": _budget_used(round_dir),
            "budget_max": GATE3_MAX_UNIQUE,
        }
    elif not gates_012_passed:
        report["gates"]["gate3"] = {"status": "NOT_RUN", "reason": "halted_by_failed_gate"}
    else:
        # Gates 0-2 passed; Gate 3 requires explicit coordinator approval,
        # DFTpy availability, and a persistent unique-evaluation budget slot.
        if importlib.util.find_spec("dftpy") is None:
            report["gates"]["gate3"] = {
                "status": "FAIL",
                "reason": "missing_dftpy_dependency",
                "error": "Python package 'dftpy' is not installed in this environment.",
                "install_hint": "pip install dftpy",
                "budget_used": _budget_used(round_dir),
                "budget_max": GATE3_MAX_UNIQUE,
            }
            failed_at = "gate3"
            report["failed_gate"] = "gate3"
            report["reason"] = "missing_dftpy_dependency"
        else:
            structural_sha = symbolic.get("structural_sha256")
            exact_sha = symbolic.get("exact_sha256", "")
            if not structural_sha:
                # Structural hash is generated in Gate 0; fail closed if absent.
                report["gates"]["gate3"] = {
                    "status": "FAIL",
                    "reason": "missing_structural_symbolic_hash",
                }
                failed_at = "gate3"
                report["failed_gate"] = "gate3"
                report["reason"] = "missing_structural_symbolic_hash"
            else:
                reservation = _reserve_gate3_slot(
                    round_dir, round_id, structural_sha, exact_sha,
                    candidate_stem, meta
                )
                if not reservation.get("granted"):
                    report["gates"]["gate3"] = {
                        "status": "FAIL",
                        "reason": reservation.get("reason"),
                        "reservation": reservation,
                    }
                    failed_at = "gate3"
                    report["failed_gate"] = "gate3"
                    report["reason"] = reservation.get("reason")
                else:
                    ledger_path = round_dir / "gate3_budget.json"
                    if suite == "solids_v3":
                        gate3_payload = _run_solids_v3_gate3(
                            candidate_abs, candidate_stem, round_id, round_dir, reservation
                        )
                        entry_updates = {
                            "status": "evaluated" if gate3_payload["status"] == "PASS" else "failed",
                            "completed_at": _utc_now(),
                            "suite": "solids_v3",
                            "gate3_status": gate3_payload["status"],
                            "train_eos": {
                                name: {
                                    "status": e.get("status"),
                                    "V0_rel_error_percent": (e.get("metrics") or {}).get("V0_rel_error_percent"),
                                    "B0_rel_error_percent": (e.get("metrics") or {}).get("B0_rel_error_percent"),
                                    "E0_abs_error_meV_per_atom": (e.get("metrics") or {}).get("E0_abs_error_meV_per_atom"),
                                }
                                for name, e in gate3_payload["train"]["systems"].items()
                            },
                            "blind_eos_aggregate": gate3_payload["blind"],
                        }
                    else:
                        gate3_payload = {
                            "gate": "gate3",
                            "title": "3D Periodic OFDFT SCF via DFTpy",
                            "round": round_id,
                            "status": "PASS",
                            "reason": None,
                            "reservation": reservation,
                            "cells": {},
                            "limits": {
                                "timeout_seconds_per_cell": GATE_SPECS["gate3"]["timeout_s"],
                                "ram_cap_gb": GATE_SPECS["gate3"]["ram_gb"],
                                "max_optimizer_iterations": 200,
                            },
                        }
                        for cell in GATE3_CELLS:
                            if gate3_payload["status"] != "PASS":
                                gate3_payload["cells"][cell] = {
                                    "status": "NOT_RUN",
                                    "reason": "halted_by_failed_cell",
                                }
                                continue
                            cell_tmp = round_dir / f".result_gate3_{candidate_stem}_{cell}.json"
                            cell_out = _run_gate_subprocess(
                                GATE_SPECS["gate3"]["script"],
                                list(common_args) + ["--cell", cell],
                                GATE_SPECS["gate3"]["timeout_s"],
                                GATE_SPECS["gate3"]["ram_gb"],
                                cell_tmp,
                            )
                            gate3_payload["cells"][cell] = cell_out
                            if cell_out.get("status") != "PASS":
                                gate3_payload["status"] = "FAIL"
                                gate3_payload["reason"] = cell_out.get("reason") or "gate3_cell_failed"
                        entry_updates = {
                            "status": "evaluated" if gate3_payload["status"] == "PASS" else "failed",
                            "completed_at": _utc_now(),
                            "gate3_status": gate3_payload["status"],
                            "cells": {
                                name: {
                                    "status": cell.get("status"),
                                    "reason": cell.get("reason"),
                                    "total_energy_Ha": cell.get("total_energy_Ha"),
                                    "converged": cell.get("converged"),
                                }
                                for name, cell in gate3_payload["cells"].items()
                            },
                        }
                    _update_gate3_slot(round_dir, ledger_path, structural_sha, entry_updates)
                    report["gates"]["gate3"] = gate3_payload
                    if gate3_payload["status"] != "PASS":
                        failed_at = "gate3"
                        report["failed_gate"] = "gate3"
                        report["reason"] = gate3_payload.get("reason")

    if failed_at is None:
        report["status"] = "PASS"
        report["failed_gate"] = None
        report["reason"] = None
    else:
        report["status"] = "FAIL"
        report["failed_gate"] = failed_at
        report["reason"] = report.get("reason") or f"{failed_at}_failed"

    report["run_finished_at_utc"] = _utc_now()
    report["elapsed_seconds_total"] = round(time.monotonic() - t0, 6)
    report["gate3_budget"] = _budget_snapshot(round_dir)
    _atomic_write_json(report_path, report)

    try:
        report_rel = str(report_path.relative_to(REPO_ROOT))
    except ValueError:
        report_rel = str(report_path)
    _print_summary(report, report_rel)
    return 0 if report["status"] == "PASS" else 2


def _budget_snapshot(round_dir: Path) -> dict[str, Any]:
    ledger = _read_json(round_dir / "gate3_budget.json") or {}
    entries = ledger.get("entries", [])
    ledger_path = round_dir / "gate3_budget.json"
    try:
        ledger_display = str(ledger_path.relative_to(REPO_ROOT))
    except ValueError:
        ledger_display = str(ledger_path)
    return {
        "ledger_path": ledger_display,
        "max_unique_evaluations": ledger.get("max_unique_evaluations", GATE3_MAX_UNIQUE),
        "used_unique_evaluations": len(entries),
        "entries": [
            {
                "slot": e.get("slot"),
                "candidate": e.get("candidate"),
                "structural_sha256": e.get("structural_sha256"),
                "exact_sha256": e.get("exact_sha256"),
                "status": e.get("status"),
                "reserved_at": e.get("reserved_at"),
            }
            for e in entries
        ],
    }


def _budget_used(round_dir: Path) -> int:
    ledger = _read_json(round_dir / "gate3_budget.json") or {}
    return len(ledger.get("entries", []))


if __name__ == "__main__":
    raise SystemExit(main())
