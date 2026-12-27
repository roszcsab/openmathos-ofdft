#!/usr/bin/env python3
"""Independently verify a controlled timing summary before manuscript integration.

Usage after installing both scripts in external_validation_blps/:
  python3 -B external_validation_blps/verify_timing_summary.py \
    external_validation_blps/timing_controlled/prb_v1/summary.json

No scientific calculation is run. The verifier recomputes all summary statistics,
checks all 118 default tasks and three measured rounds, verifies raw-result hashes,
and rechecks hashes of the frozen runner, references, verifier, controls, and result.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import sys
from typing import Any


def load_driver(path: Path):
    spec = importlib.util.spec_from_file_location("controlled_timing_driver", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def same(left: Any, right: Any) -> bool:
    return left == right


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--driver", type=Path, default=None)
    parser.add_argument("--report-json", type=Path, default=None,
                        help="optional new report path; must not overwrite an existing file")
    args = parser.parse_args()
    summary_path = args.summary.resolve()
    root = (args.repo_root or summary_path.parents[3]).resolve()
    driver_path = (args.driver or root / "external_validation_blps/benchmark_timing.py").resolve()
    driver = load_driver(driver_path)
    data = json.loads(summary_path.read_text())
    checks: list[dict[str, Any]] = []

    def check(name: str, condition: bool, detail: Any = None) -> None:
        checks.append({"id": name, "pass": bool(condition), "detail": detail})

    check("schema", data.get("schema") == driver.SCHEMA, data.get("schema"))
    check("not_dry_run", data.get("dry_run") is False)
    check("not_marked_synthetic", data.get("synthetic_test_only") is not True)
    check("complete", data.get("protocol_complete") is True)
    check("scope_declared", data.get("scope") in driver.SCOPES, data.get("scope"))
    check("scope_coverage", data.get("scope_coverage") is True)
    check("full_default_coverage_consistent",
          data.get("full_default_coverage") is (data.get("scope") == "full"))
    check("integration_ready_flag", data.get("integration_ready") is True)
    execution = data.get("execution", {})
    check("one_worker", execution.get("scientific_workers_at_once") == 1)
    check("no_concurrent_executor", execution.get("concurrent_executor") is False)
    check("three_measured_rounds", execution.get("measured_rounds") == 3)
    check("one_warmup", execution.get("warmups_per_task") == 1)
    check("fixed_order", execution.get("order") == "fixed task order; all warm-ups, then measured rounds")
    check("thread_environment", data.get("thread_environment") == driver.THREAD_ENV,
          data.get("thread_environment"))
    host = data.get("host", {})
    check("host_cpu_model", bool(host.get("cpu_model")), host.get("cpu_model"))
    check("host_nproc", bool(host.get("nproc")), host.get("nproc"))
    check("host_load_recorded", bool(host.get("initial_load", {}).get("proc_loadavg")))
    check("dftpy_2_2_0", data.get("dftpy_version") == "2.2.0", data.get("dftpy_version"))
    runner = root / "external_validation_blps/run_blps_validation.py"
    runner_hash = driver.sha256(runner)
    check("runner_current_hash", data.get("runner", {}).get("sha256") == runner_hash, runner_hash)
    check("driver_current_hash", data.get("driver", {}).get("sha256") == driver.sha256(driver_path))
    archived = json.loads((root / "external_validation_blps/results_blps.json").read_text())
    required = driver.task_plan(*driver.SCOPES[data.get("scope", "full")])
    planned = {(row["kind"], row["functional"], row["system"]) for row in data.get("plan", [])}
    check("planned_tasks_exact", len(required) > 0 and planned == set(required),
          {"scope": data.get("scope"), "required": len(required), "planned": len(planned)})
    stats_ok = True
    raw_hash_ok = True
    outcome_ok = True
    per_trial_ok = True
    tasks = data.get("tasks", {})
    for kind, functional, system in required:
        entry = tasks.get(kind, {}).get(functional, {}).get(system)
        if entry is None:
            outcome_ok = False
            continue
        measured = entry.get("measured", [])
        warmups = entry.get("warmup", [])
        if len(measured) != 3 or len(warmups) != 1:
            per_trial_ok = False
            continue
        old = archived[kind][functional][system]
        for repeat, row in enumerate(measured, 1):
            if (row.get("phase") != "measured" or row.get("repeat") != repeat
                    or row.get("task") != {"kind": kind, "functional": functional, "system": system}
                    or row.get("thread_environment") != driver.THREAD_ENV
                    or row.get("infrastructure_ok") is not True
                    or row.get("parent_wall_seconds", 0) <= 0
                    or not row.get("load_before", {}).get("proc_loadavg")
                    or not row.get("load_after", {}).get("proc_loadavg")
                    or row.get("timeout_seconds") != driver.TIMEOUTS[kind]):
                per_trial_ok = False
            if (row.get("status"), row.get("converged")) != (old.get("status"), old.get("converged")):
                outcome_ok = False
            raw = root / row["result_json"]
            if not row.get("timed_out"):
                if not raw.is_file() or driver.sha256(raw) != row.get("result_json_sha256"):
                    raw_hash_ok = False
                else:
                    result = json.loads(raw.read_text())
                    if (result.get("kind"), result.get("functional"), result.get("system")) != (kind, functional, system):
                        outcome_ok = False
                    if result.get("runner_sha256") != runner_hash:
                        outcome_ok = False
                    if kind == "scf" and result.get("dftpy_version") != "2.2.0":
                        outcome_ok = False
        parent_values = [row["parent_wall_seconds"] for row in measured]
        internal_values = [row["worker_elapsed_seconds"] for row in measured
                           if row.get("worker_elapsed_seconds") is not None]
        if not same(entry.get("parent_wall_seconds"), driver.stats(parent_values)):
            stats_ok = False
        if not same(entry.get("worker_elapsed_seconds"), driver.stats(internal_values)):
            stats_ok = False
        if entry.get("any_timeout") != any(row.get("timed_out") for row in measured):
            stats_ok = False
    check("per_trial_protocol", per_trial_ok)
    check("raw_result_hashes_and_identities", raw_hash_ok)
    check("archived_outcomes_reproduced", outcome_ok)
    check("per_system_statistics_recomputed", stats_ok)
    aggregate_ok = planned == set(required)
    if aggregate_ok:
        for functional in sorted({f for _, f, _ in planned}):
            if all(("scf", functional, s) in planned for s in driver.SYSTEMS):
                for group, systems in (("bulk_6", driver.BULK), ("periodic_array_2", driver.SYSTEMS[6:]),
                                       ("all_8", driver.SYSTEMS)):
                    expected = driver.aggregate(tasks["scf"], "scf", functional, systems, 3)
                    if data["aggregates"]["scf"][functional][group] != expected:
                        aggregate_ok = False
            if all(("eos", functional, s) in planned for s in driver.EOS_SYSTEMS):
                expected = driver.aggregate(tasks["eos"], "eos", functional, driver.EOS_SYSTEMS, 3)
                if data["aggregates"]["eos"][functional]["all_4"] != expected:
                    aggregate_ok = False
    check("aggregate_statistics_recomputed", aggregate_ok)
    current = driver.protected_hashes(root, runner)
    check("protected_before_after", data.get("protected_input_sha256_before") == data.get("protected_input_sha256_after"))
    check("protected_unchanged_at_verification", data.get("protected_input_sha256_after") == current,
          {"files": len(current)})
    check("no_integration_exclusions", data.get("integration_exclusions") == [],
          data.get("integration_exclusions"))
    human_report_path = summary_path.parent / "REPORT_CONTROLLED_TIMING.md"
    human_report = human_report_path.read_text() if human_report_path.is_file() else ""
    check("human_report_current", driver.sha256(summary_path) in human_report
          and "## Group aggregates" in human_report and "REPORT_BLPS_EXTERNAL.md" in human_report)
    report = {"schema": "blps-controlled-timing-verification-1.0",
              "summary": str(summary_path), "summary_sha256": driver.sha256(summary_path),
              "clean": all(row["pass"] for row in checks), "checks": checks}
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.report_json:
        destination = args.report_json.resolve()
        if destination.exists():
            parser.error(f"refusing to overwrite report: {destination}")
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(text)
    print(text, end="")
    return 0 if report["clean"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
