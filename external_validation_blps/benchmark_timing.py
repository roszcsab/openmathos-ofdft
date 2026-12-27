#!/usr/bin/env python3
"""Controlled, sequential BLPS OF-DFT wall-time benchmark.

Install at external_validation_blps/benchmark_timing.py. This driver never uses
the frozen runner's parent/scheduling mode and never writes results_blps.json,
work/, logs/, references, verifier files, or candidates. Each scientific task is
one fresh worker subprocess; the parent waits for it before starting another.

Full controlled run (on an otherwise idle host):
  python3 -B external_validation_blps/benchmark_timing.py \
    --output-dir external_validation_blps/timing_controlled/prb_v1

Plumbing only (one small SCF, not publication evidence):
  python3 -B external_validation_blps/benchmark_timing.py --dry-run \
    --output-dir external_validation_blps/timing_controlled/dry_run

The real protocol is one warm-up execution of every selected task in fixed order,
then three measured rounds in that same fixed order. WT periodic arrays retain
the frozen protocol exclusion. SCF and seven-point EOS tasks have independent
120 s and 300 s hard limits. Primary wall time is measured around the complete
fresh worker process. The runner's internal elapsed time is retained separately.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import signal
import statistics
import subprocess
import sys
from typing import Any

SCHEMA = "blps-controlled-timing-1.0"
SYSTEMS = ("Al_fcc", "Al_bcc", "Li_bcc", "Mg_fcc", "Si_diamond", "Si_betaSn",
           "Al4_cluster_box", "Si2_dimer_box")
BULK = SYSTEMS[:6]
EOS_SYSTEMS = ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond")
FUNCTIONALS = ("synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex",
               "tf_vw9", "lkt", "synth_a", "WT", "LMGP", "MGP", "HC")
CANDIDATES = {
    "synth_nl_a": "round9_nonlocal_breakthrough/candidates/synth_nl_a.py",
    "w2_windowed_vw_reg": "round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py",
    "w1_coercive_q4_filteredconvex": "round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py",
    "tf_vw9": "verifier/controls/tf_vw9.py",
    "lkt": "verifier/controls/lkt.py",
    "synth_a": "round8_solids_v3/candidates/synth_a.py",
}
THREAD_ENV = {
    "PYTHONDONTWRITEBYTECODE": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}
SCOPES = {
    "full": (FUNCTIONALS, ("scf", "eos")),
    "scf_complete5": (("synth_nl_a", "w2_windowed_vw_reg", "w1_coercive_q4_filteredconvex",
                       "lkt", "synth_a"), ("scf",)),
}
TIMEOUTS = {"scf": 120, "eos": 300}


def utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def rel(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return str(path.resolve())


def load_sample() -> dict[str, Any]:
    sample: dict[str, Any] = {"utc": utc(), "getloadavg": list(os.getloadavg())}
    try:
        sample["proc_loadavg"] = Path("/proc/loadavg").read_text().strip()
    except OSError:
        sample["proc_loadavg"] = None
    return sample


def cpu_model() -> str | None:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith(("model name", "Hardware", "Processor")) and ":" in line:
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or None


def host_record() -> dict[str, Any]:
    try:
        affinity = sorted(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        affinity = None
    try:
        nproc = subprocess.check_output(["nproc"], text=True).strip()
    except (OSError, subprocess.SubprocessError):
        nproc = None
    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_model": cpu_model(),
        "python": sys.version,
        "os_cpu_count": os.cpu_count(),
        "nproc": nproc,
        "affinity_cpu_count": len(affinity) if affinity is not None else None,
        "affinity_cpus": affinity,
        "initial_load": load_sample(),
    }


def protected_hashes(root: Path, runner: Path) -> dict[str, str]:
    files = {runner, root / "external_validation_blps/results_blps.json"}
    files.update(root / path for path in CANDIDATES.values())
    files.update((root / "verifier").rglob("*.py"))
    files.update(path for path in (root / "reference_data_blps").rglob("*") if path.is_file())
    return {rel(path, root): sha256(path) for path in sorted(files) if path.is_file()}


def stats(values: list[float]) -> dict[str, Any]:
    if not values:
        return {"n": 0, "values_seconds": [], "median_seconds": None,
                "min_seconds": None, "max_seconds": None,
                "spread_min_max_seconds": None, "mad_seconds": None}
    median = float(statistics.median(values))
    deviations = [abs(value - median) for value in values]
    return {
        "n": len(values),
        "values_seconds": values,
        "median_seconds": median,
        "min_seconds": min(values),
        "max_seconds": max(values),
        "spread_min_max_seconds": [min(values), max(values)],
        "mad_seconds": float(statistics.median(deviations)),
    }


def task_plan(functionals: tuple[str, ...], kinds: tuple[str, ...]) -> list[tuple[str, str, str]]:
    plan = []
    for kind in kinds:
        for functional in functionals:
            systems = EOS_SYSTEMS if kind == "eos" else SYSTEMS
            for system in systems:
                if kind == "scf" and functional == "WT" and system in SYSTEMS[6:]:
                    continue
                plan.append((kind, functional, system))
    return plan


def validate_output(root: Path, output: Path) -> None:
    protected_dirs = [root / name for name in
                      ("verifier", "reference_data", "reference_data_blps", "reference_data_lpp",
                       "external_validation_blps/work", "external_validation_blps/logs")]
    protected_dirs += [path for path in root.glob("round*") if path.is_dir()]
    for directory in protected_dirs:
        if directory.exists() and (output == directory or directory in output.parents or output in directory.parents):
            raise ValueError(f"output directory overlaps protected tree: {directory}")
    if output == root / "external_validation_blps":
        raise ValueError("output must be a new subdirectory, not external_validation_blps itself")
    if output.exists() and any(output.iterdir()):
        raise ValueError(f"refusing to overwrite or mix with nonempty output directory: {output}")


def execute(root: Path, runner: Path, output: Path, task: tuple[str, str, str],
            phase: str, repeat: int, timeout: int) -> dict[str, Any]:
    kind, functional, system = task
    stem = f"{phase}__{repeat:02d}__{kind}__{functional}__{system}"
    result_path = output / "workers" / (stem + ".json")
    log_path = output / "logs" / (stem + ".log")
    result_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, "-B", str(runner), "--worker", kind,
               "--functional", functional, "--system", system,
               "--result-json", str(result_path)]
    environment = os.environ.copy()
    environment.update(THREAD_ENV)
    record: dict[str, Any] = {
        "task": {"kind": kind, "functional": functional, "system": system},
        "phase": phase, "repeat": repeat, "command": command,
        "cwd": str(root), "thread_environment": dict(THREAD_ENV),
        "timeout_seconds": timeout, "started_utc": utc(), "load_before": load_sample(),
    }
    import time
    start = time.monotonic()
    timed_out = False
    with log_path.open("w") as log:
        process = subprocess.Popen(command, cwd=root, env=environment,
                                   stdout=log, stderr=subprocess.STDOUT,
                                   start_new_session=True)
        try:
            returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            returncode = process.wait()
    parent_seconds = time.monotonic() - start
    record.update({
        "finished_utc": utc(), "load_after": load_sample(),
        "parent_wall_seconds": parent_seconds, "returncode": returncode,
        "timed_out": timed_out, "result_json": rel(result_path, root),
        "log_file": rel(log_path, root),
    })
    result = None
    if result_path.is_file():
        result = json.loads(result_path.read_text())
        record["result_json_sha256"] = sha256(result_path)
    if timed_out:
        record.update({"status": "TIMEOUT", "converged": False, "censored": True,
                       "infrastructure_ok": True})
    elif result is None:
        record.update({"status": "FAIL", "reason": f"missing_result_returncode_{returncode}",
                       "converged": False, "censored": False, "infrastructure_ok": False})
    else:
        expected = (result.get("kind") == kind and result.get("functional") == functional
                    and result.get("system") == system and result.get("complete") is True)
        if not expected or returncode != 0:
            raise RuntimeError(f"invalid worker result for {task}: returncode={returncode}, identity_ok={expected}")
        record.update({
            "status": result.get("status"), "reason": result.get("reason"),
            "converged": result.get("converged"), "censored": False,
            "infrastructure_ok": True,
            "worker_elapsed_seconds": result.get("elapsed_seconds"),
            "iterations": result.get("iterations"),
            "dftpy_version": result.get("dftpy_version"),
            "runner_sha256": result.get("runner_sha256"),
        })
        internal = result.get("elapsed_seconds")
        record["outside_worker_elapsed_seconds"] = (parent_seconds - internal) if internal is not None else None
    print(f"{phase} {repeat} {kind}/{functional}/{system}: {record['status']} "
          f"parent={parent_seconds:.3f}s load={record['load_before']['getloadavg']}", flush=True)
    return record


def aggregate(tasks: dict[str, Any], kind: str, functional: str,
              systems: tuple[str, ...], trials: int) -> dict[str, Any]:
    complete_values, available_values = [], []
    available_systems = []
    for repeat in range(1, trials + 1):
        rows = [(system, tasks[functional].get(system, {}).get("measured", [])) for system in systems]
        passed = [(system, measured[repeat - 1]) for system, measured in rows
                  if len(measured) >= repeat
                  and measured[repeat - 1].get("status") == "PASS"
                  and (kind != "scf" or measured[repeat - 1].get("converged") is True)]
        if len(passed) == len(systems):
            complete_values.append(sum(row["parent_wall_seconds"] for _, row in passed) / len(systems))
        if passed:
            available_values.append(sum(row["parent_wall_seconds"] for _, row in passed) / len(passed))
            available_systems.append([system for system, _ in passed])
    return {
        "definition": "unweighted per-round arithmetic mean of fresh-process parent wall times; median/min/max across rounds",
        "complete_group_all_rounds": len(complete_values) == trials,
        "complete": stats(complete_values) if len(complete_values) == trials else stats([]),
        "available": stats(available_values),
        "available_systems_by_round": available_systems,
    }


def markdown_report(data: dict[str, Any], summary_path: Path) -> str:
    """Human-readable per-system and aggregate record; never alters archived reports."""
    lines = [
        "# Controlled isolated BLPS wall-time record", "",
        "**DRY RUN — NOT PUBLICATION EVIDENCE.**" if data["dry_run"] else
        "**Controlled full-suite record; use only when `integration_ready` is true and the independent verifier is CLEAN.**", "",
        "The archived `results_blps.json` and `REPORT_BLPS_EXTERNAL.md` retain their original one-shot concurrent scheduling diagnostics. "
        "They are superseded for publication wall-time statements only by this new record; their scientific values are not rewritten.", "",
        f"- Schema: `{data['schema']}`", f"- Started: `{data['started_utc']}`; finished: `{data['finished_utc']}`",
        f"- DFTpy: `{data['dftpy_version']}`; runner SHA-256: `{data['runner']['sha256']}`",
        f"- Driver SHA-256: `{data['driver']['sha256']}`", f"- Summary SHA-256: `{sha256(summary_path)}`",
        f"- CPU: `{data['host'].get('cpu_model')}`; nproc: `{data['host'].get('nproc')}`; affinity count: `{data['host'].get('affinity_cpu_count')}`",
        f"- Initial load (1/5/15 min): `{data['host']['initial_load']['getloadavg']}`",
        f"- Integration ready: `{data['integration_ready']}`; protected inputs unchanged: `{data['protected_inputs_unchanged']}`", "",
        "## Protocol", "",
        "One scientific worker at a time; no concurrent executor. Fixed task order, one warm-up of every task, then three measured rounds. "
        "Every worker has `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` (plus single-thread NumExpr/vecLib settings). "
        "Primary time is parent wall time around the complete fresh worker process. Internal worker time and parent-minus-internal overhead are retained in JSON. "
        "Timeouts (SCF 120 s, EOS 300 s) are right-censored, not completed-cost measurements. Group statistics are medians over three per-round unweighted arithmetic means.", "",
        "All entries below are seconds in the form **median [minimum, maximum]**; MAD is the median absolute deviation from the median.", "",
    ]
    for kind in ("scf", "eos"):
        lines += [f"## {kind.upper()} per-system times", "",
                  "| Functional | System | Outcome | Parent wall median [min,max] (s) | MAD (s) | Worker-internal median (s) |",
                  "|---|---|---|---:|---:|---:|"]
        for functional in FUNCTIONALS:
            for system, entry in data["tasks"].get(kind, {}).get(functional, {}).items():
                stat = entry["parent_wall_seconds"]
                outcome = "TIMEOUT (censored)" if entry["any_timeout"] else str(entry["measured"][0]["status"])
                cell = (f"{stat['median_seconds']:.6f} [{stat['min_seconds']:.6f}, {stat['max_seconds']:.6f}]"
                        if stat["n"] else "--")
                internal = entry["worker_elapsed_seconds"]["median_seconds"]
                lines.append(f"| `{functional}` | `{system}` | {outcome} | {cell} | {stat['mad_seconds']:.6f} | "
                             f"{internal:.6f} |" if internal is not None else
                             f"| `{functional}` | `{system}` | {outcome} | {cell} | {stat['mad_seconds']:.6f} | -- |")
        lines.append("")
    lines += ["## Group aggregates", "",
              "| Kind | Functional | Group | Complete-group median [min,max] (s) | Available/converged median [min,max] (s) |",
              "|---|---|---|---:|---:|"]
    for kind in ("scf", "eos"):
        for functional, groups in data["aggregates"].get(kind, {}).items():
            for group, entry in groups.items():
                cells = []
                for key in ("complete", "available"):
                    stat = entry[key]
                    cells.append(f"{stat['median_seconds']:.6f} [{stat['min_seconds']:.6f}, {stat['max_seconds']:.6f}]"
                                 if stat["n"] else "--")
                lines.append(f"| {kind} | `{functional}` | `{group}` | {cells[0]} | {cells[1]} |")
    lines += ["", "Complete-group cells require the full group to pass in every measured round. Available cells use only passing/converged systems and are not complete-group means.", ""]
    return "\n".join(lines)


def main() -> int:
    default_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=default_root,
                        help="repository root; default is the parent of external_validation_blps")
    parser.add_argument("--output-dir", type=Path,
                        default=Path("external_validation_blps/timing_controlled/prb_v1"))
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--scope", choices=tuple(SCOPES), default="full",
                        help="full=all 118 SCF+EOS tasks; scf_complete5=the five complete all-eight SCF groups")
    parser.add_argument("--functionals", default=None)
    parser.add_argument("--kinds", default=None)
    parser.add_argument("--dry-run", action="store_true",
                        help="exactly one lkt/Al_fcc SCF; never publication evidence")
    parser.add_argument("--list", action="store_true", help="print the plan without running any worker")
    args = parser.parse_args()
    root = args.repo_root.resolve()
    runner = root / "external_validation_blps/run_blps_validation.py"
    output = args.output_dir if args.output_dir.is_absolute() else root / args.output_dir
    output = output.resolve()
    if not runner.is_file():
        parser.error(f"frozen runner not found: {runner}")
    if args.scope == "full":
        if args.functionals is None:
            args.functionals = ",".join(FUNCTIONALS)
        if args.kinds is None:
            args.kinds = "scf,eos"
    else:
        scope_functionals, scope_kinds = SCOPES[args.scope]
        if args.functionals is None:
            args.functionals = ",".join(scope_functionals)
        if args.kinds is None:
            args.kinds = ",".join(scope_kinds)
    if args.dry_run:
        args.trials, args.warmups = 1, 0
        plan = [("scf", "lkt", "Al_fcc")]
    else:
        if args.trials < 3 or args.warmups < 1:
            parser.error("publication protocol requires --trials >=3 and --warmups >=1; use --dry-run for plumbing")
        functionals = tuple(args.functionals.split(","))
        kinds = tuple(args.kinds.split(","))
        if set(functionals) - set(FUNCTIONALS) or set(kinds) - set(TIMEOUTS):
            parser.error("unknown functional or kind")
        plan = task_plan(functionals, kinds)
    validate_output(root, output)
    if args.list:
        print(json.dumps({"root": str(root), "output": str(output), "dry_run": args.dry_run,
                          "warmups": args.warmups, "trials": args.trials,
                          "tasks": len(plan), "worker_invocations": len(plan) * (args.warmups + args.trials),
                          "plan": plan}, indent=2))
        return 0
    output.mkdir(parents=True, exist_ok=True)
    before = protected_hashes(root, runner)
    metadata = {
        "schema": SCHEMA, "started_utc": utc(), "dry_run": args.dry_run,
        "scope": args.scope,
        "protocol_complete": False, "integration_ready": False,
        "driver": {"path": rel(Path(__file__), root), "sha256": sha256(Path(__file__))},
        "runner": {"path": rel(runner, root), "sha256": sha256(runner)},
        "dftpy_version": importlib.metadata.version("dftpy"),
        "host": host_record(), "thread_environment": dict(THREAD_ENV),
        "execution": {"scientific_workers_at_once": 1, "concurrent_executor": False,
                      "order": "fixed task order; all warm-ups, then measured rounds",
                      "warmups_per_task": args.warmups, "measured_rounds": args.trials,
                      "timeouts_seconds": TIMEOUTS},
        "wall_time_definition": {
            "primary": "parent wall time around one fresh worker process, including startup, input, setup, solve, final evaluation, and result JSON",
            "secondary": "runner-internal elapsed_seconds; outside_worker_elapsed_seconds=primary-secondary",
            "timeout_rule": "120/300 s outcomes are right-censored and are not completed-cost measurements",
        },
        "protected_input_sha256_before": before,
        "plan": [{"kind": k, "functional": f, "system": s} for k, f, s in plan],
    }
    write_json(output / "run_state.json", metadata)
    records: dict[tuple[str, str, str], dict[str, list[dict[str, Any]]]] = {
        task: {"warmup": [], "measured": []} for task in plan
    }
    try:
        jobs = [(task, "warmup", index + 1)
                for index in range(args.warmups) for task in plan]
        jobs += [(task, "measured", repeat)
                 for repeat in range(1, args.trials + 1) for task in plan]
        for number, (task, phase, repeat) in enumerate(jobs, 1):
            record = execute(root, runner, output, task, phase, repeat, TIMEOUTS[task[0]])
            records[task][phase].append(record)
            write_json(output / "run_state.json", {**metadata, "completed_worker_invocations": number,
                                                   "total_worker_invocations": len(jobs),
                                                   "last_record": record})
    except BaseException:
        write_json(output / "run_state.json", {**metadata, "interrupted_utc": utc()})
        raise
    after = protected_hashes(root, runner)
    archived = json.loads((root / "external_validation_blps/results_blps.json").read_text())
    tasks: dict[str, Any] = {kind: {} for kind in TIMEOUTS}
    outcome_mismatches = []
    for task in plan:
        kind, functional, system = task
        measured = records[task]["measured"]
        old = archived[kind][functional][system]
        old_outcome = (old.get("status"), old.get("converged"))
        new_outcomes = [[row.get("status"), row.get("converged")] for row in measured]
        stable = all(outcome == new_outcomes[0] for outcome in new_outcomes)
        archived_match = all(outcome == list(old_outcome) for outcome in new_outcomes)
        execution_ok = all(row.get("infrastructure_ok") is True for row in measured)
        if not stable or not archived_match or not execution_ok:
            outcome_mismatches.append({"kind": kind, "functional": functional, "system": system,
                                       "archived": old_outcome, "measured": new_outcomes,
                                       "infrastructure_ok": execution_ok})
        parent_values = [row["parent_wall_seconds"] for row in measured]
        internal_values = [row["worker_elapsed_seconds"] for row in measured
                           if row.get("worker_elapsed_seconds") is not None]
        entry = {
            "warmup": records[task]["warmup"], "measured": measured,
            "parent_wall_seconds": stats(parent_values),
            "worker_elapsed_seconds": stats(internal_values),
            "any_timeout": any(row["timed_out"] for row in measured),
            "stable_outcome_across_rounds": stable,
            "archived_outcome_match": archived_match,
        }
        tasks[kind].setdefault(functional, {})[system] = entry
    aggregates: dict[str, Any] = {"scf": {}, "eos": {}}
    for functional in {task[1] for task in plan}:
        if all(("scf", functional, system) in records for system in SYSTEMS):
            aggregates["scf"][functional] = {
                "bulk_6": aggregate(tasks["scf"], "scf", functional, BULK, args.trials),
                "periodic_array_2": aggregate(tasks["scf"], "scf", functional, SYSTEMS[6:], args.trials),
                "all_8": aggregate(tasks["scf"], "scf", functional, SYSTEMS, args.trials),
            }
        if all(("eos", functional, system) in records for system in EOS_SYSTEMS):
            aggregates["eos"][functional] = {
                "all_4": aggregate(tasks["eos"], "eos", functional, EOS_SYSTEMS, args.trials)
            }
    protected_unchanged = before == after
    scope_functionals, scope_kinds = SCOPES[args.scope]
    full_coverage = set(plan) == set(task_plan(FUNCTIONALS, ("scf", "eos")))
    scope_coverage = set(plan) == set(task_plan(scope_functionals, scope_kinds))
    integration_ready = bool(not args.dry_run and args.trials >= 3 and args.warmups >= 1
                             and scope_coverage and protected_unchanged and not outcome_mismatches)
    summary = {**metadata, "finished_utc": utc(), "protocol_complete": True,
               "full_default_coverage": full_coverage, "scope_coverage": scope_coverage,
               "integration_ready": integration_ready,
               "integration_exclusions": outcome_mismatches,
               "protected_input_sha256_after": after,
               "protected_inputs_unchanged": protected_unchanged,
               "tasks": tasks, "aggregates": aggregates}
    write_json(output / "summary.json", summary)
    (output / "REPORT_CONTROLLED_TIMING.md").write_text(
        markdown_report(summary, output / "summary.json"))
    write_json(output / "run_state.json", {**metadata, "protocol_complete": True,
                                           "integration_ready": integration_ready,
                                           "summary": rel(output / "summary.json", root)})
    print(f"Wrote {output / 'summary.json'}; integration_ready={integration_ready}; "
          f"protected_inputs_unchanged={protected_unchanged}", flush=True)
    return 0 if integration_ready or args.dry_run else 2


if __name__ == "__main__":
    raise SystemExit(main())
