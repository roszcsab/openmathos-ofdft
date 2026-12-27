#!/usr/bin/env python3
"""Reproduce one VSP operator control without writing to frozen inputs.

The output directory must be new and below the repository's .ultramath/ or
.scratch/ directory.  Each invocation runs exactly one control.  A zero exit
from this wrapper means that the raw verifier returned the expected historical
or current outcome; it does not certify the variable-field numerics.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

SCRIPT_REL = Path("round5_closing/worker1_vsp/verify_vsp_r5.py")
V2_COMMIT = "5368f4178bd529a6a184b1a9723f9258f45f561f"
MODES = {
    "current": 1,
    "v2": 0,
    "current_python": 1,
    "hybrid_v2scalar_currentfield": 1,
    "hybrid_currentscalar_v2field": 1,
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def find_repo() -> Path:
    for parent in Path(__file__).resolve().parents:
        if (parent / SCRIPT_REL).is_file() and (parent / "verifier/operators.py").is_file():
            return parent
    raise RuntimeError("repository root not found; pass --repo")


def git_show(repo: Path, rel: str) -> bytes:
    proc = subprocess.run(
        ["git", "-C", str(repo), "show", f"{V2_COMMIT}:{rel}"],
        capture_output=True,
        check=True,
    )
    return proc.stdout


def write_wrapper(out: Path, repo: Path, mode: str, script: Path) -> Path | None:
    if mode in {"current", "v2"}:
        return None
    v2_path = out / "control/v2_operators.py"
    prefix = f"""from pathlib import Path
import runpy
import sys
REPO = Path({str(repo)!r})
SCRIPT = Path({str(script)!r})
sys.path.insert(0, str(REPO))
import verifier.operators as current
"""
    if mode == "current_python":
        body = """current._load_helmholtz_c_lib = lambda: None
sys.argv = [str(SCRIPT)]
runpy.run_path(str(SCRIPT), run_name='__main__')
"""
    else:
        body = f"""import importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('v2_operators_control', {str(v2_path)!r})
v2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v2)
current_solve = current.grid3d_helmholtz_solve
mode = {mode!r}
def hybrid_solve(rhs, ell2, grid, *args, **kwargs):
    scalar = np.ndim(ell2) == 0
    if mode == 'hybrid_v2scalar_currentfield' and scalar:
        return v2.grid3d_helmholtz_solve(rhs, ell2, grid, *args, **kwargs)
    if mode == 'hybrid_currentscalar_v2field' and not scalar:
        return v2.grid3d_helmholtz_solve(rhs, ell2, grid, *args, **kwargs)
    return current_solve(rhs, ell2, grid, *args, **kwargs)
current.grid3d_helmholtz_solve = hybrid_solve
sys.argv = [str(SCRIPT)]
runpy.run_path(str(SCRIPT), run_name='__main__')
"""
    wrapper = out / "run_wrapper.py"
    wrapper.write_text(prefix + body)
    return wrapper


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=None)
    parser.add_argument("--mode", choices=sorted(MODES), required=True)
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="new directory below .ultramath/ or .scratch/")
    args = parser.parse_args()
    repo = (args.repo or find_repo()).resolve()
    out = args.output_dir.resolve()
    allowed = (repo / ".ultramath", repo / ".scratch")
    if not any(out.is_relative_to(parent) for parent in allowed):
        parser.error("output directory must be below repository .ultramath/ or .scratch/")
    if out.exists():
        parser.error("output directory already exists; choose a new one")
    if not (repo / SCRIPT_REL).is_file():
        parser.error("frozen VSP script not found")

    out.mkdir(parents=True)
    run = out / "run"
    run.mkdir()
    script = run / "verify_vsp_r5.py"
    shutil.copy2(repo / SCRIPT_REL, script)
    pythonpath = repo
    if args.mode == "v2":
        verifier = out / "verifier"
        verifier.mkdir()
        for name in ("__init__.py", "operators.py", "schema.py"):
            (verifier / name).write_bytes(git_show(repo, f"verifier/{name}"))
        pythonpath = out
    elif args.mode.startswith("hybrid_"):
        control = out / "control"
        control.mkdir()
        (control / "v2_operators.py").write_bytes(git_show(repo, "verifier/operators.py"))
    wrapper = write_wrapper(out, repo, args.mode, script)
    command = [sys.executable, "-B", str(wrapper or script)]
    env = {
        **os.environ,
        "PYTHONPATH": str(pythonpath),
        "PYTHONDONTWRITEBYTECODE": "1",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    }
    with (out / "verification_stdout.txt").open("w") as stdout, \
            (out / "verification_stderr.txt").open("w") as stderr:
        proc = subprocess.run(command, cwd=repo, env=env, stdout=stdout,
                              stderr=stderr, text=True, timeout=300)
    result_path = run / "vsp_verification.json"
    result = json.loads(result_path.read_text()) if result_path.is_file() else {}
    metadata = {
        "mode": args.mode,
        "command": command,
        "raw_exit_code": proc.returncode,
        "expected_raw_exit_code": MODES[args.mode],
        "checks_passed": result.get("checks_passed"),
        "checks_total": result.get("checks_total"),
        "failed_checks": [r.get("name") for r in result.get("results", [])
                          if r.get("status") != "PASS"],
        "script_sha256": sha256(script),
        "result_sha256": sha256(result_path) if result_path.is_file() else None,
        "current_operator_sha256": sha256(repo / "verifier/operators.py"),
        "output_dir": str(out),
        "wrapper_zero_means_expected_outcome_not_certificate_validity": True,
    }
    (out / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))
    return 0 if proc.returncode == MODES[args.mode] and result else 1


if __name__ == "__main__":
    raise SystemExit(main())
