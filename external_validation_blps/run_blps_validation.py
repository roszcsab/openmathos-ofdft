#!/usr/bin/env python3
"""Zero-modification external BLPS validation of frozen KEDFs.

Run from the repository root:
    python3 -B external_validation_blps/run_blps_validation.py --jobs 2

Every scientific task runs in a fresh subprocess. Equilibrium/static tasks have
a 120 s hard timeout and each complete seven-point EOS has a 300 s hard timeout.
Task outputs are resumable only when this runner's SHA-256 is unchanged.
No file in verifier/, reference_data/, reference_data_lpp/, reference_data_blps/
or any frozen candidate is written by this program.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import datetime as _datetime
import functools
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback
from typing import Any

import numpy as np

sys.dont_write_bytecode = True
SCRIPT_PATH = Path(__file__).resolve()
OUT_DIR = SCRIPT_PATH.parent
REPO_ROOT = OUT_DIR.parent
WORK_DIR = OUT_DIR / "work"
LOG_DIR = OUT_DIR / "logs"
RESULTS_PATH = OUT_DIR / "results_blps.json"
REF_DIR = REPO_ROOT / "reference_data_blps"
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
EXPECTED_MANIFEST_SHA256 = "38e9c3a702b38d24705cf2a313fef703d2d71f0d0926ff22d238b6ba72e9bad6"
MAX_OPTIMIZER_ITERATIONS = 200
SYSTEM_TIMEOUT_S = 120
EOS_TIMEOUT_S = 300
SCF_MONOTONE_TOL_PER_ELECTRON = 1.0e-6
TOL_VW_LOWER_BOUND = 1.0e-10
HA_TO_MEV = 27211.386245988
HA_BOHR3_TO_GPA = 29421.02648438959
RESULT_SCHEMA = "blps-external-validation-1.0"

SYSTEM_FILES: dict[str, str] = {
    "Al_fcc": "Al_fcc_eq.npz",
    "Al_bcc": "Al_bcc.npz",
    "Li_bcc": "Li_bcc_eq.npz",
    "Mg_fcc": "Mg_fcc_eq.npz",
    "Si_diamond": "Si_diamond_eq.npz",
    "Si_betaSn": "Si_betaSn.npz",
    "Al4_cluster_box": "Al4_cluster_box.npz",
    "Si2_dimer_box": "Si2_dimer_box.npz",
}
BULK_SYSTEMS = ("Al_fcc", "Al_bcc", "Li_bcc", "Mg_fcc", "Si_diamond", "Si_betaSn")
VACUUM_SYSTEMS = ("Al4_cluster_box", "Si2_dimer_box")
EOS_SYSTEMS = ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond")
CUSTOM_FUNCTIONALS: dict[str, str] = {
    "synth_nl_a": "round9_nonlocal_breakthrough/candidates/synth_nl_a.py",
    "w2_windowed_vw_reg": "round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py",
    "w1_coercive_q4_filteredconvex": "round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py",
    "tf_vw9": "verifier/controls/tf_vw9.py",
    "lkt": "verifier/controls/lkt.py",
    "synth_a": "round8_solids_v3/candidates/synth_a.py",
}
BUILTIN_FUNCTIONALS = ("WT", "LMGP", "MGP", "HC")
FUNCTIONALS = tuple(CUSTOM_FUNCTIONALS) + BUILTIN_FUNCTIONALS
EXPECTED_FROZEN: dict[str, dict[str, str]] = {
    "synth_nl_a": {
        "file": "299e5c6df549be3c15049476ea99969be87348444c67e7fe87395a5303c0d74f",
        "structural": "29913de212d091aa3747d2ac98969578b78d5eb1c87f42b118d517eb3b0a3eb6",
        "exact": "eb3686d01f067ace98db6e69fc490badb0e38d9ef1234588a8c420941f99aca6",
        "summary": "round9_nonlocal_breakthrough/summary_r9.csv",
    },
    "w2_windowed_vw_reg": {
        "file": "5ea07d657ab422c0c17fa52f672872460eaa6fd63c45777b2a259da9addf2605",
        "structural": "7a9cc20f65220d5fe196ea79d50532e556c3d87d6390f8466e08dacb3397f822",
        "exact": "6c86c20a7238c08cc22b30974c90679b74370a6b123780f78c01b2a0c42c8988",
        "summary": "round9_nonlocal_breakthrough/summary_r9.csv",
    },
    "w1_coercive_q4_filteredconvex": {
        "file": "6f6178b3f4a597a5ee5d6b77fbfd07b61605e55e3159b6446bb754bab8f3c214",
        "structural": "c94282f2a68a5547487a2edae1dbca9436a6b7d1c388295e82abf6b338f75bd6",
        "exact": "51079a2b0182d0cc94fc94b888c9054c1543d6787b883bbaab2e925434031a8b",
        "summary": "round9_nonlocal_breakthrough/summary_r9.csv",
    },
    "synth_a": {
        "file": "e6508f618632c215fb85723e9eeaa34f8936e82ea9660981d1115de6d2bcc381",
        "structural": "5209eccdaaacf57b4b19ce1e99de91ded2c8bcfc95d2e1564846b2600727a80b",
        "exact": "0ccfda68292eab3a57695e5986023370630dfd0adfcd609196c3882431c5e7ff",
        "summary": "round8_solids_v3/summary_r8.csv",
    },
}
BUILTIN_SETTINGS = {
    "WT": {"x": 1.0, "y": 1.0, "alpha": 5.0 / 6.0, "beta": 5.0 / 6.0, "rho0": "density mean at each evaluation"},
    "LMGP": {"kerneltype": "MGP", "alpha": 5.0 / 6.0, "beta": 5.0 / 6.0, "ratio": 1.15, "etamax": 50.0, "neta": 50000, "maxpoints": 1000, "interp": "linear", "kdd": 3, "lumpfactor": None},
    "MGP": {"alpha": 5.0 / 6.0, "beta": 5.0 / 6.0, "lumpfactor": 0.2, "maxpoint": 1000, "symmetrization": None, "revke": True},
    "HC": {"kerneltype": "HC", "alpha": 2.0, "beta": 2.0 / 3.0, "ratio": 1.15, "etamax": 50.0, "neta": 50000, "maxpoints": 1000, "interp": "hermite", "kdd": 3, "functional": "HC", "lumpfactor": None},
}
OPTIMIZER_OPTIONS = {
    "maxiter": MAX_OPTIMIZER_ITERATIONS,
    "maxfun": MAX_OPTIMIZER_ITERATIONS,
    "econv_per_electron_Ha": 1.0e-7,
    "ftol": 1.0e-11,
    "xtol": 1.0e-12,
    "maxls": 20,
    "ncheck": 2,
    "algorithm": "EMM",
    "vector": "Orthogonalization",
    "optimization_method": "LBFGS",
}


def utc_now() -> str:
    return _datetime.datetime.now(_datetime.timezone.utc).isoformat()


def json_default(obj: Any):
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    return str(obj)


def _json_finite(obj: Any) -> Any:
    """Convert non-finite scientific results to null, preserving valid JSON."""
    if isinstance(obj, (float, np.floating)):
        return float(obj) if math.isfinite(float(obj)) else None
    if isinstance(obj, dict):
        return {str(k): _json_finite(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_finite(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _json_finite(obj.tolist())
    return obj


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(_json_finite(payload), indent=2, default=json_default, allow_nan=False) + "\n")
    tmp.replace(path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def sha256_tree(path: Path) -> dict[str, Any]:
    h = hashlib.sha256()
    files = sorted(p for p in path.rglob("*") if p.is_file())
    for p in files:
        rel = p.relative_to(path).as_posix()
        digest = sha256_file(p)
        h.update(rel.encode("utf-8") + b"\0" + digest.encode("ascii") + b"\n")
    return {"path": str(path.relative_to(REPO_ROOT)), "files": len(files), "sha256": h.hexdigest()}


def protected_snapshot() -> dict[str, Any]:
    trees = [sha256_tree(REPO_ROOT / name) for name in ("verifier", "reference_data", "reference_data_lpp")]
    candidates = {name: sha256_file(REPO_ROOT / rel) for name, rel in CUSTOM_FUNCTIONALS.items()}
    return {"trees": trees, "candidate_file_sha256": candidates}


def runner_sha256() -> str:
    return sha256_file(SCRIPT_PATH)


def task_path(kind: str, functional: str, system: str) -> Path:
    return WORK_DIR / f"{kind}__{functional}__{system}.json"


def na_result(kind: str, functional: str, system: str, reason: str) -> dict[str, Any]:
    return {
        "schema": RESULT_SCHEMA,
        "complete": True,
        "kind": kind,
        "functional": functional,
        "system": system,
        "status": "N/A",
        "reason": reason,
        "runner_sha256": runner_sha256(),
    }


def load_system(filename: str) -> dict[str, Any]:
    if Path(filename).name != filename:
        raise ValueError("BLPS NPZ names must use the flat layout")
    path = REF_DIR / filename
    with np.load(path, allow_pickle=False) as d:
        cell = np.asarray(d["cell_bohr"], dtype=float)
        if cell.shape != (3, 3) or not np.allclose(cell, np.diag(np.diag(cell)), atol=1.0e-12, rtol=0.0):
            raise ValueError(f"{filename}: only diagonal cells are supported")
        lengths = tuple(float(x) for x in np.diag(cell))
        rho = np.asarray(d["rho"], dtype=float)
        shape = tuple(int(x) for x in rho.shape)
        spacing = tuple(L / n for L, n in zip(lengths, shape))
        dV = float(d["dV"])
        if not math.isclose(dV, math.prod(spacing), rel_tol=1.0e-10, abs_tol=1.0e-12):
            raise ValueError(f"{filename}: dV/grid mismatch")
        volume = math.prod(lengths)
        if "volume_bohr3" in d and not math.isclose(volume, float(d["volume_bohr3"]), rel_tol=1.0e-10, abs_tol=1.0e-8):
            raise ValueError(f"{filename}: cell/volume mismatch")
        grid = {"shape": shape, "spacing": spacing, "cell": lengths, "periodic": bool(d["periodic"]), "volume_element": dV}
        get_float = lambda key: float(d[key]) if key in d else None
        get_str = lambda key: str(d[key].item()) if key in d else None
        data = {
            "filename": filename,
            "system_name": get_str("system_name"),
            "base_system_name": get_str("base_system_name") or get_str("system_name"),
            "kind": get_str("kind"),
            "xc": get_str("xc"),
            "pp_file": get_str("pp_file"),
            "pp_sha256": get_str("pp_sha256"),
            "cell_bohr": cell,
            "grid": grid,
            "volume_bohr3": volume,
            "N_elec": float(d["N_elec"]),
            "n_atoms": int(d["n_atoms"]),
            "positions_bohr": np.asarray(d["positions_bohr"], dtype=float),
            "ion_charges": np.asarray(d["ion_charges"], dtype=float),
            "rho": rho,
            "v_loc": np.asarray(d["v_loc"], dtype=float),
            "v_H": np.asarray(d["v_H"], dtype=float),
            "v_xc": np.asarray(d["v_xc"], dtype=float),
            "T_s": float(d["T_s"]),
            "T_vw_ref": get_float("T_vw"),
            "E_loc": float(d["E_loc"]),
            "E_H": float(d["E_H"]),
            "E_xc": float(d["E_xc"]),
            "E_ewald": float(d["E_ewald"]),
            "E_total": float(d["E_total"]),
            "mu": float(d["mu"]),
            "smearing_Ha": get_float("smearing_Ha"),
            "TS_Ha": get_float("TS_Ha"),
            "free_energy_Ha": get_float("free_energy_Ha"),
            "kmesh": np.asarray(d["kmesh"], dtype=int).tolist() if "kmesh" in d else None,
        }
    data["energy_decomposition_residual_Ha"] = data["E_total"] - (
        data["T_s"] + data["E_loc"] + data["E_H"] + data["E_xc"] + data["E_ewald"]
    )
    data["nelec_grid"] = float(np.sum(rho) * dV)
    data["nelec_abs_error"] = abs(data["nelec_grid"] - data["N_elec"])
    if data["free_energy_Ha"] is not None and data["TS_Ha"] is not None:
        data["free_energy_identity_residual_Ha"] = data["free_energy_Ha"] - (data["E_total"] - data["TS_Ha"])
    else:
        data["free_energy_identity_residual_Ha"] = None
    return data


def eval_vw_3d(rho: np.ndarray, grid: dict[str, Any]) -> float:
    from verifier.operators import grid3d_grad, grid3d_integrate
    psi = np.sqrt(np.maximum(np.asarray(rho, dtype=float), 0.0))
    gx, gy, gz = grid3d_grad(psi, grid)
    return float(grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid))


def vp_grad_l2(vp: np.ndarray, grid: dict[str, Any]) -> float:
    from verifier.operators import grid3d_grad, grid3d_integrate
    gx, gy, gz = grid3d_grad(np.asarray(vp, dtype=float), grid)
    return math.sqrt(max(float(grid3d_integrate(gx * gx + gy * gy + gz * gz, grid)), 0.0))


@functools.lru_cache(maxsize=None)
def load_candidate(functional: str):
    from verifier.schema import load_and_validate
    return load_and_validate(REPO_ROOT / CUSTOM_FUNCTIONALS[functional])


@functools.lru_cache(maxsize=None)
def builtin_functional(functional: str):
    from dftpy.functional import Functional
    return Functional(type="KEDF", name=functional)


def dftpy_grid(data: dict[str, Any]):
    from dftpy.grid import DirectGrid
    return DirectGrid(lattice=data["cell_bohr"].T, nr=data["grid"]["shape"], full=False)


def evaluate_functional(functional: str, rho: np.ndarray, data: dict[str, Any], grid_obj=None):
    if functional in CUSTOM_FUNCTIONALS:
        from verifier.schema import call_3d_grid
        module, _ = load_candidate(functional)
        return call_3d_grid(module, rho, data["grid"])
    from dftpy.field import DirectField
    from verifier.schema import tf_potential, vw_potential_3d
    if grid_obj is None:
        grid_obj = dftpy_grid(data)
    field = DirectField(grid=grid_obj, griddata_3d=np.asarray(rho, dtype=float))
    out = builtin_functional(functional).compute(field, calcType={"E", "V"})
    ts = float(out.energy)
    vs = np.asarray(out.potential, dtype=float)
    vvw = vw_potential_3d(np.maximum(rho, 0.0), data["grid"])
    vp = vs - vvw
    vex = vs - tf_potential(np.maximum(rho, 0.0))
    return ts, vs, vp, vex


def verify_provenance() -> dict[str, Any]:
    manifest_path = REF_DIR / "manifest.json"
    manifest_sha = sha256_file(manifest_path)
    if manifest_sha != EXPECTED_MANIFEST_SHA256:
        raise RuntimeError(f"manifest SHA mismatch: {manifest_sha}")
    manifest = json.loads(manifest_path.read_text())
    sha_map = manifest.get("sha256", {})
    if len(sha_map) != 58:
        raise RuntimeError(f"expected 58 manifest entries, got {len(sha_map)}")
    failures = []
    checked = []
    for rel, expected in sorted(sha_map.items()):
        p = REF_DIR / rel
        actual = sha256_file(p) if p.is_file() else None
        if actual != expected:
            failures.append({"path": rel, "expected": expected, "actual": actual})
        else:
            checked.append({"path": rel, "sha256": actual})
    actual_files = sorted(p for p in REF_DIR.rglob("*") if p.is_file())
    unlisted = [p.relative_to(REF_DIR).as_posix() for p in actual_files if p.name != "manifest.json" and p.relative_to(REF_DIR).as_posix() not in sha_map]
    if failures or unlisted:
        raise RuntimeError(f"BLPS integrity failure: {failures}; unlisted={unlisted}")

    candidates = {}
    expected_by_summary = {}
    for name, expected in EXPECTED_FROZEN.items():
        with (REPO_ROOT / expected["summary"]).open(newline="") as f:
            for row in csv.DictReader(f):
                if row["candidate"] == name:
                    expected_by_summary[name] = row
                    break
    for name, rel in CUSTOM_FUNCTIONALS.items():
        path = REPO_ROOT / rel
        raw_sha = sha256_file(path)
        module, info = load_candidate(name)
        symbolic = info["symbolic"]
        entry = {
            "path": rel,
            "file_sha256": raw_sha,
            "structural_sha256": symbolic["structural_sha256"],
            "exact_symbolic_sha256": symbolic["exact_sha256"],
            "metadata": info["metadata"],
        }
        if name in EXPECTED_FROZEN:
            expected = EXPECTED_FROZEN[name]
            entry["expected_file_sha256"] = expected["file"]
            entry["expected_structural_sha256"] = expected["structural"]
            entry["expected_exact_symbolic_sha256"] = expected["exact"]
            entry["summary_ledger"] = expected["summary"]
            row = expected_by_summary.get(name)
            entry["matches_frozen_summary"] = bool(
                row
                and raw_sha == expected["file"] == row["candidate_file_sha256"]
                and symbolic["structural_sha256"] == expected["structural"] == row["structural_sha256"]
                and symbolic["exact_sha256"] == expected["exact"] == row["exact_sha256"]
            )
            if not entry["matches_frozen_summary"]:
                raise RuntimeError(f"frozen candidate ledger mismatch: {name}: {entry}")
        candidates[name] = entry

    reference_files = dict(SYSTEM_FILES)
    for eos_name in EOS_SYSTEMS:
        eos = json.loads((REF_DIR / f"{eos_name}_eos.json").read_text())
        for point in eos["point_files"]:
            reference_files[point["system_name"]] = point["file"]
    reference_checks = {}
    recpot_hashes = {v["sha256"] for v in manifest["pseudopotentials"].values()}
    for name, filename in sorted(reference_files.items()):
        data = load_system(filename)
        tvw = eval_vw_3d(data["rho"], data["grid"])
        reference_checks[name] = {
            "file": filename,
            "file_sha256": sha256_file(REF_DIR / filename),
            "kind": data["kind"],
            "xc": data["xc"],
            "pp_sha256": data["pp_sha256"],
            "pp_sha256_matches_archived_recpot": data["pp_sha256"] in recpot_hashes,
            "N_elec": data["N_elec"],
            "N_grid": data["nelec_grid"],
            "nelec_abs_error": data["nelec_abs_error"],
            "E_total_Ha": data["E_total"],
            "energy_decomposition_residual_Ha": data["energy_decomposition_residual_Ha"],
            "free_energy_Ha": data["free_energy_Ha"],
            "TS_Ha": data["TS_Ha"],
            "free_energy_identity_residual_Ha": data["free_energy_identity_residual_Ha"],
            "T_vw_stored_Ha": data["T_vw_ref"],
            "T_vw_recomputed_Ha": tvw,
            "T_vw_abs_error_Ha": abs(tvw - data["T_vw_ref"]),
            "smearing_Ha": data["smearing_Ha"],
            "kmesh": data["kmesh"],
        }
        if abs(data["energy_decomposition_residual_Ha"]) > 1.8e-15:
            raise RuntimeError(f"KS energy decomposition outside stated tolerance: {name}")
        if data["nelec_abs_error"] > 1.0e-8:
            raise RuntimeError(f"KS electron-number mismatch: {name}")
        if data["pp_sha256"] not in recpot_hashes:
            raise RuntimeError(f"KS pseudopotential provenance mismatch: {name}")

    al_fcc = load_system(SYSTEM_FILES["Al_fcc"])
    al_bcc = load_system(SYSTEM_FILES["Al_bcc"])
    si_cd = load_system(SYSTEM_FILES["Si_diamond"])
    si_bs = load_system(SYSTEM_FILES["Si_betaSn"])
    phase_reference = {
        "Al_bcc_minus_fcc": {
            "dE_meV_per_atom": (al_bcc["E_total"] / al_bcc["n_atoms"] - al_fcc["E_total"] / al_fcc["n_atoms"]) * HA_TO_MEV,
            "dF_meV_per_atom": (al_bcc["free_energy_Ha"] / al_bcc["n_atoms"] - al_fcc["free_energy_Ha"] / al_fcc["n_atoms"]) * HA_TO_MEV,
            "smearing_Ha": [al_fcc["smearing_Ha"], al_bcc["smearing_Ha"]],
            "stable_phase_at_0K": "fcc" ,
        },
        "Si_betaSn_minus_diamond": {
            "dE_meV_per_atom": (si_bs["E_total"] / si_bs["n_atoms"] - si_cd["E_total"] / si_cd["n_atoms"]) * HA_TO_MEV,
            "dF_meV_per_atom": (si_bs["free_energy_Ha"] / si_bs["n_atoms"] - si_cd["free_energy_Ha"] / si_cd["n_atoms"]) * HA_TO_MEV,
            "smearing_Ha": [si_cd["smearing_Ha"], si_bs["smearing_Ha"]],
            "stable_phase_at_0K": "diamond",
        },
    }
    eos_reference = {}
    for name in EOS_SYSTEMS:
        eos = json.loads((REF_DIR / f"{name}_eos.json").read_text())
        eos_reference[name] = {
            "n_atoms": int(eos["n_atoms"]),
            "V0_bohr3": float(eos["V0_bohr3"]),
            "V0_per_atom_bohr3": float(eos["V0_per_atom_bohr3"]),
            "B0_GPa": float(eos["B0_GPa"]),
            "B0_prime": float(eos["B0_prime"]),
            "E0_Ha": float(eos["E0_Ha"]),
            "E0_per_atom_Ha": float(eos["E0_per_atom_Ha"]),
            "fit_rms_Ha": float(eos["fit_rms_Ha"]),
            "point_files": [p["file"] for p in eos["point_files"]],
        }
    try:
        dftpy_version = importlib.metadata.version("dftpy")
    except Exception:
        dftpy_version = "unknown"
    from dftpy.functional.kedf import KEDFEngines
    return {
        "ok": True,
        "reference_directory": "reference_data_blps",
        "reference_read_only_no_write_bit": not any(p.stat().st_mode & 0o222 for p in [REF_DIR, *REF_DIR.rglob("*")]),
        "manifest_sha256": manifest_sha,
        "manifest_expected_sha256": EXPECTED_MANIFEST_SHA256,
        "manifest_entries_checked": len(checked),
        "manifest_entries_expected": len(sha_map),
        "manifest_checks": checked,
        "unlisted_payload_files": unlisted,
        "recpot_sha256": {el: {"file": v["file"], "sha256": sha256_file(REF_DIR / v["file"])} for el, v in manifest["pseudopotentials"].items()},
        "candidates": candidates,
        "reference_npz_checks": reference_checks,
        "max_abs_energy_decomposition_residual_Ha": max(abs(v["energy_decomposition_residual_Ha"]) for v in reference_checks.values()),
        "max_abs_T_vw_recompute_error_Ha": max(v["T_vw_abs_error_Ha"] for v in reference_checks.values()),
        "phase_reference": phase_reference,
        "eos_reference": eos_reference,
        "manifest_solver": manifest["solver"],
        "dftpy_version": dftpy_version,
        "dftpy_available_kedf_keys": sorted(KEDFEngines),
        "builtin_settings": BUILTIN_SETTINGS,
        "protected_snapshot_at_start": protected_snapshot(),
    }


def initial_density_guess(data: dict[str, Any], grid_obj) -> np.ndarray:
    nr = data["grid"]["shape"]
    N = data["N_elec"]
    if data["kind"] == "vacuum_cluster":
        coords = np.asarray(grid_obj.r, dtype=float)
        lengths = data["grid"]["cell"]
        guess = np.full(nr, 1.0e-6, dtype=float)
        sigma2 = 4.0
        for pos, charge in zip(data["positions_bohr"], data["ion_charges"]):
            dx = coords[0] - float(pos[0]); dx -= lengths[0] * np.round(dx / lengths[0])
            dy = coords[1] - float(pos[1]); dy -= lengths[1] * np.round(dy / lengths[1])
            dz = coords[2] - float(pos[2]); dz -= lengths[2] * np.round(dz / lengths[2])
            guess += float(charge) * np.exp(-0.5 * (dx * dx + dy * dy + dz * dz) / sigma2)
        guess *= N / (float(np.sum(guess)) * data["grid"]["volume_element"])
        return guess
    return np.full(nr, N / data["volume_bohr3"], dtype=float)


def run_static(functional: str, system: str) -> dict[str, Any]:
    t0 = time.monotonic()
    data = load_system(SYSTEM_FILES[system])
    ts, vs, vp, vex = evaluate_functional(functional, data["rho"], data)
    tvw = eval_vw_3d(data["rho"], data["grid"])
    dV = data["grid"]["volume_element"]
    N = data["N_elec"]
    veff = vs + data["v_loc"] + data["v_H"] + data["v_xc"]
    mu_mean = float(np.mean(veff))
    residual = veff - mu_mean
    euler_l2 = math.sqrt(max(float(np.sum(residual * residual) * dV), 0.0))
    rho_pos = np.maximum(data["rho"], 0.0)
    mu_rho = float(np.sum(rho_pos * veff) * dV) / N
    residual_rho = veff - mu_rho
    euler_weighted = math.sqrt(max(float(np.sum(rho_pos * residual_rho * residual_rho) * dV) / N, 0.0))
    tp = float(ts - tvw)
    finite = bool(np.isfinite(ts) and np.all(np.isfinite(vs)) and np.all(np.isfinite(vp)) and np.all(np.isfinite(vex)))
    return {
        "schema": RESULT_SCHEMA, "complete": True, "kind": "static", "functional": functional, "system": system,
        "status": "PASS" if finite else "FAIL", "runner_sha256": runner_sha256(),
        "T_candidate_Ha": float(ts), "T_ref_Ha": data["T_s"], "T_vW_Ha": tvw,
        "T_P_Ha": tp, "min_T_P_Ha": tp,
        "T_relative_error": abs(ts - data["T_s"]) / abs(data["T_s"]),
        "T_relative_error_percent": 100.0 * abs(ts - data["T_s"]) / abs(data["T_s"]),
        "T_signed_error_Ha": float(ts - data["T_s"]),
        "vw_lower_bound_satisfied": bool(tp >= -TOL_VW_LOWER_BOUND),
        "euler_residual_L2": euler_l2, "euler_residual_weighted_rms": euler_weighted,
        "euler_chemical_potential_convention": "mean-shifted effective potential",
        "mu_eff_mean_Ha": mu_mean, "mu_eff_density_weighted_Ha": mu_rho, "mu_ref_Ha": data["mu"],
        "vP_grad_L2": vp_grad_l2(vp, data["grid"]),
        "min_vP_Ha": float(np.min(vp)), "max_vP_Ha": float(np.max(vp)),
        "finite": finite, "elapsed_seconds": time.monotonic() - t0,
    }


def run_scf(functional: str, data: dict[str, Any]) -> dict[str, Any]:
    t0 = time.monotonic()
    try:
        from dftpy.field import DirectField
        from dftpy.functional import ExternalPotential, Functional, TotalFunctional
        from dftpy.functional.abstract_functional import AbstractFunctional
        from dftpy.functional.functional_output import FunctionalOutput
        from dftpy.optimization import Optimization
        grid_obj = dftpy_grid(data)
        grid_dict = data["grid"]
        N = float(data["N_elec"])
        n_atoms = int(data["n_atoms"])
        if functional in CUSTOM_FUNCTIONALS:
            module, info = load_candidate(functional)
            class CandidateKEDF(AbstractFunctional):
                def __init__(self):
                    self.name = str(info["metadata"].get("name", functional))[:48]
                    self.type = "KEDF"
                def compute(self, rho, calcType={"E", "V"}, **kwargs):
                    from verifier.schema import call_3d_grid
                    ts, vs, _, _ = call_3d_grid(module, np.asarray(rho, dtype=float), grid_dict)
                    out = FunctionalOutput(name=self.name, energy=float(ts))
                    if "V" in calcType:
                        out.potential = DirectField(grid=grid_obj, griddata_3d=np.asarray(vs, dtype=float))
                    return out
            ke = CandidateKEDF()
        else:
            ke = builtin_functional(functional)
        hartree = Functional(type="HARTREE")
        xc = Functional(type="XC", name="LDA", libxc=False)
        ext = ExternalPotential(v=DirectField(grid=grid_obj, griddata_3d=data["v_loc"]))
        total = TotalFunctional(KineticEnergyFunctional=ke, HARTREE=hartree, XCFunctional=xc, ExternalPotential=ext)
        options = {
            "maxiter": MAX_OPTIMIZER_ITERATIONS, "maxfun": MAX_OPTIMIZER_ITERATIONS,
            "econv": 1.0e-7 * N, "ftol": 1.0e-11, "xtol": 1.0e-12,
            "maxls": 20, "ncheck": 2, "algorithm": "EMM", "vector": "Orthogonalization",
        }
        opt = Optimization(EnergyEvaluator=total, optimization_options=options, optimization_method="LBFGS")
        energy_history: list[float] = []
        original_check = opt.check_converge
        def recording_check(hist):
            energy_history[:] = [float(v) for v in hist]
            return original_check(hist)
        opt.check_converge = recording_check
        guess = DirectField(grid=grid_obj, griddata_3d=initial_density_guess(data, grid_obj))
        rho_final = opt.optimize_rho(guess_rho=guess)
        final = np.asarray(rho_final, dtype=float)
        potential = np.asarray(opt.functional.potential, dtype=float)
        mu = float(opt.mu)
        ts, vs, vp, vex = evaluate_functional(functional, final, data, grid_obj=grid_obj)
        eh = float(hartree.compute(rho_final, calcType={"E"}).energy)
        exc = float(xc.compute(rho_final, calcType={"E"}).energy)
        eloc = float(np.sum(final * data["v_loc"]) * grid_obj.dV)
        ewald = float(data["E_ewald"])
        e_total = float(ts + eloc + eh + exc + ewald)
        opt_electronic = float(opt.functional.energy)
        tvw = eval_vw_3d(final, grid_dict)
        dV = float(grid_obj.dV)
        finite = bool(math.isfinite(e_total) and math.isfinite(mu) and np.all(np.isfinite(final)) and np.all(np.isfinite(potential)))
        norm_err = abs(float(rho_final.integral()) - N) if finite else float("inf")
        iterations = max(0, len(energy_history) - 1)
        max_increase = max(0.0, float(np.max(np.diff(energy_history)))) if len(energy_history) > 1 else 0.0
        monotone = bool(finite and max_increase <= SCF_MONOTONE_TOL_PER_ELECTRON * max(1.0, N))
        dftpy_ok = bool(int(opt.converged) == 0)
        converged = bool(finite and dftpy_ok and monotone and norm_err < 1.0e-6 * max(1.0, N))
        d0 = float(np.sum(np.abs(final - data["rho"])) * dV) / (2.0 * N) if finite else None
        de = (e_total - data["E_total"]) / n_atoms * HA_TO_MEV if finite else None
        residual = (potential - mu) * np.sqrt(np.maximum(final, 0.0)) if finite else None
        euler = math.sqrt(max(float(np.sum(residual * residual) * dV), 0.0)) if finite else None
        reason = None
        if not converged:
            if not finite: reason = "dftpy_scf_nonfinite"
            elif not dftpy_ok: reason = f"dftpy_scf_not_converged_flag_{int(opt.converged)}"
            elif not monotone: reason = "dftpy_scf_nonmonotone_energy"
            else: reason = "dftpy_scf_normalization_error"
        return {
            "complete": True, "status": "PASS" if converged else "FAIL", "reason": reason,
            "functional": functional, "system": data["system_name"], "kind": "scf",
            "dftpy_version": importlib.metadata.version("dftpy"), "converged": converged,
            "dftpy_converged_flag": int(opt.converged), "monotone": monotone,
            "iterations": iterations, "max_optimizer_iterations": MAX_OPTIMIZER_ITERATIONS,
            "energy_history_electronic_Ha": energy_history,
            "max_energy_increase_Ha": max_increase,
            "monotonicity_tolerance_Ha": SCF_MONOTONE_TOL_PER_ELECTRON * max(1.0, N),
            "finite": finite, "N_target": N, "N_final": float(rho_final.integral()),
            "normalization_error": norm_err, "n_atoms": n_atoms,
            "D0_fraction": d0, "D0_percent": 100.0 * d0 if d0 is not None else None,
            "E_total_Ha": e_total, "E_total_ref_Ha": data["E_total"],
            "E_total_per_atom_Ha": e_total / n_atoms,
            "E_total_ref_per_atom_Ha": data["E_total"] / n_atoms,
            "dE_total_meV_per_atom": de, "abs_dE_total_meV_per_atom": abs(de) if de is not None else None,
            "energy_components_Ha": {"T_s": ts, "E_loc": eloc, "E_H": eh, "E_xc": exc, "E_ewald": ewald},
            "dftpy_last_electronic_energy_Ha": opt_electronic,
            "energy_closure_recomputed_minus_dftpy_Ha": e_total - ewald - opt_electronic,
            "T_s_scf_Ha": ts, "T_vW_scf_Ha": tvw, "T_P_scf_Ha": ts - tvw,
            "vw_lower_bound_satisfied": bool(ts - tvw >= -TOL_VW_LOWER_BOUND),
            "mu_Ha": mu, "mu_ref_Ha": data["mu"], "euler_residual_density_weighted_L2": euler,
            "elapsed_seconds": time.monotonic() - t0,
        }
    except Exception as exc:
        return {
            "complete": True, "status": "FAIL", "reason": f"scf_exception:{type(exc).__name__}",
            "functional": functional, "system": data["system_name"], "kind": "scf",
            "error": str(exc), "traceback_tail": traceback.format_exc().splitlines()[-12:],
            "elapsed_seconds": time.monotonic() - t0,
        }


def _bm_energy(V: np.ndarray, E0: float, V0: float, B0: float, Bp: float) -> np.ndarray:
    ratio = (V0 / V) ** (2.0 / 3.0)
    eta = ratio - 1.0
    return E0 + (9.0 * V0 * B0 / 16.0) * (eta**3 * Bp + eta**2 * (6.0 - 4.0 * ratio))


def fit_birch_murnaghan(volumes: list[float], energies: list[float]) -> dict[str, Any]:
    from scipy.optimize import least_squares
    V = np.asarray(volumes, dtype=float); E = np.asarray(energies, dtype=float)
    if V.size != 7 or E.size != 7 or not np.all(np.isfinite(V)) or not np.all(np.isfinite(E)) or np.any(V <= 0):
        return {"valid": False, "reason": "invalid_eos_points"}
    x = V ** (-2.0 / 3.0)
    poly = np.polyfit(x, E, 2)
    x0 = -poly[1] / (2.0 * poly[0]) if poly[0] > 0 else float(x[np.argmin(E)])
    vmin, vmax = float(np.min(V)), float(np.max(V))
    v0_guess = float(np.clip(x0 ** (-1.5), 0.65 * vmin, 1.35 * vmax)) if x0 > 0 else float(V[np.argmin(E)])
    p_v = np.polyfit(V, E, 2)
    b0_guess = float(np.clip(2.0 * p_v[0] * v0_guess, 1.0e-5, 0.5))
    try:
        res = least_squares(
            lambda p: _bm_energy(V, p[0], p[1], p[2], p[3]) - E,
            x0=[float(np.min(E)), v0_guess, b0_guess, 4.0],
            bounds=([-np.inf, 0.4 * vmin, 1.0e-7, 0.1], [np.inf, 1.8 * vmax, 2.0, 20.0]),
            ftol=1.0e-14, xtol=1.0e-14, gtol=1.0e-14, max_nfev=2000,
        )
    except Exception as exc:
        return {"valid": False, "reason": f"bm_fit_exception:{type(exc).__name__}"}
    e0, v0, b0, bp = (float(v) for v in res.x)
    valid = bool(res.success and all(math.isfinite(v) for v in (e0, v0, b0, bp)) and v0 > 0 and b0 > 0)
    return {
        "valid": valid, "reason": None if valid else "bm_fit_did_not_converge",
        "E0_Ha": e0, "V0_bohr3": v0, "B0_Ha_bohr3": b0,
        "B0_GPa": b0 * HA_BOHR3_TO_GPA, "B_prime": bp,
        "fit_rms_Ha": float(np.sqrt(np.mean(res.fun**2))),
    }


def run_eos(functional: str, eos_name: str) -> dict[str, Any]:
    t0 = time.monotonic()
    eos_ref = json.loads((REF_DIR / f"{eos_name}_eos.json").read_text())
    points = []
    for point in eos_ref["point_files"]:
        data = load_system(point["file"])
        scf = run_scf(functional, data)
        scf["volume_bohr3"] = data["volume_bohr3"]
        scf["nominal_ratio"] = point.get("nominal_ratio")
        points.append(scf)
    all_converged = all(p.get("converged") is True for p in points)
    bm = fit_birch_murnaghan([p["volume_bohr3"] for p in points], [p.get("E_total_Ha", float("nan")) for p in points]) if all_converged else {"valid": False, "reason": "eos_points_not_all_converged"}
    result = {
        "schema": RESULT_SCHEMA, "complete": True, "kind": "eos", "functional": functional, "system": eos_name,
        "runner_sha256": runner_sha256(), "status": "PASS" if all_converged and bm.get("valid") else "FAIL",
        "reason": None if all_converged and bm.get("valid") else ("eos_scf_not_converged" if not all_converged else bm.get("reason")),
        "n_atoms": int(eos_ref["n_atoms"]), "n_points": len(points), "all_points_converged": all_converged,
        "bm_fit_valid": bool(bm.get("valid")), "bm_fit": bm, "points": points,
        "reference": {"V0_bohr3": float(eos_ref["V0_bohr3"]), "B0_GPa": float(eos_ref["B0_GPa"]), "E0_Ha": float(eos_ref["E0_Ha"]), "B0_prime": float(eos_ref["B0_prime"])},
        "elapsed_seconds": time.monotonic() - t0,
    }
    if bm.get("valid"):
        n = int(eos_ref["n_atoms"])
        v0_err = 100.0 * (bm["V0_bohr3"] - float(eos_ref["V0_bohr3"])) / float(eos_ref["V0_bohr3"])
        b0_err = 100.0 * (bm["B0_GPa"] - float(eos_ref["B0_GPa"])) / float(eos_ref["B0_GPa"])
        e0_err = (bm["E0_Ha"] - float(eos_ref["E0_Ha"])) / n * HA_TO_MEV
        result["metrics"] = {
            "V0_bohr3": bm["V0_bohr3"], "V0_ref_bohr3": float(eos_ref["V0_bohr3"]),
            "V0_per_atom_bohr3": bm["V0_bohr3"] / n,
            "V0_signed_error_percent": v0_err, "V0_rel_error_percent": abs(v0_err),
            "B0_GPa": bm["B0_GPa"], "B0_ref_GPa": float(eos_ref["B0_GPa"]),
            "B0_signed_error_percent": b0_err, "B0_rel_error_percent": abs(b0_err),
            "B_prime": bm["B_prime"], "B_prime_ref": float(eos_ref["B0_prime"]),
            "E0_Ha": bm["E0_Ha"], "E0_ref_Ha": float(eos_ref["E0_Ha"]),
            "E0_per_atom_Ha": bm["E0_Ha"] / n,
            "E0_signed_error_meV_per_atom": e0_err, "E0_abs_error_meV_per_atom": abs(e0_err),
            "fit_rms_Ha": bm["fit_rms_Ha"],
        }
    return result


def run_reference_validation() -> dict[str, Any]:
    from dftpy.field import DirectField
    from dftpy.functional import Functional
    checks = {}
    for system, filename in SYSTEM_FILES.items():
        data = load_system(filename)
        grid = dftpy_grid(data)
        rho = DirectField(grid=grid, griddata_3d=data["rho"])
        xc = Functional(type="XC", name="LDA", libxc=False).compute(rho, calcType={"E", "V"})
        hartree = Functional(type="HARTREE").compute(rho, calcType={"E", "V"})
        vxc_err = float(np.max(np.abs(np.asarray(xc.potential) - data["v_xc"])))
        vh_err = float(np.max(np.abs(np.asarray(hartree.potential) - data["v_H"])))
        eloc = float(np.sum(data["rho"] * data["v_loc"]) * grid.dV)
        checks[system] = {
            "xc": "DFTpy LDA (internal lda_x + lda_c_pz; libxc=False)",
            "E_xc_dftpy_Ha": float(xc.energy), "E_xc_ref_Ha": data["E_xc"],
            "E_xc_abs_error_Ha": abs(float(xc.energy) - data["E_xc"]), "v_xc_max_abs_error_Ha": vxc_err,
            "E_H_dftpy_Ha": float(hartree.energy), "E_H_ref_Ha": data["E_H"],
            "E_H_abs_error_Ha": abs(float(hartree.energy) - data["E_H"]), "v_H_max_abs_error_Ha": vh_err,
            "E_loc_from_frozen_v_loc_Ha": eloc, "E_loc_ref_Ha": data["E_loc"], "E_loc_abs_error_Ha": abs(eloc - data["E_loc"]),
            "E_ewald_used_Ha": data["E_ewald"],
        }
    ok = all(v["E_xc_abs_error_Ha"] < 1e-10 and v["v_xc_max_abs_error_Ha"] < 1e-10 and v["E_H_abs_error_Ha"] < 1e-10 and v["v_H_max_abs_error_Ha"] < 1e-10 and v["E_loc_abs_error_Ha"] < 1e-9 for v in checks.values())
    return {"schema": RESULT_SCHEMA, "complete": True, "kind": "reference", "functional": "reference", "system": "all", "runner_sha256": runner_sha256(), "status": "PASS" if ok else "FAIL", "systems": checks}


def execute_worker(args) -> int:
    if args.worker == "static":
        result = run_static(args.functional, args.system)
    elif args.worker == "scf":
        result = run_scf(args.functional, load_system(SYSTEM_FILES[args.system]))
        result.update({"schema": RESULT_SCHEMA, "runner_sha256": runner_sha256(), "system": args.system})
    elif args.worker == "eos":
        result = run_eos(args.functional, args.system)
    elif args.worker == "reference":
        result = run_reference_validation()
    else:
        raise ValueError(args.worker)
    result["complete"] = True
    result.setdefault("runner_sha256", runner_sha256())
    atomic_write_json(Path(args.result_json), result)
    return 0


def launch_task(kind: str, functional: str, system: str, timeout: int) -> dict[str, Any]:
    path = task_path(kind, functional, system)
    log_path = LOG_DIR / f"{kind}__{functional}__{system}.log"
    cmd = [sys.executable, "-B", str(SCRIPT_PATH), "--worker", kind, "--functional", functional, "--system", system, "--result-json", str(path)]
    env = os.environ.copy()
    env.update({"PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    t0 = time.monotonic()
    try:
        with log_path.open("w") as log:
            proc = subprocess.run(cmd, cwd=REPO_ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=timeout, check=False)
        if not path.is_file():
            tail = log_path.read_text(errors="replace").splitlines()[-12:] if log_path.is_file() else []
            return {"schema": RESULT_SCHEMA, "complete": True, "kind": kind, "functional": functional, "system": system, "status": "FAIL", "reason": f"worker_exit_{proc.returncode}", "returncode": proc.returncode, "log_tail": tail, "runner_sha256": runner_sha256(), "parent_elapsed_seconds": time.monotonic() - t0}
        result = json.loads(path.read_text())
        result["returncode"] = proc.returncode
        result["parent_elapsed_seconds"] = time.monotonic() - t0
        result["log_file"] = str(log_path.relative_to(REPO_ROOT))
        atomic_write_json(path, result)
        return result
    except subprocess.TimeoutExpired:
        tail = log_path.read_text(errors="replace").splitlines()[-12:] if log_path.is_file() else []
        result = {"schema": RESULT_SCHEMA, "complete": True, "kind": kind, "functional": functional, "system": system, "status": "TIMEOUT", "reason": f"hard_timeout_{timeout}_s", "converged": False, "timeout_seconds": timeout, "log_tail": tail, "runner_sha256": runner_sha256(), "parent_elapsed_seconds": time.monotonic() - t0, "log_file": str(log_path.relative_to(REPO_ROOT))}
        atomic_write_json(path, result)
        return result


def valid_cached(kind: str, functional: str, system: str) -> dict[str, Any] | None:
    path = task_path(kind, functional, system)
    if not path.is_file():
        return None
    try:
        result = json.loads(path.read_text())
    except Exception:
        return None
    if result.get("complete") and result.get("runner_sha256") == runner_sha256() and result.get("kind") == kind and result.get("functional") == functional and result.get("system") == system:
        return result
    return None


def aggregate_scf(results: dict[str, Any]) -> dict[str, Any]:
    out = {}
    for functional in FUNCTIONALS:
        out[functional] = {}
        for group, names in (("bulk_6", BULK_SYSTEMS), ("all_8", tuple(SYSTEM_FILES))):
            entries = [results["scf"].get(functional, {}).get(s) for s in names]
            passed = [e for e in entries if e and e.get("status") == "PASS" and e.get("converged") is True]
            complete = len(passed) == len(names)
            def mean(key):
                return float(np.mean([float(e[key]) for e in passed])) if passed else None
            out[functional][group] = {
                "expected_systems": len(names), "converged_systems": len(passed), "complete": complete,
                "mean_D0_percent": mean("D0_percent") if complete else None,
                "mean_signed_dE_meV_per_atom": mean("dE_total_meV_per_atom") if complete else None,
                "mean_abs_dE_meV_per_atom": mean("abs_dE_total_meV_per_atom") if complete else None,
                "mean_iterations": mean("iterations") if complete else None,
                "mean_wall_seconds": mean("elapsed_seconds") if complete else None,
                "available_mean_D0_percent": mean("D0_percent"),
                "available_mean_abs_dE_meV_per_atom": mean("abs_dE_total_meV_per_atom"),
                "unavailable_or_failed_systems": [s for s, e in zip(names, entries) if not e or e.get("status") != "PASS"],
            }
    return out


def aggregate_static(results: dict[str, Any]) -> dict[str, Any]:
    out = {}
    for functional in FUNCTIONALS:
        out[functional] = {}
        for group, names in (("bulk_6", BULK_SYSTEMS), ("all_8", tuple(SYSTEM_FILES))):
            entries = [results["static"].get(functional, {}).get(s) for s in names]
            passed = [e for e in entries if e and e.get("status") == "PASS"]
            complete = len(passed) == len(names)
            tps = [float(e["T_P_Ha"]) for e in passed]
            out[functional][group] = {
                "expected_systems": len(names), "evaluated_systems": len(passed), "complete": complete,
                "mean_static_T_relative_error_percent": float(np.mean([e["T_relative_error_percent"] for e in passed])) if complete else None,
                "mean_euler_residual_L2": float(np.mean([e["euler_residual_L2"] for e in passed])) if complete else None,
                "min_T_P_Ha": min(tps) if passed else None,
                "all_satisfy_vW_lower_bound": all(e["vw_lower_bound_satisfied"] for e in passed) if passed else None,
            }
    return out


def compute_phase_ordering(results: dict[str, Any]) -> dict[str, Any]:
    reference = results["provenance"]["phase_reference"]
    out = {"reference": reference, "functionals": {}}
    pairs = {"Al_bcc_minus_fcc": ("Al_bcc", "Al_fcc"), "Si_betaSn_minus_diamond": ("Si_betaSn", "Si_diamond")}
    for functional in FUNCTIONALS:
        out["functionals"][functional] = {}
        for phase, (high, low) in pairs.items():
            eh = results["scf"].get(functional, {}).get(high)
            el = results["scf"].get(functional, {}).get(low)
            valid = bool(eh and el and eh.get("status") == "PASS" and el.get("status") == "PASS")
            delta = (eh["E_total_Ha"] / eh["n_atoms"] - el["E_total_Ha"] / el["n_atoms"]) * HA_TO_MEV if valid else None
            ref_delta = reference[phase]["dE_meV_per_atom"]
            out["functionals"][functional][phase] = {
                "valid": valid, "deltaE_meV_per_atom": delta, "reference_deltaE_meV_per_atom": ref_delta,
                "signed_error_meV_per_atom": delta - ref_delta if delta is not None else None,
                "absolute_error_meV_per_atom": abs(delta - ref_delta) if delta is not None else None,
                "stability_sign_correct": bool(delta > 0) if delta is not None else None,
                "reference_dF_meV_per_atom": reference[phase]["dF_meV_per_atom"],
                "reference_smearing_Ha": reference[phase]["smearing_Ha"],
            }
    return out


def assemble_results(provenance: dict[str, Any], expected_tasks: list[tuple[str, str, str]], complete: bool) -> dict[str, Any]:
    results: dict[str, Any] = {
        "schema": RESULT_SCHEMA, "generated_utc": utc_now(), "complete": complete,
        "runner": {"path": str(SCRIPT_PATH.relative_to(REPO_ROOT)), "sha256": runner_sha256(), "dftpy_version": importlib.metadata.version("dftpy"), "system_timeout_seconds": SYSTEM_TIMEOUT_S, "eos_timeout_seconds": EOS_TIMEOUT_S, "optimizer": OPTIMIZER_OPTIONS},
        "provenance": provenance, "reference_validation": None,
        "static": {f: {} for f in FUNCTIONALS}, "scf": {f: {} for f in FUNCTIONALS}, "eos": {f: {} for f in FUNCTIONALS},
    }
    ref = valid_cached("reference", "reference", "all")
    if ref:
        results["reference_validation"] = ref
    for kind, functional, system in expected_tasks:
        if kind == "reference":
            continue
        cached = valid_cached(kind, functional, system)
        if cached:
            results[kind][functional][system] = cached
    for functional in FUNCTIONALS:
        if functional == "WT":
            for system in VACUUM_SYSTEMS:
                results["static"][functional][system] = na_result("static", functional, system, "N/A: WT is bulk-only; fails vacuum/size-consistency")
                results["scf"][functional][system] = na_result("scf", functional, system, "N/A (fails vacuum/size-consistency); WT restricted to bulk periodic solids")
    results["aggregates"] = {"scf": aggregate_scf(results), "static": aggregate_static(results)}
    results["phase_ordering"] = compute_phase_ordering(results)
    results["task_coverage"] = {"expected": len(expected_tasks), "cached": sum(valid_cached(*t) is not None for t in expected_tasks)}
    if complete:
        end = protected_snapshot()
        results["provenance"]["protected_snapshot_at_end"] = end
        results["provenance"]["protected_trees_and_candidates_unchanged"] = end == provenance["protected_snapshot_at_start"]
    return results


def run_parent(args) -> int:
    WORK_DIR.mkdir(parents=True, exist_ok=True); LOG_DIR.mkdir(parents=True, exist_ok=True)
    provenance = verify_provenance()
    functionals = tuple(args.functionals.split(",")) if args.functionals else FUNCTIONALS
    unknown = set(functionals) - set(FUNCTIONALS)
    if unknown:
        raise ValueError(f"unknown functionals: {sorted(unknown)}")
    stages = set(args.stages.split(","))
    expected: list[tuple[str, str, str]] = [("reference", "reference", "all")]
    if "static" in stages:
        expected += [("static", f, s) for f in functionals for s in SYSTEM_FILES if not (f == "WT" and s in VACUUM_SYSTEMS)]
    if "scf" in stages:
        expected += [("scf", f, s) for f in functionals for s in SYSTEM_FILES if not (f == "WT" and s in VACUUM_SYSTEMS)]
    if "eos" in stages:
        expected += [("eos", f, s) for f in functionals for s in EOS_SYSTEMS]
    # Validate references before spending time on scientific runs.
    if not valid_cached("reference", "reference", "all"):
        ref = launch_task("reference", "reference", "all", SYSTEM_TIMEOUT_S)
        if ref.get("status") != "PASS":
            atomic_write_json(RESULTS_PATH, assemble_results(provenance, expected, False))
            raise RuntimeError(f"reference validation failed: {ref}")
    todo = [t for t in expected if t == ("reference", "reference", "all") or valid_cached(*t) is None]
    atomic_write_json(RESULTS_PATH, assemble_results(provenance, expected, False))
    print(f"BLPS validation: {len(todo)} tasks to run, {len(expected)-len(todo)} cached; jobs={args.jobs}", flush=True)
    def one(task):
        kind, functional, system = task
        if kind == "reference":
            return valid_cached(*task)
        return launch_task(kind, functional, system, EOS_TIMEOUT_S if kind == "eos" else SYSTEM_TIMEOUT_S)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(one, t): t for t in todo}
        for future in concurrent.futures.as_completed(futures):
            task = futures[future]
            try:
                result = future.result()
                print(f"{task[0]} {task[1]} {task[2]}: {result.get('status')} ({result.get('parent_elapsed_seconds', result.get('elapsed_seconds', 0.0)):.2f}s)", flush=True)
            except Exception as exc:
                print(f"{task}: PARENT ERROR {type(exc).__name__}: {exc}", flush=True)
            atomic_write_json(RESULTS_PATH, assemble_results(provenance, expected, False))
    final = assemble_results(provenance, expected, True)
    atomic_write_json(RESULTS_PATH, final)
    if not final["provenance"]["protected_trees_and_candidates_unchanged"]:
        raise RuntimeError("protected tree/candidate hash changed during validation")
    print(f"Wrote {RESULTS_PATH}; coverage={final['task_coverage']}; protected_unchanged=True", flush=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", choices=("reference", "static", "scf", "eos"))
    parser.add_argument("--functional", default="reference")
    parser.add_argument("--system", default="all")
    parser.add_argument("--result-json")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--stages", default="static,scf,eos")
    parser.add_argument("--functionals", default=None, help="comma-separated subset; default all")
    args = parser.parse_args()
    if args.worker:
        if not args.result_json:
            parser.error("--result-json is required with --worker")
        return execute_worker(args)
    if args.jobs < 1 or args.jobs > 4:
        parser.error("--jobs must be between 1 and 4")
    return run_parent(args)


if __name__ == "__main__":
    raise SystemExit(main())
