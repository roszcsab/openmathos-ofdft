#!/usr/bin/env python3
"""Shared read-only dataset loader, integrity guard, DFTpy SCF, and EOS fitter
for Verifier v3.0 (`--suite solids_v3`).

Never modifies `reference_data/` or `reference_data_lpp/`.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from operators import grid3d_grad, grid3d_integrate
from schema import call_3d_grid

VERIFIER_DIR = Path(__file__).resolve().parent
REPO_ROOT = VERIFIER_DIR.parent
LPP_REF_DIR = REPO_ROOT / "reference_data_lpp"

HA_TO_EV = 27.211386245988
HA_TO_MEV = 27211.386245988
HA_BOHR3_TO_GPA = 29421.02648438959
TOL_VW_LOWER_BOUND = 1.0e-10
MAX_OPTIMIZER_ITERATIONS = 200
SCF_MONOTONE_TOL_PER_ELECTRON = 1.0e-6

TRAIN_EQ_SYSTEMS: tuple[tuple[str, str], ...] = (
    ("Al_fcc", "train/Al_fcc_eq.npz"),
    ("Al_bcc", "train/Al_bcc.npz"),
    ("Si_diamond", "train/Si_diamond_eq.npz"),
    ("Al4_cluster_box", "train/Al4_cluster_box.npz"),
)
BLIND_EQ_SYSTEMS: tuple[tuple[str, str], ...] = (
    ("Li_bcc", "blind/Li_bcc_eq.npz"),
    ("Mg_fcc", "blind/Mg_fcc_eq.npz"),
    ("Si_betaSn", "blind/Si_betaSn.npz"),
    ("Si2_dimer_box", "blind/Si2_dimer_box.npz"),
)
TRAIN_EOS_SYSTEMS: tuple[tuple[str, str], ...] = (
    ("Al_fcc", "train/Al_fcc_eos.json"),
    ("Si_diamond", "train/Si_diamond_eos.json"),
)
BLIND_EOS_SYSTEMS: tuple[tuple[str, str], ...] = (
    ("Li_bcc", "blind/Li_bcc_eos.json"),
    ("Mg_fcc", "blind/Mg_fcc_eos.json"),
)

ALL_EQ_SYSTEM_MAP: dict[str, tuple[str, str]] = {
    name: ("train", rel) for name, rel in TRAIN_EQ_SYSTEMS
} | {
    name: ("blind", rel) for name, rel in BLIND_EQ_SYSTEMS
}

ALL_EOS_SYSTEM_MAP: dict[str, tuple[str, str]] = {
    name: ("train", rel) for name, rel in TRAIN_EOS_SYSTEMS
} | {
    name: ("blind", rel) for name, rel in BLIND_EOS_SYSTEMS
}


def json_default(obj: Any):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    return str(obj)


def write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=json_default) + "\n")
    tmp.replace(path)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_lpp_reference_integrity() -> dict[str, Any]:
    """Verify every frozen file in `reference_data_lpp/manifest.json`."""
    manifest_path = LPP_REF_DIR / "manifest.json"
    result: dict[str, Any] = {
        "ok": False,
        "manifest": "reference_data_lpp/manifest.json",
        "files_checked": 0,
        "expected_files": 0,
        "errors": [],
    }
    if not manifest_path.is_file():
        result["errors"].append("lpp_manifest_missing")
        return result
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        result["errors"].append(f"lpp_manifest_invalid_json:{type(exc).__name__}")
        return result

    sha_map = manifest.get("sha256")
    if not isinstance(sha_map, dict) or not sha_map:
        result["errors"].append("lpp_manifest_missing_sha256_map")
        return result

    result["manifest_sha256"] = _sha256_file(manifest_path)
    listed_paths: set[str] = set()
    checked: list[dict[str, Any]] = []
    for rel_path, expected_sha in sorted(sha_map.items()):
        if not isinstance(rel_path, str) or not isinstance(expected_sha, str):
            result["errors"].append(f"malformed_manifest_entry:{rel_path!r}")
            continue
        if rel_path.startswith("/") or ".." in Path(rel_path).parts:
            result["errors"].append(f"invalid_manifest_path:{rel_path}")
            continue
        listed_paths.add(rel_path)
        full_path = (LPP_REF_DIR / rel_path).resolve()
        try:
            full_path.relative_to(LPP_REF_DIR.resolve())
        except ValueError:
            result["errors"].append(f"manifest_path_escapes_lpp_ref_dir:{rel_path}")
            continue
        if not full_path.is_file():
            result["errors"].append(f"missing_lpp_reference_file:{rel_path}")
            continue
        actual_sha = _sha256_file(full_path)
        if actual_sha != expected_sha:
            result["errors"].append(
                f"sha256_mismatch:{rel_path}:expected={expected_sha}:actual={actual_sha}"
            )
            continue
        checked.append({"path": rel_path, "status": "OK", "sha256": actual_sha})

    for split in ("train", "blind"):
        split_dir = LPP_REF_DIR / split
        if not split_dir.is_dir():
            result["errors"].append(f"missing_split_dir:{split}")
            continue
        for p in sorted(split_dir.iterdir()):
            if p.is_file() and (p.suffix == ".npz" or p.name.endswith("_eos.json")):
                rel = f"{split}/{p.name}"
                if rel not in listed_paths:
                    result["errors"].append(f"unlisted_lpp_reference_file:{rel}")

    result["files_checked"] = len(checked)
    result["expected_files"] = len(listed_paths)
    result["ok"] = (len(result["errors"]) == 0) and (
        len(checked) == len(listed_paths) and len(listed_paths) > 0
    )
    return result


def load_lpp_npz(rel_path: str) -> dict[str, Any]:
    """Load and validate a frozen local-PP KS-DFT `.npz` reference file."""
    path = LPP_REF_DIR / rel_path
    if not path.is_file():
        raise FileNotFoundError(f"missing LPP reference file: {path}")
    with np.load(path, allow_pickle=False) as d:
        cell = np.asarray(d["cell_bohr"], dtype=float)
        if cell.shape != (3, 3) or not np.allclose(cell, np.diag(np.diag(cell)), atol=1.0e-12):
            raise ValueError(f"{rel_path}: only diagonal orthorhombic cell_bohr is supported")
        lengths = tuple(float(v) for v in np.diag(cell))
        rho = np.asarray(d["rho"], dtype=float)
        shape = tuple(int(n) for n in rho.shape)
        spacings = tuple(L / n for L, n in zip(lengths, shape))
        dV = float(d["dV"])
        if abs(dV - float(np.prod(spacings))) > 1.0e-9 * max(dV, 1.0):
            raise ValueError(f"{rel_path}: dV mismatch")
        grid = {
            "shape": shape,
            "spacing": spacings,
            "cell": lengths,
            "periodic": bool(d["periodic"]) if "periodic" in d else True,
            "volume_element": dV,
        }
        return {
            "rel_path": rel_path,
            "system_name": str(d["system_name"].item()),
            "base_system_name": str(d["base_system_name"].item()) if "base_system_name" in d else str(d["system_name"].item()),
            "split": str(d["split"].item()),
            "kind": str(d["kind"].item()),
            "cell_bohr": cell,
            "grid": grid,
            "volume_bohr3": float(np.prod(lengths)),
            "N_elec": float(d["N_elec"]),
            "n_atoms": int(d["n_atoms"]),
            "positions_bohr": np.asarray(d["positions_bohr"], dtype=float),
            "ion_charges": np.asarray(d["ion_charges"], dtype=float),
            "rho": rho,
            "v_loc": np.asarray(d["v_loc"], dtype=float),
            "v_H": np.asarray(d["v_H"], dtype=float),
            "v_xc": np.asarray(d["v_xc"], dtype=float),
            "T_s": float(d["T_s"]),
            "T_vw_ref": float(d["T_vw"]) if "T_vw" in d else None,
            "E_loc": float(d["E_loc"]),
            "E_H": float(d["E_H"]),
            "E_xc": float(d["E_xc"]),
            "E_ewald": float(d["E_ewald"]),
            "E_total": float(d["E_total"]),
            "mu": float(d["mu"]),
        }


def load_lpp_eos(rel_path: str) -> dict[str, Any]:
    path = LPP_REF_DIR / rel_path
    if not path.is_file():
        raise FileNotFoundError(f"missing LPP EOS file: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def load_baselines_solids_v3() -> dict[str, Any] | None:
    path = LPP_REF_DIR / "baselines_solids_v3.json"
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def eval_vw_3d(rho: np.ndarray, grid: dict[str, Any]) -> float:
    psi = np.sqrt(np.maximum(np.asarray(rho, dtype=float), 0.0))
    gx, gy, gz = grid3d_grad(psi, grid)
    return float(grid3d_integrate(0.5 * (gx * gx + gy * gy + gz * gz), grid))


def vp_grad_l2(v_p: np.ndarray, grid: dict[str, Any]) -> float:
    gvx, gvy, gvz = grid3d_grad(np.asarray(v_p, dtype=float), grid)
    return math.sqrt(
        max(float(grid3d_integrate(gvx * gvx + gvy * gvy + gvz * gvz, grid)), 0.0)
    )


def _initial_density_guess(data: dict[str, Any], grid_obj) -> np.ndarray:
    """Unbiased positive initial density guess (never touches rho_KS)."""
    grid = data["grid"]
    nr = grid["shape"]
    lengths = grid["cell"]
    N = data["N_elec"]
    if data["kind"] == "vacuum_cluster":
        r_coords = np.asarray(grid_obj.r, dtype=float)
        guess = np.full(nr, 1.0e-6, dtype=float)
        sigma2 = 4.0  # sigma = 2.0 bohr broad neutral-atom superposition
        for pos, q in zip(data["positions_bohr"], data["ion_charges"]):
            dx = r_coords[0] - float(pos[0])
            dy = r_coords[1] - float(pos[1])
            dz = r_coords[2] - float(pos[2])
            dx -= lengths[0] * np.round(dx / lengths[0])
            dy -= lengths[1] * np.round(dy / lengths[1])
            dz -= lengths[2] * np.round(dz / lengths[2])
            guess += float(q) * np.exp(-0.5 * (dx * dx + dy * dy + dz * dz) / sigma2)
        guess *= N / (float(np.sum(guess)) * float(grid["volume_element"]))
        return guess
    return np.full(nr, N / float(grid_obj.volume), dtype=float)


def run_dftpy_scf(
    module,
    metadata: dict[str, Any],
    data: dict[str, Any],
    *,
    maxiter: int = MAX_OPTIMIZER_ITERATIONS,
    method: str = "LBFGS",
) -> dict[str, Any]:
    """Run full 3D DFTpy 2.2.0 SCF on a frozen local-PP cell/cluster."""
    t0 = time.monotonic()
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
        }

    cell = data["cell_bohr"]
    grid_dict = data["grid"]
    nr = grid_dict["shape"]
    N = float(data["N_elec"])
    n_atoms = int(data["n_atoms"])
    e_ewald = float(data["E_ewald"])
    e_ref = float(data["E_total"])
    rho_ks = data["rho"]
    v_loc = data["v_loc"]

    grid_obj = DirectGrid(lattice=cell.T, nr=nr, full=False)

    class CandidateKEDF(AbstractFunctional):
        def __init__(self):
            self.name = str(metadata.get("name", "candidate"))[:48]
            self.type = "KEDF"

        def compute(self, rho, calcType={"E", "V"}, **kwargs):
            arr = np.asarray(rho, dtype=float)
            t_s, v_s, _, _ = call_3d_grid(module, arr, grid_dict)
            out = FunctionalOutput(name=self.name, energy=float(t_s))
            if "V" in calcType:
                out.potential = DirectField(
                    grid=grid_obj, griddata_3d=np.asarray(v_s, dtype=float)
                )
            return out

    guess_arr = _initial_density_guess(data, grid_obj)
    rho_guess = DirectField(grid=grid_obj, griddata_3d=guess_arr)

    ke = CandidateKEDF()
    hartree = Functional(type="HARTREE")
    xc = Functional(type="XC", name="LDA", libxc=False)
    ext = ExternalPotential(v=DirectField(grid=grid_obj, griddata_3d=v_loc))
    total = TotalFunctional(
        KineticEnergyFunctional=ke,
        HARTREE=hartree,
        XCFunctional=xc,
        ExternalPotential=ext,
    )

    options = {
        "maxiter": int(maxiter),
        "maxfun": int(maxiter),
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
        optimization_method=method,
    )
    energy_history: list[float] = []
    orig_check = opt.check_converge

    def _recording_check(hist):
        energy_history[:] = [float(v) for v in hist]
        return orig_check(hist)

    opt.check_converge = _recording_check
    rho_final = opt.optimize_rho(guess_rho=rho_guess)

    elapsed = time.monotonic() - t0
    final_arr = np.asarray(rho_final, dtype=float)
    e_elec = float(opt.functional.energy)
    e_total = e_elec + e_ewald
    mu = float(opt.mu)
    pot = np.asarray(opt.functional.potential, dtype=float)

    finite = bool(
        math.isfinite(e_total)
        and math.isfinite(mu)
        and np.all(np.isfinite(final_arr))
        and np.all(np.isfinite(pot))
    )
    dV = float(grid_obj.dV)
    norm_err = abs(float(rho_final.integral()) - N) if finite else float("inf")
    iterations = max(0, len(energy_history) - 1) if energy_history else 0
    max_energy_inc = 0.0
    if len(energy_history) > 1:
        diffs = np.diff(np.asarray(energy_history, dtype=float))
        max_energy_inc = max(0.0, float(np.max(diffs)))
    monotone = bool(finite and max_energy_inc <= SCF_MONOTONE_TOL_PER_ELECTRON * max(1.0, N))
    dftpy_conv_ok = bool(int(opt.converged) == 0)
    converged = bool(
        finite
        and dftpy_conv_ok
        and monotone
        and norm_err < 1.0e-6 * max(1.0, N)
    )

    if finite:
        d0_frac = float(np.sum(np.abs(final_arr - rho_ks)) * dV) / max(2.0 * N, 1.0e-30)
        d0_pct = 100.0 * d0_frac
        de_mev = ((e_total - e_ref) / max(n_atoms, 1)) * HA_TO_MEV
        abs_de_mev = abs(de_mev)
        residual = (pot - mu) * np.sqrt(np.maximum(final_arr, 0.0))
        euler_res_l2 = math.sqrt(max(float(np.sum(residual * residual) * dV), 0.0))
        t_s_final, _, _, _ = call_3d_grid(module, final_arr, grid_dict)
        t_vw_final = eval_vw_3d(final_arr, grid_dict)
        t_p_final = float(t_s_final - t_vw_final)
    else:
        d0_frac = None
        d0_pct = None
        de_mev = None
        abs_de_mev = None
        euler_res_l2 = None
        t_s_final = None
        t_vw_final = None
        t_p_final = None

    try:
        dftpy_version = importlib.metadata.version("dftpy")
    except Exception:
        dftpy_version = "unknown"

    if converged:
        reason = None
    elif not finite:
        reason = "dftpy_scf_nonfinite"
    elif not dftpy_conv_ok:
        reason = f"dftpy_scf_not_converged_flag_{int(opt.converged)}"
    elif not monotone:
        reason = "dftpy_scf_nonmonotone_energy"
    else:
        reason = "dftpy_scf_normalization_error"

    return {
        "status": "PASS" if converged else "FAIL",
        "reason": reason,
        "system_name": data["system_name"],
        "kind": data["kind"],
        "dftpy_version": dftpy_version,
        "optimizer": f"DFTpy Optimization {method}",
        "optimizer_maxiter": int(maxiter),
        "iterations": int(iterations),
        "dftpy_converged_flag": int(opt.converged),
        "converged": converged,
        "monotone": monotone,
        "max_energy_increase_Ha": float(max_energy_inc),
        "finite": finite,
        "grid_shape": list(nr),
        "volume_bohr3": float(data["volume_bohr3"]),
        "N_target": N,
        "N_final": float(rho_final.integral()) if finite else None,
        "normalization_error": float(norm_err) if finite else None,
        "n_atoms": n_atoms,
        "E_total_Ha": float(e_total) if finite else None,
        "E_total_ref_Ha": e_ref,
        "E_total_per_atom_Ha": float(e_total / n_atoms) if finite else None,
        "E_total_ref_per_atom_Ha": float(e_ref / n_atoms),
        "dE_total_meV_per_atom": float(de_mev) if de_mev is not None else None,
        "abs_dE_total_meV_per_atom": float(abs_de_mev) if abs_de_mev is not None else None,
        "D0_fraction": float(d0_frac) if d0_frac is not None else None,
        "D0_percent": float(d0_pct) if d0_pct is not None else None,
        "T_s_scf_Ha": float(t_s_final) if t_s_final is not None else None,
        "T_vW_scf_Ha": float(t_vw_final) if t_vw_final is not None else None,
        "T_P_scf_Ha": float(t_p_final) if t_p_final is not None else None,
        "mu_Ha": float(mu) if finite else None,
        "mu_ref_Ha": float(data["mu"]),
        "euler_residual_L2": float(euler_res_l2) if euler_res_l2 is not None else None,
        "elapsed_seconds": round(elapsed, 4),
    }


def _bm_energy(V: np.ndarray, E0: float, V0: float, B0: float, Bp: float) -> np.ndarray:
    ratio = (V0 / V) ** (2.0 / 3.0)
    eta = ratio - 1.0
    return E0 + (9.0 * V0 * B0 / 16.0) * (
        (eta**3) * Bp + (eta**2) * (6.0 - 4.0 * ratio)
    )


def fit_birch_murnaghan(volumes: list[float], energies: list[float]) -> dict[str, Any]:
    """Fit 3rd-order Birch-Murnaghan EOS to (volumes [bohr^3], energies [Ha])."""
    V = np.asarray(volumes, dtype=float)
    E = np.asarray(energies, dtype=float)
    if V.size < 4 or E.size != V.size or not (np.all(np.isfinite(V)) and np.all(np.isfinite(E))):
        return {"valid": False, "reason": "invalid_eos_points"}
    if np.any(V <= 0.0):
        return {"valid": False, "reason": "nonpositive_volume"}

    x = V ** (-2.0 / 3.0)
    poly = np.polyfit(x, E, 2)
    x0 = -poly[1] / (2.0 * poly[0]) if poly[0] > 0.0 else float(x[np.argmin(E)])
    v_min, v_max = float(np.min(V)), float(np.max(V))
    if x0 > 0.0:
        v0_guess = float(np.clip(x0 ** (-1.5), 0.65 * v_min, 1.35 * v_max))
    else:
        v0_guess = float(V[np.argmin(E)])
    e0_guess = float(np.min(E))
    p_v = np.polyfit(V, E, 2)
    b0_guess = float(np.clip(2.0 * p_v[0] * v0_guess, 1.0e-5, 0.5))
    bp_guess = 4.0

    try:
        res = least_squares(
            lambda p: _bm_energy(V, p[0], p[1], p[2], p[3]) - E,
            x0=[e0_guess, v0_guess, b0_guess, bp_guess],
            bounds=([-np.inf, 0.4 * v_min, 1.0e-7, 0.1], [np.inf, 1.8 * v_max, 2.0, 20.0]),
            ftol=1.0e-14,
            xtol=1.0e-14,
            gtol=1.0e-14,
            max_nfev=2000,
        )
    except Exception as exc:
        return {"valid": False, "reason": f"bm_fit_exception:{type(exc).__name__}"}

    e0, v0, b0, bp = (float(val) for val in res.x)
    rms = float(np.sqrt(np.mean(res.fun**2)))
    b0_gpa = b0 * HA_BOHR3_TO_GPA
    valid = bool(
        res.success
        and math.isfinite(e0)
        and math.isfinite(v0)
        and math.isfinite(b0)
        and math.isfinite(bp)
        and v0 > 0.0
        and b0 > 0.0
    )
    return {
        "valid": valid,
        "reason": None if valid else "bm_fit_did_not_converge",
        "E0_Ha": e0,
        "V0_bohr3": v0,
        "B0_Ha_bohr3": b0,
        "B0_GPa": b0_gpa,
        "B_prime": bp,
        "fit_rms_Ha": rms,
    }
