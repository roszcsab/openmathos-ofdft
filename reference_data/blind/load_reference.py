#!/usr/bin/env python3
"""Read-only loader for frozen radial and 3D-grid Kohn-Sham reference files.

The adapter accepts both the original long key names (T_ref, rho_radial, N,
spacing, ...) and the frozen offline-bundle key names (T_s, rho, N_elec,
cell_bohr, dV, v_ks, ...).  It never modifies or rewrites any `.npz` file.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
SPLIT = "blind"


def _load_npz(path: Path) -> dict[str, Any]:
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def _scalar(record: dict[str, Any], key: str) -> Any:
    value = np.asarray(record[key])
    if value.shape != ():
        raise ValueError(f"key {key!r} must be a scalar")
    return value.item()


def _first_present(record: dict[str, Any], names: tuple[str, ...]) -> str | None:
    for name in names:
        if name in record:
            return name
    return None


def validate_radial(record: dict[str, Any], source: str) -> dict[str, Any]:
    key_rho = _first_present(record, ("rho_radial", "rho"))
    key_t = _first_present(record, ("T_ref", "T_s"))
    key_n = _first_present(record, ("N", "N_elec"))
    for label, key in (
        ("r", "r" if "r" in record else None),
        ("rho", key_rho),
        ("T_ref", key_t),
        ("N", key_n),
        ("Z", "Z" if "Z" in record else None),
    ):
        if key is None:
            raise ValueError(f"{source}: missing radial key for {label!r}")

    r = np.asarray(record["r"], dtype=float)
    rho = np.asarray(record[key_rho], dtype=float)
    if r.ndim != 1 or rho.shape != r.shape or r.size < 8:
        raise ValueError(f"{source}: invalid radial grid/density shapes")
    if np.any(r <= 0.0) or np.any(np.diff(r) <= 0.0):
        raise ValueError(f"{source}: r must be positive and strictly increasing")
    if not (np.all(np.isfinite(r)) and np.all(np.isfinite(rho))):
        raise ValueError(f"{source}: non-finite radial data")
    if np.any(rho < -1.0e-14):
        raise ValueError(f"{source}: negative radial density")

    t_ref = float(_scalar(record, key_t))
    n_elec = float(_scalar(record, key_n))
    z = float(_scalar(record, "Z"))
    if not (np.isfinite(t_ref) and np.isfinite(n_elec) and np.isfinite(z)):
        raise ValueError(f"{source}: non-finite scalar radial metadata")

    out = {
        "source": source,
        "split": SPLIT,
        "r": r,
        "rho_radial": rho,
        "T_ref": t_ref,
        "N": n_elec,
        "Z": z,
    }
    if "T_s_grid" in record:
        out["T_s_grid"] = float(_scalar(record, "T_s_grid"))
    if "v_s_ref" in record:
        vs = np.asarray(record["v_s_ref"], dtype=float)
    elif "mu" in record and "v_ks" in record:
        # Euler equation for the noninteracting kinetic functional:
        # v_s = mu - (v_ext + v_H + v_xc) = mu - v_ks.
        vs = float(_scalar(record, "mu")) - np.asarray(record["v_ks"], dtype=float)
    elif "mu" in record and "v_H" in record and "v_xc" in record:
        vs = (
            float(_scalar(record, "mu"))
            - np.asarray(record["v_H"], dtype=float)
            - np.asarray(record["v_xc"], dtype=float)
        )
    else:
        vs = None
    if vs is not None:
        if vs.shape != r.shape or not np.all(np.isfinite(vs)):
            raise ValueError(f"{source}: invalid v_s_ref")
        out["v_s_ref"] = vs
    if "mu_ref" in record or "mu" in record:
        out["mu_ref"] = float(_scalar(record, "mu_ref" if "mu_ref" in record else "mu"))
    if "E_total_ref" in record or "E_total" in record:
        out["E_total_ref"] = float(
            _scalar(record, "E_total_ref" if "E_total_ref" in record else "E_total")
        )
    return out


def validate_grid(record: dict[str, Any], source: str) -> dict[str, Any]:
    key_t = _first_present(record, ("T_ref", "T_s"))
    key_n = _first_present(record, ("N", "N_elec"))
    for label, key in (
        ("rho", "rho" if "rho" in record else None),
        ("T_ref", key_t),
        ("N", key_n),
    ):
        if key is None:
            raise ValueError(f"{source}: missing 3D-grid key for {label!r}")

    rho = np.asarray(record["rho"], dtype=float)
    if rho.ndim != 3:
        raise ValueError(f"{source}: rho must be 3D")
    if not np.all(np.isfinite(rho)):
        raise ValueError(f"{source}: non-finite 3D-grid density")
    if np.any(rho < -1.0e-14):
        raise ValueError(f"{source}: negative grid density")

    shape = tuple(int(n) for n in rho.shape)
    if "spacing" in record:
        spacing = np.asarray(record["spacing"], dtype=float).reshape(-1)
        if spacing.shape != (3,) or np.any(spacing <= 0.0):
            raise ValueError(f"{source}: spacing must be a positive 3-vector")
        spacing_tuple = tuple(float(h) for h in spacing)
        if "cell" in record:
            cell_arr = np.asarray(record["cell"], dtype=float).reshape(-1)
            if cell_arr.shape != (3,):
                raise ValueError(f"{source}: cell must be a 3-vector")
            cell_tuple = tuple(float(v) for v in cell_arr)
        else:
            cell_tuple = tuple(float(n * h) for n, h in zip(shape, spacing_tuple))
    elif "cell_bohr" in record and "grid_shape" in record:
        cell_matrix = np.asarray(record["cell_bohr"], dtype=float)
        grid_shape = np.asarray(record["grid_shape"], dtype=int).reshape(-1)
        if cell_matrix.shape != (3, 3) or grid_shape.shape != (3,):
            raise ValueError(f"{source}: invalid cell_bohr/grid_shape")
        if tuple(int(n) for n in grid_shape) != shape:
            raise ValueError(f"{source}: grid_shape does not match rho shape")
        if not np.allclose(cell_matrix, np.diag(np.diag(cell_matrix)), rtol=0.0, atol=1.0e-12):
            raise ValueError(f"{source}: only orthorhombic/cubic cell_bohr is supported by the grid contract")
        lengths = np.diag(cell_matrix)
        if np.any(lengths <= 0.0):
            raise ValueError(f"{source}: non-positive cell lengths")
        cell_tuple = tuple(float(v) for v in lengths)
        spacing_tuple = tuple(float(v / n) for v, n in zip(lengths, shape))
    else:
        raise ValueError(f"{source}: missing spacing (or cell_bohr+grid_shape)")

    if "volume_element" in record or "dV" in record:
        dV_key = "volume_element" if "volume_element" in record else "dV"
        dV = float(_scalar(record, dV_key))
        prod_dV = float(np.prod(spacing_tuple))
        if not np.isfinite(dV) or abs(dV - prod_dV) > 1.0e-9 * max(abs(dV), abs(prod_dV), 1.0):
            raise ValueError(f"{source}: dV does not match spacing product")
    else:
        dV = float(np.prod(spacing_tuple))

    if "v_s_ref" in record:
        vs = np.asarray(record["v_s_ref"], dtype=float)
    elif "mu" in record and "v_H" in record and "v_xc" in record:
        # Local Euler target available from the frozen grid fields.  The
        # periodic pseudopotential bundle does not store a separate local
        # external potential; this is the exact stored-field combination
        # mu - v_H - v_xc (no array is altered or invented).
        vs = (
            float(_scalar(record, "mu"))
            - np.asarray(record["v_H"], dtype=float)
            - np.asarray(record["v_xc"], dtype=float)
        )
    else:
        vs = None
    if vs is not None:
        if vs.shape != rho.shape or not np.all(np.isfinite(vs)):
            raise ValueError(f"{source}: invalid v_s_ref")

    t_ref = float(_scalar(record, key_t))
    n_elec = float(_scalar(record, key_n))
    if not (np.isfinite(t_ref) and np.isfinite(n_elec)):
        raise ValueError(f"{source}: non-finite scalar grid metadata")

    if "system_name" in record:
        system = str(_scalar(record, "system_name"))
    elif "system" in record:
        system = str(_scalar(record, "system"))
    else:
        system = Path(source).stem
        for prefix in ("grid_", "gate2_"):
            if system.startswith(prefix):
                system = system[len(prefix):]
    out = {
        "source": source,
        "split": SPLIT,
        "rho": rho,
        "T_ref": t_ref,
        "spacing": spacing_tuple,
        "shape": shape,
        "cell": cell_tuple,
        "N": n_elec,
        "periodic": bool(_scalar(record, "periodic")) if "periodic" in record else True,
        "volume_element": dV,
        "system": system,
    }
    if "T_s_grid" in record:
        out["T_s_grid"] = float(_scalar(record, "T_s_grid"))
    if vs is not None:
        out["v_s_ref"] = vs
    if "v_H" in record:
        out["v_H"] = np.asarray(record["v_H"], dtype=float)
    if "v_xc" in record:
        out["v_xc"] = np.asarray(record["v_xc"], dtype=float)
    if "mu" in record:
        out["mu_ref"] = float(_scalar(record, "mu"))
    return out


def _candidate_paths(base: Path, symbol: str) -> list[Path]:
    names = [
        f"radial_{symbol.lower()}.npz",
        f"gate1_{symbol}.npz",
        f"gate1_{symbol.lower()}.npz",
    ]
    seen: set[Path] = set()
    paths: list[Path] = []
    for name in names:
        path = base / name
        if path not in seen and path.is_file():
            seen.add(path)
            paths.append(path)
    return paths


def load_radial(symbol: str, split_dir: Path | None = None) -> dict[str, Any] | None:
    base = Path(split_dir) if split_dir is not None else HERE
    paths = _candidate_paths(base, symbol)
    if not paths:
        return None
    return validate_radial(_load_npz(paths[0]), str(paths[0]))


def load_grid_all(split_dir: Path | None = None) -> list[dict[str, Any]]:
    base = Path(split_dir) if split_dir is not None else HERE
    paths = sorted(set(base.glob("grid_*.npz")) | set(base.glob("gate2_*.npz")))
    return [validate_grid(_load_npz(path), str(path)) for path in paths]
