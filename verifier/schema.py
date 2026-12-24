#!/usr/bin/env python3
"""Mandatory candidate interface for the orbital-free KEDF verifier.

This module is the single source of truth for the candidate contract.  A
candidate is a Python file that exports:

    METADATA : dict
        Required keys
          name                 : non-empty str
          empirical_parameters : list (use [] when there are no fitted constants)
          locality             : "local" | "semilocal" | "nonlocal"
        Optional keys
          claims_vP_nonnegative : bool (default False)
          is_baseline_control   : bool (default False)

    sympy_expression() -> sympy.Expr | str
        Canonical symbolic expression (or structural signature).  The exact
        S-expression and a numeric-constant-insensitive structural digest are
        recorded and used for SHA-256 deduplication.

    eval_1d_radial(r, rho) -> (T_s, v_s, v_P)
        Evaluate a 3D spherically symmetric density rho(r) on radial grid r.
        T_s is the total kinetic energy (including 4*pi*r**2 dr).
        v_s and v_P are pointwise functional derivatives with respect to rho(r),
        hence arrays of shape (len(r),).  v_P = v_s - v_TF, with
        v_TF = (5/3) * C3 * rho**(2/3).

    eval_3d_grid(rho, grid) -> (T_s, v_s, v_P)
        Evaluate a density sampled on a uniform 3D grid.
        rho has shape grid["shape"]; T_s is the total kinetic energy including
        dV = prod(grid["spacing"]); v_s and v_P have the shape of rho.
        grid keys:
          shape          : (nx, ny, nz)
          spacing        : (hx, hy, hz) in Bohr
          cell           : (Lx, Ly, Lz) in Bohr
          periodic       : bool
          volume_element : hx * hy * hz

Standardized numerical operators (Round 4+ mandatory rule):
    All Round 4+ candidate modules MUST import radial and 3D differential,
    integration, and Helmholtz operators from `verifier.operators`
    (`radial_grad`, `radial_laplacian`, `radial_integrate`, `grid3d_grad`,
    `grid3d_laplacian`, `grid3d_helmholtz_solve`, `grid3d_integrate`, and their
    exact discrete adjoint companions) rather than implementing custom
    finite-difference, spline, or quadrature stencils for grad(rho) or lap(rho).
    Legacy controls under `verifier/controls/` are exempt.

The harness uses atomic units (Hartree, Bohr) throughout.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import re
import sys
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping

import numpy as np
import sympy as sp

VERIFIER_DIR = Path(__file__).resolve().parent
REPO_ROOT = VERIFIER_DIR.parent
CONTROLS_DIR = (VERIFIER_DIR / "controls").resolve()

TF_C3 = (3.0 / 10.0) * (3.0 * math.pi**2) ** (2.0 / 3.0)
TF_V_PREFACTOR = (5.0 / 3.0) * TF_C3
REQUIRED_METADATA_KEYS = ("name", "empirical_parameters", "locality")
ALLOWED_LOCALITIES = frozenset({"local", "semilocal", "nonlocal"})
SCHEMA_VERSION = "1.0"


class CandidateContractError(RuntimeError):
    """Raised when a candidate violates the mandatory interface."""


def tf_potential(rho: np.ndarray | float) -> np.ndarray:
    """Exact spin-unpolarized 3D Thomas-Fermi potential."""
    return TF_V_PREFACTOR * np.maximum(np.asarray(rho, dtype=float), 0.0) ** (2.0 / 3.0)


def _shape_sort_key(shape: Any) -> str:
    return json.dumps(shape, separators=(",", ":"), sort_keys=True)


def _number_free_shape(expr: sp.Expr) -> Any:
    """Return an expression-tree shape with every numeric atom erased.

    Erasing all coefficients AND numeric exponents deliberately treats a
    parameter sweep (including mild power tweaks) as the same structural
    candidate for Gate-3 budget deduplication.  Commutative Add/Mul arguments
    are sorted by their own number-free shape so that a coefficient change
    cannot change the tree merely because SymPy ordered terms differently.
    Structural distinctions such as TF+vW versus vW+a(N)TF remain distinct
    because their operators and symbols differ.
    """
    if isinstance(expr, sp.Number):
        return ["NUM"]
    if isinstance(expr, sp.Symbol):
        return ["SYM", expr.name]
    if isinstance(expr, sp.Add):
        children = [_number_free_shape(a) for a in expr.args]
        return ["Add", sorted(children, key=_shape_sort_key)]
    if isinstance(expr, sp.Mul):
        children = [_number_free_shape(a) for a in expr.args]
        # Numeric factors are fully ignored; retain one NUM marker so an
        # all-numeric expression remains distinguishable from an empty Mul.
        non_numeric = [c for c in children if c != ["NUM"]]
        marked = sorted(non_numeric, key=_shape_sort_key)
        if len(non_numeric) != len(children) or not marked:
            marked.append(["NUM"])
        return ["Mul", marked]
    if isinstance(expr, sp.Function):
        return ["FUNC", expr.func.__name__, [_number_free_shape(a) for a in expr.args]]
    return [type(expr).__name__, [_number_free_shape(a) for a in expr.args]]


def _string_structure(text: str) -> str:
    text = re.sub(r"\s+", " ", text.strip())
    text = re.sub(
        r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?",
        "NUM",
        text,
    )
    return text


def canonical_symbolic_signature(raw: Any) -> dict[str, Any]:
    """Canonicalize sympy_expression() and return exact + structural digests."""
    parsed = False
    expr: sp.Expr | None = None
    if isinstance(raw, sp.Basic):
        expr = raw
        parsed = True
    elif isinstance(raw, str):
        try:
            expr = sp.sympify(raw)
            parsed = True
        except Exception:
            expr = None

    if parsed and expr is not None:
        exact_text = sp.srepr(expr)
        # Expand before taking the number-free structure so that coefficient
        # placement/factoring introduced by SymPy simplification is canonical.
        structure_expr = sp.expand(expr)
        structure_obj = _number_free_shape(structure_expr)
        structure_text = json.dumps(structure_obj, separators=(",", ":"), sort_keys=True)
        free_symbols = sorted(str(s) for s in getattr(expr, "free_symbols", set()))
    else:
        exact_text = raw if isinstance(raw, str) else str(raw)
        structure_text = _string_structure(exact_text)
        free_symbols = sorted(set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", exact_text)))

    exact_sha = hashlib.sha256(exact_text.encode("utf-8")).hexdigest()
    structural_sha = hashlib.sha256(
        ("kedf-structure-v1:" + structure_text).encode("utf-8")
    ).hexdigest()
    return {
        "parsed_as_sympy": parsed,
        "canonical_expr": exact_text,
        "structural_signature": structure_text,
        "exact_sha256": exact_sha,
        "structural_sha256": structural_sha,
        "free_symbols": free_symbols,
    }


_SPLINE_STENCIL_NAMES = frozenset(
    {
        "CubicSpline",
        "UnivariateSpline",
        "InterpolatedUnivariateSpline",
        "PchipInterpolator",
        "Akima1DInterpolator",
        "make_interp_spline",
    }
)


def check_operator_imports(path: str | Path) -> dict[str, Any]:
    """Statically verify whether a candidate imports `verifier.operators`.

    Legacy controls under `verifier/controls/` are exempted.  For all other
    candidates, AST imports are inspected for `verifier.operators` and for
    custom finite-difference / spline / quadrature primitives.
    """
    candidate_path = Path(path).resolve()
    try:
        is_control = candidate_path.is_relative_to(CONTROLS_DIR)
    except AttributeError:
        is_control = str(candidate_path).startswith(str(CONTROLS_DIR) + "/")

    if is_control:
        return {
            "status": "EXEMPT",
            "compliant": True,
            "exempt": True,
            "exempt_reason": "legacy_verifier_control",
            "imports_verifier_operators": False,
            "imported_operators": [],
            "custom_stencil_indicators": [],
            "warning": None,
        }

    try:
        source = candidate_path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(candidate_path))
    except Exception as exc:
        return {
            "status": "FAIL_AST_PARSE",
            "compliant": False,
            "exempt": False,
            "exempt_reason": None,
            "imports_verifier_operators": False,
            "imported_operators": [],
            "custom_stencil_indicators": [],
            "warning": f"unable to parse candidate AST: {type(exc).__name__}: {exc}",
        }

    imports_ops = False
    imported_ops: set[str] = set()
    stencil_indicators: set[str] = set()

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "verifier.operators":
                    imports_ops = True
                    imported_ops.add(alias.asname or "verifier.operators")
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod == "verifier.operators":
                imports_ops = True
                for alias in node.names:
                    imported_ops.add(alias.name)
            elif mod == "verifier":
                for alias in node.names:
                    if alias.name == "operators":
                        imports_ops = True
                        imported_ops.add("operators")
            elif mod.startswith("scipy.interpolate"):
                for alias in node.names:
                    if alias.name in _SPLINE_STENCIL_NAMES or alias.name == "*":
                        stencil_indicators.add(f"{mod}.{alias.name}")
            elif mod.startswith("scipy.ndimage"):
                for alias in node.names:
                    if alias.name == "correlate1d":
                        stencil_indicators.add(f"{mod}.correlate1d")
        elif isinstance(node, ast.Attribute):
            if node.attr in ("gradient", "trapezoid", "trapz"):
                if isinstance(node.value, ast.Name) and node.value.id in ("np", "numpy"):
                    stencil_indicators.add(f"numpy.{node.attr}")
            elif node.attr in _SPLINE_STENCIL_NAMES:
                stencil_indicators.add(f"interpolate.{node.attr}")

    indicators_sorted = sorted(stencil_indicators)
    imported_sorted = sorted(imported_ops)

    if not imports_ops:
        status = "WARNING_MISSING_VERIFIER_OPERATORS"
        compliant = False
        warning = (
            "candidate does not import verifier.operators "
            "(mandatory for Round 4+ candidates)"
        )
    elif indicators_sorted:
        status = "WARNING_CUSTOM_STENCIL_DETECTED"
        compliant = False
        warning = (
            "imports verifier.operators but also references custom stencil/quadrature "
            "primitives: " + ", ".join(indicators_sorted)
        )
    else:
        status = "OK"
        compliant = True
        warning = None

    return {
        "status": status,
        "compliant": compliant,
        "exempt": False,
        "exempt_reason": None,
        "imports_verifier_operators": imports_ops,
        "imported_operators": imported_sorted,
        "custom_stencil_indicators": indicators_sorted,
        "warning": warning,
    }


def _import_candidate(path: str | Path) -> tuple[ModuleType, Path]:
    candidate_path = Path(path).resolve()
    if not candidate_path.is_file():
        raise CandidateContractError(f"candidate file not found: {candidate_path}")
    # Ensure REPO_ROOT and VERIFIER_DIR are importable so `import verifier.operators`
    # works identically regardless of how a gate script or CLI was launched.
    for root_entry in (str(VERIFIER_DIR), str(REPO_ROOT)):
        if root_entry not in sys.path:
            sys.path.insert(0, root_entry)
    # Allow a candidate to import helpers shipped beside it.
    parent = str(candidate_path.parent)
    inserted = parent not in sys.path
    if inserted:
        sys.path.insert(0, parent)
    name = "kedf_candidate_" + hashlib.sha1(str(candidate_path).encode()).hexdigest()[:12]
    spec = importlib.util.spec_from_file_location(name, candidate_path)
    if spec is None or spec.loader is None:
        raise CandidateContractError(f"cannot build import spec for {candidate_path}")
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    finally:
        if inserted and sys.path and sys.path[0] == parent:
            sys.path.pop(0)
    return module, candidate_path


def validate_candidate_module(module: ModuleType) -> dict[str, Any]:
    """Validate the mandatory interface.  Returns normalized metadata + digests."""
    errors: list[str] = []
    metadata = getattr(module, "METADATA", None)
    if not isinstance(metadata, Mapping):
        errors.append("METADATA must be a dict")
        metadata = {}
    else:
        metadata = dict(metadata)

    for key in REQUIRED_METADATA_KEYS:
        if key not in metadata:
            errors.append(f"METADATA missing required key {key!r}")

    name = metadata.get("name")
    if not isinstance(name, str) or not name.strip():
        errors.append("METADATA['name'] must be a non-empty string")

    params = metadata.get("empirical_parameters")
    if not isinstance(params, (list, tuple)):
        errors.append("METADATA['empirical_parameters'] must be an explicit list")

    locality = metadata.get("locality")
    if locality not in ALLOWED_LOCALITIES:
        errors.append(
            "METADATA['locality'] must be one of " + ", ".join(sorted(ALLOWED_LOCALITIES))
        )

    if "claims_vP_nonnegative" in metadata and not isinstance(
        metadata["claims_vP_nonnegative"], bool
    ):
        errors.append("METADATA['claims_vP_nonnegative'] must be bool when present")
    if "is_baseline_control" in metadata and not isinstance(
        metadata["is_baseline_control"], bool
    ):
        errors.append("METADATA['is_baseline_control'] must be bool when present")

    for fn_name in ("sympy_expression", "eval_1d_radial", "eval_3d_grid"):
        if not callable(getattr(module, fn_name, None)):
            errors.append(f"candidate must export callable {fn_name}()")

    if errors:
        raise CandidateContractError("; ".join(errors))

    symbolic = canonical_symbolic_signature(module.sympy_expression())
    normalized = {
        "name": str(metadata["name"]),
        "empirical_parameters": list(metadata["empirical_parameters"]),
        "n_empirical_parameters": len(metadata["empirical_parameters"]),
        "locality": str(metadata["locality"]),
        "claims_vP_nonnegative": bool(metadata.get("claims_vP_nonnegative", False)),
        "is_baseline_control": bool(metadata.get("is_baseline_control", False)),
    }
    extras = {
        k: v
        for k, v in metadata.items()
        if k
        not in {
            "name",
            "empirical_parameters",
            "locality",
            "claims_vP_nonnegative",
            "is_baseline_control",
        }
    }
    if extras:
        # Extra descriptive metadata is allowed, but must be JSON serializable.
        try:
            json.dumps(extras)
        except TypeError as exc:
            raise CandidateContractError(f"METADATA contains non-JSON value: {exc}") from exc
        normalized["extra"] = extras
    return {"metadata": normalized, "symbolic": symbolic}


def load_and_validate(path: str | Path) -> tuple[ModuleType, dict[str, Any]]:
    module, _ = _import_candidate(path)
    info = validate_candidate_module(module)
    return module, info


def _coerce_evaluation(result: Any, expected_shape: tuple[int, ...], label: str):
    if not isinstance(result, (tuple, list)) or len(result) != 3:
        raise CandidateContractError(f"{label} must return (T_s, v_s, v_P)")
    ts_raw, vs_raw, vp_raw = result
    try:
        ts = float(np.asarray(ts_raw).reshape(()))
    except Exception as exc:
        raise CandidateContractError(f"{label}: T_s must be a scalar") from exc
    vs = np.asarray(vs_raw, dtype=float)
    vp = np.asarray(vp_raw, dtype=float)
    if vs.shape != expected_shape:
        raise CandidateContractError(
            f"{label}: v_s shape {vs.shape} does not match density shape {expected_shape}"
        )
    if vp.shape != expected_shape:
        raise CandidateContractError(
            f"{label}: v_P shape {vp.shape} does not match density shape {expected_shape}"
        )
    if not np.isfinite(ts):
        raise CandidateContractError(f"{label}: T_s is not finite")
    if not (np.all(np.isfinite(vs)) and np.all(np.isfinite(vp))):
        raise CandidateContractError(f"{label}: v_s or v_P contains NaN/Inf")
    return ts, vs, vp


def call_1d_radial(module: ModuleType, r: np.ndarray, rho: np.ndarray):
    r_arr = np.asarray(r, dtype=float)
    rho_arr = np.asarray(rho, dtype=float)
    result = module.eval_1d_radial(r_arr.copy(), rho_arr.copy())
    return _coerce_evaluation(result, rho_arr.shape, "eval_1d_radial")


def call_3d_grid(module: ModuleType, rho: np.ndarray, grid: dict[str, Any]):
    rho_arr = np.asarray(rho, dtype=float)
    result = module.eval_3d_grid(rho_arr.copy(), dict(grid))
    return _coerce_evaluation(result, rho_arr.shape, "eval_3d_grid")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


__all__ = [
    "ALLOWED_LOCALITIES",
    "CandidateContractError",
    "REQUIRED_METADATA_KEYS",
    "SCHEMA_VERSION",
    "TF_C3",
    "TF_V_PREFACTOR",
    "call_1d_radial",
    "call_3d_grid",
    "canonical_symbolic_signature",
    "check_operator_imports",
    "load_and_validate",
    "tf_potential",
    "validate_candidate_module",
]
