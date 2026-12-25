#!/usr/bin/env python3
"""Gate 0: exact laws, symbolic identity, Lindhard response, and v_P positivity.

All checks are binary blockers.  The checks run in the numbered order required
by the protocol:
  1. coordinate scaling
  2. size consistency
  3. functional derivative exactness (centered 4th-order directional FD)
  4. potential decomposition consistency (physical v_P = v_s - v_vW and
     schema v_TF_excess = v_s - v_TF on 3D periodic and 1D radial grids)
  5. exact 3D Thomas-Fermi / uniform electron gas limit (v_s = v_TF,
     physical v_P = v_TF, schema v_TF_excess = 0)
  6. UEG Lindhard static linear-response stability and accuracy diagnostics
     across eta = q/(2 k_F) in [0.1, 3.0]
  7. adversarial positivity scan (physical v_P = v_s - v_vW and schema
     v_TF_excess = v_s - v_TF reported and enforced separately)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import traceback
from pathlib import Path
from typing import Any

import numpy as np

from schema import (
    TF_C3,
    call_1d_radial,
    call_3d_grid,
    load_and_validate,
    tf_potential,
    vw_potential_3d,
    vw_potential_radial,
)

TOL_SCALING = 1.0e-10
TOL_SIZE_CONSISTENCY = 1.0e-10
TOL_DERIVATIVE = 1.0e-10
TOL_VTF_EXCESS = 1.0e-10
TOL_VP_DECOMPOSITION = 1.0e-3
TOL_UEG = 1.0e-10
TOL_POSITIVITY = 1.0e-10
# The UEG/TF limit is a thermodynamic-limit statement: every uniform box must
# hold N >> 2 particles, comfortably above particle-number gating thresholds.
MIN_UEG_PARTICLES = 100.0


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return str(obj)


def _write_result(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n")
    tmp.replace(path)


def _grid(shape, cell, periodic=True):
    shape = tuple(int(n) for n in shape)
    cell = tuple(float(v) for v in cell)
    spacing = tuple(L / n for L, n in zip(cell, shape))
    return {
        "shape": shape,
        "spacing": spacing,
        "cell": cell,
        "periodic": bool(periodic),
        "volume_element": float(spacing[0] * spacing[1] * spacing[2]),
    }


def _coords(grid):
    return tuple(
        (np.arange(n, dtype=float) - n // 2) * h
        for n, h in zip(grid["shape"], grid["spacing"])
    )


def check_coordinate_scaling(module) -> dict[str, Any]:
    """T_s[lambda^3 rho(lambda r)] = lambda^2 T_s[rho] on a periodic grid."""
    n = 16
    cell = (2.0 * math.pi, 2.0 * math.pi, 2.0 * math.pi)
    grid0 = _grid((n, n, n), cell, periodic=True)
    x, y, z = (np.arange(n) * (2.0 * math.pi / n) for _ in range(3))
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    rho = (
        1.0
        + 0.18 * np.cos(X) * np.cos(Y)
        + 0.12 * np.sin(X + 0.7) * np.cos(Z)
        + 0.08 * np.cos(2.0 * Y - Z)
    )
    if float(np.min(rho)) <= 0.0:
        raise RuntimeError("internal scaling density is not positive")
    ts0, _, _, _ = call_3d_grid(module, rho, grid0)
    trials = []
    worst = 0.0
    for lam in (0.55, 1.37, 2.0):
        grid_l = _grid((n, n, n), tuple(L / lam for L in cell), periodic=True)
        rho_l = (lam**3) * rho
        ts_l, _, _, _ = call_3d_grid(module, rho_l, grid_l)
        expected = lam**2 * ts0
        rel = abs(ts_l - expected) / max(abs(expected), 1.0e-30)
        worst = max(worst, rel)
        trials.append(
            {
                "lambda": lam,
                "T_scaled": ts_l,
                "lambda2_T_base": expected,
                "relative_error": rel,
            }
        )
    return {
        "status": "PASS" if worst < TOL_SCALING else "FAIL",
        "reason": None if worst < TOL_SCALING else "coordinate_scaling_mismatch",
        "tolerance": TOL_SCALING,
        "max_relative_error": worst,
        "T_base": ts0,
        "trials": trials,
    }


def _compact_bump(X, Y, Z, center, radius):
    dx = X - center[0]
    dy = Y - center[1]
    dz = Z - center[2]
    u = (dx * dx + dy * dy + dz * dz) / (radius * radius)
    out = np.zeros_like(u)
    inside = u < 1.0
    out[inside] = np.exp(1.0 - 1.0 / (1.0 - u[inside]))
    return out


def check_size_consistency(module) -> dict[str, Any]:
    """Two smooth compact bumps separated by >20 Bohr vacuum must be additive."""
    nx, ny, nz = 128, 28, 28
    h = 0.25
    Lx, Ly, Lz = nx * h, ny * h, nz * h
    grid = _grid((nx, ny, nz), (Lx, Ly, Lz), periodic=False)
    ax = tuple(
        (np.arange(n, dtype=float) - n // 2) * spacing
        for n, spacing in zip(grid["shape"], grid["spacing"])
    )
    X, Y, Z = np.meshgrid(*ax, indexing="ij")
    radius = 2.0
    center_a = (-12.5, 0.0, 0.0)
    center_b = (12.5, 0.0, 0.0)
    bump_a = _compact_bump(X, Y, Z, center_a, radius)
    bump_b = _compact_bump(X, Y, Z, center_b, radius)
    dV = grid["volume_element"]
    mass_a_shape = float(np.sum(bump_a)) * dV
    mass_b_shape = float(np.sum(bump_b)) * dV
    if mass_a_shape <= 0.0 or mass_b_shape <= 0.0:
        raise RuntimeError("compact bump discretization has zero mass")
    # Both separate pieces have N=1.2 (in the NTF control this is a=0), while
    # their union has N=2.4 and enters the gated bridge.  The TF+vW/9 control is
    # insensitive to this normalization and must remain additive.
    rho_a = bump_a * (1.2 / mass_a_shape)
    rho_b = bump_b * (1.2 / mass_b_shape)
    rho_ab = rho_a + rho_b
    ts_a, _, _, _ = call_3d_grid(module, rho_a, grid)
    ts_b, _, _, _ = call_3d_grid(module, rho_b, grid)
    ts_ab, _, _, _ = call_3d_grid(module, rho_ab, grid)
    addition_error = abs(ts_ab - (ts_a + ts_b))
    rel = addition_error / max(abs(ts_a) + abs(ts_b), 1.0, 1.0e-30)
    gap = abs(center_b[0] - center_a[0]) - 2.0 * radius
    geometry_ok = gap >= 20.0 - 1.0e-12 and gap > 4.0 * h
    passed = geometry_ok and addition_error < TOL_SIZE_CONSISTENCY
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": (
            None
            if passed
            else (
                "size_consistency_geometry_invalid"
                if not geometry_ok
                else "size_consistency_failure"
            )
        ),
        "tolerance_absolute": TOL_SIZE_CONSISTENCY,
        "required_minimum_gap_Bohr": 20.0,
        "T_A": ts_a,
        "T_B": ts_b,
        "T_AB": ts_ab,
        "T_A_plus_T_B": ts_a + ts_b,
        "absolute_error": addition_error,
        "relative_error": rel,
        "N_A": float(np.sum(rho_a)) * dV,
        "N_B": float(np.sum(rho_b)) * dV,
        "N_AB": float(np.sum(rho_ab)) * dV,
        "support_radius_Bohr": radius,
        "center_separation_Bohr": abs(center_b[0] - center_a[0]),
        "vacuum_gap_Bohr": gap,
        "cutoff_stencil_radius_Bohr": 4.0 * h,
        "separated_beyond_cutoff": gap > 4.0 * h,
    }


def check_functional_derivative(module) -> dict[str, Any]:
    """Centered 4th-order directional derivative must match integral(v_s eta)."""
    n = 16
    cell = (2.0 * math.pi, 2.0 * math.pi, 2.0 * math.pi)
    grid = _grid((n, n, n), cell, periodic=True)
    x, y, z = (np.arange(n) * (2.0 * math.pi / n) for _ in range(3))
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    rho = (
        1.0
        + 0.16 * np.cos(X) * np.cos(Y)
        + 0.10 * np.sin(Y) * np.cos(Z)
        + 0.06 * np.cos(2.0 * Z)
    )
    eta = (
        0.35
        + 0.15 * np.cos(X)
        + 0.10 * np.sin(Y + Z)
        + 0.05 * np.cos(X - 2.0 * Z)
    )
    dV = grid["volume_element"]
    eps = 2.0e-4

    def energy(scale):
        value, _, _, _ = call_3d_grid(module, rho + scale * eta, grid)
        return value

    _, v_s, _, _ = call_3d_grid(module, rho, grid)
    integral = float(np.sum(v_s * eta)) * dV
    # Standard centered five-point stencil, O(eps^4):
    fd = (
        -energy(2.0 * eps)
        + 8.0 * energy(eps)
        - 8.0 * energy(-eps)
        + energy(-2.0 * eps)
    ) / (12.0 * eps)
    denom = max(abs(fd), abs(integral), 1.0e-30)
    rel = abs(fd - integral) / denom
    passed = rel < TOL_DERIVATIVE
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": None if passed else "functional_derivative_mismatch",
        "tolerance_relative": TOL_DERIVATIVE,
        "epsilon": eps,
        "stencil": "centered_4th_order_5_point",
        "directional_derivative_FD4": fd,
        "integral_vs_eta": integral,
        "absolute_error": abs(fd - integral),
        "relative_error": rel,
        "eta_mean": float(np.mean(eta)),
        "variation_is_nonzero_mean": abs(float(np.mean(eta))) > 1.0e-6,
        "density_min_perturbed": float(np.min(rho)) - 2.0 * eps * float(np.max(np.abs(eta))),
    }


def check_potential_decomposition(module) -> dict[str, Any]:
    """Verify physical v_P = v_s - v_vW and schema v_TF_excess = v_s - v_TF.

    Tests both a smooth inhomogeneous periodic 3D density and the interior of a
    smooth radial density so physical Pauli and TF-excess schema slots can
    never be conflated, swapped, or omitted.
    """
    # 1. Smooth inhomogeneous periodic 3D density.
    n = 16
    cell = (2.0 * math.pi, 2.0 * math.pi, 2.0 * math.pi)
    grid = _grid((n, n, n), cell, periodic=True)
    x, y, z = (np.arange(n) * (2.0 * math.pi / n) for _ in range(3))
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    rho3 = (
        1.0
        + 0.16 * np.cos(X) * np.cos(Y)
        + 0.10 * np.sin(Y) * np.cos(Z)
        + 0.06 * np.cos(2.0 * Z)
    )
    _, vs3, vp3, vex3 = call_3d_grid(module, rho3, grid)
    vtf3 = tf_potential(rho3)
    vvw3 = vw_potential_3d(rho3, grid)
    exp_vp3 = vs3 - vvw3
    exp_vex3 = vs3 - vtf3

    ex3_scale = max(float(np.max(np.abs(vs3))), float(np.max(np.abs(vtf3))), 1.0)
    ex3_abs = float(np.max(np.abs(vex3 - exp_vex3)))
    ex3_rel = ex3_abs / ex3_scale

    vp3_scale = max(
        float(np.max(np.abs(vvw3))),
        1.0e-12 * float(np.max(np.abs(vs3))),
        1.0e-30,
    )
    vp3_abs = float(np.max(np.abs(vp3 - exp_vp3)))
    vp3_rel = vp3_abs / vp3_scale
    vp3_matches_excess = float(np.max(np.abs(vp3 - exp_vex3))) < 1.0e-6 * ex3_scale

    # 2. Smooth radial density on Gate-1 log grid (interior excludes 8 boundary
    #    points where exact discrete W-adjoint boundary fluxes live).
    r = np.geomspace(0.01, 25.0, 300)
    rho_r = 1.0 + 0.5 * np.exp(-0.5 * r * r)
    _, vs_r, vp_r, vex_r = call_1d_radial(module, r, rho_r)
    vtf_r = tf_potential(rho_r)
    vvw_r = vw_potential_radial(r, rho_r)
    exp_vex_r = vs_r - vtf_r

    exr_scale = max(float(np.max(np.abs(vs_r))), float(np.max(np.abs(vtf_r))), 1.0)
    exr_abs = float(np.max(np.abs(vex_r - exp_vex_r)))
    exr_rel = exr_abs / exr_scale

    sl = slice(8, -8)
    exp_vp_r = vs_r[sl] - vvw_r[sl]
    vpr_scale = max(
        float(np.max(np.abs(vvw_r[sl]))),
        1.0e-12 * float(np.max(np.abs(vs_r[sl]))),
        1.0e-30,
    )
    vpr_abs = float(np.max(np.abs(vp_r[sl] - exp_vp_r)))
    vpr_rel = vpr_abs / vpr_scale
    vpr_matches_excess = (
        float(np.max(np.abs(vp_r[sl] - exp_vex_r[sl]))) < 1.0e-6 * exr_scale
    )

    vp_ok = (vp3_rel < TOL_VP_DECOMPOSITION) and (vpr_rel < TOL_VP_DECOMPOSITION)
    excess_ok = (ex3_rel < TOL_VTF_EXCESS) and (exr_rel < TOL_VTF_EXCESS)
    passed = vp_ok and excess_ok

    if passed:
        reason = None
    elif (not vp_ok) and (vp3_matches_excess or vpr_matches_excess):
        reason = "v_P_conflated_with_v_TF_excess"
    elif not vp_ok:
        reason = "physical_vP_definition_mismatch"
    else:
        reason = "v_TF_excess_definition_mismatch"

    return {
        "status": "PASS" if passed else "FAIL",
        "reason": reason,
        "vP_definition": "physical_pauli: v_s - v_vW",
        "vTF_excess_definition": "schema_tf_excess: v_s - v_TF",
        "tolerance_vP_relative_to_vW": TOL_VP_DECOMPOSITION,
        "tolerance_vTF_excess_relative": TOL_VTF_EXCESS,
        "grid_3d": {
            "vP_max_abs_error": vp3_abs,
            "vP_relative_error_vs_vW": vp3_rel,
            "vTF_excess_max_abs_error": ex3_abs,
            "vTF_excess_relative_error": ex3_rel,
            "vP_looks_like_vTF_excess": vp3_matches_excess,
        },
        "radial_1d": {
            "interior_slice": [8, -8],
            "vP_interior_max_abs_error": vpr_abs,
            "vP_interior_relative_error_vs_vW": vpr_rel,
            "vTF_excess_max_abs_error": exr_abs,
            "vTF_excess_relative_error": exr_rel,
            "vP_looks_like_vTF_excess": vpr_matches_excess,
        },
    }


def check_ueg_tf(module) -> dict[str, Any]:
    """Exact 3D Thomas-Fermi limit on uniform periodic grids with N >> 2.

    On a uniform electron gas rho(r) = rho0 > 0, v_vW[rho0] = 0 identically, so
    exact UEG/TF requires:
      T_s = T_TF(rho0),
      v_s = v_TF(rho0),
      v_P = v_s - v_vW = v_TF(rho0) > 0  (physical Pauli potential),
      v_TF_excess = v_s - v_TF = 0       (schema TF-excess potential).
    """
    n = 10
    cell = (16.0, 16.0, 16.0)
    grid = _grid((n, n, n), cell, periodic=True)
    volume = float(np.prod(cell))
    trials = []
    worst_energy = 0.0
    worst_potential = 0.0
    worst_vp_ueg = 0.0
    worst_v_tf_excess = 0.0
    min_particles = math.inf
    for rho0 in (0.05, 1.0, 7.0):
        particles = rho0 * volume
        min_particles = min(min_particles, particles)
        rho = np.full(grid["shape"], rho0, dtype=float)
        ts, vs, vp, v_tf_excess = call_3d_grid(module, rho, grid)
        expected_t = TF_C3 * rho0 ** (5.0 / 3.0) * volume
        expected_v = (5.0 / 3.0) * TF_C3 * rho0 ** (2.0 / 3.0)
        e_rel = abs(ts - expected_t) / max(abs(expected_t), 1.0e-30)
        v_rel = float(np.max(np.abs(vs - expected_v))) / max(abs(expected_v), 1.0e-30)
        vp_ueg_rel = float(np.max(np.abs(vp - expected_v))) / max(abs(expected_v), 1.0e-30)
        v_excess_max = float(np.max(np.abs(v_tf_excess)))
        worst_energy = max(worst_energy, e_rel)
        worst_potential = max(worst_potential, v_rel)
        worst_vp_ueg = max(worst_vp_ueg, vp_ueg_rel)
        worst_v_tf_excess = max(worst_v_tf_excess, v_excess_max)
        trials.append(
            {
                "rho0": rho0,
                "n_particles": particles,
                "T_candidate": ts,
                "T_TF_exact": expected_t,
                "v_TF_exact": expected_v,
                "energy_relative_error": e_rel,
                "potential_relative_error": v_rel,
                "vP_ueg_relative_error": vp_ueg_rel,
                "max_abs_vTF_excess": v_excess_max,
            }
        )
    geometry_ok = min_particles >= MIN_UEG_PARTICLES
    energy_pot_ok = worst_energy < TOL_UEG and worst_potential < TOL_UEG
    vp_ok = worst_vp_ueg < TOL_UEG
    excess_ok = worst_v_tf_excess < TOL_UEG
    passed = geometry_ok and energy_pot_ok and vp_ok and excess_ok
    if passed:
        reason = None
    elif not geometry_ok:
        reason = "ueg_box_particle_count_too_small"
    elif not energy_pot_ok:
        reason = "ueg_thomas_fermi_limit_mismatch"
    elif not vp_ok:
        reason = "ueg_physical_vP_not_equal_to_vTF"
    else:
        reason = "ueg_vTF_excess_nonzero"
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": reason,
        "tolerance": TOL_UEG,
        "box_cell_Bohr": list(cell),
        "box_volume_Bohr3": volume,
        "min_particles": min_particles,
        "required_minimum_particles": MIN_UEG_PARTICLES,
        "max_energy_relative_error": worst_energy,
        "max_potential_relative_error": worst_potential,
        "max_vP_ueg_relative_error": worst_vp_ueg,
        "max_abs_vTF_excess": worst_v_tf_excess,
        "trials": trials,
    }


LINDHARD_RHO0 = 1.0
LINDHARD_EPS = 1.0e-4
LINDHARD_GRID_N = 12
LINDHARD_ETAS = (0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0)
LINDHARD_HIGHQ_SPACING = 0.35
LINDHARD_HIGHQ_ODD_N = 11
LINDHARD_HIGHQ_EVEN_N = 12


def _lindhard_F(eta: float) -> float:
    """Exact 3D spin-unpolarized Lindhard function F_Lind(eta)."""
    if eta < 1.0e-8:
        return 1.0 - (eta * eta) / 3.0 - (eta**4) / 15.0
    if abs(eta - 1.0) < 1.0e-12:
        return 0.5
    return 0.5 + ((1.0 - eta * eta) / (4.0 * eta)) * math.log(
        abs((1.0 + eta) / (1.0 - eta))
    )


def _probe_ueg_mode_ks(
    module,
    rho0: float,
    eps: float,
    mode: np.ndarray,
    grid: dict[str, Any],
) -> float:
    """Centered linear-response kernel K_s on an arbitrary zero-mean real mode m(r).

    Uses the exact linear-response identity
        K_s[m] = <v_s[rho0 + eps m] - v_s[rho0 - eps m], m> / (2 eps <m, m>),
    which reduces identically to (1/(eps V)) int (v_s^+ - v_s^-) cos(q.r) d^3r
    for non-Nyquist plane waves (<cos^2> = V/2) and remains exact for even-grid
    Nyquist checkerboard modes where m(r)^2 == 1 (<m, m> = V).
    """
    _, vs_plus, _, _ = call_3d_grid(module, rho0 + eps * mode, grid)
    _, vs_minus, _, _ = call_3d_grid(module, rho0 - eps * mode, grid)
    denom = 2.0 * eps * float(np.sum(mode * mode))
    return float(np.sum((vs_plus - vs_minus) * mode)) / denom


def check_ueg_lindhard_response(module) -> dict[str, Any]:
    """Static UEG linear-response kernel K_s(q) vs exact 3D Lindhard response.

    Extracts K_s^cand(q) at 10 wavevectors spanning eta = q/(2 k_F) in [0.1, 3.0]
    on a periodic cubic box at rho0 = 1.0 via centered potential perturbation:
        K_s^cand(q) = (1 / (eps V)) integral (v_s[rho0 + eps cos(q.r)]
                                            - v_s[rho0 - eps cos(q.r)]) cos(q.r) d^3r.
    Also runs a High-q / Grid-Nyquist Stability Check at h = 0.35 Bohr (rho0 = 1.0)
    on both an odd 11^3 periodic box (highest active axial & corner wavevectors)
    and an even 12^3 periodic box (exact axial & corner Nyquist checkerboard modes,
    where even-n spectral gradient operators zero k_Nyq while finite-volume kernels
    attain their maximum eigenvalue).

    Hard stability blockers:
      - FAIL (`ueg_lindhard_linearly_unstable`) if min_eta K_s^cand(eta) <= 0.
      - FAIL (`ueg_highq_nyquist_instability`) if min K_s^cand(q_hi) / K_TF <= 0.
    """
    rho0 = LINDHARD_RHO0
    eps = LINDHARD_EPS
    n = LINDHARD_GRID_N
    k_f = (3.0 * math.pi**2 * rho0) ** (1.0 / 3.0)
    ks_tf = (math.pi**2) / k_f

    etas_list: list[float] = []
    ks_cand_list: list[float] = []
    ks_exact_list: list[float] = []
    wavevectors: list[dict[str, Any]] = []

    for eta in LINDHARD_ETAS:
        q = 2.0 * k_f * eta
        L = 2.0 * math.pi / q
        grid = _grid((n, n, n), (L, L, L), periodic=True)
        h = grid["spacing"][0]
        V = L * L * L
        x = np.arange(n, dtype=float) * h
        cos_qr = np.broadcast_to(np.cos(q * x)[:, None, None], (n, n, n))
        _, vs_plus, _, _ = call_3d_grid(module, rho0 + eps * cos_qr, grid)
        _, vs_minus, _, _ = call_3d_grid(module, rho0 - eps * cos_qr, grid)
        ks_cand = (
            float(np.sum((vs_plus - vs_minus) * cos_qr) * grid["volume_element"])
            / (eps * V)
        )
        f_lind = _lindhard_F(eta)
        ks_exact = ks_tf / f_lind
        rel_err = abs(ks_cand - ks_exact) / max(abs(ks_exact), 1.0e-30)

        etas_list.append(float(eta))
        ks_cand_list.append(ks_cand)
        ks_exact_list.append(ks_exact)
        wavevectors.append(
            {
                "eta": float(eta),
                "q_Bohr_inv": float(q),
                "box_L_Bohr": float(L),
                "F_Lind": float(f_lind),
                "Ks_cand": float(ks_cand),
                "Ks_exact": float(ks_exact),
                "Ks_cand_over_TF": float(ks_cand / ks_tf),
                "Ks_exact_over_TF": float(ks_exact / ks_tf),
                "relative_error": float(rel_err),
            }
        )

    etas_arr = np.asarray(etas_list, dtype=float)
    cand_arr = np.asarray(ks_cand_list, dtype=float)
    exact_arr = np.asarray(ks_exact_list, dtype=float)
    scan_finite = bool(np.all(np.isfinite(cand_arr)))
    min_ks = float(np.min(cand_arr)) if scan_finite else float("nan")
    min_ks_over_tf = float(min_ks / ks_tf) if scan_finite else float("nan")

    def _regime_rel_l2(mask: np.ndarray) -> float | None:
        if not scan_finite or not np.any(mask):
            return None
        diff_norm = float(np.linalg.norm(cand_arr[mask] - exact_arr[mask]))
        ref_norm = float(np.linalg.norm(exact_arr[mask]))
        return diff_norm / max(ref_norm, 1.0e-30)

    rel_l2_all = _regime_rel_l2(np.ones(etas_arr.size, dtype=bool))
    rel_l2_low = _regime_rel_l2(etas_arr <= 0.5)
    rel_l2_cross = _regime_rel_l2((etas_arr >= 0.5) & (etas_arr <= 1.5))
    rel_l2_high = _regime_rel_l2(etas_arr > 1.5)

    if scan_finite:
        pt_rel = np.abs(cand_arr - exact_arr) / np.maximum(np.abs(exact_arr), 1.0e-30)
        pointwise_rms_rel = float(math.sqrt(float(np.mean(pt_rel * pt_rel))))
        le1_mask = etas_arr <= 1.0 + 1.0e-12
        max_rel_eta_le_1 = float(np.max(pt_rel[le1_mask])) if np.any(le1_mask) else None
    else:
        pointwise_rms_rel = None
        max_rel_eta_le_1 = None

    # High-q / Grid-Nyquist stability probes at representative solids_v3 spacing h = 0.35 Bohr.
    h_hi = LINDHARD_HIGHQ_SPACING
    n_odd = LINDHARD_HIGHQ_ODD_N
    L_odd = n_odd * h_hi
    grid_odd = _grid((n_odd, n_odd, n_odd), (L_odd, L_odd, L_odd), periodic=True)
    k_max_odd = ((n_odd - 1) // 2) * (2.0 * math.pi / L_odd)
    c_odd = np.arange(n_odd, dtype=float) * h_hi
    Xo, Yo, Zo = np.meshgrid(c_odd, c_odd, c_odd, indexing="ij")

    n_even = LINDHARD_HIGHQ_EVEN_N
    L_even = n_even * h_hi
    grid_even = _grid((n_even, n_even, n_even), (L_even, L_even, L_even), periodic=True)
    k_nyq_even = math.pi / h_hi
    idx_e = np.arange(n_even, dtype=int)
    Ie, Je, Ke = np.meshgrid(idx_e, idx_e, idx_e, indexing="ij")

    probe_specs = [
        (
            "odd11_axial",
            grid_odd,
            k_max_odd,
            np.cos(k_max_odd * Xo),
        ),
        (
            "odd11_corner",
            grid_odd,
            math.sqrt(3.0) * k_max_odd,
            np.cos(k_max_odd * (Xo + Yo + Zo)),
        ),
        (
            "even12_nyquist_axial",
            grid_even,
            k_nyq_even,
            np.where((Ie & 1) == 0, 1.0, -1.0),
        ),
        (
            "even12_nyquist_corner",
            grid_even,
            math.sqrt(3.0) * k_nyq_even,
            np.where(((Ie + Je + Ke) & 1) == 0, 1.0, -1.0),
        ),
    ]

    highq_probes: list[dict[str, Any]] = []
    highq_ratios: list[float] = []
    for pname, pgrid, q_mag, mode in probe_specs:
        ks_hi = _probe_ueg_mode_ks(module, rho0, eps, mode, pgrid)
        ratio_hi = ks_hi / ks_tf
        highq_ratios.append(ratio_hi)
        highq_probes.append(
            {
                "name": pname,
                "grid_shape": list(pgrid["shape"]),
                "spacing_Bohr": float(h_hi),
                "q_Bohr_inv": float(q_mag),
                "eta": float(q_mag / (2.0 * k_f)),
                "Ks_cand": float(ks_hi),
                "Ks_cand_over_TF": float(ratio_hi),
            }
        )

    highq_arr = np.asarray(highq_ratios, dtype=float)
    highq_finite = bool(np.all(np.isfinite(highq_arr)))
    min_highq_over_tf = float(np.min(highq_arr)) if highq_finite else float("nan")

    all_finite = bool(scan_finite and highq_finite)
    scan_stable = bool(scan_finite and min_ks > 0.0)
    highq_stable = bool(highq_finite and min_highq_over_tf > 0.0)
    stable = bool(all_finite and scan_stable and highq_stable)

    if stable:
        reason = None
    elif not all_finite:
        reason = "ueg_lindhard_nonfinite"
    elif not scan_stable:
        reason = "ueg_lindhard_linearly_unstable"
    else:
        reason = "ueg_highq_nyquist_instability"

    return {
        "status": "PASS" if stable else "FAIL",
        "reason": reason,
        "rho0": rho0,
        "k_F": float(k_f),
        "Ks_TF": float(ks_tf),
        "epsilon": eps,
        "grid_shape": [n, n, n],
        "n_wavevectors": len(LINDHARD_ETAS),
        "eta_range": [float(LINDHARD_ETAS[0]), float(LINDHARD_ETAS[-1])],
        "linearly_stable": stable,
        "min_Ks_cand": min_ks if scan_finite else None,
        "min_Ks_over_TF": min_ks_over_tf if scan_finite else None,
        "lindhard_rel_L2_error": rel_l2_all,
        "lindhard_pointwise_rms_rel_error": pointwise_rms_rel,
        "lindhard_max_rel_error_eta_le_1": max_rel_eta_le_1,
        "lindhard_low_q_rel_error": rel_l2_low,
        "lindhard_crossover_rel_error": rel_l2_cross,
        "lindhard_high_q_rel_error": rel_l2_high,
        "highq_nyquist_stable": highq_stable,
        "min_Ks_over_TF_highq_nyquist": min_highq_over_tf if highq_finite else None,
        "highq_nyquist_probes": highq_probes,
        "wavevectors": wavevectors,
    }


def _adversarial_eval(module, rho, grid, interior_margin=3):
    _, _, vp, v_tf_excess = call_3d_grid(module, rho, grid)
    # Exclude the outermost stencil layers from the reported sampled minima.
    margin = interior_margin
    if margin > 0:
        core_vp = vp[margin:-margin, margin:-margin, margin:-margin]
        core_ex = v_tf_excess[margin:-margin, margin:-margin, margin:-margin]
    else:
        core_vp = vp
        core_ex = v_tf_excess
    idx_vp = np.unravel_index(int(np.argmin(core_vp)), core_vp.shape)
    min_vp = float(core_vp[idx_vp])
    idx_ex = np.unravel_index(int(np.argmin(core_ex)), core_ex.shape)
    min_ex = float(core_ex[idx_ex])
    return (
        min_vp,
        tuple(int(v + margin) for v in idx_vp),
        min_ex,
        tuple(int(v + margin) for v in idx_ex),
    )


def _adversarial_case_record(
    name: str,
    formula: str,
    grid_shape: list[int],
    min_vp: float,
    idx_vp: tuple[int, ...],
    min_ex: float,
    idx_ex: tuple[int, ...],
) -> dict[str, Any]:
    return {
        "name": name,
        "formula": formula,
        "grid_shape": grid_shape,
        "finite_difference": "4th_order_central_nonperiodic",
        "inf_vP_sampled": min_vp,
        "abs_inf_vP": abs(min_vp),
        "log10_abs_inf_vP": math.log10(max(abs(min_vp), 1.0e-300)),
        "argmin_index": idx_vp,
        "argmin_index_vP": idx_vp,
        "at_min_nonnegative": bool(min_vp >= -TOL_POSITIVITY),
        "at_min_vP_nonnegative": bool(min_vp >= -TOL_POSITIVITY),
        "inf_vTF_excess_sampled": min_ex,
        "abs_inf_vTF_excess": abs(min_ex),
        "log10_abs_inf_vTF_excess": math.log10(max(abs(min_ex), 1.0e-300)),
        "argmin_index_vTF_excess": idx_ex,
        "at_min_vTF_excess_nonnegative": bool(min_ex >= -TOL_POSITIVITY),
    }


def check_adversarial_positivity(module, metadata: dict[str, Any]) -> dict[str, Any]:
    """Evaluate physical v_P and schema v_TF_excess infima on adversarial grids."""
    cases = []

    # 1. Exact Round-1 adversary in the x-direction, smooth 3D extension
    #    rho(x,y,z) = exp(x + 99*x^2/2 - x^4).  Positive curvature at origin
    #    drives v_vW << 0 (schema v_TF_excess negative for TF+a*vW).
    nx, ny, nz = 321, 5, 5
    Lx = 0.8
    grid_r1 = _grid((nx, ny, nz), (Lx, 0.4, 0.4), periodic=False)
    x = (np.arange(nx) - nx // 2) * grid_r1["spacing"][0]
    y = (np.arange(ny) - ny // 2) * grid_r1["spacing"][1]
    z = (np.arange(nz) - nz // 2) * grid_r1["spacing"][2]
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    phi = X + 0.5 * 99.0 * X * X - X**4
    rho_r1 = np.exp(phi)
    rho_r1 = np.broadcast_to(rho_r1, (nx, ny, nz)).copy()
    min_vp, idx_vp, min_ex, idx_ex = _adversarial_eval(
        module, rho_r1, grid_r1, interior_margin=2
    )
    cases.append(
        _adversarial_case_record(
            "round1_adversary",
            "rho(x,y,z)=exp(x+99*x^2/2-x^4), constant in y,z",
            [nx, ny, nz],
            min_vp,
            idx_vp,
            min_ex,
            idx_ex,
        )
    )

    # 2. Sharp-curvature localized density with positive curvature at origin.
    n = 33
    L = 7.0
    grid_sharp = _grid((n, n, n), (L, L, L), periodic=False)
    ax = (np.arange(n) - n // 2) * grid_sharp["spacing"][0]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    rho_sharp = np.exp(2.0 * r2 - 0.25 * r2 * r2)
    min_vp, idx_vp, min_ex, idx_ex = _adversarial_eval(module, rho_sharp, grid_sharp)
    cases.append(
        _adversarial_case_record(
            "sharp_curvature",
            "rho=exp(2*r^2 - 0.25*r^4)",
            [n, n, n],
            min_vp,
            idx_vp,
            min_ex,
            idx_ex,
        )
    )

    # 3. Heavy Gaussian tail: v_vW becomes negative once r > sqrt(3).
    n = 41
    h = 0.25
    L = n * h
    grid_tail = _grid((n, n, n), (L, L, L), periodic=False)
    ax = (np.arange(n) - n // 2) * h
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    rho_tail = np.exp(-r2)
    min_vp, idx_vp, min_ex, idx_ex = _adversarial_eval(module, rho_tail, grid_tail)
    cases.append(
        _adversarial_case_record(
            "heavy_tail",
            "rho=exp(-r^2)",
            [n, n, n],
            min_vp,
            idx_vp,
            min_ex,
            idx_ex,
        )
    )

    # 4. Narrow sharp Gaussian peak: v_vW(0) = 3/(4*sigma^2) = 18.75 >> v_TF(1),
    #    which drives physical v_P = v_s - v_vW negative for TF, TF+(1/9)vW, and
    #    smooth GEA2 GGAs (Round-3 Theorem D2a sharp-maximum obstruction).
    n = 33
    L = 1.0
    sigma = 0.20
    grid_peak = _grid((n, n, n), (L, L, L), periodic=False)
    ax = (np.arange(n) - n // 2) * grid_peak["spacing"][0]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    rho_peak = np.exp(-r2 / (2.0 * sigma * sigma))
    min_vp, idx_vp, min_ex, idx_ex = _adversarial_eval(module, rho_peak, grid_peak)
    cases.append(
        _adversarial_case_record(
            "sharp_peak",
            "rho=exp(-r^2/(2*0.20^2))",
            [n, n, n],
            min_vp,
            idx_vp,
            min_ex,
            idx_ex,
        )
    )

    global_min_vp = min(case["inf_vP_sampled"] for case in cases)
    global_min_ex = min(case["inf_vTF_excess_sampled"] for case in cases)
    claimed_vp = bool(metadata.get("claims_vP_nonnegative", False))
    claimed_ex = bool(metadata.get("claims_vTF_excess_nonnegative", False))
    violated_vp = global_min_vp < -TOL_POSITIVITY
    violated_ex = global_min_ex < -TOL_POSITIVITY
    vp_ok = (not claimed_vp) or (not violated_vp)
    ex_ok = (not claimed_ex) or (not violated_ex)
    passed = vp_ok and ex_ok
    if passed:
        reason = None
    elif not vp_ok:
        reason = "claimed_global_vP_nonnegative_but_inf_vP_negative"
    else:
        reason = "claimed_global_vTF_excess_nonnegative_but_inf_vTF_excess_negative"
    return {
        "status": "PASS" if passed else "FAIL",
        "reason": reason,
        "positivity_tolerance": TOL_POSITIVITY,
        "vP_definition": "physical_pauli: v_s - v_vW",
        "vTF_excess_definition": "schema_tf_excess: v_s - v_TF",
        "global_positivity_claimed": claimed_vp,
        "global_inf_vP_sampled": global_min_vp,
        "global_inf_vP_abs": abs(global_min_vp),
        "global_inf_vP_log10_abs": math.log10(max(abs(global_min_vp), 1.0e-300)),
        "violates_global_positivity": violated_vp,
        "global_vTF_excess_positivity_claimed": claimed_ex,
        "global_inf_vTF_excess_sampled": global_min_ex,
        "global_inf_vTF_excess_abs": abs(global_min_ex),
        "global_inf_vTF_excess_log10_abs": math.log10(max(abs(global_min_ex), 1.0e-300)),
        "violates_global_vTF_excess_positivity": violated_ex,
        "cases": cases,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--round", required=True)
    parser.add_argument("--result-json", required=True)
    args = parser.parse_args()
    out_path = Path(args.result_json)
    payload: dict[str, Any] = {
        "gate": "gate0",
        "title": "Exact Laws & Symbolic Checks",
        "candidate_path": str(Path(args.candidate).resolve()),
        "round": args.round,
        "checks": [],
        "status": "FAIL",
    }
    try:
        module, info = load_and_validate(args.candidate)
        payload["metadata"] = info["metadata"]
        payload["symbolic"] = info["symbolic"]
        runners = [
            ("coordinate_scaling", lambda: check_coordinate_scaling(module)),
            ("size_consistency", lambda: check_size_consistency(module)),
            ("functional_derivative", lambda: check_functional_derivative(module)),
            ("potential_decomposition", lambda: check_potential_decomposition(module)),
            ("ueg_thomas_fermi_limit", lambda: check_ueg_tf(module)),
            ("ueg_lindhard_response", lambda: check_ueg_lindhard_response(module)),
            (
                "adversarial_positivity",
                lambda: check_adversarial_positivity(module, info["metadata"]),
            ),
        ]
        failed = False
        for name, runner in runners:
            if failed:
                payload["checks"].append({"name": name, "status": "NOT_RUN"})
                continue
            try:
                result = runner()
            except Exception as exc:
                result = {
                    "status": "FAIL",
                    "reason": f"exception:{type(exc).__name__}",
                    "error": str(exc),
                    "traceback_tail": traceback.format_exc().splitlines()[-6:],
                }
            result["name"] = name
            payload["checks"].append(result)
            if result["status"] != "PASS":
                failed = True
                payload["status"] = "FAIL"
                payload["reason"] = result.get("reason") or f"{name}_failed"
                payload["failed_check"] = name
        if not failed:
            payload["status"] = "PASS"
            payload["reason"] = None
    except Exception as exc:
        payload["status"] = "FAIL"
        payload["reason"] = f"schema_or_import_error:{type(exc).__name__}"
        payload["error"] = str(exc)
        payload["traceback_tail"] = traceback.format_exc().splitlines()[-8:]
    _write_result(out_path, payload)
    return 0 if payload.get("status") == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
