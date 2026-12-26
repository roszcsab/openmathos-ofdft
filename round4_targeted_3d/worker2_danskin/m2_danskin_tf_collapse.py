"""Unique Gate-0 witness after localized-Danskin/schema-positivity collapse.

Theorem (see m2_derivation.md): if Q=T_s-T_TF has a nonnegative Gateaux
derivative on the positive density cone and Q vanishes on every uniform
periodic density, then Q vanishes on every strictly positive periodic density.
Consequently an honest global claims_vP_nonnegative=True witness cannot retain
any non-TF Danskin or screening correction. This module evaluates that unique
collapsed witness, T_s=T_TF and v_P=0; it is not offered as a Gate-1/2 accuracy
improvement.
"""
from __future__ import annotations

import numpy as np
import sympy as sp

from verifier.operators import grid3d_integrate, radial_integrate
from verifier.schema import TF_C3, TF_V_PREFACTOR


METADATA = {
    "name": "m2_danskin_tf_collapse",
    "empirical_parameters": [],
    "locality": "local",
    "claims_vP_nonnegative": True,
    "is_baseline_control": False,
    "role": "unique_witness_under_exact_UEG_and_global_schema_vP_positivity",
    "danskin_status": "all_nonzero_screening_corrections_pinned_to_zero",
}


def sympy_expression():
    rho = sp.Symbol("rho", nonnegative=True)
    volume = sp.Symbol("Omega_3", positive=True)
    return sp.Symbol("C_TF", positive=True) * sp.Function("Integral")(
        rho ** sp.Rational(5, 3), volume
    )


def _potentials(rho: np.ndarray):
    positive = np.maximum(np.asarray(rho, dtype=float), 0.0)
    v_s = TF_V_PREFACTOR * positive ** (2.0 / 3.0)
    return positive, v_s, np.zeros_like(positive)


def eval_1d_radial(r, rho):
    rho_arr = np.asarray(rho, dtype=float)
    positive, v_s, v_p = _potentials(rho_arr)
    t_s = radial_integrate(TF_C3 * positive ** (5.0 / 3.0), r)
    return float(t_s), v_s, v_p


def eval_3d_grid(rho, grid):
    positive, v_s, v_p = _potentials(rho)
    t_s = grid3d_integrate(TF_C3 * positive ** (5.0 / 3.0), grid)
    return float(t_s), v_s, v_p
