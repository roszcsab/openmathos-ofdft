#!/usr/bin/env python3
"""Train-only numerical diagnosis of the Round-3 m4 radial functional."""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = next(p for p in Path(__file__).resolve().parents
            if (p / "verifier" / "operators.py").is_file())
sys.path.insert(0, str(ROOT / "verifier"))
import gate1_radial_atoms as gate1  # noqa: E402


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def internals(m, r, rho):
    W, dt = m._radial_weights(r)
    D = m._deriv_matrix(r.size) / dt
    rho_reg = rho + m.EPS_RAD
    psi = np.sqrt(rho_reg)
    psi_t = D @ psi
    tau_vw = 0.5 * (psi_t / r) ** 2
    tau_tf = m.TF_C3 * rho_reg ** (5.0 / 3.0)
    K = m._radial_kernel(r)
    den = m._radial_den(K, W)
    a_s = m._smooth_radial(tau_vw, W, K, den)
    b_s = m._smooth_radial(tau_tf, W, K, den)
    B = b_s + m.EPS_DEN
    eta = np.maximum(a_s, 0.0) / B
    g, gp = m._gate_and_deriv(eta)
    Avec = W * tau_tf * gp / (B * den)
    cvw = 1.0 + K @ Avec
    ctf = g - K @ (Avec * eta)
    return {"W": W, "rho_reg": rho_reg, "tau_vw": tau_vw, "tau_tf": tau_tf,
            "eta": eta, "g": g, "gp": gp, "cvw": cvw, "ctf": ctf}


def field_stats(r, x, prefix):
    i_min = int(np.argmin(x))
    i_max = int(np.argmax(x))
    return {prefix + "_min": float(x[i_min]), prefix + "_min_r": float(r[i_min]),
            prefix + "_max": float(x[i_max]), prefix + "_max_r": float(r[i_max])}


def shell_peaks(r, rho):
    n = 4.0 * np.pi * r * r * rho
    ids, _ = find_peaks(n)
    return [{"r": float(r[i]), "n": float(n[i])} for i in ids]


def main():
    m = load_module(ROOT / "round3_size_consistent_3d/candidates/m4_frac_smooth.py", "m4diag")
    loader = gate1._load_reference_loader("train")
    output = {}
    for sym, Z, N in gate1.TRAIN_SYSTEMS:
        solved = gate1.solve_atom(m, Z, N)
        r, rho, W = solved["r"], solved["rho"], solved["W"]
        ref = loader.load_radial(sym)
        rr, rhoref = ref["r"], ref["rho_radial"]
        q = internals(m, r, rho)
        KH = W[None, :] / np.maximum(r[:, None], r[None, :])
        ts, vs, vp = m.eval_1d_radial(r, rho)
        v_h = KH @ rho
        cx = (3.0 / np.pi) ** (1.0 / 3.0)
        vtot = vs - Z / r + v_h - cx * np.maximum(rho, 0.0) ** (1.0 / 3.0)
        mu = float(np.sum(W * rho * vtot) / N)
        residual = vtot - mu
        active = rho > 1.0e-6 * np.max(rho)
        active_ids = np.flatnonzero(active)
        worst = active_ids[np.argsort(np.abs(residual[active]))[-5:][::-1]]
        qs = internals(m, rr, rhoref)
        entry = {
            "scf": solved["metrics"],
            "shell_peaks_scf": shell_peaks(r, rho),
            "shell_peaks_reference": shell_peaks(rr, rhoref),
            "floor_active_points": int(np.count_nonzero(rho < m.EPS_RAD)),
            "max_abs_gp": float(np.max(np.abs(q["gp"]))),
            "negative_cvw_points": int(np.count_nonzero(q["cvw"] < 0.0)),
            "negative_ctf_points": int(np.count_nonzero(q["ctf"] < 0.0)),
            "worst_active_residuals": [
                {"r": float(r[i]), "rho": float(rho[i]), "residual": float(residual[i]),
                 "eta": float(q["eta"][i]), "g": float(q["g"][i]),
                 "cvw": float(q["cvw"][i]), "vP": float(vp[i])} for i in worst
            ],
            "scf_fields": {},
            "reference_fields": {},
        }
        for prefix, key in [("eta", "eta"), ("g", "g"), ("cvw", "cvw"),
                            ("ctf", "ctf"), ("vP", None)]:
            arr = vp if key is None else q[key]
            entry["scf_fields"].update(field_stats(r, arr, prefix))
        for prefix, key in [("eta", "eta"), ("g", "g"), ("cvw", "cvw"), ("ctf", "ctf")]:
            entry["reference_fields"].update(field_stats(rr, qs[key], prefix))
        output[sym] = entry
        print(sym, json.dumps(entry, indent=2))
    Path(__file__).with_name("m4_train_diagnosis.json").write_text(
        json.dumps(output, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
