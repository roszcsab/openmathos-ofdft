#!/usr/bin/env python3
"""Reproduce Worker-3 exact constants and analytic FV-response diagnostics."""
import json
from pathlib import Path

import numpy as np

ETAS = np.array([0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0])
CF = (3.0 * np.pi**2) ** (2.0 / 3.0)
FAC12 = 144.0 * np.sin(np.pi / 12.0) ** 2 / np.pi**2


def flind(eta):
    if abs(eta - 1.0) < 1.0e-14:
        return 0.5
    return 0.5 + (1.0 - eta * eta) / (4.0 * eta) * np.log(abs((1.0 + eta) / (1.0 - eta)))


def metrics(a, c, c0=0.25, q=0.0):
    exact = np.array([1.0 / flind(e) for e in ETAS])
    r = 1.0 / (1.0 + a[:, None] * FAC12 * ETAS[None, :] ** 2)
    K = c0 + np.sum(c[:, None] * r * r, axis=0)
    ks = 3.0 * ETAS**2 - 0.25 + 1.25 * K + 0.625 * q * (K - 1.0) ** 2
    rel = (ks - exact) / exact
    even = []
    for axes in (1, 3):
        rr = 1.0 / (1.0 + a * axes / (CF * 0.35**2))
        kk = c0 + np.sum(c * rr * rr)
        even.append(-0.25 + 1.25 * kk + 0.625 * q * (kk - 1.0) ** 2)
    return {
        "pointwise_rms_rel_error": float(np.sqrt(np.mean(rel**2))),
        "max_rel_error_eta_le_1": float(np.max(np.abs(rel[:5]))),
        "rel_L2_error": float(np.linalg.norm(ks - exact) / np.linalg.norm(exact)),
        "even_fv_axial_corner": even,
        "Ks_over_TF": ks.tolist(),
        "K": K.tolist(),
    }


a = np.array([8.0 * (8.0 + np.sqrt(31.0)) / 45.0, 16.0 * (4.0 + np.sqrt(31.0)) / 45.0])
c = np.array([1.5, -0.75])
alpha = 0.4684250792811792481463827339188329
cubic_c = np.array([
    -10.76463650262626035244733887501465,
    19.22500503862905200154416583557139,
    -7.710368536002791649096826960556732,
])

# The signed cubic uses powers R,R^2,R^3; evaluate it separately.
def cubic_metrics():
    exact = np.array([1.0 / flind(e) for e in ETAS])
    r = 1.0 / (1.0 + alpha * FAC12 * ETAS**2)
    K = 0.25 + cubic_c[0] * r + cubic_c[1] * r**2 + cubic_c[2] * r**3
    ks = 3.0 * ETAS**2 - 0.25 + 1.25 * K
    rel = (ks - exact) / exact
    even = []
    for axes in (1, 3):
        rr = 1.0 / (1.0 + alpha * axes / (CF * 0.35**2))
        kk = 0.25 + cubic_c[0] * rr + cubic_c[1] * rr**2 + cubic_c[2] * rr**3
        even.append(-0.25 + 1.25 * kk)
    return {
        "alpha": alpha,
        "C1_C2_C3": cubic_c.tolist(),
        "pointwise_rms_rel_error": float(np.sqrt(np.mean(rel**2))),
        "max_rel_error_eta_le_1": float(np.max(np.abs(rel[:5]))),
        "even_fv_axial_corner": even,
        "ueg_sum": float(0.25 + cubic_c.sum()),
        "GEA2_moment": float(np.dot(cubic_c, [1, 2, 3]) - 32.0 / (15.0 * alpha)),
        "GEA4_moment": float(np.dot(cubic_c, [2, 6, 12]) - 64.0 / (225.0 * alpha**2)),
        "continuum_K_at_eta1": -0.6,
    }

out = {
    "PSD_obstruction": {
        "exact_K_at_eta1": -0.6,
        "formula": "Ks/KTF=3 eta^2-1/4+(5/4)K+(5q/8)(K-1)^2",
        "PSD_c0_floor_at_eta1": 3.0 - 0.25 + 1.25 * 0.25,
        "PSD_c0_floor_relative_error": (3.0 - 0.25 + 1.25 * 0.25) / 2.0 - 1.0,
        "exact_crossover_max_q": 5.0 / 16.0,
    },
    "positive_floor16": {
        "a1_a2": a.tolist(),
        "C0_C1_C2": [0.25, 1.5, -0.75],
        "GEA2_moment": float(np.dot(c, a)),
        "GEA2_target": 16.0 / 15.0,
        "GEA4_moment": float(np.dot(c, a * a)),
        "GEA4_target": 32.0 / 675.0,
        "q0": metrics(a, c, q=0.0),
        "qhalf": metrics(a, c, q=0.5),
    },
    "withdrawn_signed_cubic_analytic_only": cubic_metrics(),
    "envelopes": {
        "floor35": "Phi=3/5+z^4-(3/5)z^5; Phi'=z^3(4-3z); Phi-z=(1-z)^3(3z^2+4z+3)/5",
        "qhalf": "Phi=1/2+(5/4)z^3-z^4+(1/4)z^5; Phi''(1)=1/2; UEG Hessian determinant 2q-1=0",
    },
}
Path(__file__).with_name("response_analysis.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
