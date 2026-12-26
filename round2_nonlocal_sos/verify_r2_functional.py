#!/usr/bin/env python3
"""Symbolic and numerical verification of the N-resolved TF Pauli functional.

Run from this member directory: python3 verify_r2_functional.py
Writes verification_r2.json and adversarial_r2.csv.
"""
from __future__ import annotations

import csv
import json
from math import exp, log, pi, sqrt

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

from ntf_r2 import (BRIDGE_K, CF, DELTA, coefficient,
                    coefficient_derivative)

results: dict[str, object] = {"functional": "T_vW + a(N) T_TF"}

# ---------------------------------------------------------------------------
# Exact algebra: coefficient bridge, scaling, homogeneous limit, and vW EL.
N = sp.symbols("N", positive=True)
lam, y = sp.symbols("lambda y", positive=True)
b = 1 - sp.pi * N**sp.Rational(-3, 2)
bp = sp.diff(b, N)
delta = sp.pi / 2**sp.Rational(3, 2) - 1
k = 3 * sp.pi / (4 * (sp.pi - 2 * sp.sqrt(2)))
a_bridge = b + delta * (3 - N)**k
ap_bridge = bp - delta * k * (3 - N)**(k - 1)
assert sp.simplify(sp.diff(a_bridge, N) - ap_bridge) == 0
assert sp.simplify(a_bridge.subs(N, 2)) == 0
assert sp.simplify(ap_bridge.subs(N, 2)) == 0
assert sp.simplify(a_bridge.subs(N, 3) - b.subs(N, 3)) == 0
assert sp.simplify(sp.limit(ap_bridge, N, 3, dir="-") - bp.subs(N, 3)) == 0
assert sp.limit(b, N, sp.oo) == 1
assert k > sp.Rational(9, 4)  # k-1 > 5/4, used in the monotonicity proof.
assert abs(float(k) - BRIDGE_K) < 1e-14
assert abs(float(delta) - DELTA) < 1e-15

# Uniform 1D scaling rho_lambda(x)=lambda rho(lambda x).
R = sp.Function("R")
r = R(y)
rl = lam * r
rl_x = lam**2 * sp.diff(r, y)
# The measure contributes lambda^-1; no numerical quadrature is needed here.
# Under dx=lambda^-1 dy, both vW and TF energy densities contribute lambda^3.
assert sp.simplify((rl_x**2 / rl) / lam**3 - sp.diff(r, y)**2 / r) == 0
assert sp.simplify(sp.powsimp(rl**3 / lam**3 - r**3, force=True)) == 0
# In dimension d, both energy densities acquire lambda^(d+2), measure lambda^-d.
d = sp.symbols("d", positive=True)
gamma = 1 + 2 / d
assert sp.simplify(d * gamma - d - 2) == 0

# Exact 1D von Weizsaecker Euler--Lagrange derivative.
x = sp.symbols("x", real=True)
r_x = sp.Function("rho")(x)
rx = sp.diff(r_x, x)
rxx = sp.diff(r_x, x, 2)
Lvw = rx**2 / (8 * r_x)
v_direct = sp.diff(Lvw, r_x) - sp.diff(sp.diff(Lvw, rx), x)
v_closed = rx**2 / (8 * r_x**2) - rxx / (4 * r_x)
assert sp.simplify(v_direct - v_closed) == 0
results["symbolic_checks"] = {
    "bridge_C1_and_a2_zero": True,
    "bridge_monotonicity_ingredient_k_gt_9/4": True,
    "uniform_scaling_degree": 2,
    "homogeneous_a_limit": 1,
    "vW_Euler_Lagrange": True,
    "full_Pauli_derivative": "a*pi^2*rho^2/8 + a_prime*T_TF",
}

# Dense numerical scan supplements (but does not replace) the analytical proof.
ns = np.r_[np.linspace(1e-5, 2.0, 1000, endpoint=False),
           np.linspace(2.0, 3.0, 2001), np.logspace(log(3.0), 5.0, 2000)]
av = np.array([coefficient(float(q)) for q in ns])
apv = np.array([coefficient_derivative(float(q)) for q in ns])
assert np.min(av) >= 0.0 and np.min(apv) >= -2e-14
results["coefficient_scan"] = {"count": len(ns), "min_a": float(np.min(av)),
                                "min_ap": float(np.min(apv))}

# ---------------------------------------------------------------------------
# Centered directional derivatives, including dN[rho]/dN chain rule.
# Periodic trapezoidal quadrature is dx*sum (not np.trapezoid on an open grid).
ngrid = 256
dx = 2 * pi / ngrid
xx = dx * np.arange(ngrid)
freq = np.fft.fftfreq(ngrid, d=1.0 / ngrid)


def fourier_d1(f):
    return np.real(np.fft.ifft(1j * freq * np.fft.fft(f)))


def fourier_d2(f):
    return np.real(np.fft.ifft(-freq**2 * np.fft.fft(f)))


def integral(f):
    return dx * np.sum(f)


def energy_periodic(rho):
    charge = integral(rho)
    tvw = integral(fourier_d1(rho)**2 / (8 * rho))
    ttf = CF * integral(rho**3)
    return tvw + coefficient(charge) * ttf


fd_rows = []
for scale in (0.3, 0.4, 0.8):
    rho = scale * (1 + 0.15 * np.cos(xx) + 0.07 * np.sin(2 * xx))
    eta = scale * (0.05 + 0.08 * np.cos(3 * xx) - 0.03 * np.sin(xx))
    charge = integral(rho)
    ttf = CF * integral(rho**3)
    v = (fourier_d1(rho)**2 / (8 * rho**2) - fourier_d2(rho) / (4 * rho)
         + coefficient(charge) * pi**2 * rho**2 / 8
         + coefficient_derivative(charge) * ttf)
    adjoint = integral(v * eta)
    eps = 0.003
    # Fourth-order centered difference: (-f(2e)+8f(e)-8f(-e)+f(-2e))/(12e).
    fd4 = (-energy_periodic(rho + 2 * eps * eta)
           + 8 * energy_periodic(rho + eps * eta)
           - 8 * energy_periodic(rho - eps * eta)
           + energy_periodic(rho - 2 * eps * eta)) / (12 * eps)
    rel = abs(fd4 / adjoint - 1)
    assert rel < 1e-10
    fd_rows.append({"N": charge, "a": coefficient(charge),
                    "a_prime": coefficient_derivative(charge),
                    "adjoint": adjoint, "centered_FD4": fd4,
                    "relative_error": rel, "epsilon": eps})
results["directional_derivatives"] = fd_rows

# ---------------------------------------------------------------------------
# Adversarial density, evaluated without overflowing rho^3.
def qadv(t):
    return t + 49.5 * t * t - t**4


def qadv_p(t):
    return 1 + 99 * t - 4 * t**3


critical = [brentq(qadv_p, -6, -1), brentq(qadv_p, -0.1, 0.1),
            brentq(qadv_p, 1, 6)]
xmax = max(critical, key=qadv)
qmax = qadv(xmax)
I1 = quad(lambda t: exp(qadv(t) - qmax), -8, 8, points=critical,
          epsabs=1e-12, epsrel=1e-12, limit=1000)[0]
I3 = quad(lambda t: exp(3 * (qadv(t) - qmax)), -8, 8, points=critical,
          epsabs=1e-12, epsrel=1e-12, limit=1000)[0]
log_Nadv = qmax + log(I1)
log_TTFadv = log(CF) + 3 * qmax + log(I3)
log_chain_adv = log(1.5 * pi) - 2.5 * log_Nadv + log_TTFadv
# a(Nadv) differs from 1 by far below double precision; the chain term is positive.
adv = {
    "density": "exp(x+99*x^2/2-x^4)",
    "x_of_largest_peak": xmax,
    "log_N": log_Nadv,
    "log10_N": log_Nadv / log(10),
    "log_TTF": log_TTFadv,
    "log10_TTF": log_TTFadv / log(10),
    "sector_vP_at_0": pi**2 / 8.0,
    "full_vP_at_0_log10": log_chain_adv / log(10),
    "full_vP_infimum_log10": log_chain_adv / log(10),
    "global_minimum_is_nonnegative": True,
}
assert np.isfinite(log_chain_adv)
results["round1_adversarial"] = adv

# A second, sharp-maximum example, normalized to N=4 and N=6.
sharp_rows = []
for charge in (4, 6):
    g = lambda t: exp(-49.5 * t * t - t**4)
    Z = quad(g, -1.0, 1.0, epsabs=1e-13, epsrel=1e-13)[0]
    amp = charge / Z
    ttf = CF * amp**3 * quad(lambda t: g(t)**3, -1.0, 1.0,
                             epsabs=1e-12, epsrel=1e-12)[0]
    local0 = coefficient(charge) * pi**2 * amp**2 / 8
    chain = coefficient_derivative(charge) * ttf
    row = {"density": "A*exp(-99*x^2/2-x^4), A chosen by N", "N": charge,
           "A": amp, "sector_vP_at_0": local0,
           "full_vP_at_0": local0 + chain,
           "full_vP_infimum": chain, "nonnegative": local0 >= 0 and chain >= 0}
    assert row["nonnegative"]
    sharp_rows.append(row)
results["sharp_maximum_checks"] = sharp_rows

with open("verification_r2.json", "w") as f:
    json.dump(results, f, indent=2, sort_keys=True)
with open("adversarial_r2.csv", "w", newline="") as f:
    fields = ["density", "N", "A", "sector_vP_at_0", "full_vP_at_0",
              "full_vP_infimum", "nonnegative"]
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for row in sharp_rows:
        writer.writerow(row)
    writer.writerow({"density": adv["density"], "N": "exp(%.12f)" % log_Nadv,
                     "A": "1", "sector_vP_at_0": adv["sector_vP_at_0"],
                     "full_vP_at_0": "10^(%.12f)" % adv["full_vP_at_0_log10"],
                     "full_vP_infimum": "10^(%.12f)" % adv["full_vP_infimum_log10"],
                     "nonnegative": True})

print("ALL NTF SYMBOLIC AND NUMERICAL CHECKS PASSED")
print("bridge delta = %.15g, k = %.15g" % (DELTA, BRIDGE_K))
for row in fd_rows:
    print("directional derivative: N=%.12f, relative error=%.3e" %
          (row["N"], row["relative_error"]))
print("rho_adv: log10(N)=%.12f, log10(T_TF)=%.12f" %
      (adv["log10_N"], adv["log10_TTF"]))
print("rho_adv: full v_P infimum = 10^(%.12f) > 0" %
      adv["full_vP_infimum_log10"])
for row in sharp_rows:
    print("sharp N=%d: full v_P(0)=%.12g, infimum=%.12g" %
          (row["N"], row["full_vP_at_0"], row["full_vP_infimum"]))
