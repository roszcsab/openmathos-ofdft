#!/usr/bin/env python3
"""Shared numerical routines for the Round-2 N-resolved TF (NTF) functional.

T_s[rho] = T_vW[rho] + a(N[rho]) T_TF[rho],  N[rho] = integral rho.
All quantities use atomic units in one dimension and spin degeneracy two.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import factorial, pi, sqrt

import numpy as np
from scipy.integrate import simpson
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import spsolve

CF = pi**2 / 24.0
DELTA = pi / 2.0**1.5 - 1.0
BRIDGE_K = 3.0 * pi / (4.0 * (pi - 2.0 * sqrt(2.0)))


def coefficient(N: float) -> float:
    """Monotone C^1 shell coefficient, defined for every N>0."""
    if N <= 2.0:
        return 0.0
    b = 1.0 - pi / N**1.5
    if N < 3.0:
        return b + DELTA * (3.0 - N) ** BRIDGE_K
    return b


def coefficient_derivative(N: float) -> float:
    """Exact da/dN, including both ends of the C^1 bridge."""
    if N <= 2.0:
        return 0.0
    bp = 1.5 * pi / N**2.5
    if N < 3.0:
        return bp - DELTA * BRIDGE_K * (3.0 - N) ** (BRIDGE_K - 1.0)
    return bp


def ho_density(N: int, x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact HO density and its first two analytical derivatives.

    rho_N = 2 sum_{n=0}^{N/2-1} |psi_n|^2, V=x^2/2.
    """
    if N < 2 or N % 2:
        raise ValueError("N must be a positive even integer")
    x = np.asarray(x, dtype=float)
    H = [np.ones_like(x), 2.0 * x]
    for n in range(1, N // 2):
        H.append(2.0 * x * H[n] - 2.0 * n * H[n - 1])
    rho = np.zeros_like(x)
    rho_x = np.zeros_like(x)
    rho_xx = np.zeros_like(x)
    envelope = np.exp(-0.5 * x * x)
    for n in range(N // 2):
        norm = pi**-0.25 / sqrt(2.0**n * factorial(n))
        psi = norm * envelope * H[n]
        Hp = 2.0 * n * H[n - 1] if n else np.zeros_like(x)
        psi_x = norm * envelope * (Hp - x * H[n])
        # The stationary Schroedinger equation avoids a second Hermite derivative.
        psi_xx = (x * x - (2.0 * n + 1.0)) * psi
        rho += 2.0 * psi * psi
        rho_x += 4.0 * psi * psi_x
        rho_xx += 4.0 * (psi_x * psi_x + psi * psi_xx)
    return rho, rho_x, rho_xx


def vw_potential(rho: np.ndarray, rho_x: np.ndarray, rho_xx: np.ndarray) -> np.ndarray:
    return rho_x**2 / (8.0 * rho**2) - rho_xx / (4.0 * rho)


def static_ntf(N: int) -> dict[str, float]:
    """Static NTF data using the same quadrature conventions as Round 1."""
    x = np.linspace(-14.0, 14.0, 5601)  # h=0.005
    rho, rho_x, _ = ho_density(N, x)
    tvw = simpson(rho_x**2 / (8.0 * rho), x=x)
    ttf = CF * simpson(rho**3, x=x)
    a = coefficient(float(N))
    ap = coefficient_derivative(float(N))
    ts = tvw + a * ttf
    chain = ap * ttf

    xr = np.linspace(-6.0, 6.0, 6001)  # h=0.002
    rr, rrx, rrxx = ho_density(N, xr)
    mu = (N - 1.0) / 2.0
    vp_sector = a * pi**2 * rr**2 / 8.0
    residual_sector = vw_potential(rr, rrx, rrxx) + vp_sector + xr**2 / 2.0 - mu
    residual_full = residual_sector + chain

    xt = np.linspace(-4.0, 4.0, 4001)  # h=0.002
    rt, rtx, _ = ho_density(N, xt)
    vp_t = a * pi**2 * rt**2 / 8.0
    vp_t_x = a * pi**2 * rt * rtx / 4.0
    vp_domain = a * pi**2 * rho**2 / 8.0

    exact = N**2 / 8.0
    return {
        "N": N,
        "a": a,
        "ap": ap,
        "T_vW": tvw,
        "T_TF": ttf,
        "T_static": ts,
        "abs_T_error": abs(ts - exact),
        "chain_constant": chain,
        "residual_sector_L2": sqrt(float(simpson(residual_sector**2, x=xr))),
        "residual_full_L2": sqrt(float(simpson(residual_full**2, x=xr))),
        "min_vP_sector_domain": float(np.min(vp_domain)),
        "min_vP_full_domain": float(np.min(vp_domain + chain)),
        "min_vP_full_core": float(np.min(vp_t + chain)),
        "TV_vP_core": simpson(np.abs(vp_t_x), x=xt),
    }


@dataclass
class SCFResult:
    N: int
    x: np.ndarray
    u: np.ndarray
    rho: np.ndarray
    mu_sector: float
    kinetic: float
    tf: float
    external: float
    total: float
    iterations: int
    history: list[dict[str, float]]


def scf_newton(N: int, *, L: float = 12.0, h: float = 0.005,
               sigma: float = 1.5, tol: float = 1.0e-10,
               maxiter: int = 30) -> SCFResult:
    """Full-step projected Newton--KKT solve; no line search or damping.

    rho=u^2.  The amplitude Euler equation is
      -u''/2 + V u + a*pi^2*u^5/8 - mu*u = 0.
    After every full KKT step u is rescaled to enforce integral u^2=N.
    """
    x = np.arange(-L + h, L, h)
    m = len(x)
    V = x * x / 2.0
    z = (pi * sigma * sigma) ** -0.25 * np.exp(-x * x / (2.0 * sigma * sigma))
    u = sqrt(N) * z / sqrt(h * float(z @ z))
    a = coefficient(float(N))

    # D=-d^2/dx^2 with Dirichlet boundaries; K=-1/2 d^2/dx^2.
    D = diags([-np.ones(m - 1) / h**2,
               2.0 * np.ones(m) / h**2,
               -np.ones(m - 1) / h**2], [-1, 0, 1], format="csr")
    K = 0.5 * D

    def energies(q: np.ndarray) -> tuple[float, float, float, float]:
        kinetic = h * float(q @ (K @ q))
        tf = a * CF * h * float(np.sum(q**6))
        external = h * float(np.sum(V * q * q))
        return kinetic, tf, external, kinetic + tf + external

    kinetic, tf, external, total = energies(u)
    mu = (kinetic + external + 3.0 * tf) / N
    history: list[dict[str, float]] = []
    for iteration in range(maxiter + 1):
        F = K @ u + V * u + 3.0 * a * CF * u**5 - mu * u
        norm_error = h * float(u @ u) - N
        res_l2 = sqrt(h * float(F @ F))
        history.append({
            "iteration": iteration,
            "gradient_L2": res_l2,
            "gradient_inf": float(np.max(np.abs(F))),
            "kinetic_vW": kinetic,
            "TF_Pauli": tf,
            "T_s": kinetic + tf,
            "external": external,
            "total_energy": total,
            "mu_sector": mu,
            "normalization_error": norm_error,
            "min_amplitude": float(np.min(u)),
            "min_density": float(np.min(u * u)),
            "step_size": 1.0,
        })
        if res_l2 < tol and abs(norm_error) < tol:
            break
        if iteration == maxiter:
            raise RuntimeError(f"SCF did not converge in {maxiter} iterations")
        A = K + diags(V + 15.0 * a * CF * u**4 - mu, format="csr")
        J = bmat([[A, csr_matrix(-u[:, None])],
                  [csr_matrix(2.0 * h * u[None, :]), csr_matrix((1, 1))]],
                 format="csr")
        delta = spsolve(J, -np.r_[F, norm_error])
        # Complete Newton step (no step-length reduction), followed only by
        # normalization onto the constraint manifold.
        u = u + delta[:-1]
        norm = h * float(u @ u)
        if not np.isfinite(norm) or norm <= 0.0:
            raise RuntimeError("non-finite amplitude in Newton SCF")
        u *= sqrt(N / norm)
        kinetic, tf, external, total = energies(u)
        mu = (kinetic + external + 3.0 * tf) / N

    return SCFResult(N, x, u, u * u, mu, kinetic, tf, external, total,
                     len(history) - 1, history)


def scf_metrics(result: SCFResult) -> dict[str, float]:
    N = result.N
    exact_rho, _, _ = ho_density(N, result.x)
    h = result.x[1] - result.x[0]
    density_l2 = sqrt(h * float(np.sum((result.rho - exact_rho) ** 2)))
    exact_t = N**2 / 8.0
    exact_e = N**2 / 4.0
    energies = np.array([q["total_energy"] for q in result.history])
    residuals = np.array([q["gradient_L2"] for q in result.history])
    a = coefficient(float(N))
    bare_ttf = result.tf / a if a > 0.0 else 0.0
    chain = coefficient_derivative(float(N)) * bare_ttf
    return {
        "N": N,
        "iterations": result.iterations,
        "final_gradient_L2": result.history[-1]["gradient_L2"],
        "final_gradient_inf": result.history[-1]["gradient_inf"],
        "normalization_error": result.history[-1]["normalization_error"],
        "min_density": float(np.min(result.rho)),
        "T_scf": result.kinetic + result.tf,
        "abs_T_error": abs(result.kinetic + result.tf - exact_t),
        "total_energy": result.total,
        "abs_total_energy_error": abs(result.total - exact_e),
        "density_L2": density_l2,
        "mu_sector": result.mu_sector,
        "mu_full": result.mu_sector + chain,
        "chain_constant": chain,
        "max_energy_increase": float(max(0.0, np.max(np.diff(energies), initial=0.0))),
        "max_residual_increase": float(max(0.0, np.max(np.diff(residuals), initial=0.0))),
    }


def tf_scf_density(N: int, x: np.ndarray) -> np.ndarray:
    """Closed-form self-consistent plain-TF density for the 1D HO."""
    return (2.0 / pi) * np.sqrt(np.maximum(0.0, N - x * x))
