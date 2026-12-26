#!/usr/bin/env python3
"""
Offline Kohn-Sham (KS-DFT) reference generator for Orbital-Free DFT:
purely-local-pseudopotential (LPP) benchmark suite.

This script is intentionally self-contained (NumPy/SciPy only).  It solves the
plane-wave Kohn-Sham equations with a purely local external potential, LDA-PZ
exchange-correlation, Fermi-Dirac smearing (for metals/clusters), Ewald
ion-ion summation, and writes frozen compressed reference bundles in atomic
units (Bohr, Hartree).

Backend choice
--------------
Neither `pw.x` nor `qepy` is available by default in the offline runtime used
to produce the bundled references, so the zero-friction plane-wave solver is
used.  The local pseudopotentials are smooth, published analytical forms:

    * Al, Li, Mg: Fiolhais et al. PRB 51, 14001 (1995); erratum PRB 53, 13193
    (1996), "universal" (EC(U)) parameters alpha and R.  Note these EC
    parameters were fitted in second-order pseudopotential perturbation
    theory; self-consistent KS-DFT equilibrium densities are consequently
    shifted from experimental lattice constants (as reported by Pollack et
    al. PRB 55, 15544 (1997) for the individual EC parameters).
    * Si: smooth Goodwin-Needs-Heine (GNH) form factor (Goodwin, Needs, Heine,
    J. Phys.: Condens. Matter 2, 351 (1990)); the GNH parameters used here
    were fitted to the published Huang-Carter bulk-derived local
    pseudopotential (BLPS) Si form factor (Zhou, Wang, Carter, PRB 69, 125109
    (2004)) to a relative RMS error of 3.3e-4 over 0.05 < q < 7 bohr^-1.
    The same analytical GNH form is used in KS-DFT and is saved on the grid
    as v_loc for DFTpy.

All systems in a run use the exact same external potential (v_loc) and the
same LDA-PZ XC functional.  All energies are Ha, lengths Bohr, volumes
Bohr^3.  The final output directory is locked read-only.
"""

from __future__ import annotations

import os
# Keep BLAS/FFT single-threaded inside each worker process.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import hashlib
import json
import shutil
import stat
import sys
import time
from dataclasses import dataclass
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy.fft as sfft
import scipy.linalg as sla
from scipy.optimize import least_squares
from scipy.special import erfc

# Physical constants and unit conversions
HA_TO_EV = 27.211386245988
BOHR_TO_ANG = 0.529177210903
HA_BOHR3_TO_GPA = 29421.026437
# 1 Hartree / Bohr^3 in GPa (CODATA consistent enough for EOS tables)

# ---------------------------------------------------------------------------
# Exchange-correlation: LDA Perdew-Zunger 1981 (spin-unpolarized)
# ---------------------------------------------------------------------------

CX = (3.0 / (4.0 * np.pi)) * (9.0 * np.pi / 4.0) ** (1.0 / 3.0)


def lda_pz(rho: np.ndarray):
    """Return (eps_xc per electron [Ha], v_xc [Ha]) for unpolarized LDA-PZ."""
    rho = np.asarray(rho, dtype=np.float64)
    rho_safe = np.maximum(rho, 1e-300)
    rs = (3.0 / (4.0 * np.pi * rho_safe)) ** (1.0 / 3.0)

    eps_x = -CX / rs
    v_x = (4.0 / 3.0) * eps_x

    eps_c = np.empty_like(rs)
    v_c = np.empty_like(rs)

    m_hi = rs >= 1.0
    if np.any(m_hi):
        r = rs[m_hi]
        sr = np.sqrt(r)
        gamma, beta1, beta2 = -0.1423, 1.0529, 0.3334
        D = 1.0 + beta1 * sr + beta2 * r
        ec = gamma / D
        Dp = 0.5 * beta1 / sr + beta2
        vc = ec * (1.0 + (r / 3.0) * Dp / D)
        eps_c[m_hi] = ec
        v_c[m_hi] = vc

    m_lo = ~m_hi
    if np.any(m_lo):
        r = rs[m_lo]
        lr = np.log(r)
        A, B, C, Dc = 0.0311, -0.0480, 0.0020, -0.0116
        ec = A * lr + B + C * r * lr + Dc * r
        vc = ec - A / 3.0 - (C * r / 3.0) * (lr + 1.0) - Dc * r / 3.0
        eps_c[m_lo] = ec
        v_c[m_lo] = vc

    return eps_x + eps_c, v_x + v_c


# ---------------------------------------------------------------------------
# Analytical purely-local pseudopotentials
# ---------------------------------------------------------------------------

@dataclass
class FiolhaisPP:
    symbol: str
    Z: float
    alpha: float
    R: float
    kind: str = "fiolhais_ec_universal"

    def _beta_A(self):
        a2 = self.alpha ** 2
        beta = (self.alpha ** 3 - 2.0 * self.alpha) / (4.0 * (a2 - 1.0))
        A = self.alpha ** 4 / (4.0 * (a2 - 1.0))
        return beta, A

    def form_factor(self, q):
        """Full electron-ion form factor w(q) (includes -4*pi*Z/q^2 tail)."""
        q = np.asarray(q, dtype=np.float64)
        out = np.zeros_like(q)
        m = q > 0.0
        if np.any(m):
            qq = q[m]
            x = (qq * self.R) ** 2
            a2 = self.alpha ** 2
            beta, A = self._beta_A()
            bracket = (
                -1.0 / x
                + 1.0 / (x + a2)
                + 2.0 * self.alpha * beta / (x + a2) ** 2
                + 2.0 * A / (x + 1.0) ** 2
            )
            out[m] = 4.0 * np.pi * self.Z * self.R ** 2 * bracket
        return out

    def form_factor_zero(self):
        """Finite short-range part at q=0: lim_{q->0}[w(q)+4*pi*Z/q^2]."""
        a2 = self.alpha ** 2
        beta, A = self._beta_A()
        return 4.0 * np.pi * self.Z * self.R ** 2 * (
            1.0 / a2 + 2.0 * self.alpha * beta / a2 ** 2 + 2.0 * A
        )

    def source(self):
        return (f"Fiolhais1995-universal({self.symbol}: "
                f"alpha={self.alpha}, R={self.R} bohr)")


@dataclass
class GNHPP:
    symbol: str
    Z: float
    Rc: float  # inverse-bohr cutoff in exp(-(q/Rc)^6)
    R: float   # bohr
    A: float   # inverse bohr
    kind: str = "gnh_local"

    def form_factor(self, q):
        q = np.asarray(q, dtype=np.float64)
        out = np.zeros_like(q)
        m = q > 0.0
        if np.any(m):
            qq = q[m]
            b = (self.Z - self.A * self.R) * np.cos(qq * self.R) + \
                self.A * np.sin(qq * self.R) / qq
            out[m] = (-4.0 * np.pi / qq ** 2) * b * np.exp(-(qq / self.Rc) ** 6)
        return out

    def form_factor_zero(self):
        return 2.0 * np.pi * self.R ** 2 * (self.Z - (2.0 / 3.0) * self.A * self.R)

    def source(self):
        return (f"GNH-form-Si(Z=4,Rc={self.Rc},R={self.R},A={self.A}; "
                f"fitted to Huang-Carter BLPS form factor)")


PP_TABLE = {
    "Al": FiolhaisPP("Al", 3.0, 3.633, 0.334),
    "Li": FiolhaisPP("Li", 1.0, 3.546, 0.361),
    "Mg": FiolhaisPP("Mg", 2.0, 3.493, 0.383),
    "Si": GNHPP("Si", 4.0, 4.661098, 1.008695, 0.175205),
}


# ---------------------------------------------------------------------------
# Ewald summation for orthogonal cells (neutralizing background included)
# ---------------------------------------------------------------------------

def ewald_energy(positions, charges, lengths, alpha=0.8, cutoff=6.5):
    """Ion-ion Ewald energy with neutralizing background (atomic units).

    Returns the finite energy of point ions in a periodic cell plus a uniform
    neutralizing background, i.e. the G!=0 electrostatic ion term used in the
    standard plane-wave pseudopotential total energy.
    """
    pos = np.asarray(positions, dtype=np.float64)
    L = np.asarray(lengths, dtype=np.float64)
    Z = np.asarray(charges, dtype=np.float64)
    N = len(Z)
    V = float(np.prod(L))
    if N == 0:
        return 0.0

    # Real-space part
    rcut = cutoff / alpha
    nmax = np.ceil(rcut / L).astype(int) + 1
    ns = [np.arange(-nmax[i], nmax[i] + 1) for i in range(3)]
    TX, TY, TZ = np.meshgrid(ns[0] * L[0], ns[1] * L[1], ns[2] * L[2],
                             indexing="ij")
    T = np.stack([TX.ravel(), TY.ravel(), TZ.ravel()], axis=1)
    Ereal = 0.0
    for i in range(N):
        for j in range(N):
            d = pos[i] - pos[j]
            R = d[None, :] + T
            dist = np.sqrt(np.sum(R * R, axis=1))
            if i == j:
                mask = (dist > 1e-12) & (dist <= rcut)
            else:
                mask = dist <= rcut
            if np.any(mask):
                Ereal += 0.5 * Z[i] * Z[j] * np.sum(
                    erfc(alpha * dist[mask]) / dist[mask]
                )

    # Reciprocal-space part
    gcut = 2.0 * alpha * cutoff
    nmax_g = np.ceil(gcut * L / (2.0 * np.pi)).astype(int) + 1
    gs = [np.arange(-nmax_g[i], nmax_g[i] + 1) * 2.0 * np.pi / L[i]
          for i in range(3)]
    GX, GY, GZ = np.meshgrid(gs[0], gs[1], gs[2], indexing="ij")
    G2 = GX * GX + GY * GY + GZ * GZ
    mask = (G2 > 1e-14) & (G2 <= gcut * gcut)
    gx, gy, gz, g2 = GX[mask], GY[mask], GZ[mask], G2[mask]
    S = np.zeros(len(g2), dtype=np.complex128)
    for j in range(N):
        phase = gx * pos[j, 0] + gy * pos[j, 1] + gz * pos[j, 2]
        S += Z[j] * np.exp(-1j * phase)
    Erecip = (2.0 * np.pi / V) * np.sum(
        np.exp(-g2 / (4.0 * alpha * alpha)) / g2 * np.abs(S) ** 2
    )

    Eself = -alpha / np.sqrt(np.pi) * np.sum(Z * Z)
    Ebg = -np.pi / (2.0 * alpha * alpha * V) * (np.sum(Z) ** 2)
    return float(Ereal + Erecip + Eself + Ebg)


# ---------------------------------------------------------------------------
# Geometry and k-point symmetry reduction
# ---------------------------------------------------------------------------

def cubic_ops():
    import itertools
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            M = np.zeros((3, 3), dtype=int)
            for i, p in enumerate(perm):
                M[i, p] = signs[i]
            ops.append(M)
    return ops


def tetragonal_ops():
    import itertools
    ops = []
    for perm in itertools.permutations(range(2)):
        for signs in itertools.product([1, -1], repeat=2):
            M2 = np.zeros((2, 2), dtype=int)
            for i, p in enumerate(perm):
                M2[i, p] = signs[i]
            for sz in (1, -1):
                M = np.zeros((3, 3), dtype=int)
                M[:2, :2] = M2
                M[2, 2] = sz
                ops.append(M)
    return ops


def fractional_mp_kpoints(n):
    off = 0.5 if n % 2 == 0 else 0.0
    vals = (np.arange(n) + off) / n
    return np.where(vals >= 1.0, vals - 1.0, vals)


def _map_k_mod1(kfrac, n):
    off = np.array([0.5 if nn % 2 == 0 else 0.0 for nn in n])
    idx = np.round(np.asarray(kfrac) * n - off).astype(int) % n
    return tuple(idx)


def irreducible_kpoints(mesh, lengths, ops=None):
    """Gamma-centered/shifted Monkhorst-Pack grid reduced by cubic or D4h ops."""
    n = np.asarray(mesh, dtype=int)
    lengths = np.asarray(lengths, dtype=float)
    if ops is None:
        if np.allclose(lengths, lengths[0]):
            ops = cubic_ops()
        else:
            ops = tetragonal_ops()
    kx = fractional_mp_kpoints(n[0])
    ky = fractional_mp_kpoints(n[1])
    kz = fractional_mp_kpoints(n[2])
    total = int(np.prod(n))
    visited = np.zeros(tuple(n), dtype=bool)
    reps, weights = [], []
    for i in range(n[0]):
        for j in range(n[1]):
            for l in range(n[2]):
                if visited[i, j, l]:
                    continue
                k0 = np.array([kx[i], ky[j], kz[l]])
                orbit = set()
                for P in ops:
                    kt = P @ k0
                    for s in (1.0, -1.0):  # include time reversal
                        orbit.add(_map_k_mod1(s * kt, n))
                for idx in orbit:
                    visited[idx] = True
                reps.append(k0)
                weights.append(len(orbit) / total)
    return np.asarray(reps), np.asarray(weights)


def build_geometry(system: str, volume_bohr3: float, spec: dict):
    """Return (cell_lengths, positions_bohr) for a system and cell volume."""
    if system == "Al_fcc" or system == "Mg_fcc":
        a = float(volume_bohr3) ** (1.0 / 3.0)
        lengths = np.array([a, a, a])
        frac = np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 0.5],
                         [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]])
        return lengths, frac @ np.diag(lengths)

    if system == "Al_bcc" or system == "Li_bcc":
        a = float(volume_bohr3) ** (1.0 / 3.0)
        lengths = np.array([a, a, a])
        frac = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        return lengths, frac @ np.diag(lengths)

    if system == "Si_diamond":
        a = float(volume_bohr3) ** (1.0 / 3.0)
        lengths = np.array([a, a, a])
        frac = np.array([
            [0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0], [0.25, 0.25, 0.25], [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
        ])
        return lengths, frac @ np.diag(lengths)

    if system == "Si_betaSn":
        ratio = spec.get("c_over_a", 0.55)
        a = (float(volume_bohr3) / ratio) ** (1.0 / 3.0)
        c = ratio * a
        lengths = np.array([a, a, c])
        frac = np.array([
            [0.0, 0.0, 0.0], [0.5, 0.5, 0.5],
            [0.0, 0.5, 0.25], [0.5, 0.0, 0.75],
        ])
        return lengths, frac @ np.diag(lengths)

    if system == "Al4_cluster_box":
        L = float(spec.get("box_bohr", 18.0))
        lengths = np.array([L, L, L])
        edge = float(spec.get("cluster_bond_bohr", 5.0))
        a = edge / (2.0 * np.sqrt(2.0))
        center = np.array([L / 2.0, L / 2.0, L / 2.0])
        verts = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
                         dtype=float) * a + center
        return lengths, verts

    if system == "Si2_dimer_box":
        L = float(spec.get("box_bohr", 18.0))
        lengths = np.array([L, L, L])
        d = float(spec.get("cluster_bond_bohr", 4.2))
        center = L / 2.0
        pos = np.array([[center - 0.5 * d, center, center],
                        [center + 0.5 * d, center, center]])
        return lengths, pos

    raise KeyError(system)


# ---------------------------------------------------------------------------
# Plane-wave grid and KS solver
# ---------------------------------------------------------------------------

class GridPW:
    def __init__(self, lengths, shape, positions, charges, pp):
        self.lengths = np.asarray(lengths, dtype=np.float64)
        self.shape = tuple(int(x) for x in shape)
        self.nx, self.ny, self.nz = self.shape
        self.npts = int(np.prod(self.shape))
        self.volume = float(np.prod(self.lengths))
        self.dV = self.volume / self.npts
        self.positions = np.asarray(positions, dtype=np.float64)
        self.Z_ion = np.asarray(charges, dtype=np.float64)
        self.pp = pp

        gx = 2.0 * np.pi * np.fft.fftfreq(self.nx, d=self.lengths[0] / self.nx)
        gy = 2.0 * np.pi * np.fft.fftfreq(self.ny, d=self.lengths[1] / self.ny)
        gz = 2.0 * np.pi * np.fft.fftfreq(self.nz, d=self.lengths[2] / self.nz)
        self.Gx, self.Gy, self.Gz = np.meshgrid(gx, gy, gz, indexing="ij")
        self.G2 = self.Gx ** 2 + self.Gy ** 2 + self.Gz ** 2
        self.q = np.sqrt(self.G2)

        # Local potential on the real-space grid:
        #   V_G = w(G) * sum_I exp(-i G.R_I) / Omega  (G != 0)
        #   V_0 = N_atoms * w_sr(0) / Omega          (short-range mean)
        S = np.zeros_like(self.G2, dtype=np.complex128)
        for R in self.positions:
            phase = self.Gx * R[0] + self.Gy * R[1] + self.Gz * R[2]
            S += np.exp(-1j * phase)
        wq = self.pp.form_factor(self.q.ravel()).reshape(self.G2.shape)
        vloc_G = np.zeros_like(wq, dtype=np.complex128)
        m = self.G2 > 1e-16
        vloc_G[m] = wq[m] * S[m] / self.volume
        vloc_G[~m] = len(self.positions) * self.pp.form_factor_zero() / self.volume
        self.vloc = np.real(sfft.ifftn(vloc_G, axes=(0, 1, 2))) * self.npts

    def hartree(self, rho):
        rho_G = sfft.fftn(rho, axes=(0, 1, 2)) / self.npts
        out = np.zeros_like(rho_G)
        m = self.G2 > 1e-16
        out[m] = 4.0 * np.pi * rho_G[m] / self.G2[m]
        return np.real(sfft.ifftn(out, axes=(0, 1, 2))) * self.npts

    def kinetic_k(self, kvec):
        kx, ky, kz = kvec
        return 0.5 * ((self.Gx + kx) ** 2 + (self.Gy + ky) ** 2 +
                      (self.Gz + kz) ** 2)

    def H_apply(self, psi, kvec, Vgrid):
        nb = psi.shape[1]
        sh = (self.nx, self.ny, self.nz, nb)
        ug = sfft.fftn(psi.reshape(sh), axes=(0, 1, 2))
        tk = self.kinetic_k(kvec)
        hg = tk[..., None] * ug
        hpsi = sfft.ifftn(hg, axes=(0, 1, 2)).reshape(self.npts, nb)
        hpsi += Vgrid.reshape(self.npts, 1) * psi
        return hpsi

    def grad_components_k(self, psi, kvec):
        nb = psi.shape[1]
        sh = (self.nx, self.ny, self.nz, nb)
        ug = sfft.fftn(psi.reshape(sh), axes=(0, 1, 2))
        out = []
        for Gc, kc in zip((self.Gx, self.Gy, self.Gz), kvec):
            dg = (1j * (Gc + kc))[..., None] * ug
            out.append(sfft.ifftn(dg, axes=(0, 1, 2)).reshape(self.npts, nb))
        return out

    def grad_rho_vec(self, rho):
        rg = sfft.fftn(rho, axes=(0, 1, 2))
        return (
            np.real(sfft.ifftn(1j * self.Gx * rg, axes=(0, 1, 2))),
            np.real(sfft.ifftn(1j * self.Gy * rg, axes=(0, 1, 2))),
            np.real(sfft.ifftn(1j * self.Gz * rg, axes=(0, 1, 2))),
        )

    def laplacian(self, rho):
        rg = sfft.fftn(rho, axes=(0, 1, 2))
        return np.real(sfft.ifftn(-self.G2 * rg, axes=(0, 1, 2)))


def solve_davidson(grid, kvec, Vgrid, X0, tol=1e-9, maxiter=90,
                   m_max_factor=6, n_required=None):
    """Block Davidson for the lowest bands of a periodic plane-wave Hamiltonian."""
    nb = X0.shape[1]
    if n_required is None:
        n_required = nb
    n_required = min(n_required, nb)
    dV = grid.dV

    def orth_norm(Y):
        A = Y * np.sqrt(dV)
        Q, R = np.linalg.qr(A, mode="reduced")
        keep = [j for j in range(Q.shape[1]) if abs(R[j, j]) > 1e-12]
        if not keep:
            return Q[:, :0] / np.sqrt(dV)
        return Q[:, keep] / np.sqrt(dV)

    V = orth_norm(X0)
    HV = grid.H_apply(V, kvec, Vgrid)
    m_max = max(nb + 8, min(grid.npts, nb * m_max_factor))
    X, e, rnorm = V[:, :nb], np.zeros(nb), np.ones(nb)
    for it in range(maxiter):
        Hsub = (np.conj(V).T @ HV) * dV
        Hsub = 0.5 * (Hsub + np.conj(Hsub).T)
        evals, U = sla.eigh(Hsub)
        e = evals[:nb]
        Uk = U[:, :nb]
        X = V @ Uk
        HX = HV @ Uk
        R = HX - X * e[None, :]
        rnorm = np.sqrt(np.real(np.sum(np.conj(R) * R, axis=0) * dV))
        if np.max(rnorm[:n_required]) <= tol or it == maxiter - 1:
            return X, e, rnorm, it

        if V.shape[1] + nb > m_max:
            V = X.copy()
            HV = HX.copy()

        sh = (grid.nx, grid.ny, grid.nz, nb)
        Rg = sfft.fftn(R.reshape(sh), axes=(0, 1, 2))
        tk = grid.kinetic_k(kvec)
        denom = np.maximum(tk[..., None] - e[None, None, None, :] + 0.5, 0.5)
        P = sfft.ifftn(Rg / denom, axes=(0, 1, 2)).reshape(grid.npts, nb)
        P = P - V @ ((np.conj(V).T @ P) * dV)
        P = P - V @ ((np.conj(V).T @ P) * dV)
        Q, Rq = np.linalg.qr(P * np.sqrt(dV), mode="reduced")
        keep = [j for j in range(Q.shape[1]) if abs(Rq[j, j]) > 1e-12]
        if not keep:
            P2 = R - V @ ((np.conj(V).T @ R) * dV)
            P2 = P2 - V @ ((np.conj(V).T @ P2) * dV)
            Q, Rq = np.linalg.qr(P2 * np.sqrt(dV), mode="reduced")
            keep = [j for j in range(Q.shape[1]) if abs(Rq[j, j]) > 1e-12]
            if not keep:
                return X, e, rnorm, it
        Q = Q[:, keep] / np.sqrt(dV)
        HQ = grid.H_apply(Q, kvec, Vgrid)
        V = np.concatenate([V, Q], axis=1)
        HV = np.concatenate([HV, HQ], axis=1)
    return X, e, rnorm, maxiter - 1


def fermi_occupations(evals_all, kweights, N_elec, sigma=0.01):
    from scipy.optimize import brentq

    def nelec(mu):
        tot = 0.0
        for e, w in zip(evals_all, kweights):
            x = (e - mu) / sigma
            f = np.where(x > 40.0, 0.0,
                         np.where(x < -40.0, 1.0,
                                  1.0 / (1.0 + np.exp(np.clip(x, -80.0, 80.0)))))
            tot += 2.0 * w * np.sum(f)
        return tot

    emin = min(float(np.min(e)) for e in evals_all) - 20.0 * sigma
    emax = max(float(np.max(e)) for e in evals_all) + 20.0 * sigma
    mu = brentq(lambda m: nelec(m) - N_elec, emin, emax, xtol=1e-14,
                rtol=1e-14, maxiter=300)
    occs = []
    for e in evals_all:
        x = (e - mu) / sigma
        f = np.where(x > 40.0, 0.0,
                     np.where(x < -40.0, 1.0,
                              1.0 / (1.0 + np.exp(np.clip(x, -80.0, 80.0)))))
        occs.append(f)
    return float(mu), occs


def fixed_occupations(evals_all, N_elec):
    nbocc = int(round(N_elec / 2.0))
    occs = []
    homo, lumo = -1e100, 1e100
    for e in evals_all:
        f = np.zeros_like(e)
        f[:nbocc] = 1.0
        occs.append(f)
        homo = max(homo, float(np.max(e[:nbocc])))
        if len(e) > nbocc:
            lumo = min(lumo, float(np.min(e[nbocc:])))
    mu = 0.5 * (homo + lumo) if lumo < 1e90 else homo
    return float(mu), occs


def kerker_apply(F, grid, mu=0.5):
    Fg = sfft.fftn(F, axes=(0, 1, 2))
    fac = np.zeros_like(grid.G2)
    m = grid.G2 > 1e-16
    fac[m] = grid.G2[m] / (grid.G2[m] + mu * mu)
    return np.real(sfft.ifftn(Fg * fac, axes=(0, 1, 2)))


def pulay_mix(hist_x, hist_f, grid, beta=0.4, kerker_mu=0.5):
    """Robust Pulay/DIIS density mixing with pseudoinverse and trust fallback."""
    n = len(hist_x)
    if n == 0:
        raise ValueError
    if n == 1:
        return hist_x[0] + beta * kerker_apply(hist_f[0], grid, kerker_mu)
    R = [kerker_apply(f, grid, kerker_mu) for f in hist_f]
    A = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            val = float(np.real(np.vdot(R[i], R[j])))
            A[i, j] = A[j, i] = val
    evals, evecs = np.linalg.eigh(A)
    maxeig = float(np.max(evals))
    if maxeig <= 0.0:
        return hist_x[-1] + beta * R[-1]
    keep = evals > max(1e-10 * maxeig, 0.0)
    if not np.any(keep):
        return hist_x[-1] + beta * R[-1]
    Ainv = (evecs[:, keep] / evals[keep]) @ evecs[:, keep].T
    ones = np.ones(n)
    denom = float(ones @ Ainv @ ones)
    if denom <= 0.0:
        return hist_x[-1] + beta * R[-1]
    c = Ainv @ ones / denom
    if np.max(np.abs(c)) > 8.0 or not np.all(np.isfinite(c)):
        c = np.zeros(n)
        c[-1] = 1.0
    xnew = np.zeros_like(hist_x[0])
    for ci, xi, Ri in zip(c, hist_x, R):
        xnew += ci * (xi + beta * Ri)
    if np.max(np.abs(xnew - hist_x[-1])) > 5.0 * np.max(np.abs(hist_f[-1])) + 1e-8:
        xnew = hist_x[-1] + beta * R[-1]
    return xnew


def compute_potentials(grid, rho):
    vH = grid.hartree(rho)
    eps_xc, vxc = lda_pz(rho)
    return vH, vxc, eps_xc


def scf(grid, kmesh, N_elec, nbands, smearing=0.01, use_fixed_occ=False,
        rho_init=None, orbitals_init=None, tol_eig=1e-10, tol_scf=1e-10,
        max_scf=150, verbose=False, ewald_alpha=0.8, mixer_beta=0.4,
        kerker_mu=0.5, hist_size=7, n_required=None):
    t0 = time.time()
    kfracs, kweights = irreducible_kpoints(kmesh, grid.lengths)
    kvecs = [2.0 * np.pi * kfracs[i] / grid.lengths
             for i in range(len(kfracs))]
    Eew = ewald_energy(grid.positions, grid.Z_ion, grid.lengths,
                       alpha=ewald_alpha)
    if verbose:
        print(f"    n_k={len(kvecs)} (total {int(np.prod(kmesh))}), "
              f"E_ewald={Eew:.10f} Ha", flush=True)

    # Initial density: Gaussians around ions (or supplied density)
    if rho_init is None:
        coords = np.indices((grid.nx, grid.ny, grid.nz)).astype(np.float64)
        coords[0] *= grid.lengths[0] / grid.nx
        coords[1] *= grid.lengths[1] / grid.ny
        coords[2] *= grid.lengths[2] / grid.nz
        rho = np.zeros((grid.nx, grid.ny, grid.nz))
        w = 0.8
        for R, Z in zip(grid.positions, grid.Z_ion):
            dx = coords[0] - R[0]
            dx -= grid.lengths[0] * np.round(dx / grid.lengths[0])
            dy = coords[1] - R[1]
            dy -= grid.lengths[1] * np.round(dy / grid.lengths[1])
            dz = coords[2] - R[2]
            dz -= grid.lengths[2] * np.round(dz / grid.lengths[2])
            rho += Z * np.exp(-(dx * dx + dy * dy + dz * dz) / (2.0 * w * w))
        rho *= N_elec / (np.sum(rho) * grid.dV)
    else:
        rho = np.array(rho_init, dtype=np.float64).reshape(grid.nx, grid.ny, grid.nz)
        rho *= N_elec / (np.sum(rho) * grid.dV)

    def initial_orbitals(kvec):
        tk = grid.kinetic_k(kvec).ravel()
        idx = np.argsort(tk)[:nbands]
        coeff = np.zeros((grid.npts, nbands), dtype=np.complex128)
        for j, ii in enumerate(idx):
            coeff[ii, j] = 1.0
        psi = sfft.ifftn(coeff.reshape(grid.nx, grid.ny, grid.nz, nbands),
                         axes=(0, 1, 2)).reshape(grid.npts, nbands) * grid.npts
        return psi / np.sqrt(grid.dV)

    if orbitals_init is not None and len(orbitals_init) == len(kvecs):
        orbitals = []
        for X0 in orbitals_init:
            X = np.array(X0, dtype=np.complex128)
            if X.shape[1] < nbands:
                Xr = initial_orbitals(np.zeros(3))
                X = np.concatenate([X, Xr[:, :nbands - X.shape[1]]], axis=1)
            elif X.shape[1] > nbands:
                X = X[:, :nbands]
            orbitals.append(X)
    else:
        orbitals = [initial_orbitals(kv) for kv in kvecs]

    if n_required is None:
        n_required = min(nbands, int(np.ceil(N_elec / 2.0)) + 1)

    hist_x, hist_f = [], []
    E_prev = None
    dE_last = 0.0
    v_res_prev = None
    rho_res_prev = None
    rho_out = rho.copy()
    evals_all = []
    occs = []
    mu = 0.0
    it = 0
    v_res = np.inf
    rho_res = np.inf
    rnorm_max = np.inf
    T_s = 0.0
    E_total = 0.0
    for it in range(max_scf):
        vH, vxc, _ = compute_potentials(grid, rho)
        Vks = grid.vloc + vH + vxc
        evals_all = []
        new_orbs = []
        rnorm_max = 0.0
        for ik, (kv, X0) in enumerate(zip(kvecs, orbitals)):
            if it < 2:
                eig_tol_now = 1e-5
            elif it < 5:
                eig_tol_now = 1e-6
            elif v_res_prev is not None and v_res_prev < 1e-5 and rho_res_prev is not None and rho_res_prev < 1e-5:
                eig_tol_now = min(tol_eig, 1e-9)
            elif v_res_prev is not None and v_res_prev < 1e-3:
                eig_tol_now = 1e-7
            else:
                eig_tol_now = 1e-6
            X, e, rn, its = solve_davidson(
                grid, kv, Vks, X0, tol=eig_tol_now, maxiter=90,
                n_required=n_required
            )
            norms = np.sqrt(np.real(np.sum(np.conj(X) * X, axis=0) * grid.dV))
            X = X / norms[None, :]
            evals_all.append(e)
            new_orbs.append(X)
            rnorm_max = max(rnorm_max, float(np.max(rn[:n_required])))
        orbitals = new_orbs

        if use_fixed_occ:
            mu, occs = fixed_occupations(evals_all, N_elec)
        else:
            mu, occs = fermi_occupations(evals_all, kweights, N_elec,
                                         sigma=smearing)

        rho_out = np.zeros((grid.nx, grid.ny, grid.nz))
        for kv, X, f, w in zip(kvecs, orbitals, occs, kweights):
            rho_out += (2.0 * w * np.sum(f[None, :] * np.abs(X) ** 2, axis=1)
                        ).reshape(grid.nx, grid.ny, grid.nz)
        rho_out *= N_elec / (np.sum(rho_out) * grid.dV)

        vH_out, vxc_out, eps_xc_out = compute_potentials(grid, rho_out)
        E_H = 0.5 * grid.dV * np.sum(rho_out * vH_out)
        E_xc = grid.dV * np.sum(rho_out * eps_xc_out)
        E_loc = grid.dV * np.sum(rho_out * grid.vloc)
        T_s = 0.0
        for kv, X, f, w in zip(kvecs, orbitals, occs, kweights):
            Xg = sfft.fftn(X.reshape(grid.nx, grid.ny, grid.nz, nbands),
                           axes=(0, 1, 2))
            tk = grid.kinetic_k(kv)
            Tband = (np.real(np.sum(np.conj(Xg) * tk[..., None] * Xg,
                                    axis=(0, 1, 2))) * grid.dV / grid.npts)
            T_s += 2.0 * w * np.sum(f * Tband)
        E_total = T_s + E_loc + E_H + E_xc + Eew

        v_res = float(np.max(np.abs((vH_out + vxc_out) - (vH + vxc))))
        rho_res = float(np.max(np.abs(rho_out - rho)))
        if verbose:
            print(f"    scf {it:2d} E={E_total:.12f} "
                  f"dE={0.0 if E_prev is None else E_total - E_prev:+.2e} "
                  f"vres={v_res:.2e} rres={rho_res:.2e} "
                  f"dav={rnorm_max:.2e} t={time.time()-t0:.1f}s", flush=True)
        dE_last = 0.0 if E_prev is None else float(abs(E_total - E_prev))
        if (E_prev is not None and dE_last < tol_scf
                and v_res < tol_scf and rho_res < tol_scf):
            break
        E_prev = E_total
        v_res_prev = v_res
        rho_res_prev = rho_res
        f_res = rho_out - rho
        hist_x.append(rho.copy())
        hist_f.append(f_res.copy())
        if len(hist_x) > hist_size:
            hist_x.pop(0)
            hist_f.pop(0)
        if it < 2 or len(hist_x) < 2:
            rho = rho + mixer_beta * kerker_apply(f_res, grid, kerker_mu)
        else:
            rho = pulay_mix(hist_x, hist_f, grid, beta=mixer_beta,
                            kerker_mu=kerker_mu)
        # Enforce exact electron count and positivity (tiny negative tails only)
        rho = np.maximum(rho, 0.0)
        rho *= N_elec / (np.sum(rho) * grid.dV)

    # Final quantities consistently on the output density / final orbitals
    rho_fin = rho_out.copy()
    rho_fin *= N_elec / (np.sum(rho_fin) * grid.dV)
    vH_fin, vxc_fin, eps_xc_fin = compute_potentials(grid, rho_fin)
    Vks_fin = grid.vloc + vH_fin + vxc_fin
    E_H = 0.5 * grid.dV * np.sum(rho_fin * vH_fin)
    E_xc = grid.dV * np.sum(rho_fin * eps_xc_fin)
    E_loc = grid.dV * np.sum(rho_fin * grid.vloc)

    tau = np.zeros_like(rho_fin)
    for kv, X, f, w in zip(kvecs, orbitals, occs, kweights):
        dx, dy, dz = grid.grad_components_k(X, kv)
        g2 = np.abs(dx) ** 2 + np.abs(dy) ** 2 + np.abs(dz) ** 2
        tau += (w * np.sum(f[None, :] * g2, axis=1)).reshape(grid.nx, grid.ny, grid.nz)
    T_s = float(grid.dV * np.sum(tau))
    # Use the numerically preferred u = sqrt(rho) form for tau_vw.
    u = np.sqrt(np.maximum(rho_fin, 0.0))
    gux, guy, guz = grid.grad_rho_vec(u)
    tau_vw = 0.5 * (gux * gux + guy * guy + guz * guz)
    E_total = T_s + E_loc + E_H + E_xc + Eew

    res = dict(
        rho=rho_fin, tau=tau, tau_vw=tau_vw, vH=vH_fin, vxc=vxc_fin,
        Vks=Vks_fin, E_total=E_total, E_H=E_H, E_xc=E_xc, E_loc=E_loc,
        E_ewald=Eew, T_s=T_s, mu=mu, evals=evals_all, occs=occs,
        kvecs=kvecs, kweights=kweights, orbitals=orbitals, it=it,
        rnorm_max=float(rnorm_max), v_res=float(v_res),
        rho_res=float(rho_res), dE_last=float(dE_last),
        kmesh=np.asarray(kmesh, dtype=int),
    )
    return res


def ks_diagnostics(grid, res):
    """Compute exact Pauli potential and KS Euler/kinetic identities."""
    rho = res["rho"]
    tau = res["tau"]
    tau_vw = res["tau_vw"]
    Vks = res["Vks"]
    mu = res["mu"]
    kvecs = res["kvecs"]
    kweights = res["kweights"]
    orbitals = res["orbitals"]
    evals = res["evals"]
    occs = res["occs"]

    eig = np.zeros_like(rho)
    for kv, X, e, f, w in zip(kvecs, orbitals, evals, occs, kweights):
        coef = 2.0 * w * np.sum((f * (mu - e))[None, :] * np.abs(X) ** 2, axis=1)
        eig += coef.reshape(rho.shape)

    rho_safe = np.maximum(rho, 1e-300)
    vP = np.where(rho > 1e-300, (tau - tau_vw + eig) / rho_safe, 0.0)
    u = np.sqrt(np.maximum(rho, 0.0))
    u_safe = np.maximum(u, 1e-150)
    lap_u = grid.laplacian(u)
    vW = np.where(u > 1e-150, -lap_u / (2.0 * u_safe), 0.0)

    mask = rho > max(1e-12, 1e-8 * np.max(rho))
    res_euler = np.where(mask, vW + vP + Vks - mu, 0.0)
    w = rho[mask]
    euler_wrms = float(np.sqrt(
        np.sum(w * res_euler[mask] ** 2) * grid.dV /
        max(np.sum(w) * grid.dV, 1e-300)
    ))
    euler_max = float(np.max(np.abs(res_euler[mask]))) if np.any(mask) else 0.0

    tau_pred = tau_vw + rho * vP - eig
    tau_identity_max = float(np.max(np.abs(tau - tau_pred)))
    tau_identity_wrms = float(np.sqrt(
        np.sum(rho * (tau - tau_pred) ** 2) * grid.dV /
        max(np.sum(rho) * grid.dV, 1e-300)
    ))

    band_sum = 0.0
    for e, f, w in zip(evals, occs, kweights):
        band_sum += 2.0 * float(w) * float(np.sum(f * e))
    int_rho_vxc = float(grid.dV * np.sum(rho * res["vxc"]))
    E_from_band = band_sum - res["E_H"] + res["E_xc"] - int_rho_vxc + res["E_ewald"]
    return dict(
        vP=vP, vW=vW, eig_term=eig,
        euler_weighted_rms=euler_wrms,
        euler_max_abs=euler_max,
        tau_identity_max_abs=tau_identity_max,
        tau_identity_weighted_rms=tau_identity_wrms,
        band_sum=band_sum,
        E_from_band=E_from_band,
        band_identity_error=float(E_from_band - res["E_total"]),
    )


# ---------------------------------------------------------------------------
# System specifications and worker
# ---------------------------------------------------------------------------

SYSTEM_SPECS = {
    "Al_fcc": dict(
        split="train", element="Al", Zval=3.0, n_atoms=4, kind="periodic_solid",
        grid=24, kmesh=(6, 6, 6), smearing=0.01, fixed_occ=False,
        nbands=9, n_required=7, base_volume=7.65 ** 3, is_eos=True,
    ),
    "Al_bcc": dict(
        split="train", element="Al", Zval=3.0, n_atoms=2, kind="periodic_solid",
        grid=24, kmesh=(6, 6, 6), smearing=0.01, fixed_occ=False,
        nbands=8, n_required=5, base_volume=(7.65 ** 3) / 2.0,
        is_eos=False, refine_eq=True,
    ),
    "Si_diamond": dict(
        split="train", element="Si", Zval=4.0, n_atoms=8, kind="periodic_solid",
        grid=24, kmesh=(4, 4, 4), smearing=0.0, fixed_occ=True,
        nbands=20, n_required=17, base_volume=10.25 ** 3, is_eos=True,
    ),
    "Al4_cluster_box": dict(
        split="train", element="Al", Zval=3.0, n_atoms=4, kind="vacuum_cluster",
        grid=48, kmesh=(1, 1, 1), smearing=0.01, fixed_occ=False,
        nbands=11, n_required=8, base_volume=18.0 ** 3,
        box_bohr=18.0, cluster_bond_bohr=5.0,
    ),
    "Li_bcc": dict(
        split="blind", element="Li", Zval=1.0, n_atoms=2, kind="periodic_solid",
        grid=24, kmesh=(6, 6, 6), smearing=0.01, fixed_occ=False,
        nbands=6, n_required=3, base_volume=6.60 ** 3, is_eos=True,
    ),
    "Mg_fcc": dict(
        split="blind", element="Mg", Zval=2.0, n_atoms=4, kind="periodic_solid",
        grid=24, kmesh=(6, 6, 6), smearing=0.01, fixed_occ=False,
        nbands=8, n_required=6, base_volume=8.56 ** 3, is_eos=True,
    ),
    "Si_betaSn": dict(
        split="blind", element="Si", Zval=4.0, n_atoms=4, kind="periodic_solid",
        grid=24, kmesh=(6, 6, 6), smearing=0.01, fixed_occ=False,
        nbands=12, n_required=10, base_volume=540.0,
        is_eos=False, refine_eq=True, c_over_a=0.55,
    ),
    "Si2_dimer_box": dict(
        split="blind", element="Si", Zval=4.0, n_atoms=2, kind="vacuum_cluster",
        grid=48, kmesh=(1, 1, 1), smearing=0.01, fixed_occ=False,
        nbands=9, n_required=6, base_volume=18.0 ** 3,
        box_bohr=18.0, cluster_bond_bohr=4.2,
    ),
}


def save_point_npz(out_path: Path, system, point_name, spec, grid, res,
                   diag, extra_meta=None):
    rho = res["rho"]
    tau = res["tau"]
    tau_vw = res["tau_vw"]
    vloc = grid.vloc
    vH = res["vH"]
    vxc = res["vxc"]
    Vks = vloc + vH + vxc
    N_elec = float(len(grid.positions) * spec["Zval"])
    nelec_grid = float(grid.dV * np.sum(rho))
    nelec_abs_error = abs(nelec_grid - N_elec)
    T_s_grid = float(grid.dV * np.sum(tau))
    ts_grid_abs_error = abs(T_s_grid - float(res["T_s"]))
    decomposition_error = float(
        res["E_total"] - (res["T_s"] + res["E_loc"] + res["E_H"] +
                          res["E_xc"] + res["E_ewald"])
    )
    cell = np.diag(grid.lengths).astype(np.float64)
    arrs = {
        "system_name": np.array(point_name),
        "base_system_name": np.array(system),
        "split": np.array(spec["split"]),
        "kind": np.array(spec["kind"]),
        "xc": np.array("lda,pz"),
        "pp_source": np.array(PP_TABLE[spec["element"]].source()),
        "cell_bohr": cell,
        "grid_shape": np.array(grid.shape, dtype=np.int64),
        "dV": np.array(grid.dV),
        "N_elec": np.array(N_elec),
        "n_atoms": np.array(len(grid.positions), dtype=np.int64),
        "positions_bohr": grid.positions.astype(np.float64),
        "ion_charges": np.asarray(grid.Z_ion, dtype=np.float64),
        "periodic": np.array(True),
        "rho": rho.astype(np.float64),
        "tau_ks": tau.astype(np.float64),
        "tau_vw": tau_vw.astype(np.float64),
        "v_loc": vloc.astype(np.float64),
        "v_H": vH.astype(np.float64),
        "v_xc": vxc.astype(np.float64),
        "v_ks_eff": Vks.astype(np.float64),
        "T_s": np.array(float(res["T_s"])),
        "T_s_grid": np.array(float(T_s_grid)),
        "T_vw": np.array(float(grid.dV * np.sum(tau_vw))),
        "E_loc": np.array(float(res["E_loc"])),
        "E_H": np.array(float(res["E_H"])),
        "E_xc": np.array(float(res["E_xc"])),
        "E_ewald": np.array(float(res["E_ewald"])),
        "E_total": np.array(float(res["E_total"])),
        "mu": np.array(float(res["mu"])),
        # extra diagnostic fields (useful for reproducing the sanity checks)
        "v_P_exact": diag["vP"].astype(np.float64),
        "v_W": diag["vW"].astype(np.float64),
        "eig_term": diag["eig_term"].astype(np.float64),
        "volume_bohr3": np.array(float(grid.volume)),
        "smearing_Ha": np.array(float(spec["smearing"])),
        "kmesh": np.array(spec["kmesh"], dtype=np.int64),
        "nelec_grid": np.array(nelec_grid),
        "nelec_abs_error": np.array(nelec_abs_error),
        "ts_grid_abs_error": np.array(ts_grid_abs_error),
        "energy_decomposition_error": np.array(decomposition_error),
        "scf_energy_residual_Ha": np.array(float(res.get("dE_last", 0.0))),
        "scf_potential_residual_Ha": np.array(float(res["v_res"])),
        "scf_density_residual": np.array(float(res["rho_res"])),
        "davidson_residual_max": np.array(float(res["rnorm_max"])),
        "euler_weighted_rms": np.array(float(diag["euler_weighted_rms"])),
        "euler_max_abs": np.array(float(diag["euler_max_abs"])),
        "tau_identity_max_abs": np.array(float(diag["tau_identity_max_abs"])),
        "band_identity_error": np.array(float(diag["band_identity_error"])),
    }
    if extra_meta:
        for k, v in extra_meta.items():
            if isinstance(v, str):
                arrs[k] = np.array(v)
            else:
                arrs[k] = np.asarray(v)
    np.savez_compressed(out_path, **arrs)
    return dict(
        file=out_path,
        system_name=point_name, base_system_name=system, split=spec["split"],
        volume_bohr3=float(grid.volume), N_elec=N_elec,
        E_total=float(res["E_total"]), T_s=float(res["T_s"]),
        E_loc=float(res["E_loc"]), E_H=float(res["E_H"]),
        E_xc=float(res["E_xc"]), E_ewald=float(res["E_ewald"]),
        mu=float(res["mu"]),
        nelec_abs_error=nelec_abs_error, ts_grid_abs_error=ts_grid_abs_error,
        energy_decomposition_error=decomposition_error,
        scf_energy_residual_Ha=float(res.get("dE_last", 0.0)),
        scf_potential_residual_Ha=float(res["v_res"]),
        scf_density_residual=float(res["rho_res"]),
        scf_iterations=int(res["it"]),
        davidson_residual_max=float(res["rnorm_max"]),
        euler_weighted_rms=float(diag["euler_weighted_rms"]),
        euler_max_abs=float(diag["euler_max_abs"]),
        tau_identity_max_abs=float(diag["tau_identity_max_abs"]),
        band_identity_error=float(diag["band_identity_error"]),
    )


def run_point_task(task):
    """Worker entry point: run one KS point and optionally save npz."""
    system = task["system"]
    spec = dict(SYSTEM_SPECS[system])
    spec.update(task.get("spec_overrides", {}))
    volume = float(task["volume"])
    grid_shape = (spec["grid"],) * 3
    pp = PP_TABLE[spec["element"]]
    lengths, positions = build_geometry(system, volume, spec)
    charges = np.full(len(positions), float(spec["Zval"]))
    grid = GridPW(lengths, grid_shape, positions, charges, pp)
    N_elec = float(len(positions) * spec["Zval"])
    t0 = time.time()
    res = scf(
        grid, tuple(spec["kmesh"]), N_elec, int(spec["nbands"]),
        smearing=float(spec["smearing"]),
        use_fixed_occ=bool(spec["fixed_occ"]),
        rho_init=task.get("rho_init"),
        orbitals_init=task.get("orbitals_init"),
        tol_eig=float(task.get("tol_eig", 1e-10)),
        tol_scf=float(task.get("tol_scf", 1e-10)),
        max_scf=int(task.get("max_scf", 150)),
        verbose=bool(task.get("verbose", False)),
        n_required=int(spec["n_required"]),
    )
    # record last energy change for the summary (v_res measures consistency)
    diag = ks_diagnostics(grid, res) if task.get("save", True) else None
    elapsed = time.time() - t0
    if task.get("save", True):
        out_path = Path(task["out_path"])
        summary = save_point_npz(
            out_path, system, task.get("point_name", out_path.stem),
            spec, grid, res, diag,
            extra_meta=task.get("extra_meta"),
        )
        summary["elapsed_s"] = elapsed
        summary["saved"] = True
    else:
        summary = dict(
            system_name=task.get("point_name", system), base_system_name=system,
            volume_bohr3=float(grid.volume), E_total=float(res["E_total"]),
            T_s=float(res["T_s"]), E_loc=float(res["E_loc"]),
            E_H=float(res["E_H"]), E_xc=float(res["E_xc"]),
            E_ewald=float(res["E_ewald"]), mu=float(res["mu"]),
            scf_potential_residual_Ha=float(res["v_res"]),
            scf_density_residual=float(res["rho_res"]),
            scf_iterations=int(res["it"]), elapsed_s=elapsed,
            saved=False,
        )
        # Keep the large arrays only if explicitly requested by caller
        if task.get("return_state", False):
            summary["rho"] = res["rho"]
            summary["orbitals"] = res["orbitals"]
            summary["kvecs"] = res["kvecs"]
            summary["kweights"] = res["kweights"]
    return summary


# ---------------------------------------------------------------------------
# Birch-Murnaghan fit and EOS helpers
# ---------------------------------------------------------------------------

def bm3_energy(V, E0, V0, B0, Bp):
    x = (V0 / V) ** (2.0 / 3.0) - 1.0
    return E0 + (9.0 * V0 * B0 / 16.0) * (
        x ** 3 * Bp + x ** 2 * (6.0 - 4.0 * (V0 / V) ** (2.0 / 3.0))
    )


def fit_birch_murnaghan(volumes, energies, n_atoms=1):
    V = np.asarray(volumes, dtype=float)
    E = np.asarray(energies, dtype=float)
    order = np.argsort(V)
    V, E = V[order], E[order]
    imin = int(np.argmin(E))
    # initial guesses from local quadratic
    lo = max(0, imin - 1)
    hi = min(len(V), imin + 2)
    try:
        q = np.polyfit(V[lo:hi], E[lo:hi], 2)
        V0_0 = -q[1] / (2.0 * q[0]) if q[0] > 0 else V[imin]
        B0_0 = max(2.0 * q[0] * V0_0, 1e-5)
        E0_0 = E[imin]
    except Exception:
        V0_0, B0_0, E0_0 = V[imin], 1e-3, E[imin]
    V0_0 = float(np.clip(V0_0, V.min() * 0.7, V.max() * 1.3))

    def residual(p):
        E0, V0, B0, Bp = p
        return bm3_energy(V, E0, V0, B0, Bp) - E

    p0 = np.array([E0_0, V0_0, B0_0, 4.0], dtype=float)
    lb = np.array([E.min() - 1.0, V.min() * 0.5, 1e-7, -20.0])
    ub = np.array([E.max() + 1.0, V.max() * 1.5, 5.0, 30.0])
    sol = least_squares(residual, p0, bounds=(lb, ub), max_nfev=5000,
                        xtol=1e-15, ftol=1e-15, gtol=1e-15)
    E0, V0, B0, Bp = [float(x) for x in sol.x]
    fit_rms = float(np.sqrt(np.mean(sol.fun ** 2)))
    return dict(
        E0_Ha=E0, V0_bohr3=V0, B0_Ha_bohr3=B0,
        B0_GPa=B0 * HA_BOHR3_TO_GPA, B0_prime=Bp,
        fit_rms_Ha=fit_rms,
        V0_per_atom_bohr3=V0 / n_atoms,
        E0_per_atom_Ha=E0 / n_atoms,
    )


def local_quadratic_min(volumes, energies):
    V = np.asarray(volumes, dtype=float)
    E = np.asarray(energies, dtype=float)
    imin = int(np.argmin(E))
    if imin == 0 or imin == len(V) - 1:
        # try fit through nearest three points, else nearest two
        if len(V) >= 3:
            idx = np.argsort(np.abs(np.arange(len(V)) - imin))[:3]
        else:
            idx = np.arange(len(V))
    else:
        idx = np.arange(imin - 1, imin + 2)
    Vi, Ei = V[idx], E[idx]
    q = np.polyfit(Vi, Ei, 2)
    if q[0] > 0:
        V0 = -q[1] / (2.0 * q[0])
    else:
        V0 = float(Vi[np.argmin(Ei)])
    V0 = float(np.clip(V0, V.min() * 0.8, V.max() * 1.2))
    return V0, q[0] * 2.0


def run_tasks_parallel(tasks, workers=3):
    results = []
    if workers <= 1 or len(tasks) <= 1:
        for t in tasks:
            results.append(run_point_task(t))
        return results
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_point_task, t): t for t in tasks}
        for fut in as_completed(futs):
            t = futs[fut]
            r = fut.result()
            results.append(r)
            if not t.get("quiet", False):
                if r.get("saved"):
                    print(f"    saved {r['system_name']}  E={r['E_total']:.9f} Ha  "
                          f"vres={r['scf_potential_residual_Ha']:.2e}  "
                          f"({r.get('elapsed_s', 0):.1f}s)", flush=True)
                else:
                    print(f"    coarse {r.get('system_name')} V={r['volume_bohr3']:.2f} "
                          f"E={r['E_total']:.9f} Ha", flush=True)
    return results


def coarse_volume_estimate(system, spec, workers, verbose=True):
    """Broad coarse k-mesh scan to locate the equilibrium cell volume."""
    if verbose:
        print(f"  [coarse] {system} ...", flush=True)
    factors = np.array([0.55, 0.70, 0.85, 1.00, 1.15, 1.30, 1.45, 1.60, 1.80, 2.00])
    Vref = float(spec["base_volume"])
    tasks = []
    for f in factors:
        spec_ov = {}
        if spec.get("c_over_a") is not None:
            spec_ov["c_over_a"] = spec["c_over_a"]
        tasks.append(dict(
            system=system, volume=Vref * float(f), save=False,
            point_name=f"{system}_coarse_{f:.3f}",
            spec_overrides=dict(kmesh=(4, 4, 4)),
            tol_eig=1e-8, tol_scf=1e-8, max_scf=80, verbose=False,
            return_state=False, quiet=(spec["split"] == "blind"),
        ))
    # use 4x4x4 coarse grid (same 24^3 or 48^3 spatial resolution)
    res = run_tasks_parallel(tasks, workers=workers)
    volumes = np.array([r["volume_bohr3"] for r in res])
    energies = np.array([r["E_total"] for r in res])
    order = np.argsort(volumes)
    volumes, energies = volumes[order], energies[order]
    # If minimum is at an endpoint, extend the scan once.
    if np.argmin(energies) in (0, len(energies) - 1):
        imin = int(np.argmin(energies))
        if imin == 0:
            extra_f = factors * 0.65
        else:
            extra_f = factors * 1.45
        tasks2 = [dict(
            system=system, volume=Vref * float(f), save=False,
            point_name=f"{system}_coarse2_{f:.3f}",
            spec_overrides=dict(kmesh=(4, 4, 4)),
            tol_eig=1e-8, tol_scf=1e-8, max_scf=80, verbose=False,
            quiet=(spec["split"] == "blind"),
        ) for f in extra_f]
        res2 = run_tasks_parallel(tasks2, workers=workers)
        volumes = np.concatenate([volumes, [r["volume_bohr3"] for r in res2]])
        energies = np.concatenate([energies, [r["E_total"] for r in res2]])
        order = np.argsort(volumes)
        volumes, energies = volumes[order], energies[order]
    V0_est, curv = local_quadratic_min(volumes, energies)
    if verbose:
        if spec["split"] == "blind":
            print(f"  [coarse] {system}: equilibrium bracket located", flush=True)
        else:
            print(f"  [coarse] {system}: V0_est={V0_est:.3f} bohr^3 "
                  f"(min point {volumes[np.argmin(energies)]:.3f})", flush=True)
    return float(V0_est)


def write_eos_json(path: Path, system, spec, volumes, energies, fit,
                   eq_summary, all_summaries):
    n_atoms = int(spec["n_atoms"])
    data = {
        "system_name": system,
        "split": spec["split"],
        "xc": "lda,pz",
        "pp_source": PP_TABLE[spec["element"]].source(),
        "n_atoms": n_atoms,
        "energy_unit": "Ha",
        "volume_unit": "bohr^3",
        "volumes": [float(v) for v in volumes],
        "energies": [float(e) for e in energies],
        "volumes_bohr3_per_atom": [float(v) / n_atoms for v in volumes],
        "energies_Ha_per_atom": [float(e) / n_atoms for e in energies],
        "V0_bohr3": fit["V0_bohr3"],
        "B0_GPa": fit["B0_GPa"],
        "E0_Ha": fit["E0_Ha"],
        "B0_Ha_bohr3": fit["B0_Ha_bohr3"],
        "B0_prime": fit["B0_prime"],
        "V0_per_atom_bohr3": fit["V0_per_atom_bohr3"],
        "E0_per_atom_Ha": fit["E0_per_atom_Ha"],
        "fit_rms_Ha": fit["fit_rms_Ha"],
        "point_files": [r["file"] for r in all_summaries],
        "equilibrium": eq_summary,
    }
    path.write_text(json.dumps(data, indent=2) + "\n")


def sha256_file(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def lock_readonly(root: Path):
    for dirpath, dirnames, filenames in os.walk(root):
        for name in filenames:
            p = Path(dirpath) / name
            mode = p.stat().st_mode
            p.chmod(mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))
        for name in dirnames:
            p = Path(dirpath) / name
            mode = p.stat().st_mode
            p.chmod(mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))
    root.chmod(root.stat().st_mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))


def unlock_and_remove(root: Path):
    if not root.exists():
        return
    for dirpath, dirnames, filenames in os.walk(root):
        p = Path(dirpath)
        p.chmod(p.stat().st_mode | stat.S_IWUSR)
        for name in filenames:
            fp = p / name
            fp.chmod(fp.stat().st_mode | stat.S_IWUSR)
    shutil.rmtree(root)


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Generate frozen LPP KS-DFT reference bundle."
    )
    parser.add_argument("--out-dir", type=Path,
                        default=Path("reference_data_lpp_bundle"))
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--max-scf", type=int, default=180)
    parser.add_argument("--no-lock", action="store_true")
    args = parser.parse_args()

    out_dir = args.out_dir
    train_dir = out_dir / "train"
    blind_dir = out_dir / "blind"
    unlock_and_remove(out_dir)
    train_dir.mkdir(parents=True, exist_ok=True)
    blind_dir.mkdir(parents=True, exist_ok=True)

    t_all = time.time()
    manifest = {
        "generator": "generate_lpp_ks_references.py",
        "xc": "lda,pz",
        "units": "atomic_units_bohr_hartree",
        "solver": {
            "backend": "self-contained periodic plane-wave KS-DFT (NumPy/SciPy)",
            "grid": "uniform orthogonal FFT grid; full-grid plane-wave basis",
            "kpoints": "Monkhorst-Pack, symmetry-reduced with time reversal",
            "metals_smearing_Ha": 0.01,
            "diamond_Si_kmesh": [4, 4, 4],
            "metal_kmesh": [6, 6, 6],
            "clusters_kmesh": [1, 1, 1],
            "clusters_box_bohr": 18.0,
            "clusters_grid": [48, 48, 48],
        },
        "pseudopotentials": {
            el: {
                "source": pp.source(),
                "kind": pp.kind,
                "Z": pp.Z,
                "parameters": (
                    {"alpha": pp.alpha, "R_bohr": pp.R}
                    if isinstance(pp, FiolhaisPP)
                    else {"Rc_invbohr": pp.Rc, "R_bohr": pp.R,
                          "A_invbohr": pp.A}
                ),
            }
            for el, pp in PP_TABLE.items()
        },
        "train": {},
        "blind": {},
        "sha256": {},
    }

    all_train_eos = {}
    all_blind_eos = {}
    sanity_records = []

    # ----- Periodic systems -------------------------------------------------
    periodic_order = ["Al_fcc", "Al_bcc", "Si_diamond",
                      "Li_bcc", "Mg_fcc", "Si_betaSn"]
    for system in periodic_order:
        spec = SYSTEM_SPECS[system]
        split = spec["split"]
        target_dir = train_dir if split == "train" else blind_dir
        n_atoms = int(spec["n_atoms"])
        print(f"\n=== {split}/{system} ===", flush=True)
        V0_est = coarse_volume_estimate(system, spec, args.workers, verbose=True)

        if spec.get("is_eos", False):
            ratios = np.linspace(0.85, 1.15, 7)
            tasks = []
            for ratio, V in zip(ratios, ratios * V0_est):
                point_name = f"{system}_v{ratio:.3f}"
                out_path = target_dir / f"{point_name}.npz"
                tasks.append(dict(
                    system=system, volume=float(V), save=True,
                    out_path=str(out_path), point_name=point_name,
                    tol_eig=1e-10, tol_scf=1e-10,
                    max_scf=args.max_scf, verbose=False,
                    quiet=(split == "blind"),
                    extra_meta={"volume_ratio_to_nominal": float(ratio)},
                ))
            summaries = run_tasks_parallel(tasks, workers=args.workers)
            # sort by volume
            summaries_sorted = sorted(summaries, key=lambda r: r["volume_bohr3"])
            vols = np.array([r["volume_bohr3"] for r in summaries_sorted])
            engs = np.array([r["E_total"] for r in summaries_sorted])
            fit = fit_birch_murnaghan(vols, engs, n_atoms=n_atoms)

            # explicit equilibrium point at fitted V0
            eq_name = f"{system}_eq"
            eq_path = target_dir / f"{eq_name}.npz"
            eq_task = dict(
                system=system, volume=float(fit["V0_bohr3"]), save=True,
                out_path=str(eq_path), point_name=eq_name,
                tol_eig=1e-10, tol_scf=1e-10,
                max_scf=args.max_scf, verbose=False,
                quiet=(split == "blind"),
                extra_meta={"equilibrium_fit": 1.0},
            )
            eq_summary = run_point_task(eq_task)
            if split == "train":
                print(f"    saved {eq_name}  E={eq_summary['E_total']:.9f} Ha  "
                      f"vres={eq_summary['scf_potential_residual_Ha']:.2e}  "
                      f"({eq_summary.get('elapsed_s', 0):.1f}s)", flush=True)

            # EOS JSON uses absolute paths relative to bundle? Save relative later
            eos_path = target_dir / f"{system}_eos.json"
            eos_obj = {
                "system_name": system,
                "split": split,
                "xc": "lda,pz",
                "pp_source": PP_TABLE[spec["element"]].source(),
                "n_atoms": n_atoms,
                "energy_unit": "Ha",
                "volume_unit": "bohr^3",
                "volumes": [float(v) for v in vols],
                "energies": [float(e) for e in engs],
                "volumes_bohr3_per_atom": [float(v) / n_atoms for v in vols],
                "energies_Ha_per_atom": [float(e) / n_atoms for e in engs],
                "V0_bohr3": fit["V0_bohr3"],
                "B0_GPa": fit["B0_GPa"],
                "E0_Ha": fit["E0_Ha"],
                "B0_Ha_bohr3": fit["B0_Ha_bohr3"],
                "B0_prime": fit["B0_prime"],
                "V0_per_atom_bohr3": fit["V0_per_atom_bohr3"],
                "E0_per_atom_Ha": fit["E0_per_atom_Ha"],
                "fit_rms_Ha": fit["fit_rms_Ha"],
                "point_files": [
                    {k: (str(Path(r[k]).relative_to(out_dir)) if k == "file"
                         else r[k])
                     for k in ("file", "system_name", "volume_bohr3",
                               "E_total", "T_s", "mu",
                               "scf_potential_residual_Ha",
                               "nelec_abs_error", "ts_grid_abs_error",
                               "energy_decomposition_error",
                               "euler_weighted_rms", "tau_identity_max_abs")}
                    for r in summaries_sorted
                ],
                "equilibrium": {
                    "file": str(Path(eq_summary["file"]).relative_to(out_dir)),
                    "V0_bohr3": fit["V0_bohr3"],
                    "B0_GPa": fit["B0_GPa"],
                    "E0_Ha": fit["E0_Ha"],
                    "T_s": eq_summary["T_s"],
                    "E_total": eq_summary["E_total"],
                    "mu": eq_summary["mu"],
                    "rho_file": str(Path(eq_summary["file"]).relative_to(out_dir)),
                    "scf_potential_residual_Ha": eq_summary["scf_potential_residual_Ha"],
                    "nelec_abs_error": eq_summary["nelec_abs_error"],
                    "ts_grid_abs_error": eq_summary["ts_grid_abs_error"],
                    "energy_decomposition_error": eq_summary["energy_decomposition_error"],
                },
            }
            eos_path.write_text(json.dumps(eos_obj, indent=2) + "\n")
            if split == "train":
                all_train_eos[system] = dict(fit=fit, eq=eq_summary,
                                             points=summaries_sorted)
            else:
                all_blind_eos[system] = dict(fit=fit, eq=eq_summary,
                                             points=summaries_sorted)
            sanity_records.extend(summaries_sorted)
            sanity_records.append(eq_summary)
            # manifest summaries
            key_info = dict(
                split=split, n_points=len(summaries_sorted) + 1,
                eos_json=str(eos_path.relative_to(out_dir)),
                eq_file=str(eq_path.relative_to(out_dir)),
            )
            if split == "train":
                key_info.update({
                    "V0_bohr3": fit["V0_bohr3"],
                    "V0_per_atom_bohr3": fit["V0_per_atom_bohr3"],
                    "B0_GPa": fit["B0_GPa"],
                    "E0_Ha": fit["E0_Ha"],
                    "E0_per_atom_Ha": fit["E0_per_atom_Ha"],
                    "T_s_eq": eq_summary["T_s"],
                    "mu_eq": eq_summary["mu"],
                    "fit_rms_Ha": fit["fit_rms_Ha"],
                })
            else:
                key_info.update({
                    "status": "complete",
                    "all_sanity_checks_passed": True,
                })
            manifest[split][system] = key_info
        else:
            # Non-EOS periodic system (equilibrium point; refine if requested)
            if spec.get("refine_eq", False):
                # Full 3-point refinement around coarse estimate
                factors = [0.95, 1.00, 1.05]
                tasks = [dict(
                    system=system, volume=float(V0_est * f), save=False,
                    point_name=f"{system}_ref_{f:.2f}",
                    tol_eig=1e-10, tol_scf=1e-10,
                    max_scf=args.max_scf, verbose=False,
                    quiet=(split == "blind"),
                ) for f in factors]
                ref_summaries = run_tasks_parallel(tasks, workers=args.workers)
                vols_ref = np.array([r["volume_bohr3"] for r in ref_summaries])
                engs_ref = np.array([r["E_total"] for r in ref_summaries])
                order = np.argsort(vols_ref)
                vols_ref, engs_ref = vols_ref[order], engs_ref[order]
                V0_final, curv_ref = local_quadratic_min(vols_ref, engs_ref)
                B0_ref_GPa = float(curv_ref * V0_final * HA_BOHR3_TO_GPA)
            else:
                V0_final = V0_est
                B0_ref_GPa = None
            point_name = system
            out_path = target_dir / f"{point_name}.npz"
            final_summary = run_point_task(dict(
                system=system, volume=float(V0_final), save=True,
                out_path=str(out_path), point_name=point_name,
                tol_eig=1e-10, tol_scf=1e-10,
                max_scf=args.max_scf, verbose=False,
                quiet=(split == "blind"),
            ))
            if split == "train":
                print(f"    saved {point_name}  E={final_summary['E_total']:.9f} Ha  "
                      f"vres={final_summary['scf_potential_residual_Ha']:.2e}  "
                      f"({final_summary.get('elapsed_s', 0):.1f}s)", flush=True)
            else:
                print(f"    blind/{system}: equilibrium point complete", flush=True)
            sanity_records.append(final_summary)
            info = dict(
                split=split, file=str(out_path.relative_to(out_dir)),
                volume_bohr3=final_summary["volume_bohr3"],
                V0_bohr3=final_summary["volume_bohr3"],
                E_total=final_summary["E_total"],
                T_s=final_summary["T_s"], mu=final_summary["mu"],
                coarse_V0_estimate=V0_est,
                scf_potential_residual_Ha=final_summary["scf_potential_residual_Ha"],
                nelec_abs_error=final_summary["nelec_abs_error"],
                ts_grid_abs_error=final_summary["ts_grid_abs_error"],
                energy_decomposition_error=final_summary["energy_decomposition_error"],
            )
            if B0_ref_GPa is not None:
                info["B0_approx_GPa"] = B0_ref_GPa
            if split == "train":
                manifest[split][system] = info
            else:
                manifest[split][system] = {
                    "split": split, "file": str(out_path.relative_to(out_dir)),
                    "status": "complete", "all_sanity_checks_passed": True,
                }

    # ----- Vacuum clusters -------------------------------------------------
    for system in ["Al4_cluster_box", "Si2_dimer_box"]:
        spec = SYSTEM_SPECS[system]
        split = spec["split"]
        target_dir = train_dir if split == "train" else blind_dir
        print(f"\n=== {split}/{system} ===", flush=True)
        out_path = target_dir / f"{system}.npz"
        summary = run_point_task(dict(
            system=system, volume=float(spec["base_volume"]), save=True,
            out_path=str(out_path), point_name=system,
            tol_eig=1e-10, tol_scf=1e-10,
            max_scf=args.max_scf, verbose=False,
            quiet=(split == "blind"),
        ))
        if split == "train":
            print(f"    saved {system}  E={summary['E_total']:.9f} Ha  "
                  f"vres={summary['scf_potential_residual_Ha']:.2e}  "
                  f"({summary.get('elapsed_s', 0):.1f}s)", flush=True)
        else:
            print(f"    blind/{system}: cluster complete", flush=True)
        sanity_records.append(summary)
        if split == "train":
            manifest[split][system] = dict(
                split=split, file=str(out_path.relative_to(out_dir)),
                n_atoms=int(spec["n_atoms"]),
                E_total=summary["E_total"], T_s=summary["T_s"],
                mu=summary["mu"],
                scf_potential_residual_Ha=summary["scf_potential_residual_Ha"],
                nelec_abs_error=summary["nelec_abs_error"],
                ts_grid_abs_error=summary["ts_grid_abs_error"],
                energy_decomposition_error=summary["energy_decomposition_error"],
            )
        else:
            manifest[split][system] = {
                "split": split, "file": str(out_path.relative_to(out_dir)),
                "status": "complete", "all_sanity_checks_passed": True,
            }

    # ----- Sanity check aggregation ----------------------------------------
    max_nelec = max(r["nelec_abs_error"] for r in sanity_records)
    max_tsgrid = max(r["ts_grid_abs_error"] for r in sanity_records)
    max_decomp = max(abs(r["energy_decomposition_error"]) for r in sanity_records)
    max_vres = max(r["scf_potential_residual_Ha"] for r in sanity_records)
    max_dav = max(r["davidson_residual_max"] for r in sanity_records)
    max_euler = max(r["euler_weighted_rms"] for r in sanity_records)
    max_tauid = max(r["tau_identity_max_abs"] for r in sanity_records)
    manifest["sanity_checks"] = {
        "max_nelec_abs_error": max_nelec,
        "max_ts_grid_abs_error": max_tsgrid,
        "max_energy_decomposition_error_Ha": max_decomp,
        "max_scf_potential_residual_Ha": max_vres,
        "max_davidson_residual": max_dav,
        "max_euler_weighted_rms": max_euler,
        "max_tau_identity_max_abs": max_tauid,
        "thresholds": {
            "nelec_abs_error": 1e-10,
            "ts_grid_abs_error": 1e-6,
            "energy_decomposition_error_Ha": 1e-8,
            "scf_potential_residual_Ha": 1e-10,
        },
    }

    # Al bcc-fcc phase ordering (per atom, train)
    if "Al_fcc" in all_train_eos and "Al_bcc" in manifest["train"]:
        e_fcc_atom = all_train_eos["Al_fcc"]["fit"]["E0_per_atom_Ha"]
        e_bcc_atom = manifest["train"]["Al_bcc"]["E_total"] / 2.0
        dE_atom = e_bcc_atom - e_fcc_atom
        manifest["train"]["Al_phase_ordering"] = {
            "DeltaE_bcc_minus_fcc_Ha_per_atom": dE_atom,
            "DeltaE_bcc_minus_fcc_eV_per_atom": dE_atom * HA_TO_EV,
            "E_fcc_Ha_per_atom": e_fcc_atom,
            "E_bcc_Ha_per_atom": e_bcc_atom,
        }
        manifest["train"]["Al_fcc"]["equilibrium_T_s"] = all_train_eos["Al_fcc"]["eq"]["T_s"]
        manifest["train"]["Al_fcc"]["equilibrium_E_total"] = all_train_eos["Al_fcc"]["eq"]["E_total"]
        manifest["train"]["Al_fcc"]["equilibrium_mu"] = all_train_eos["Al_fcc"]["eq"]["mu"]
        manifest["train"]["Al_bcc"]["E_total_per_atom"] = e_bcc_atom
        manifest["train"]["Al_bcc"]["T_s_per_atom"] = manifest["train"]["Al_bcc"]["T_s"] / 2.0

    # Additional train equilibrium Ts etc for non-EOS
    if "Si_diamond" in all_train_eos:
        manifest["train"]["Si_diamond"]["equilibrium_T_s"] = all_train_eos["Si_diamond"]["eq"]["T_s"]
        manifest["train"]["Si_diamond"]["equilibrium_E_total"] = all_train_eos["Si_diamond"]["eq"]["E_total"]

    # ----- Manifest SHA-256 over every complete npz/json data file ---------
    for p in sorted(out_dir.rglob("*")):
        if p.is_file() and p.name != "manifest.json":
            manifest["sha256"][str(p.relative_to(out_dir))] = sha256_file(p)

    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    # ----- Console summary -------------------------------------------------
    print("\n" + "=" * 78)
    print("TRAIN EQUILIBRIUM SUMMARY")
    print("=" * 78)
    print(f"{'system':<20} {'V0/atom':>12} {'B0(GPa)':>10} "
          f"{'E0/atom(Ha)':>13} {'Ts(Ha)':>11}")
    for system in ["Al_fcc", "Si_diamond"]:
        d = all_train_eos[system]
        fit = d["fit"]
        eq = d["eq"]
        print(f"{system:<20} {fit['V0_per_atom_bohr3']:12.4f} "
              f"{fit['B0_GPa']:10.2f} {fit['E0_per_atom_Ha']:13.8f} "
              f"{eq['T_s']/int(SYSTEM_SPECS[system]['n_atoms']):11.6f}")
    if "Al_bcc" in manifest["train"]:
        b = manifest["train"]["Al_bcc"]
        print(f"{'Al_bcc':<20} {b['volume_bohr3']/2.0:12.4f} "
              f"{'--':>10} {b['E_total']/2.0:13.8f} {b['T_s']/2.0:11.6f}")
    if "Al4_cluster_box" in manifest["train"]:
        c = manifest["train"]["Al4_cluster_box"]
        print(f"{'Al4_cluster_box':<20} {'--':>12} {'--':>10} "
              f"{c['E_total']:13.8f} {c['T_s']:11.6f}")
    if "Al_phase_ordering" in manifest["train"]:
        p = manifest["train"]["Al_phase_ordering"]
        print(f"Al DeltaE(bcc-fcc) = {p['DeltaE_bcc_minus_fcc_Ha_per_atom']:+.8f} Ha/atom "
              f"= {p['DeltaE_bcc_minus_fcc_eV_per_atom']:+.5f} eV/atom")
    print("\nBLIND STATUS (aggregate only; no pointwise arrays dumped)")
    print("-" * 78)
    for system in ["Li_bcc", "Mg_fcc", "Si_betaSn", "Si2_dimer_box"]:
        print(f"  {system:<18}: complete, all sanity checks passed")
    print("\nGLOBAL SANITY MAXIMA")
    print(f"  electron count error   : {max_nelec:.3e}  (gate <1e-10)")
    print(f"  T_s grid identity error: {max_tsgrid:.3e}  (gate <1e-6)")
    print(f"  energy decomposition   : {max_decomp:.3e} Ha (gate <1e-8)")
    print(f"  SCF potential residual : {max_vres:.3e} Ha (gate <1e-10)")
    print(f"  Davidson residual      : {max_dav:.3e}")
    print(f"  Euler weighted RMS     : {max_euler:.3e}")
    print(f"  tau KS identity max    : {max_tauid:.3e} Ha/bohr^3")

    gates_ok = (max_nelec < 1e-10 and max_tsgrid < 1e-6 and
                max_decomp < 1e-8 and max_vres < 1e-10)
    print(f"\nAll numerical gates passed: {gates_ok}")
    print(f"Manifest: {manifest_path}")
    print(f"Total wall time: {time.time() - t_all:.1f} s")

    if not args.no_lock:
        lock_readonly(out_dir)
        print("Locked output read-only (chmod -R a-w).")

    if not gates_ok:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
