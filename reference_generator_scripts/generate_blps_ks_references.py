#!/usr/bin/env python3
"""
Genuine Huang-Carter BLPS Kohn-Sham (KS-DFT) external-validation reference
generator (LDA-PZ, plane-wave spectral solver, NumPy/SciPy only).

The calculation uses the exact published Huang-Carter bulk-derived local
pseudopotential (BLPS) reciprocal-space form factors (LDA family) for Al, Li,
Mg, and Si, archived byte-for-byte in blps_pseudopotentials_source/ and copied
into <bundle>/pseudopotentials/.  No analytic or fitted pseudopotential is
constructed here.  The local potential is evaluated on the same uniform 3D
FFT grid as the orbitals:

    V_loc(G!=0) = v_BLPS(|G|) * S(G) / Omega,
    V_loc(G=0)  = N_atoms * v_sr(0) / Omega,

where v_BLPS(q) = v_sr(q) - 4*pi*Z/q^2, v_sr(q) is the smooth short-range part
tabulated by the published recpot file (v_sr(0) is its q=0 entry), and S(G) is
the ionic structure factor.  Exchange-correlation is Perdew-Zunger 1981 LDA.
Metals use Fermi-Dirac smearing (0.01 Ha) and dense Monkhorst-Pack meshes;
diamond Si uses fixed occupations; clusters use Gamma only in an 18 Bohr box.
All energies are Hartree, lengths Bohr, volumes Bohr^3.  The output bundle is
locked read-only only after all numerical exactness and physical sanity gates
pass.
"""

from __future__ import annotations

import os
import multiprocessing
# Keep BLAS/FFT single-threaded inside each worker process.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import hashlib
import json
import platform
import shutil
import stat
import sys
import time
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from pathlib import Path

import numpy as np
import scipy
import scipy.fft as sfft
import scipy.linalg as sla
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.special import erfc

# Physical constants and unit conversions (CODATA)
HA_TO_EV = 27.211386245988
BOHR_TO_ANG = 0.529177210903
HA_BOHR3_TO_GPA = 29421.026437

# DFTpy's RECPOT reader constants (Units.Ha, Units.Bohr); retained exactly so
# the tabulated BLPS recpot conversion matches the official DFTpy reader.
DFTPY_HA_TO_EV = 27.2113834279111
DFTPY_BOHR_TO_ANG = 0.5291772106712
RECPOT_RAW_TO_HA_BOHR3 = 1.0 / (DFTPY_HA_TO_EV * DFTPY_BOHR_TO_ANG ** 3)

# Pinned raw pseudopotential provenance (Princeton BLPSLibrary LDA/reci and
# its byte-identical DFTpy examples/DATA mirror; supplementary real-space LPS
# and OFPP LDA UPF copies).
BLPS_LIB_COMMIT = "b3406622cd129478002ef16e53044e175321ad71"
DFTPY_COMMIT = "35e39032db3d839cd813dfdf84e18ae24e810a08"
OFPP_COMMIT = "67ab39f74bef5acbc6a1e86e83ecb0eb0c2a74b8"

EXPECTED_FILES = {
    "recpot/al.lda.recpot": "c2fd4300aa39aa2466149a315e1c7cd87aac6615032db5ded8f237e9c40df803",
    "recpot/li.lda.recpot": "0acfb560a8afbeefbc26faf694b5663c8baf6ebfb6c4262ed978394dfe7565f9",
    "recpot/mg.lda.recpot": "ba2828392892d0959d8e2570653e7eff68ffc79f13cc89d63ae2843538b3264a",
    "recpot/si.lda.recpot": "9ff34bdeb5fbce1c0a1231c2f7dd3fddefaace6499366501eea11ac7add98b50",
    "real_lps/al.lda.lps": "c56cb5db5b738ad3307a5beea9d2210ca7cd2f36dfbe255aaf747dc8e94adffb",
    "real_lps/li.lda.lps": "7d52e07a79b24e01d4b1ffbb11a170a01501811d7fad2228487c62158387db3f",
    "real_lps/mg.lda.lps": "4b964580cfbd798708299bb0e0baef2f437983d29e6d7040f63b7532038b4259",
    "real_lps/si.lda.lps": "e26b53025cdc2a062c2b4a38040278b92352932dd9c946994a003d6d87fb7218",
    "upf_ofpp/al.lda.upf": "131133eba0ac16f6a6194f5a4f8bde2f621fd0abc7a736cb8623d0fb2e0364bb",
    "upf_ofpp/li.lda.upf": "161135bf724fdbda310b4d70f1281716b1655826e5dc5a34d46a0e2df42cf553",
    "upf_ofpp/mg.lda.upf": "2ba74ef1971247c353feeb16963e387e1200c34c46ae1411ceeea4dcb2423fd7",
    "upf_ofpp/si.lda.upf": "9932970a53595f95adedfe2b411715d56fb293dffeaeefce7c1ee7153fac1824",
}

PRIMARY_RECPOT = {
    "Al": dict(file="recpot/al.lda.recpot", Z=3.0,
               comment="al BLPS | nov-7-2007 | Vg=25.18 bohr^-1 | Coulombic tail starts@6.5 bohr | OscTailCut=5.582 | Al_swAll_NO2.mat files"),
    "Li": dict(file="recpot/li.lda.recpot", Z=1.0,
               comment="BLPS: generated on 20140218 (Steven); Rho from GGA"),
    "Mg": dict(file="recpot/mg.lda.recpot", Z=2.0,
               comment="q-grid spacing is 0.002 bohr^-1; qMax is 30 bohr^-1; Mg - Created by Chen Huang"),
    "Si": dict(file="recpot/si.lda.recpot", Z=4.0,
               comment="Silicon BLPS (LDA recpot; cross-checked against OFPP si.lda.upf header: Silicon BLPS | coulombic tail starts at 10.5 bohr | Vg=24.55 | TC=6.14)"),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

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
# Genuine Huang-Carter BLPS pseudopotentials (tabulated recpot form factors)
# ---------------------------------------------------------------------------

class RECPOTPP:
    """Reader for a published Huang-Carter BLPS .recpot reciprocal-space file.

    Format (CASTEP/DFTpy/Princeton BLPSLibrary): comment block ending in
    'END COMMENT', marker line '3 5', scalar header gmax_raw (in Angstrom^-1),
    then reciprocal-space values v(q) in eV*Angstrom^3 terminated by '1000'.
    For q>0, v(q) is the full electron-ion form factor including the
    -4*pi*Z/q^2 Coulomb tail; the q=0 row is the finite short-range limit
    v_sr(0).  DFTpy's RECPOT reader constructs q=linspace(0,gmax_raw*Bohr,N)
    and converts v=raw/(Ha*Bohr**3).  This class reproduces that convention
    exactly and interpolates the smooth short-range part v_sr(q).
    """

    def __init__(self, symbol: str, path: Path, Z: float,
                 kind: str = "HuangCarter_BLPS_recpot"):
        self.symbol = str(symbol)
        self.path = Path(path)
        self.Z = float(Z)
        self.kind = kind
        self.sha256 = sha256_file(self.path)
        expected_key = f"recpot/{self.path.name}"
        if expected_key in EXPECTED_FILES and self.sha256 != EXPECTED_FILES[expected_key]:
            raise RuntimeError(f"refusing {self.path}: SHA-256 {self.sha256} != pinned {EXPECTED_FILES[expected_key]}")
        lines = self.path.read_text().splitlines()
        iend = None
        comment_lines = []
        for i, line in enumerate(lines):
            if "END COMMENT" in line:
                iend = i
                break
            if i > 0:
                comment_lines.append(line.strip())
        if iend is None:
            raise ValueError(f"{self.path}: missing END COMMENT")
        self.comment = " ".join(x for x in comment_lines if x)
        meta = lines[iend + 1].split()
        if meta != ["3", "5"]:
            raise ValueError(f"{self.path}: unexpected recpot marker {meta!r}")
        gmax_raw = float(lines[iend + 2])
        raw = []
        for line in lines[iend + 3:]:
            if line.strip() == "1000":
                break
            raw.extend(float(x) for x in line.split())
        raw = np.asarray(raw, dtype=np.float64)
        if raw.size < 100:
            raise ValueError(f"{self.path}: too few recpot samples ({raw.size})")
        self.npts = int(raw.size)
        self.qmax_bohr = float(gmax_raw * DFTPY_BOHR_TO_ANG)
        self.dq_bohr = float(self.qmax_bohr / (self.npts - 1))
        self.q = np.linspace(0.0, self.qmax_bohr, self.npts)
        v_full = raw * RECPOT_RAW_TO_HA_BOHR3
        vsr = v_full.copy()
        m = self.q > 0.0
        vsr[m] = v_full[m] + 4.0 * np.pi * self.Z / self.q[m] ** 2
        self.vsr0 = float(vsr[0])
        # Validate the Coulomb tail and valence Z.
        q1 = self.q[1]
        z_tail = -float(v_full[1] * q1 * q1 / (4.0 * np.pi))
        if abs(z_tail - self.Z) > 5e-3:
            raise ValueError(f"{self.path}: Coulomb tail implies Z={z_tail:.6f}, expected {self.Z}")
        # Short-range part is smooth and even in q; clamp d(v_sr)/dq=0 at q=0.
        self.spline = CubicSpline(self.q, vsr, bc_type=((1, 0.0), (1, 0.0)))

    def form_factor(self, q):
        """Full electron-ion form factor v(q) in Ha*bohr^3 (q=0 -> v_sr(0))."""
        q = np.asarray(q, dtype=np.float64)
        if np.any(q > self.qmax_bohr + 1e-9):
            raise ValueError(f"{self.path}: q={q.max()} exceeds tabulated qmax={self.qmax_bohr}")
        out = np.zeros_like(q)
        m = q > 1e-12
        if np.any(m):
            qq = q[m]
            out[m] = self.spline(qq) - 4.0 * np.pi * self.Z / qq ** 2
        if np.any(~m):
            out[~m] = self.vsr0
        return out

    def form_factor_zero(self):
        """Finite short-range average v_sr(0) = lim_{q->0}[v(q)+4*pi*Z/q^2]."""
        return self.vsr0

    def source(self):
        return (f"Huang-Carter BLPS recpot: {self.path.name} sha256={self.sha256} "
                f"Z={self.Z:g} [{self.kind}]")

    def metadata(self):
        return dict(
            kind=self.kind, element=self.symbol, Z=self.Z, file=self.path.name,
            sha256=self.sha256, npts=self.npts, qmax_bohr=self.qmax_bohr,
            dq_bohr=self.dq_bohr, vsr0_Ha_bohr3=self.vsr0,
            comment=self.comment,
            raw_unit="eV*Angstrom^3",
            q_unit="bohr^-1",
            conversion_factor=RECPOT_RAW_TO_HA_BOHR3,
            dftpy_constants=dict(Ha_eV=DFTPY_HA_TO_EV, Bohr_Ang=DFTPY_BOHR_TO_ANG),
            q0_convention="v(0)=v_sr(0); v(q>0)=v_sr(q)-4*pi*Z/q^2",
        )


_PP_CACHE = {}


def load_pp(element: str, pp_dir: Path) -> RECPOTPP:
    key = (str(pp_dir), str(element))
    if key not in _PP_CACHE:
        info = PRIMARY_RECPOT[element]
        path = Path(pp_dir).parent / info["file"] if Path(pp_dir).name == "recpot" else Path(pp_dir) / Path(info["file"]).name
        # pp_dir is expected to be <bundle>/pseudopotentials/recpot
        if not path.exists():
            path = Path(pp_dir) / Path(info["file"]).name
        _PP_CACHE[key] = RECPOTPP(element, path, info["Z"])
    return _PP_CACHE[key]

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
        rho_init=None, orbitals_init=None, tol_eig=1e-10, tol_scf=1e-11,
        tol_res=1e-8, max_scf=200, verbose=False, ewald_alpha=0.8, mixer_beta=0.4,
        kerker_mu=0.5, hist_size=7, n_required=None):
    t0 = time.time()
    kfracs, kweights = irreducible_kpoints(kmesh, grid.lengths)
    if abs(float(kweights.sum()) - 1.0) > 1e-12:
        raise RuntimeError(f"k-point weights sum to {kweights.sum()} != 1")
    kvecs = [2.0 * np.pi * kfracs[i] / grid.lengths
             for i in range(len(kfracs))]
    Eew = ewald_energy(grid.positions, grid.Z_ion, grid.lengths,
                       alpha=ewald_alpha)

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
        n_required = nbands
    n_required = min(int(n_required), nbands)

    if use_fixed_occ:
        nbocc = int(round(N_elec / 2.0))
        if abs(N_elec - 2.0 * nbocc) > 1e-12:
            raise ValueError("fixed occupations require an even electron count")
        if nbands <= nbocc:
            raise ValueError("fixed occupations require nbands > N_elec/2")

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
    E_total = 0.0
    scf_converged = False
    homo = None
    lumo = None
    fixed_occ_gap = None
    kinetic_bands = np.zeros((len(kvecs), nbands))
    for it in range(max_scf):
        vH, vxc, _ = compute_potentials(grid, rho)
        Vks = grid.vloc + vH + vxc
        evals_all = []
        new_orbs = []
        rnorm_max = 0.0
        for ik, (kv, X0) in enumerate(zip(kvecs, orbitals)):
            if it < 2:
                eig_tol_now = 1e-3
            elif it < 4:
                eig_tol_now = 1e-4
            elif (v_res_prev is not None and rho_res_prev is not None
                  and v_res_prev < 1e-9 and rho_res_prev < 1e-9):
                eig_tol_now = tol_eig
            elif (v_res_prev is not None and rho_res_prev is not None
                  and v_res_prev < 1e-7 and rho_res_prev < 1e-7):
                eig_tol_now = max(tol_eig, 1e-9)
            elif (v_res_prev is not None and rho_res_prev is not None
                  and v_res_prev < 1e-5 and rho_res_prev < 1e-5):
                eig_tol_now = max(tol_eig, 1e-8)
            elif v_res_prev is not None and v_res_prev < 1e-3:
                eig_tol_now = 1e-6
            else:
                eig_tol_now = 1e-5
            X, e, rn, its = solve_davidson(
                grid, kv, Vks, X0, tol=eig_tol_now, maxiter=140,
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
            nbocc = int(round(N_elec / 2.0))
            homo = max(float(np.max(e[:nbocc])) for e in evals_all)
            lumo = min(float(np.min(e[nbocc:])) for e in evals_all)
            fixed_occ_gap = lumo - homo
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

        # Independent orbital kinetic expectation in reciprocal space.
        kinetic_bands = np.zeros((len(kvecs), nbands))
        T_s_orb = 0.0
        for ik, (kv, X, f, w) in enumerate(zip(kvecs, orbitals, occs, kweights)):
            Xg = sfft.fftn(X.reshape(grid.nx, grid.ny, grid.nz, nbands),
                           axes=(0, 1, 2))
            tk = grid.kinetic_k(kv)
            Tband = (np.real(np.sum(np.conj(Xg) * tk[..., None] * Xg,
                                    axis=(0, 1, 2))) * grid.dV / grid.npts)
            kinetic_bands[ik, :] = Tband
            T_s_orb += 2.0 * w * np.sum(f * Tband)
        E_total = T_s_orb + E_loc + E_H + E_xc + Eew

        v_res = float(np.max(np.abs((vH_out + vxc_out) - (vH + vxc))))
        rho_res = float(np.max(np.abs(rho_out - rho)))
        if verbose:
            print(f"    scf {it:2d} E={E_total:.12f} "
                  f"dE={0.0 if E_prev is None else E_total - E_prev:+.2e} "
                  f"vres={v_res:.2e} rres={rho_res:.2e} "
                  f"dav={rnorm_max:.2e} t={time.time()-t0:.1f}s", flush=True)
        dE_last = 0.0 if E_prev is None else float(abs(E_total - E_prev))
        if (E_prev is not None and dE_last < tol_scf
                and v_res < tol_res and rho_res < tol_res):
            scf_converged = True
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

    # Independent orbital kinetic bands and T_s (reciprocal space).
    kinetic_bands = np.zeros((len(kvecs), nbands))
    T_s_orb = 0.0
    for ik, (kv, X, f, w) in enumerate(zip(kvecs, orbitals, occs, kweights)):
        Xg = sfft.fftn(X.reshape(grid.nx, grid.ny, grid.nz, nbands),
                       axes=(0, 1, 2))
        tk = grid.kinetic_k(kv)
        Tband = (np.real(np.sum(np.conj(Xg) * tk[..., None] * Xg,
                                axis=(0, 1, 2))) * grid.dV / grid.npts)
        kinetic_bands[ik, :] = Tband
        T_s_orb += 2.0 * w * np.sum(f * Tband)

    tau = np.zeros_like(rho_fin)
    for kv, X, f, w in zip(kvecs, orbitals, occs, kweights):
        dx, dy, dz = grid.grad_components_k(X, kv)
        g2 = np.abs(dx) ** 2 + np.abs(dy) ** 2 + np.abs(dz) ** 2
        tau += (w * np.sum(f[None, :] * g2, axis=1)).reshape(grid.nx, grid.ny, grid.nz)
    T_s_grid = float(grid.dV * np.sum(tau))
    T_s = float(T_s_orb)

    u = np.sqrt(np.maximum(rho_fin, 0.0))
    gux, guy, guz = grid.grad_rho_vec(u)
    tau_vw = 0.5 * (gux * gux + guy * guy + guz * guz)

    # Fermi-Dirac entropy and Mermin free energy diagnostics.
    entropy_S = 0.0
    if (not use_fixed_occ) and smearing > 0.0:
        for f, w in zip(occs, kweights):
            ff = np.clip(np.asarray(f, dtype=float), 1e-300, 1.0 - 1e-16)
            entropy_S += -2.0 * float(w) * float(np.sum(ff * np.log(ff) + (1.0 - ff) * np.log(1.0 - ff)))
    TS_Ha = float(smearing * entropy_S) if ((not use_fixed_occ) and smearing > 0.0) else 0.0
    E_total = T_s + E_loc + E_H + E_xc + Eew
    free_energy = E_total - TS_Ha
    if use_fixed_occ:
        nbocc = int(round(N_elec / 2.0))
        homo = max(float(np.max(e[:nbocc])) for e in evals_all)
        lumo = min(float(np.min(e[nbocc:])) for e in evals_all)
        fixed_occ_gap = lumo - homo
        if fixed_occ_gap <= 0.0:
            raise RuntimeError(f"fixed occupations have non-positive converged HOMO-LUMO gap {fixed_occ_gap}")
    davidson_converged = bool(np.isfinite(rnorm_max) and rnorm_max <= max(tol_eig, 1e-11))
    converged = bool(scf_converged)

    res = dict(
        rho=rho_fin, tau=tau, tau_vw=tau_vw, vH=vH_fin, vxc=vxc_fin,
        Vks=Vks_fin, E_total=E_total, E_H=E_H, E_xc=E_xc, E_loc=E_loc,
        E_ewald=Eew, T_s=T_s, T_s_grid=T_s_grid,
        kinetic_bands=kinetic_bands,
        mu=mu, evals=evals_all, occs=occs,
        kvecs=kvecs, kfracs=kfracs, kweights=kweights,
        orbitals=orbitals, it=it,
        rnorm_max=float(rnorm_max), v_res=float(v_res),
        rho_res=float(rho_res), dE_last=float(dE_last),
        ill_conv=float(max(v_res, rho_res, dE_last)),
        scf_converged=scf_converged, davidson_converged=davidson_converged,
        converged=converged,
        entropy_S=float(entropy_S), TS_Ha=float(TS_Ha),
        free_energy=float(free_energy),
        homo=homo, lumo=lumo, fixed_occ_gap=fixed_occ_gap,
        use_fixed_occ=bool(use_fixed_occ), smearing=float(smearing),
        kmesh=np.asarray(kmesh, dtype=int),
        ewald_alpha=float(ewald_alpha),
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
# System specifications (external benchmark systems, all out-of-sample)
# ---------------------------------------------------------------------------

SYSTEM_SPECS = {
    "Al_fcc": dict(
        split="external", element="Al", Zval=3.0, n_atoms=4, kind="periodic_solid",
        grid=24, kmesh=(8, 8, 8), smearing=0.01, fixed_occ=False,
        nbands=9, n_required=8, base_volume=4 * 105.57, is_eos=True,
    ),
    "Al_bcc": dict(
        split="external", element="Al", Zval=3.0, n_atoms=2, kind="periodic_solid",
        grid=24, kmesh=(8, 8, 8), smearing=0.01, fixed_occ=False,
        nbands=8, n_required=5, base_volume=2 * 108.56, is_eos=False,
    ),
    "Li_bcc": dict(
        split="external", element="Li", Zval=1.0, n_atoms=2, kind="periodic_solid",
        grid=24, kmesh=(8, 8, 8), smearing=0.01, fixed_occ=False,
        nbands=6, n_required=4, base_volume=2 * 126.65, is_eos=True,
    ),
    "Mg_fcc": dict(
        split="external", element="Mg", Zval=2.0, n_atoms=4, kind="periodic_solid",
        grid=24, kmesh=(8, 8, 8), smearing=0.01, fixed_occ=False,
        nbands=9, n_required=8, base_volume=4 * 144.16, is_eos=True,
    ),
    "Si_diamond": dict(
        split="external", element="Si", Zval=4.0, n_atoms=8, kind="periodic_solid",
        grid=28, kmesh=(6, 6, 6), smearing=0.0, fixed_occ=True,
        nbands=17, n_required=16, base_volume=8 * 133.46, is_eos=True,
    ),
    "Si_betaSn": dict(
        split="external", element="Si", Zval=4.0, n_atoms=4, kind="periodic_solid",
        grid=28, kmesh=(8, 8, 8), smearing=0.01, fixed_occ=False,
        nbands=12, n_required=10, base_volume=4 * 98.7, c_over_a=0.54,
        is_eos=False,
    ),
    "Al4_cluster_box": dict(
        split="external", element="Al", Zval=3.0, n_atoms=4, kind="vacuum_cluster",
        grid=48, kmesh=(1, 1, 1), smearing=0.01, fixed_occ=False,
        nbands=11, n_required=8, base_volume=18.0 ** 3,
        box_bohr=18.0, cluster_bond_bohr=5.0,
    ),
    "Si2_dimer_box": dict(
        split="external", element="Si", Zval=4.0, n_atoms=2, kind="vacuum_cluster",
        grid=48, kmesh=(1, 1, 1), smearing=0.01, fixed_occ=False,
        nbands=9, n_required=6, base_volume=18.0 ** 3,
        box_bohr=18.0, cluster_bond_bohr=4.2,
    ),
}

TOL_EIG = 1e-10
TOL_SCF = 1e-11
TOL_RES = 1e-8
MAX_SCF = 200
SCF_EWALD_ALPHA = 0.8


def _spec_for(system, overrides=None):
    spec = dict(SYSTEM_SPECS[system])
    if overrides:
        spec.update(overrides)
    return spec


def _pp_dir(out_dir: Path) -> Path:
    return Path(out_dir) / "pseudopotentials" / "recpot"


def _scf_state_params(system, volume, overrides=None):
    spec = _spec_for(system, overrides)
    lengths, positions = build_geometry(system, float(volume), spec)
    shape = (int(spec["grid"]),) * 3
    return spec, lengths, positions, shape


def run_scf_point(system, volume, out_dir, state=None, overrides=None, verbose=False,
                  save_path=None, point_name=None, extra_meta=None):
    """Converge one KS point; optionally save NPZ and return (result, summary, state)."""
    spec, lengths, positions, shape = _scf_state_params(system, volume, overrides)
    pp = load_pp(spec["element"], _pp_dir(out_dir))
    charges = np.full(len(positions), float(spec["Zval"]))
    grid = GridPW(lengths, shape, positions, charges, pp)
    N_elec = float(len(positions) * spec["Zval"])
    t0 = time.time()
    rho0 = state[0] if state is not None else None
    orb0 = state[1] if state is not None else None
    res = scf(
        grid, tuple(spec["kmesh"]), N_elec, int(spec["nbands"]),
        smearing=float(spec["smearing"]),
        use_fixed_occ=bool(spec["fixed_occ"]),
        rho_init=rho0, orbitals_init=orb0,
        tol_eig=TOL_EIG, tol_scf=TOL_SCF,
        tol_res=TOL_RES,
        max_scf=MAX_SCF, verbose=bool(verbose),
        ewald_alpha=SCF_EWALD_ALPHA,
        n_required=int(spec["n_required"]),
    )
    if not res["converged"]:
        raise RuntimeError(f"{system} V={volume}: SCF not converged (it={res['it']}, "
                           f"vres={res['v_res']:.3e}, rres={res['rho_res']:.3e}, dE={res['dE_last']:.3e})")
    if res["dE_last"] > TOL_SCF:
        raise RuntimeError(f"{system} V={volume}: energy residual {res['dE_last']:.3e} > {TOL_SCF}")
    if max(res["v_res"], res["rho_res"]) > TOL_RES:
        raise RuntimeError(f"{system} V={volume}: density/potential residual above {TOL_RES}: "
                           f"vres={res['v_res']:.3e}, rres={res['rho_res']:.3e}")
    if res["rnorm_max"] > 1e-8:
        raise RuntimeError(f"{system} V={volume}: Davidson residual {res['rnorm_max']:.3e} > 1e-8")
    state_out = (res["rho"], res["orbitals"])
    summary = None
    if save_path is not None:
        diag = ks_diagnostics(grid, res)
        summary = save_point_npz(
            Path(save_path), system, point_name or Path(save_path).stem,
            spec, grid, res, diag, pp,
            out_dir=Path(out_dir), extra_meta=extra_meta,
            elapsed_s=time.time() - t0, volume_bohr3=float(volume),
        )
    return res, summary, state_out


def save_point_npz(out_path: Path, system, point_name, spec, grid, res, diag,
                   pp, out_dir=None, extra_meta=None, elapsed_s=None,
                   volume_bohr3=None):
    rho = np.asarray(res["rho"], dtype=np.float64)
    tau = np.asarray(res["tau"], dtype=np.float64)
    tau_vw = np.asarray(res["tau_vw"], dtype=np.float64)
    vloc = np.asarray(grid.vloc, dtype=np.float64)
    vH = np.asarray(res["vH"], dtype=np.float64)
    vxc = np.asarray(res["vxc"], dtype=np.float64)
    Vks = vloc + vH + vxc
    N_elec = float(len(grid.positions) * spec["Zval"])
    nelec_grid = float(grid.dV * np.sum(rho))
    nelec_abs_error = abs(nelec_grid - N_elec)
    T_s = float(res["T_s"])
    T_s_grid = float(res["T_s_grid"])
    ts_grid_abs_error = abs(T_s_grid - T_s)
    E_loc = float(res["E_loc"])
    E_H = float(res["E_H"])
    E_xc = float(res["E_xc"])
    E_ewald = float(res["E_ewald"])
    E_total = float(res["E_total"])
    energy_decomposition_error = float(E_total - (T_s + E_loc + E_H + E_xc + E_ewald))
    cell = np.diag(grid.lengths).astype(np.float64)
    volume = float(grid.volume)
    shape = tuple(int(x) for x in grid.shape)
    lengths = np.asarray(grid.lengths, float)
    ecut_min_Ry = float(np.min((np.pi * np.asarray(shape, float) / lengths) ** 2))
    ecut_corner_Ry = float(np.sum((np.pi * np.asarray(shape, float) / lengths) ** 2))
    kmesh = np.asarray(res["kmesh"], dtype=np.int64)
    nk = len(res["eval"] if "eval" in res else res["evals"])
    evals = np.asarray(res["evals"], dtype=np.float64)
    occs = np.asarray(res["occs"], dtype=np.float64)
    kinetic_bands = np.asarray(res["kinetic_bands"], dtype=np.float64)
    kfracs = np.asarray(res["kfracs"], dtype=np.float64)
    kweights = np.asarray(res["kweights"], dtype=np.float64)
    is_cluster = spec["kind"] == "vacuum_cluster"
    arrs = {
        "system_name": np.array(str(point_name)),
        "base_system_name": np.array(str(system)),
        "split": np.array(str(spec["split"])),
        "kind": np.array(str(spec["kind"])),
        "xc": np.array("lda,pz"),
        "pp_source": np.array(pp.source()),
        "pp_sha256": np.array(pp.sha256),
        "pp_file": np.array(pp.path.name),
        "pp_kind": np.array(pp.kind),
        "cell_bohr": cell,
        "grid_shape": np.asarray(shape, dtype=np.int64),
        "dV": np.array(grid.dV, dtype=np.float64),
        "N_elec": np.array(N_elec, dtype=np.float64),
        "n_atoms": np.array(len(grid.positions), dtype=np.int64),
        "positions_bohr": np.asarray(grid.positions, dtype=np.float64),
        "ion_charges": np.asarray(grid.Z_ion, dtype=np.float64),
        "periodic": np.array(True),
        "periodic_boundary": np.array(True),
        "isolated_cluster": np.array(bool(is_cluster)),
        "rho": rho,
        "tau_ks": tau,
        "tau_vw": tau_vw,
        "v_loc": vloc,
        "v_H": vH,
        "v_xc": vxc,
        "v_ks_eff": Vks,
        "T_s": np.array(T_s, dtype=np.float64),
        "T_s_orbital": np.array(T_s, dtype=np.float64),
        "T_s_grid": np.array(T_s_grid, dtype=np.float64),
        "T_vw": np.array(float(grid.dV * np.sum(tau_vw)), dtype=np.float64),
        "E_loc": np.array(E_loc, dtype=np.float64),
        "E_H": np.array(E_H, dtype=np.float64),
        "E_xc": np.array(E_xc, dtype=np.float64),
        "E_ewald": np.array(E_ewald, dtype=np.float64),
        "E_total": np.array(E_total, dtype=np.float64),
        "mu": np.array(float(res["mu"]), dtype=np.float64),
        "entropy_kB": np.array(float(res["entropy_S"]), dtype=np.float64),
        "TS_Ha": np.array(float(res["TS_Ha"]), dtype=np.float64),
        "free_energy_Ha": np.array(float(res["free_energy"]), dtype=np.float64),
        "evals": evals,
        "occs": occs,
        "kinetic_bands_Ha": kinetic_bands,
        "kfractions": kfracs,
        "kweights": kweights,
        "fixed_occupations": np.array(bool(spec["fixed_occ"])),
        "smearing_Ha": np.array(float(spec["smearing"]), dtype=np.float64),
        "kmesh": kmesh,
        "volume_bohr3": np.array(volume, dtype=np.float64),
        "ewald_alpha": np.array(float(SCF_EWALD_ALPHA), dtype=np.float64),
        "homo_Ha": np.array(-1e300 if res["homo"] is None else float(res["homo"])),
        "lumo_Ha": np.array(1e300 if res["lumo"] is None else float(res["lumo"])),
        "fixed_occ_gap_Ha": np.array(-1.0 if res["fixed_occ_gap"] is None else float(res["fixed_occ_gap"])),
        # diagnostics
        "nelec_grid": np.array(nelec_grid, dtype=np.float64),
        "nelec_abs_error": np.array(nelec_abs_error, dtype=np.float64),
        "ts_grid_abs_error": np.array(ts_grid_abs_error, dtype=np.float64),
        "energy_decomposition_error": np.array(energy_decomposition_error, dtype=np.float64),
        "scf_energy_residual_Ha": np.array(float(res["dE_last"]), dtype=np.float64),
        "scf_potential_residual_Ha": np.array(float(res["v_res"]), dtype=np.float64),
        "scf_density_residual": np.array(float(res["rho_res"]), dtype=np.float64),
        "davidson_residual_max": np.array(float(res["rnorm_max"]), dtype=np.float64),
        "band_identity_error": np.array(float(diag["band_identity_error"]), dtype=np.float64),
        "euler_weighted_rms": np.array(float(diag["euler_weighted_rms"]), dtype=np.float64),
        "euler_max_abs": np.array(float(diag["euler_max_abs"]), dtype=np.float64),
        "tau_identity_max_abs": np.array(float(diag["tau_identity_max_abs"]), dtype=np.float64),
        "v_P_exact": np.asarray(diag["vP"], dtype=np.float64),
        "v_W": np.asarray(diag["vW"], dtype=np.float64),
        "eig_term": np.asarray(diag["eig_term"], dtype=np.float64),
        "converged": np.array(bool(res["converged"])),
        "scf_converged": np.array(bool(res["scf_converged"])),
        "davidson_converged": np.array(bool(res["davidson_converged"])),
        "scf_iterations": np.array(int(res["it"]), dtype=np.int64),
        "ecutwfc_Ry_min": np.array(ecut_min_Ry, dtype=np.float64),
        "ecutwfc_Ry_grid_max": np.array(ecut_corner_Ry, dtype=np.float64),
        "elapsed_s": np.array(0.0 if elapsed_s is None else float(elapsed_s), dtype=np.float64),
    }
    if extra_meta:
        for k, v in extra_meta.items():
            if isinstance(v, str):
                arrs[k] = np.array(v)
            else:
                arrs[k] = np.asarray(v)
    np.savez_compressed(out_path, **arrs)
    rel_file = str(out_path.relative_to(out_dir)) if out_dir is not None else str(out_path)
    return dict(
        file=rel_file, system_name=str(point_name), base_system_name=str(system),
        split=spec["split"], volume_bohr3=volume,
        V0_bohr3=volume, E_total=E_total, E_free=float(res["free_energy"]),
        T_s=T_s, T_s_grid=T_s_grid, E_loc=E_loc, E_H=E_H, E_xc=E_xc,
        E_ewald=E_ewald, mu=float(res["mu"]), entropy_kB=float(res["entropy_S"]),
        TS_Ha=float(res["TS_Ha"]), n_atoms=int(len(grid.positions)),
        nelec_abs_error=nelec_abs_error, ts_grid_abs_error=ts_grid_abs_error,
        energy_decomposition_error=energy_decomposition_error,
        scf_energy_residual_Ha=float(res["dE_last"]),
        scf_potential_residual_Ha=float(res["v_res"]),
        scf_density_residual=float(res["rho_res"]),
        scf_iterations=int(res["it"]),
        davidson_residual_max=float(res["rnorm_max"]),
        band_identity_error=float(diag["band_identity_error"]),
        euler_weighted_rms=float(diag["euler_weighted_rms"]),
        euler_max_abs=float(diag["euler_max_abs"]),
        tau_identity_max_abs=float(diag["tau_identity_max_abs"]),
        converged=bool(res["converged"]),
        fixed_occ_gap_Ha=(None if res["fixed_occ_gap"] is None else float(res["fixed_occ_gap"])),
        grid_shape=list(shape), kmesh=[int(x) for x in kmesh],
        ecutwfc_Ry_min=ecut_min_Ry, ecutwfc_Ry_grid_max=ecut_corner_Ry,
    )


# ---------------------------------------------------------------------------
# EOS fitting helpers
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
    E_offset = float(np.min(E))
    dE = E - E_offset
    imin = int(np.argmin(dE))
    lo = max(0, imin - 1)
    hi = min(len(V), imin + 2)
    vmid = float(np.mean(V))
    vscale = float(max(V.max() - V.min(), 1e-12))
    x = (V - vmid) / vscale
    try:
        q = np.polyfit(x[lo:hi], dE[lo:hi], 2)
        x0 = -q[1] / (2.0 * q[0]) if q[0] > 0 else x[imin]
        V0_0 = vmid + x0 * vscale
        B0_0 = max(2.0 * q[0] * V0_0 / vscale ** 2, 1e-5)
    except Exception:
        V0_0, B0_0 = float(V[imin]), 1e-3
    V0_0 = float(np.clip(V0_0, V.min() * 0.7, V.max() * 1.3))
    p0 = np.array([E_offset + float(dE[imin]), V0_0, B0_0, 4.0], dtype=float)
    lb = np.array([E_offset + float(dE.min()) - 1.0, V.min() * 0.5, 1e-7, -20.0])
    ub = np.array([E_offset + float(dE.max()) + 1.0, V.max() * 1.5, 5.0, 30.0])

    def residual(p):
        return bm3_energy(V, *p) - E

    sol = least_squares(residual, p0, bounds=(lb, ub), max_nfev=10000,
                        xtol=1e-15, ftol=1e-15, gtol=1e-15)
    E0, V0, B0, Bp = [float(x_) for x_ in sol.x]
    fit_rms = float(np.sqrt(np.mean(sol.fun ** 2)))
    return dict(
        E0_Ha=E0, V0_bohr3=V0, B0_Ha_bohr3=B0,
        B0_GPa=B0 * HA_BOHR3_TO_GPA, B0_prime=Bp,
        fit_rms_Ha=fit_rms,
        V0_per_atom_bohr3=V0 / n_atoms,
        E0_per_atom_Ha=E0 / n_atoms,
    )


def quadratic_min(volumes, energies):
    V = np.asarray(volumes, float)
    E = np.asarray(energies, float)
    order = np.argsort(V); V = V[order]; E = E[order]
    vmid = float(np.mean(V)); vscale = float(V.max() - V.min())
    x = (V - vmid) / vscale
    E_off = float(np.mean(E)); dE = E - E_off
    coeff = np.polyfit(x, dE, 2)
    if coeff[0] <= 0:
        raise RuntimeError("quadratic refinement curvature is not positive")
    x0 = -coeff[1] / (2.0 * coeff[0])
    V0 = vmid + x0 * vscale
    if not (V.min() < V0 < V.max()):
        raise RuntimeError(f"quadratic vertex {V0} outside refinement bracket {V.min()}..{V.max()}")
    B0 = 2.0 * coeff[0] / vscale ** 2 * V0
    return float(V0), float(B0), dict(volumes=[float(v) for v in V], energies=[float(e) for e in E],
                                      V0_quad_bohr3=float(V0), B0_quad_GPa=float(B0 * HA_BOHR3_TO_GPA))


# ---------------------------------------------------------------------------
# Worker tasks
# ---------------------------------------------------------------------------

def task_eos_chain(task):
    system = task["system"]
    out_dir = Path(task["out_dir"])
    spec = _spec_for(system)
    base = float(spec["base_volume"])
    n_atoms = int(spec["n_atoms"])
    # 3-point production-level refinement around base volume (+/-5%).
    factors = (0.95, 1.00, 1.05)
    ref_vols = [base * f for f in factors]
    ref_energies = []
    state = None
    center_state = None
    for V in ref_vols:
        res, _, state = run_scf_point(system, V, out_dir, state=state, verbose=False)
        ref_energies.append(float(res["E_total"]))
        if abs(V - base) < 1e-9:
            center_state = state
    V0_ref, B0_ref_Ha, ref_meta = quadratic_min(ref_vols, ref_energies)
    # Final seven-point EOS spanning 0.85..1.15 V0_ref.
    ratios = [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]
    order = [1.00, 1.05, 1.10, 1.15, 0.95, 0.90, 0.85]
    summaries = {}
    points = []
    state = center_state
    for ratio in order:
        V = V0_ref * ratio
        point_name = f"{system}_v{ratio:.3f}"
        out_path = out_dir / f"{point_name}.npz"
        if abs(ratio - 0.95) < 1e-12:
            state = center_state
        res, summary, new_state = run_scf_point(
            system, V, out_dir, state=state, verbose=False,
            save_path=out_path, point_name=point_name,
            extra_meta={"volume_ratio_to_nominal": float(ratio), "eos_point": 1},
        )
        summaries[ratio] = summary
        points.append(summary)
        state = new_state
        if abs(ratio - 1.00) < 1e-12:
            center_state = new_state
    # Ensure sorted by volume
    points = sorted(points, key=lambda r: r["volume_bohr3"])
    vols = np.array([r["volume_bohr3"] for r in points], float)
    engs = np.array([r["E_total"] for r in points], float)
    fit = fit_birch_murnaghan(vols, engs, n_atoms=n_atoms)
    # Explicit equilibrium calculation at fitted V0.
    eq_name = f"{system}_eq"
    eq_path = out_dir / f"{eq_name}.npz"
    res_eq, eq_summary, _ = run_scf_point(
        system, float(fit["V0_bohr3"]), out_dir, state=center_state,
        verbose=False, save_path=eq_path, point_name=eq_name,
        extra_meta={"equilibrium_point": 1},
    )
    return dict(
        system=system, n_atoms=n_atoms, fit=fit, points=points, eq=eq_summary,
        refinement=ref_meta,
        actual_ratios=[float(v / fit["V0_bohr3"]) for v in vols],
    )


def task_refine_equilibrium(task):
    """Locate equilibrium volume for a non-EOS periodic system (Al_bcc)."""
    system = task["system"]
    out_dir = Path(task["out_dir"])
    spec = _spec_for(system)
    base = float(spec["base_volume"])
    n_atoms = int(spec["n_atoms"])
    factors = (0.95, 1.00, 1.05)
    vols = [base * f for f in factors]
    energies = []
    state = None
    for V in vols:
        res, _, state = run_scf_point(system, V, out_dir, state=state, verbose=False)
        energies.append(float(res["E_total"]))
    V0_final, B0_Ha, ref_meta = quadratic_min(vols, energies)
    point_name = system
    out_path = out_dir / f"{point_name}.npz"
    res, summary, _ = run_scf_point(
        system, V0_final, out_dir, state=state, verbose=False,
        save_path=out_path, point_name=point_name,
        extra_meta={"equilibrium_point": 1},
    )
    return dict(system=system, n_atoms=n_atoms, summary=summary,
                refinement=ref_meta, V0_final=V0_final,
                B0_quad_GPa=float(B0_Ha * HA_BOHR3_TO_GPA))


def task_beta_scan(task):
    """One unsaved SCF point for Si_betaSn cell-shape/volume refinement."""
    system = "Si_betaSn"
    out_dir = Path(task["out_dir"])
    V = float(task["volume"])
    ca = float(task["c_over_a"])
    overrides = {"c_over_a": ca}
    res, _, _ = run_scf_point(system, V, out_dir, state=None, overrides=overrides, verbose=False)
    return dict(volume=V, c_over_a=ca, E_total=float(res["E_total"]),
                E_per_atom=float(res["E_total"] / 4.0))


def task_beta_final(task):
    system = "Si_betaSn"
    out_dir = Path(task["out_dir"])
    V = float(task["volume"])
    ca = float(task["c_over_a"])
    spec = _spec_for(system, {"c_over_a": ca})
    out_path = out_dir / f"{system}.npz"
    res, summary, _ = run_scf_point(
        system, V, out_dir, state=None, overrides={"c_over_a": ca}, verbose=False,
        save_path=out_path, point_name=system,
        extra_meta={"equilibrium_point": 1, "c_over_a": float(ca)},
    )
    return dict(system=system, c_over_a=ca, volume=V, summary=summary)


def task_cluster(task):
    system = task["system"]
    out_dir = Path(task["out_dir"])
    spec = _spec_for(system)
    out_path = out_dir / f"{system}.npz"
    res, summary, _ = run_scf_point(
        system, float(spec["base_volume"]), out_dir, state=None, verbose=False,
        save_path=out_path, point_name=system,
        extra_meta={"box_bohr": float(spec["box_bohr"]),
                    "cluster_bond_bohr": float(spec["cluster_bond_bohr"])},
    )
    return summary


# ---------------------------------------------------------------------------
# Provenance / bundle writing / audit
# ---------------------------------------------------------------------------

def copy_pseudopotentials(source_dir: Path, out_dir: Path):
    """Copy and hash-verify exact raw PP files and provenance docs into bundle."""
    source_dir = Path(source_dir)
    pp_root = out_dir / "pseudopotentials"
    (pp_root / "recpot").mkdir(parents=True, exist_ok=True)
    (pp_root / "real_lps").mkdir(parents=True, exist_ok=True)
    (pp_root / "upf_ofpp").mkdir(parents=True, exist_ok=True)
    src_map = {
        "recpot/al.lda.recpot": source_dir / "al.lda.recpot",
        "recpot/li.lda.recpot": source_dir / "li.lda.recpot",
        "recpot/mg.lda.recpot": source_dir / "mg.lda.recpot",
        "recpot/si.lda.recpot": source_dir / "si.lda.recpot",
        "real_lps/al.lda.lps": source_dir / "real" / "al.lda.lps",
        "real_lps/li.lda.lps": source_dir / "real" / "li.lda.lps",
        "real_lps/mg.lda.lps": source_dir / "real" / "mg.lda.lps",
        "real_lps/si.lda.lps": source_dir / "real" / "si.lda.lps",
        "upf_ofpp/al.lda.upf": source_dir / "upf" / "al.lda.upf",
        "upf_ofpp/li.lda.upf": source_dir / "upf" / "li.lda.upf",
        "upf_ofpp/mg.lda.upf": source_dir / "upf" / "mg.lda.upf",
        "upf_ofpp/si.lda.upf": source_dir / "upf" / "si.lda.upf",
        "BLPSLibrary_README.md": source_dir / "BLPSLibrary_README.md",
        "BLPSLibrary_LICENSE.md": source_dir / "BLPSLibrary_LICENSE.md",
        "OFPP_EAC_README.md": source_dir / "OFPP_EAC_README.md",
    }
    files_meta = {}
    for rel, src in src_map.items():
        if not src.is_file():
            raise FileNotFoundError(f"missing source pseudopotential/provenance file: {src}")
        dst = pp_root / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        digest = sha256_file(dst)
        if rel in EXPECTED_FILES and digest != EXPECTED_FILES[rel]:
            raise RuntimeError(f"pseudopotential hash mismatch for {rel}: {digest} != {EXPECTED_FILES[rel]}")
        files_meta[rel] = dict(sha256=digest, bytes=dst.stat().st_size)
    prov = {
        "dataset": "reference_data_blps_bundle",
        "pseudopotential_family": "Huang-Carter bulk-derived local pseudopotential (BLPS), LDA family",
        "xc": "LDA Perdew-Zunger 1981 (spin-unpolarized)",
        "primary_representation": "reciprocal-space .recpot (CASTEP/PROFESS/DFTpy format) evaluated directly on the FFT grid",
        "pinned_sources": {
            "PrincetonUniversity/BLPSLibrary": {
                "repo": "https://github.com/PrincetonUniversity/BLPSLibrary",
                "commit": BLPS_LIB_COMMIT,
                "paths": {
                    "recpot/al.lda.recpot": "LDA/reci/al.lda.recpot",
                    "recpot/li.lda.recpot": "LDA/reci/li.lda.recpot",
                    "recpot/mg.lda.recpot": "LDA/reci/mg.lda.recpot",
                    "recpot/si.lda.recpot": "LDA/reci/si.lda.recpot",
                    "real_lps/al.lda.lps": "LDA/real/al.lda.lps",
                    "real_lps/li.lda.lps": "LDA/real/li.lda.lps",
                    "real_lps/mg.lda.lps": "LDA/real/mg.lda.lps",
                    "real_lps/si.lda.lps": "LDA/real/si.lda.lps",
                    "BLPSLibrary_README.md": "README.md",
                    "BLPSLibrary_LICENSE.md": "LICENSE.md",
                },
                "license": "Creative Commons Attribution-NoDerivatives 4.0",
                "note": "Primary Carter-group BLPS library. The four .recpot files used here are byte-identical to the DFTpy mirror below.",
            },
            "Quantum-MultiScale/DFTpy": {
                "repo": "https://github.com/Quantum-MultiScale/DFTpy",
                "commit": DFTPY_COMMIT,
                "paths": {
                    "recpot/al.lda.recpot": "examples/DATA/al.lda.recpot",
                    "recpot/li.lda.recpot": "examples/DATA/li.lda.recpot",
                    "recpot/mg.lda.recpot": "examples/DATA/mg.lda.recpot",
                    "recpot/si.lda.recpot": "examples/DATA/si.lda.recpot",
                },
                "note": "Official DFTpy examples/DATA mirror; identical SHA-256 to Princeton BLPSLibrary.",
            },
            "Quantum-MultiScale/OFPP": {
                "repo": "https://github.com/Quantum-MultiScale/OFPP",
                "commit": OFPP_COMMIT,
                "paths": {
                    "upf_ofpp/al.lda.upf": "EAC/upf/blps/al.lda.upf",
                    "upf_ofpp/li.lda.upf": "EAC/upf/blps/li.lda.upf",
                    "upf_ofpp/mg.lda.upf": "EAC/upf/blps/mg.lda.upf",
                    "upf_ofpp/si.lda.upf": "EAC/upf/blps/si.lda.upf",
                    "OFPP_EAC_README.md": "EAC/README.md",
                },
                "note": "Supplementary LDA UPF representation of the same BLPSs (functional=LDA corrected; dummy zero nonlocal projector; no NLCC). Not used to build v_loc.",
            },
        },
        "conversion": {
            "recpot_raw_unit": "eV*Angstrom^3",
            "raw_to_Ha_bohr3_factor": RECPOT_RAW_TO_HA_BOHR3,
            "DFTpy_Ha_eV": DFTPY_HA_TO_EV,
            "DFTpy_Bohr_Ang": DFTPY_BOHR_TO_ANG,
            "q_grid": "q_i = i * qmax/(N-1), qmax = gmax_header * DFTpy_Bohr_Ang (bohr^-1)",
            "v_form_factor": "v(q>0) = v_sr(q) - 4*pi*Z/q^2; v(0) = v_sr(0) = raw[0]*factor",
            "G0_convention": "V_loc(G=0) = N_atoms * v_sr(0) / Omega",
            "note": "Z inferred from -v(q1)*q1^2/(4*pi) agrees with 3,1,2,4 to <2e-4.",
        },
        "files": files_meta,
        "cross_checks": {
            "Al_recpot_vs_Al_psp_upf": "v_sr(0): recpot 25.088526 Ha*bohr^3 vs radial Fourier transform 25.088525965 (diff 1.5e-5 Ha*bohr^3 max q=0.1..15; rms rel 1.4e-6 q=1..10)",
            "Si_recpot_vs_OFPP_si_upf": "v_sr(0): recpot 24.6418277 vs radial 24.6445178 (relative 1.1e-4); max abs diff q>=0.1 2.2e-3 Ha*bohr^3, rms rel q=1..10 3.2e-5",
            "radial_LPS_vs_OFPP_UPF": "all four species agree to <=4.5e-16 Ha on identical 1601-point radial grid",
        },
        "citations": [
            "C. Huang and E. A. Carter, Transferable local pseudopotentials for magnesium, aluminum and silicon, Phys. Chem. Chem. Phys. 10, 7109 (2008), doi:10.1039/B810407G",
            "B. Zhou, Y. A. Wang and E. A. Carter, Transferable local pseudopotentials derived via inversion of the Kohn-Sham equations in a bulk environment, Phys. Rev. B 69, 125109 (2004), doi:10.1103/PhysRevB.69.125109",
            "Princeton University BLPSLibrary, commit " + BLPS_LIB_COMMIT + ", Creative Commons Attribution-NoDerivatives 4.0",
        ],
    }
    (pp_root / "PROVENANCE.json").write_text(json.dumps(prov, indent=2) + "\n")
    readme = f"""# Pseudopotentials

This directory archives the exact raw published Huang-Carter BLPS files used
for the KS-DFT reference calculations, with pinned provenance and SHA-256
checksums (see `PROVENANCE.json`).

- `recpot/`: the four reciprocal-space LDA BLPS tables (`al/li/mg/si.lda.recpot`)
  actually read by `generate_blps_ks_references.py`. They are byte-identical to
  PrincetonUniversity/BLPSLibrary commit `{BLPS_LIB_COMMIT}` (LDA/reci) and
  Quantum-MultiScale/DFTpy commit `{DFTPY_COMMIT}` (examples/DATA).
- `real_lps/`: original real-space radial LDA BLPS grids (ABINIT `.lps`),
  archived for cross-checking only.
- `upf_ofpp/`: OFPP LDA `.upf` representations (corrected `functional="LDA"`,
  dummy zero nonlocal projector, no NLCC), archived for cross-checking only.
- `BLPSLibrary_README.md`, `BLPSLibrary_LICENSE.md`, `OFPP_EAC_README.md`:
  upstream notices/licenses. The BLPS files are CC BY-ND 4.0.

Conversion used by the generator (matching DFTpy's RECPOT reader):
`v[Ha*bohr^3] = raw[eV*Ang^3] / ({DFTPY_HA_TO_EV} * {DFTPY_BOHR_TO_ANG}^3)`,
`q[bohr^-1] = linspace(0, gmax_header * {DFTPY_BOHR_TO_ANG}, N)`,
`v_sr(q>0) = v(q) + 4*pi*Z/q^2`, `v_sr(0) = v(0)`.
"""
    (pp_root / "README.md").write_text(readme)
    return prov


def write_bundle_readme(out_dir: Path, manifest):
    txt = """# Genuine Huang-Carter BLPS KS-DFT reference bundle

Converged LDA-PZ Kohn-Sham DFT reference data for external validation of
orbital-free DFT functionals, computed with genuine published Huang-Carter
BLPS local pseudopotentials (tabulated `.recpot`, archived in
`pseudopotentials/`) on uniform 3D FFT grids.

Contents:
- `<system>_v0.850.npz` ... `<system>_v1.150.npz`: seven-point EOS points
  (Al_fcc, Li_bcc, Mg_fcc, Si_diamond), spanning 0.85-1.15 of the fitted V0.
- `<system>_eq.npz`: explicit equilibrium calculation at the Birch-Murnaghan
  fitted V0 for the four EOS systems.
- `Al_bcc.npz`, `Si_betaSn.npz`, `Al4_cluster_box.npz`, `Si2_dimer_box.npz`.
- `<system>_eos.json`: EOS volumes/energies and Birch-Murnaghan fit.
- `manifest.json`: metadata, physical sanity gates, SHA-256 of every other file.
- `pseudopotentials/`: raw BLPS files, provenance, checksums, upstream licenses.

Schema: exact solids_v3 fields (`system_name`, `xc`, `pp_source`, `cell_bohr`,
`grid_shape`, `dV`, `N_elec`, `n_atoms`, `positions_bohr`, `rho`, `tau_ks`,
`tau_vw`, `v_loc`, `v_H`, `v_xc`, `v_ks_eff`, `T_s`, `E_loc`, `E_H`, `E_xc`,
`E_ewald`, `E_total`, `mu`) plus independent diagnostics (`T_s_grid`,
`evals`, `occs`, `kinetic_bands_Ha`, `kweights`, `free_energy_Ha`, residuals).

Conventions: all quantities in atomic units (Ha, bohr, bohr^3). Spin-unpolarized
restricted KS. Metals use Fermi-Dirac smearing 0.01 Ha and 8x8x8 MP meshes;
diamond Si uses fixed occupations and 6x6x6; clusters are Gamma-only in an
18-bohr periodic FFT box (finite-size / spin-unpolarized model noted in
manifest). `E_total = T_s + E_loc + E_H + E_xc + E_ewald` is the internal
energy; `free_energy_Ha = E_total - TS_Ha` is also stored.
"""
    (Path(out_dir) / "README.md").write_text(txt)


def _load_npz_audit(path: Path):
    d = np.load(path, allow_pickle=False)
    return d


def validate_and_gate(out_dir: Path, manifest: dict):
    """Read back every NPZ/JSON and enforce numerical exactness + physical gates."""
    out_dir = Path(out_dir)
    failures = []
    warnings = []
    metrics = {"files": {}, "eos": {}}

    # ---- Required schema / exactness fields --------------------------------
    core_fields = """system_name base_system_name split kind xc pp_source cell_bohr
grid_shape dV N_elec n_atoms positions_bohr ion_charges periodic rho tau_ks
tau_vw v_loc v_H v_xc v_ks_eff T_s T_s_grid T_vw E_loc E_H E_xc E_ewald E_total
mu volume_bohr3 smearing_Ha kmesh nelec_grid nelec_abs_error ts_grid_abs_error
energy_decomposition_error scf_energy_residual_Ha scf_potential_residual_Ha
scf_density_residual davidson_residual_max band_identity_error
free_energy_Ha entropy_kB TS_Ha evals occs kinetic_bands_Ha kweights
fixed_occupations converged scf_converged davidson_converged evals""".split()
    gridded = ["rho", "tau_ks", "tau_vw", "v_loc", "v_H", "v_xc", "v_ks_eff"]
    npz_files = sorted(out_dir.glob("*.npz"))
    if not npz_files:
        failures.append(("no_npz", "bundle contains no .npz files"))
    max_exact = {"nelec": 0.0, "ts_grid": 0.0, "decomp": 0.0,
                 "v_ks": 0.0, "vH_recompute": 0.0, "vxc_recompute": 0.0,
                 "tau_vw_recompute": 0.0, "E_loc_recompute": 0.0,
                 "E_H_recompute": 0.0, "E_xc_recompute": 0.0,
                 "E_ewald_recompute": 0.0, "band_identity": 0.0,
                 "T_s_orbital": 0.0, "occupation_recompute": 0.0,
                 "max_residual": 0.0}
    for path in npz_files:
        rel = path.name
        d = _load_npz_audit(path)
        missing = [k for k in core_fields if k not in d.files]
        if missing:
            failures.append(("schema", f"{rel}: missing {missing}"))
            continue
        if any(d[k].dtype.hasobject for k in d.files):
            failures.append(("object_array", rel)); continue
        for k in d.files:
            if d[k].dtype.kind in "fc" and not np.all(np.isfinite(d[k])):
                failures.append(("nonfinite", f"{rel}:{k}"))
        shape = tuple(int(x) for x in d["grid_shape"])
        for k in gridded:
            if d[k].shape != shape:
                failures.append(("field_shape", f"{rel}:{k}={d[k].shape} != {shape}"))
        cell = np.asarray(d["cell_bohr"], float)
        lengths = np.diag(cell)
        if cell.shape != (3, 3) or np.max(np.abs(cell - np.diag(lengths))) > 1e-10 or np.any(lengths <= 0):
            failures.append(("cell", rel)); continue
        vol = float(np.prod(lengths))
        dV = float(d["dV"])
        npts = int(np.prod(shape))
        rho = np.asarray(d["rho"], float)
        tau = np.asarray(d["tau_ks"], float)
        tauvw = np.asarray(d["tau_vw"], float)
        vloc = np.asarray(d["v_loc"], float)
        vH = np.asarray(d["v_H"], float)
        vxc = np.asarray(d["v_xc"], float)
        Vks = np.asarray(d["v_ks_eff"], float)
        N = float(d["N_elec"]); nat = int(d["n_atoms"])
        if abs(vol - float(d["volume_bohr3"])) > 1e-8:
            failures.append(("volume", f"{rel}: {abs(vol-float(d['volume_bohr3']))}"))
        if abs(dV - vol / npts) > 1e-12:
            failures.append(("dV", rel))
        nelec = abs(float(np.sum(rho)) * dV - N)
        ts_grid = abs(float(np.sum(tau)) * dV - float(d["T_s"]))
        ts_stored = abs(float(d["T_s_grid"]) - float(d["T_s"]))
        decomp = abs(float(d["E_total"]) - sum(float(d[k]) for k in ["T_s", "E_loc", "E_H", "E_xc", "E_ewald"]))
        max_exact["nelec"] = max(max_exact["nelec"], nelec)
        max_exact["ts_grid"] = max(max_exact["ts_grid"], ts_grid)
        max_exact["decomp"] = max(max_exact["decomp"], decomp)
        max_exact["v_ks"] = max(max_exact["v_ks"], float(np.max(np.abs(Vks - (vloc + vH + vxc)))))
        if nelec >= 1e-8: failures.append(("nelec_exactness", f"{rel}: {nelec}"))
        if ts_grid >= 1e-4: failures.append(("ts_grid_exactness", f"{rel}: {ts_grid}"))
        if ts_stored >= 1e-8: failures.append(("ts_grid_stored", f"{rel}: {ts_stored}"))
        if decomp >= 1e-7: failures.append(("energy_exactness", f"{rel}: {decomp}"))
        if abs(dV * float(np.sum(tauvw)) - float(d["T_vw"])) > 1e-8:
            failures.append(("T_vw", rel))
        if np.min(rho) < -1e-12 or np.min(tau) < -1e-12 or np.min(tauvw) < -1e-12:
            failures.append(("nonnegativity", rel))
        eps, vxc_ref = lda_pz(rho)
        max_exact["vxc_recompute"] = max(max_exact["vxc_recompute"], float(np.max(np.abs(vxc_ref - vxc))))
        max_exact["E_xc_recompute"] = max(max_exact["E_xc_recompute"], abs(float(np.sum(rho * eps) * dV) - float(d["E_xc"])))
        axes = [2 * np.pi * np.fft.fftfreq(shape[i], d=lengths[i] / shape[i]) for i in range(3)]
        GX, GY, GZ = np.meshgrid(*axes, indexing="ij")
        G2 = GX ** 2 + GY ** 2 + GZ ** 2
        rho_g = sfft.fftn(rho) / npts
        vh_g = np.zeros_like(rho_g)
        m = G2 > 1e-16
        vh_g[m] = 4 * np.pi * rho_g[m] / G2[m]
        vh_ref = np.real(sfft.ifftn(vh_g)) * npts
        max_exact["vH_recompute"] = max(max_exact["vH_recompute"], float(np.max(np.abs(vh_ref - vH))))
        u = np.sqrt(np.maximum(rho, 0.0))
        ug = sfft.fftn(u)
        grad2 = np.zeros(shape)
        for Gc in (GX, GY, GZ):
            grad = np.real(sfft.ifftn(1j * Gc * ug))
            grad2 += grad * grad
        max_exact["tau_vw_recompute"] = max(max_exact["tau_vw_recompute"], float(np.max(np.abs(0.5 * grad2 - tauvw))))
        max_exact["E_loc_recompute"] = max(max_exact["E_loc_recompute"], abs(float(np.sum(rho * vloc) * dV) - float(d["E_loc"])))
        max_exact["E_H_recompute"] = max(max_exact["E_H_recompute"], abs(0.5 * float(np.sum(rho * vH) * dV) - float(d["E_H"])))
        eew = ewald_energy(d["positions_bohr"], d["ion_charges"], lengths,
                           alpha=float(d["ewald_alpha"]) if "ewald_alpha" in d else 0.8)
        max_exact["E_ewald_recompute"] = max(max_exact["E_ewald_recompute"], abs(float(eew) - float(d["E_ewald"])))
        for k in ("vH_recompute", "vxc_recompute"):
            if max_exact[k] > 1e-9:
                failures.append((k, f"{rel}: {max_exact[k]}"))
        if max_exact["tau_vw_recompute"] > 1e-8: failures.append(("tau_vw_recompute", rel))
        for k in ("E_loc_recompute", "E_H_recompute", "E_xc_recompute", "E_ewald_recompute"):
            if max_exact[k] > 1e-7: failures.append((k, f"{rel}: {max_exact[k]}"))
        e_res = float(d["scf_energy_residual_Ha"])
        p_res = float(d["scf_potential_residual_Ha"])
        r_res = float(d["scf_density_residual"])
        d_res = float(d["davidson_residual_max"])
        max_exact["max_residual"] = max(max_exact["max_residual"], e_res, p_res, r_res, d_res)
        if e_res > 1e-11:
            failures.append(("convergence_energy", f"{rel}: {e_res} > 1e-11"))
        if max(p_res, r_res) > 1e-8:
            failures.append(("convergence_residual", f"{rel}: v={p_res} r={r_res} > 1e-8"))
        if d_res > 1e-8:
            failures.append(("convergence_davidson", f"{rel}: {d_res} > 1e-8"))
        if not bool(d["converged"]) or not bool(d["scf_converged"]):
            failures.append(("not_converged_flag", rel))
        max_exact["band_identity"] = max(max_exact["band_identity"], abs(float(d["band_identity_error"])))
        # Independent orbital T_s and band/occupation checks from stored arrays.
        occ = np.asarray(d["occs"], float); kweights = np.asarray(d["kweights"], float)
        tband = np.asarray(d["kinetic_bands_Ha"], float); evals = np.asarray(d["evals"], float)
        if abs(float(kweights.sum()) - 1.0) > 1e-12:
            failures.append(("kweights", rel))
        ts_ind = float(np.sum(2.0 * kweights[:, None] * occ * tband))
        max_exact["T_s_orbital"] = max(max_exact["T_s_orbital"], abs(ts_ind - float(d["T_s"])))
        if max_exact["T_s_orbital"] >= 1e-4:
            failures.append(("orbital_kinetic_exactness", f"{rel}: {max_exact['T_s_orbital']}"))
        band_sum = float(np.sum(2.0 * kweights[:, None] * occ * evals))
        eband = band_sum - float(d["E_H"]) + float(d["E_xc"]) - dV * float(np.sum(rho * vxc)) + float(d["E_ewald"])
        if abs(eband - float(d["E_total"])) > 1e-7:
            failures.append(("band_identity", f"{rel}: {abs(eband-float(d['E_total']))}"))
        if float(d["smearing_Ha"]) > 0.0 and not bool(d["fixed_occupations"]):
            x = np.clip((evals - float(d["mu"])) / float(d["smearing_Ha"]), -80, 80)
            expected = 1.0 / (1.0 + np.exp(x))
            occ_err = float(np.max(np.abs(expected - occ)))
            max_exact["occupation_recompute"] = max(max_exact["occupation_recompute"], occ_err)
            if occ_err > 1e-8:
                failures.append(("occupations", f"{rel}: {occ_err}"))
        src = str(d["pp_source"])
        if "recpot" not in src.lower() or "fiolhais" in src.lower() or "gnh-form" in src.lower():
            failures.append(("not_genuine_recpot", f"{rel}: {src}"))
        metrics["files"][rel] = dict(base_system_name=str(d["base_system_name"]),
                                     n_atoms=nat, E_total=float(d["E_total"]),
                                     E_free=float(d["free_energy_Ha"]),
                                     n_atoms_full=nat)

    # ---- EOS fits and physical sanity gates --------------------------------
    fits = {}
    for system in ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"):
        jp = out_dir / f"{system}_eos.json"
        if not jp.is_file():
            failures.append(("eos_missing", system)); continue
        data = json.loads(jp.read_text())
        V = np.asarray(data["volumes"], float)
        E = np.asarray(data["energies"], float)
        nat = int(data["n_atoms"])
        if len(V) != 7 or len(E) != 7:
            failures.append(("eos_seven_points", system)); continue
        fit = fit_birch_murnaghan(V, E, n_atoms=nat)
        fits[system] = fit
        ratios = V / fit["V0_bohr3"]
        metrics["eos"][system] = dict(fit, ratio_min=float(ratios.min()), ratio_max=float(ratios.max()))
        if abs(ratios.min() - 0.85) > 0.02 or abs(ratios.max() - 1.15) > 0.02:
            failures.append(("eos_span", f"{system}: {ratios.min()}..{ratios.max()}"))
        if abs(fit["V0_bohr3"] - float(data["V0_bohr3"])) > 1e-5 * max(1.0, abs(fit["V0_bohr3"])):
            failures.append(("eos_refit_V0", system))
        if abs(fit["B0_GPa"] - float(data["B0_GPa"])) > 1e-4 * max(1.0, abs(fit["B0_GPa"])):
            failures.append(("eos_refit_B0", system))
        if not (np.sort(V)[2] < fit["V0_bohr3"] < np.sort(V)[-3]):
            failures.append(("eos_central_bracket", system))
    # Physical gates
    gates = {
        "Al_fcc": dict(B0=(65.0, 95.0), V0=(95.0, 118.0)),
        "Si_diamond": dict(B0=(80.0, 110.0), V0=(120.0, 145.0)),
        "Li_bcc": dict(B0=(10.0, 18.0)),
        "Mg_fcc": dict(B0=(30.0, 45.0)),
    }
    for system, limits in gates.items():
        if system not in fits:
            continue
        f = fits[system]
        if not (limits["B0"][0] <= f["B0_GPa"] <= limits["B0"][1]):
            failures.append(("physical_B0", f"{system}: {f['B0_GPa']} not in {limits['B0']}"))
        if "V0" in limits and not (limits["V0"][0] <= f["V0_per_atom_bohr3"] <= limits["V0"][1]):
            failures.append(("physical_V0", f"{system}: {f['V0_per_atom_bohr3']} not in {limits['V0']}"))

    def eq_energy_per_atom(system):
        for p in (out_dir / f"{system}_eq.npz", out_dir / f"{system}.npz"):
            if p.is_file():
                d = _load_npz_audit(p)
                return float(d["E_total"]) / int(d["n_atoms"])
        return None

    phase_results = {}
    if "Al_fcc" in fits:
        e_bcc = eq_energy_per_atom("Al_bcc")
        if e_bcc is None:
            failures.append(("phase_missing", "Al_bcc"))
        else:
            dE_fit = (e_bcc - fits["Al_fcc"]["E0_per_atom_Ha"]) * HA_TO_EV
            dE_eq = (e_bcc - eq_energy_per_atom("Al_fcc")) * HA_TO_EV
            d_bcc = _load_npz_audit(out_dir / "Al_bcc.npz")
            d_fcc = _load_npz_audit(out_dir / "Al_fcc_eq.npz")
            dF = ((float(d_bcc["free_energy_Ha"]) / int(d_bcc["n_atoms"])) -
                  (float(d_fcc["free_energy_Ha"]) / int(d_fcc["n_atoms"]))) * HA_TO_EV
            phase_results["Al_bcc_minus_fcc"] = dict(dE_eV_atom_fit=dE_fit, dE_eV_atom_eq=dE_eq,
                                                      dF_eV_atom=dF)
            if dE_fit <= 0.010 or dE_eq <= 0.010:
                failures.append(("Al_phase_order", f"dE_fit={dE_fit}, dE_eq={dE_eq} eV/atom, require >0.010"))
    if "Si_diamond" in fits:
        e_beta = eq_energy_per_atom("Si_betaSn")
        if e_beta is None:
            failures.append(("phase_missing", "Si_betaSn"))
        else:
            dE_fit = (e_beta - fits["Si_diamond"]["E0_per_atom_Ha"]) * HA_TO_EV
            dE_eq = (e_beta - eq_energy_per_atom("Si_diamond")) * HA_TO_EV
            d_b = _load_npz_audit(out_dir / "Si_betaSn.npz")
            d_d = _load_npz_audit(out_dir / "Si_diamond_eq.npz")
            dF = ((float(d_b["free_energy_Ha"]) / int(d_b["n_atoms"])) -
                  (float(d_d["free_energy_Ha"]) / int(d_d["n_atoms"]))) * HA_TO_EV
            phase_results["Si_betaSn_minus_diamond"] = dict(dE_eV_atom_fit=dE_fit, dE_eV_atom_eq=dE_eq,
                                                             dF_eV_atom=dF)
            if dE_fit <= 0.100 or dE_eq <= 0.100:
                failures.append(("Si_phase_order", f"dE_fit={dE_fit}, dE_eq={dE_eq} eV/atom, require >0.100"))
    metrics["phase_ordering"] = phase_results
    metrics["max_exactness_errors"] = max_exact
    metrics["failures"] = [{"code": c, "message": m} for c, m in failures]
    metrics["warnings"] = warnings
    metrics["status"] = "PASS" if not failures else "FAIL"
    return metrics


def write_eos_json(path: Path, chain_result, system, spec, out_dir: Path):
    fit = chain_result["fit"]
    n_atoms = int(spec["n_atoms"])
    points = chain_result["points"]
    eq = chain_result["eq"]
    vols = [float(r["volume_bohr3"]) for r in points]
    engs = [float(r["E_total"]) for r in points]
    ratios = [float(v / fit["V0_bohr3"]) for v in vols]
    obj = {
        "system_name": system,
        "split": spec["split"],
        "xc": "lda,pz",
        "pp_source": load_pp(spec["element"], _pp_dir(out_dir)).source(),
        "n_atoms": n_atoms,
        "energy_unit": "Ha",
        "volume_unit": "bohr^3",
        "volumes": vols,
        "energies": engs,
        "volumes_bohr3_per_atom": [v / n_atoms for v in vols],
        "energies_Ha_per_atom": [e / n_atoms for e in engs],
        "V0_bohr3": fit["V0_bohr3"],
        "B0_GPa": fit["B0_GPa"],
        "E0_Ha": fit["E0_Ha"],
        "B0_Ha_bohr3": fit["B0_Ha_bohr3"],
        "B0_prime": fit["B0_prime"],
        "V0_per_atom_bohr3": fit["V0_per_atom_bohr3"],
        "E0_per_atom_Ha": fit["E0_per_atom_Ha"],
        "fit_rms_Ha": fit["fit_rms_Ha"],
        "fit_rms_meV_per_atom": fit["fit_rms_Ha"] / n_atoms * HA_TO_EV * 1000.0,
        "actual_ratios_to_fitted_V0": ratios,
        "nominal_ratios": [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15],
        "span_actual_V_over_V0": [min(ratios), max(ratios)],
        "refinement_around_base": chain_result["refinement"],
        "point_files": points,
        "equilibrium": eq,
        "equilibrium_minus_fit_E0_Ha_per_atom": float(eq["E_total"] / n_atoms - fit["E0_per_atom_Ha"]),
        "equilibrium_minus_fit_E0_meV_per_atom": float((eq["E_total"] / n_atoms - fit["E0_per_atom_Ha"]) * HA_TO_EV * 1000.0),
        "eos_construction": "3-point production-level quadratic refinement around literature base volume (+/-5%), then 7 production points at ratios 0.85..1.15 of refined V0; Birch-Murnaghan fit on those 7 points; explicit equilibrium point at fitted V0.",
    }
    path.write_text(json.dumps(obj, indent=2) + "\n")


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


def main():
    parser = argparse.ArgumentParser(description="Generate genuine BLPS KS-DFT reference bundle.")
    parser.add_argument("--out-dir", type=Path, default=Path("reference_data_blps_bundle"))
    parser.add_argument("--pp-source", type=Path, default=Path("blps_pseudopotentials_source"))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--max-scf", type=int, default=MAX_SCF)
    parser.add_argument("--no-lock", action="store_true")
    args = parser.parse_args()
    out_dir = args.out_dir
    if out_dir.exists():
        unlock_and_remove(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t_all = time.time()
    prov = copy_pseudopotentials(args.pp_source, out_dir)
    write_bundle_readme(out_dir, None)
    # Pseudopotential objects and metadata
    pp_table = {el: load_pp(el, _pp_dir(out_dir)) for el in ("Al", "Li", "Mg", "Si")}
    pp_manifest = {}
    for el, pp in pp_table.items():
        md = pp.metadata()
        md["file"] = "pseudopotentials/" + PRIMARY_RECPOT[el]["file"]
        md["source_url_princeton"] = (f"https://raw.githubusercontent.com/PrincetonUniversity/BLPSLibrary/{BLPS_LIB_COMMIT}/"
                                     f"{prov['pinned_sources']['PrincetonUniversity/BLPSLibrary']['paths'][PRIMARY_RECPOT[el]['file']]}")
        md["source_url_dftpy"] = (f"https://raw.githubusercontent.com/Quantum-MultiScale/DFTpy/{DFTPY_COMMIT}/"
                                  f"examples/DATA/{Path(PRIMARY_RECPOT[el]['file']).name}")
        pp_manifest[el] = md

    manifest = {
        "generator": "generate_blps_ks_references.py",
        "generator_sha256": sha256_file(Path(__file__)),
        "xc": "lda,pz",
        "units": "atomic_units_bohr_hartree",
        "pseudopotential_family": "Huang-Carter BLPS (LDA), tabulated recpot",
        "solver": {
            "backend": "self-contained periodic plane-wave KS-DFT (NumPy/SciPy spectral FFT solver)",
            "basis": "uniform orthogonal FFT grid; full-grid plane-wave basis",
            "kpoints": "Monkhorst-Pack, symmetry-reduced with time reversal; weights sum to 1",
            "metals_smearing_Ha": 0.01,
            "smearing_type": "Fermi-Dirac",
            "metal_kmesh": [8, 8, 8],
            "diamond_Si_kmesh": [6, 6, 6],
            "clusters_kmesh": [1, 1, 1],
            "clusters_box_bohr": 18.0,
            "clusters_grid": [48, 48, 48],
            "grids_bulk": {"Al_fcc": 24, "Al_bcc": 24, "Li_bcc": 24, "Mg_fcc": 24,
                           "Si_diamond": 28, "Si_betaSn": 28},
            "scf_tolerance": {"conv_thr_Ha_energy": TOL_SCF, "residual_tol_Ha": TOL_RES,
                              "davidson_tol": TOL_EIG, "max_scf": args.max_scf},
            "ewald_alpha": SCF_EWALD_ALPHA,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "pseudopotentials": pp_manifest,
        "systems": {s: {k: v for k, v in sp.items()} for s, sp in SYSTEM_SPECS.items()},
        "provenance_file": "pseudopotentials/PROVENANCE.json",
    }

    # ------------------ schedule production tasks ---------------------------
    def worker_eos(task): return task_eos_chain(task)
    def worker_abcc(task): return task_refine_equilibrium(task)
    def worker_beta_scan(task): return task_beta_scan(task)
    def worker_beta_final(task): return task_beta_final(task)
    def worker_cluster(task): return task_cluster(task)

    results = {}
    pending = {}
    chains = ["Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"]
    ex = ProcessPoolExecutor(max_workers=args.workers)
    try:
        # Initial queue: 4 EOS chains, beta c/a scan, Al_bcc, clusters.
        for s in chains:
            fut = ex.submit(task_eos_chain, dict(system=s, out_dir=str(out_dir)))
            pending[fut] = ("eos", s)
        beta_base_volume = float(SYSTEM_SPECS["Si_betaSn"]["base_volume"])
        beta_cas = [0.52, 0.54, 0.56]
        for ca in beta_cas:
            fut = ex.submit(task_beta_scan, dict(volume=beta_base_volume, c_over_a=ca, out_dir=str(out_dir)))
            pending[fut] = ("beta_ca", ca)
        fut = ex.submit(task_refine_equilibrium, dict(system="Al_bcc", out_dir=str(out_dir)))
        pending[fut] = ("al_bcc", "Al_bcc")
        for s in ("Al4_cluster_box", "Si2_dimer_box"):
            fut = ex.submit(task_cluster, dict(system=s, out_dir=str(out_dir)))
            pending[fut] = ("cluster", s)

        beta_ca_results = {}
        beta_vol_results = {}
        beta_vol_pending = False
        beta_final_pending = False

        while pending:
            done, _ = wait(list(pending.keys()), return_when=FIRST_COMPLETED)
            for fut in done:
                kind, key = pending.pop(fut)
                try:
                    res = fut.result()
                except Exception as exc:
                    print(f"TASK FAILED {kind} {key}: {exc!r}", flush=True)
                    raise
                if kind == "eos":
                    results[("eos", key)] = res
                    print(f"EOS {key}: V0/atom={res['fit']['V0_per_atom_bohr3']:.4f} "
                          f"B0={res['fit']['B0_GPa']:.2f} GPa E0/atom={res['fit']['E0_per_atom_Ha']:.9f} "
                          f"ratios={res['actual_ratios'][0]:.5f}..{res['actual_ratios'][-1]:.5f} "
                          f"t={time.time()-t_all:.0f}s", flush=True)
                elif kind == "beta_ca":
                    beta_ca_results[key] = res
                    print(f"beta_ca c/a={key}: E/atom={res['E_per_atom']:.9f} t={time.time()-t_all:.0f}s", flush=True)
                    if len(beta_ca_results) == len(beta_cas):
                        cas = np.array(sorted(beta_ca_results.keys()))
                        es = np.array([beta_ca_results[c]["E_per_atom"] for c in cas])
                        # Fit quadratic in c/a; clamp to scanned range if vertex outside.
                        x = cas - cas.mean()
                        coeff = np.polyfit(x, es - es.mean(), 2)
                        if coeff[0] > 0:
                            ca_fit = float(cas.mean() - coeff[1] / (2.0 * coeff[0]))
                        else:
                            ca_fit = float(cas[int(np.argmin(es))])
                        ca_fit = float(np.clip(ca_fit, cas.min() - 0.005, cas.max() + 0.005))
                        results[("beta_ca_fit", "Si_betaSn")] = dict(
                            c_over_a_fit=ca_fit, scans=[beta_ca_results[c] for c in sorted(beta_ca_results)])
                        print(f"Si_betaSn c/a optimal ~ {ca_fit:.4f}", flush=True)
                        for f in (0.95, 1.00, 1.05):
                            fut2 = ex.submit(task_beta_scan, dict(volume=beta_base_volume * f, c_over_a=ca_fit, out_dir=str(out_dir)))
                            pending[fut2] = ("beta_vol", f)
                        beta_vol_pending = True
                elif kind == "beta_vol":
                    beta_vol_results[round(float(key), 4)] = res
                    print(f"beta_vol factor={key}: E/atom={res['E_per_atom']:.9f} t={time.time()-t_all:.0f}s", flush=True)
                    if len(beta_vol_results) == 3:
                        keys = sorted(beta_vol_results.keys())
                        vols = np.array([beta_vol_results[k]["volume"] for k in keys])
                        es = np.array([beta_vol_results[k]["E_per_atom"] for k in keys])
                        V0_beta, _, ref_meta = quadratic_min(vols, es * 4.0)
                        ca_fit = results[("beta_ca_fit", "Si_betaSn")]["c_over_a_fit"]
                        results[("beta_vol_fit", "Si_betaSn")] = dict(V0_bohr3=V0_beta, c_over_a=ca_fit,
                                                                     refinement=ref_meta,
                                                                     scans=[beta_vol_results[k] for k in keys])
                        fut2 = ex.submit(task_beta_final, dict(volume=V0_beta, c_over_a=ca_fit, out_dir=str(out_dir)))
                        pending[fut2] = ("beta_final", "Si_betaSn")
                        print(f"Si_betaSn V0 ~ {V0_beta:.2f} bohr^3 (c/a={ca_fit:.4f}); final run queued", flush=True)
                elif kind == "beta_final":
                    results[("beta_final", "Si_betaSn")] = res
                    print(f"Si_betaSn final saved: E={res['summary']['E_total']:.9f} t={time.time()-t_all:.0f}s", flush=True)
                elif kind == "al_bcc":
                    results[("al_bcc", "Al_bcc")] = res
                    print(f"Al_bcc: V0={res['V0_final']:.3f} E={res['summary']['E_total']:.9f} "
                          f"t={time.time()-t_all:.0f}s", flush=True)
                elif kind == "cluster":
                    results[("cluster", key)] = res
                    print(f"{key}: E={res['E_total']:.9f} t={time.time()-t_all:.0f}s", flush=True)
    except Exception:
        for fut in list(pending.keys()):
            fut.cancel()
        for proc in multiprocessing.active_children():
            proc.terminate()
        ex.shutdown(wait=False, cancel_futures=True)
        raise
    else:
        ex.shutdown(wait=True)

    # ------------------ write EOS JSONs ------------------------------------
    for s in ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"):
        write_eos_json(out_dir / f"{s}_eos.json", results[("eos", s)], s,
                       SYSTEM_SPECS[s], out_dir)

    # ------------------ manifest summaries ----------------------------------
    manifest["external"] = {}
    for s in ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"):
        cr = results[("eos", s)]
        fit = cr["fit"]
        manifest["external"][s] = dict(
            split="external", n_points=len(cr["points"]) + 1,
            eos_json=f"{s}_eos.json", eq_file=cr["eq"]["file"],
            V0_bohr3=fit["V0_bohr3"], V0_per_atom_bohr3=fit["V0_per_atom_bohr3"],
            B0_GPa=fit["B0_GPa"], B0_prime=fit["B0_prime"],
            E0_Ha=fit["E0_Ha"], E0_per_atom_Ha=fit["E0_per_atom_Ha"],
            fit_rms_Ha=fit["fit_rms_Ha"],
            equilibrium_T_s=cr["eq"]["T_s"], equilibrium_E_total=cr["eq"]["E_total"],
            equilibrium_mu=cr["eq"]["mu"],
            actual_ratios=[float(x) for x in cr["actual_ratios"]],
            refinement=cr["refinement"],
        )
    ab = results[("al_bcc", "Al_bcc")]
    manifest["external"]["Al_bcc"] = dict(
        split="external", file=ab["summary"]["file"], n_atoms=2,
        V0_bohr3=ab["V0_final"], E_total=ab["summary"]["E_total"],
        E_total_per_atom=ab["summary"]["E_total"] / 2.0,
        T_s=ab["summary"]["T_s"], mu=ab["summary"]["mu"],
        refinement=ab["refinement"], B0_quad_GPa=ab["B0_quad_GPa"],
        T_s_per_atom=ab["summary"]["T_s"] / 2.0,
    )
    beta_final = results[("beta_final", "Si_betaSn")]
    manifest["external"]["Si_betaSn"] = dict(
        split="external", file=beta_final["summary"]["file"], n_atoms=4,
        V0_bohr3=beta_final["volume"], V0_per_atom_bohr3=beta_final["volume"] / 4.0,
        c_over_a=beta_final["c_over_a"],
        E_total=beta_final["summary"]["E_total"],
        E_total_per_atom=beta_final["summary"]["E_total"] / 4.0,
        T_s=beta_final["summary"]["T_s"], mu=beta_final["summary"]["mu"],
        ca_optimization=results[("beta_ca_fit", "Si_betaSn")],
        volume_refinement=results[("beta_vol_fit", "Si_betaSn")],
    )
    for s in ("Al4_cluster_box", "Si2_dimer_box"):
        cs = results[("cluster", s)]
        manifest["external"][s] = dict(
            split="external", file=cs["file"], n_atoms=cs["n_atoms"],
            E_total=cs["E_total"], T_s=cs["T_s"], mu=cs["mu"],
            kind="vacuum_cluster", box_bohr=18.0, grid=[48, 48, 48],
            periodic_fft_box=True,
            note="Gamma-only; spin-unpolarized restricted KS; cluster in periodic 18-bohr FFT box (periodic images).",
        )

    # ------------------ validate exactness + physical gates BEFORE manifest
    gate_report = validate_and_gate(out_dir, manifest)
    manifest["exactness_checks"] = gate_report["max_exactness_errors"]
    manifest["physical_sanity"] = gate_report["metrics"] if False else {
        "phase_ordering": gate_report["phase_ordering"],
        "eos": {s: {k: v for k, v in d.items() if k in
                    ("E0_Ha", "V0_bohr3", "V0_per_atom_bohr3", "B0_GPa", "B0_Ha_bohr3",
                     "B0_prime", "fit_rms_Ha", "ratio_min", "ratio_max")}
                for s, d in gate_report["eos"].items()},
    }
    if gate_report["status"] != "PASS":
        print("\nGATE FAILURES:", flush=True)
        for f in gate_report["failures"]:
            print("  FAIL", f["code"], f["message"], flush=True)
        (out_dir / "GATE_FAILURES.json").write_text(json.dumps(gate_report, indent=2) + "\n")
        raise SystemExit(2)
    manifest["gates_passed"] = True
    manifest["gate_thresholds"] = {
        "Al_fcc": {"B0_GPa": [65, 95], "V0_per_atom_bohr3": [95, 118]},
        "Si_diamond": {"B0_GPa": [80, 110], "V0_per_atom_bohr3": [120, 145]},
        "Li_bcc": {"B0_GPa": [10, 18]},
        "Mg_fcc": {"B0_GPa": [30, 45]},
        "Al_phase_ordering_eV_per_atom": {"bcc_minus_fcc": ">0.010"},
        "Si_phase_ordering_eV_per_atom": {"betaSn_minus_diamond": ">0.100"},
        "exactness": {"nelec_abs_error": 1e-8, "ts_grid_abs_error": 1e-4,
                      "energy_decomposition_error_Ha": 1e-7,
                      "conv_thr_energy_Ha": 1e-11,
                      "potential_density_residual_Ha": 1e-8,
                      "davidson_residual": 1e-8},
    }

    # ------------------ manifest SHA-256 + write + lock --------------------
    # Hash every file except manifest.json itself (it is written last).
    sha_map = {}
    for p in sorted(out_dir.rglob("*")):
        if p.is_file() and p.name != "manifest.json":
            sha_map[str(p.relative_to(out_dir))] = sha256_file(p)
    manifest["sha256"] = sha_map
    manifest["manifest_self_hash_note"] = (
        "manifest.json cannot contain its own SHA-256; all .npz, *_eos.json, "
        "pseudopotentials and documentation files are hashed in sha256.")
    manifest["wall_time_s"] = float(time.time() - t_all)
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if not args.no_lock:
        lock_readonly(out_dir)

    # ------------------ final read-back audit (hash + lock + exactness) ----
    # Re-read the locked bundle and check hashes, locks, exactness, physics.
    hashed_now = {str(p.relative_to(out_dir)): sha256_file(p)
                  for p in sorted(out_dir.rglob("*"))
                  if p.is_file() and p.name != "manifest.json"}
    if hashed_now != sha_map:
        raise RuntimeError("post-lock hash mismatch")
    if not args.no_lock:
        for p in [out_dir] + list(out_dir.rglob("*")):
            if p.stat().st_mode & (stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH):
                raise RuntimeError(f"writable path after lock: {p}")
    final_report = validate_and_gate(out_dir, manifest)
    if final_report["status"] != "PASS":
        raise RuntimeError(f"final audit failed: {final_report['failures']}")

    # ------------------ console summary ------------------------------------
    print("\n" + "=" * 84, flush=True)
    print("GENUINE BLPS KS-DFT EXTERNAL VALIDATION SUMMARY", flush=True)
    print("=" * 84, flush=True)
    print(f"{'system':<16} {'V0/atom':>10} {'B0(GPa)':>9} {'E0/atom(Ha)':>14} {'pp':>6}")
    for s in ("Al_fcc", "Li_bcc", "Mg_fcc", "Si_diamond"):
        f = results[("eos", s)]["fit"]
        el = SYSTEM_SPECS[s]["element"]
        print(f"{s:<16} {f['V0_per_atom_bohr3']:10.4f} {f['B0_GPa']:9.3f} {f['E0_per_atom_Ha']:14.9f} "
              f"{el:>6}")
    for s in ("Al_bcc", "Si_betaSn"):
        d = manifest["external"][s]
        print(f"{s:<16} {d.get('V0_per_atom_bohr3', d.get('V0_bohr3', float('nan'))/d.get('n_atoms',1)):10.4f} "
              f"{'--':>9} {d['E_total_per_atom']:14.9f} {SYSTEM_SPECS[s]['element']:>6}")
    for s in ("Al4_cluster_box", "Si2_dimer_box"):
        d = manifest["external"][s]
        print(f"{s:<16} {'--':>10} {'--':>9} {d['E_total']:14.9f} {SYSTEM_SPECS[s]['element']:>6}  (total)")
    print("phase ordering:")
    for k, v in gate_report["phase_ordering"].items():
        print(f"  {k}: dE_fit={v['dE_eV_atom_fit']:+.4f} eV/atom  "
              f"dE_eq={v['dE_eV_atom_eq']:+.4f} eV/atom  dF={v['dF_eV_atom']:+.4f} eV/atom")
    print("exactness maxima:", json.dumps(gate_report["max_exactness_errors"], indent=2))
    print(f"locked={not args.no_lock}  wall={time.time()-t_all:.1f}s  output={out_dir}", flush=True)

    # Save human/machine readable gate report outside staging manifest path.
    report_path = out_dir.parent / "blps_gate_report.json"
    report_path.write_text(json.dumps(gate_report, indent=2) + "\n")


if __name__ == "__main__":
    main()

