#!/usr/bin/env python3
"""
Offline Kohn-Sham (KS-DFT) ground-truth reference generator for OFDFT Gates 1 & 2.

Run this in a SEPARATE offline environment (with PySCF installed) so OFDFT
research agents never have runtime access to a Kohn-Sham solver.

Produces:
  <out_dir>/
    train/
      gate1_He.npz, gate1_Be.npz, gate1_Ne.npz
      gate2_Al_fcc_4atom.npz, gate2_H2_box.npz
    blind/
      gate1_Mg.npz, gate1_Ar.npz
      gate2_Si_diamond_8atom.npz, gate2_Li_bcc_2atom.npz
    manifest.json   (SHA-256 checksums, metadata, sanity-check metrics)

All quantities are in atomic units (Bohr, Hartree).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import stat
import time
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from pyscf import dft, gto
from pyscf.pbc import dft as pbcdft
from pyscf.pbc import gto as pbcgto
from pyscf.pbc import scf as pbcscf


# ---------------------------------------------------------------------------
# Gate 1: All-electron spherical closed-shell 3D atoms on a 1D radial grid
# ---------------------------------------------------------------------------

GATE1_SYSTEMS = [
    ("train", "He", 2),
    ("train", "Be", 4),
    ("train", "Ne", 10),
    ("blind", "Mg", 12),
    ("blind", "Ar", 18),
]


def _radial_log_grid(r_min: float, r_max: float, n_pts: int):
    """Uniform grid in x = ln(r) with trapezoidal radial weights."""
    x = np.linspace(np.log(r_min), np.log(r_max), n_pts)
    dx = float(x[1] - x[0])
    r = np.exp(x)
    w_x = np.ones(n_pts, dtype=np.float64) * dx
    w_x[0] *= 0.5
    w_x[-1] *= 0.5
    dr_weights = r * w_x
    w_4pi_r2 = 4.0 * np.pi * (r ** 2) * dr_weights
    return r, dx, dr_weights, w_4pi_r2


def generate_radial_atom(
    symbol: str,
    Z: int,
    xc: str = "lda,vwn",
    basis: str = "def2-qzvp",
    n_radial: int = 401,
    r_min: float = 1e-5,
    r_max: float = 25.0,
) -> tuple[dict[str, np.ndarray], dict]:
    t0 = time.perf_counter()
    mol = gto.M(
        atom=f"{symbol} 0.0 0.0 0.0",
        basis=basis,
        unit="Bohr",
        charge=0,
        spin=0,
        verbose=0,
    )
    mf = dft.RKS(mol)
    mf.xc = xc
    mf.grids.level = 5
    mf.conv_tol = 1e-12
    mf.max_cycle = 150
    e_total = float(mf.kernel())
    if not mf.converged:
        raise RuntimeError(f"Gate 1 RKS failed to converge for {symbol}")

    dm = mf.make_rdm1()
    t_ao = mol.intor("int1e_kin")
    v_nuc_ao = mol.intor("int1e_nuc")
    T_s_exact = float(np.sum(dm * t_ao))
    E_ext_exact = float(np.sum(dm * v_nuc_ao))

    occ_idx = np.where(mf.mo_occ > 1e-12)[0]
    mo_occ = mf.mo_occ[occ_idx]
    mo_e = mf.mo_energy[occ_idx]
    mo_c = mf.mo_coeff[:, occ_idx]
    mu_homo = float(np.max(mo_e))

    r, dx, dr_weights, w_4pi_r2 = _radial_log_grid(r_min, r_max, n_radial)

    # Average over 6 cardinal directions to enforce exact spherical symmetry
    directions = np.array(
        [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ],
        dtype=np.float64,
    )

    rho = np.zeros(n_radial, dtype=np.float64)
    drho_dr = np.zeros(n_radial, dtype=np.float64)
    tau_ks = np.zeros(n_radial, dtype=np.float64)
    eig_term = np.zeros(n_radial, dtype=np.float64)

    for u in directions:
        coords = np.outer(r, u)
        ao = mol.eval_gto("GTOval_sph_deriv1", coords)  # (4, n_radial, nao)
        phi = ao[0]
        c_phi = phi @ dm
        rho += np.einsum("pi,pi->p", c_phi, phi)
        grad_vec = 2.0 * np.einsum("pi,kpi->pk", c_phi, ao[1:4])
        drho_dr += grad_vec @ u
        for d in (1, 2, 3):
            tau_ks += 0.5 * np.einsum("pi,ij,pj->p", ao[d], dm, ao[d])
        psi = phi @ mo_c
        eig_term += np.sum((mo_occ * (mu_homo - mo_e))[None, :] * (psi ** 2), axis=1)

    rho /= len(directions)
    drho_dr /= len(directions)
    tau_ks /= len(directions)
    eig_term /= len(directions)
    rho = np.maximum(rho, 0.0)

    # Exact spherical Hartree potential via log-grid cumulative integration:
    # v_H(r) = (1/r) \int_0^r 4pi s^2 rho(s) ds + \int_r^inf 4pi s rho(s) ds
    f_inner = 4.0 * np.pi * (r ** 3) * rho  # integrand w.r.t. x = ln(r)
    f_outer = 4.0 * np.pi * (r ** 2) * rho  # integrand w.r.t. x = ln(r)
    q_inner = cumulative_trapezoid(f_inner, dx=dx, initial=0.0) + (4.0 * np.pi / 3.0) * (r[0] ** 3) * rho[0]
    p_outer_cum = cumulative_trapezoid(f_outer, dx=dx, initial=0.0)
    p_outer = p_outer_cum[-1] - p_outer_cum
    v_H = q_inner / r + p_outer

    v_ext = -float(Z) / r
    exc, vxc_tuple, _, _ = dft.libxc.eval_xc(xc, rho, spin=0)
    v_xc = np.asarray(vxc_tuple[0], dtype=np.float64)
    v_ks = v_ext + v_H + v_xc

    # Exact KS Pauli potential:
    # v_P(r) = (tau_KS - tau_vW)/rho + (1/rho) sum_n f_n (mu - eps_n) |psi_n|^2
    tau_vw = (drho_dr ** 2) / (8.0 * np.maximum(rho, 1e-300))
    v_P_exact = np.where(
        rho > 1e-24,
        (np.maximum(tau_ks - tau_vw, 0.0) + eig_term) / np.maximum(rho, 1e-300),
        0.0,
    )
    if Z == 2:
        # Single occupied spatial orbital -> exact v_P = 0
        v_P_exact = np.zeros_like(rho)

    # Sanity checks
    nelec_grid = float(np.sum(w_4pi_r2 * rho))
    T_s_grid = float(np.sum(w_4pi_r2 * tau_ks))
    T_vw_grid = float(np.sum(w_4pi_r2 * tau_vw))
    nelec_err = abs(nelec_grid - float(Z))
    ts_rel_err = abs(T_s_grid - T_s_exact) / max(abs(T_s_exact), 1e-12)

    if nelec_err > 1e-3 or ts_rel_err > 2e-3:
        raise RuntimeError(
            f"Grid sanity check failed for {symbol}: "
            f"nelec_err={nelec_err:.3e}, ts_rel_err={ts_rel_err:.3e}"
        )

    arrays = {
        "system_name": np.array(symbol),
        "kind": np.array("radial_atom_3d"),
        "xc": np.array(xc),
        "basis": np.array(basis),
        "Z": np.array(float(Z)),
        "N_elec": np.array(float(Z)),
        "r": r,
        "dr_weights": dr_weights,
        "w_4pi_r2": w_4pi_r2,
        "rho": rho,
        "drho_dr": drho_dr,
        "tau_ks": tau_ks,
        "tau_vw": tau_vw,
        "v_ext": v_ext,
        "v_H": v_H,
        "v_xc": v_xc,
        "v_ks": v_ks,
        "v_P_exact": v_P_exact,
        "T_s": np.array(T_s_exact),
        "T_s_grid": np.array(T_s_grid),
        "T_vw": np.array(T_vw_grid),
        "E_total": np.array(e_total),
        "E_ext": np.array(E_ext_exact),
        "mu": np.array(mu_homo),
    }

    summary = {
        "symbol": symbol,
        "Z": Z,
        "xc": xc,
        "basis": basis,
        "n_radial": n_radial,
        "T_s": T_s_exact,
        "T_vw": T_vw_grid,
        "E_total": e_total,
        "mu": mu_homo,
        "nelec_grid": nelec_grid,
        "nelec_abs_error": nelec_err,
        "T_s_grid_rel_error": ts_rel_err,
        "min_v_P_exact": float(np.min(v_P_exact)),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    return arrays, summary


# ---------------------------------------------------------------------------
# Gate 2: Periodic 3D valence grids via PySCF PBC (GTH-LDA pseudopotentials)
# ---------------------------------------------------------------------------

def _gate2_specs():
    # Cubic cells in Bohr so uniform FFT grids have orthogonal axes
    a_Al = 7.6534  # 4.05 Angstrom, fcc 4-atom conventional cell
    a_Li = 6.5951  # 3.49 Angstrom, bcc 2-atom conventional cell
    a_Si = 10.2612 # 5.43 Angstrom, diamond 8-atom conventional cell
    a_H2 = 10.0    # H2 molecule in cubic periodic box (purely local GTH-q1)

    return [
        {
            "split": "train",
            "name": "Al_fcc_4atom",
            "a_bohr": a_Al,
            "atom": [
                ("Al", (0.0, 0.0, 0.0)),
                ("Al", (0.0, 0.5 * a_Al, 0.5 * a_Al)),
                ("Al", (0.5 * a_Al, 0.0, 0.5 * a_Al)),
                ("Al", (0.5 * a_Al, 0.5 * a_Al, 0.0)),
            ],
            "basis": "gth-dzvp",
            "pseudo": "gth-lda",
            "kmesh": [2, 2, 2],
            "mesh": [28, 28, 28],
            "smearing": 0.01,
            "has_nonlocal_pp": True,
        },
        {
            "split": "train",
            "name": "H2_box",
            "a_bohr": a_H2,
            "atom": [
                ("H", (0.5 * a_H2, 0.5 * a_H2, 0.5 * a_H2 - 0.70)),
                ("H", (0.5 * a_H2, 0.5 * a_H2, 0.5 * a_H2 + 0.70)),
            ],
            "basis": "gth-dzvp",
            "pseudo": "gth-lda",
            "kmesh": [1, 1, 1],
            "mesh": [28, 28, 28],
            "smearing": 0.0,
            "has_nonlocal_pp": False,
        },
        {
            "split": "blind",
            "name": "Li_bcc_2atom",
            "a_bohr": a_Li,
            "atom": [
                ("Li", (0.0, 0.0, 0.0)),
                ("Li", (0.5 * a_Li, 0.5 * a_Li, 0.5 * a_Li)),
            ],
            "basis": "gth-dzvp",
            "pseudo": "gth-lda",
            "kmesh": [2, 2, 2],
            "mesh": [28, 28, 28],
            "smearing": 0.01,
            "has_nonlocal_pp": True,
        },
        {
            "split": "blind",
            "name": "Si_diamond_8atom",
            "a_bohr": a_Si,
            "atom": [
                ("Si", (0.0, 0.0, 0.0)),
                ("Si", (0.0, 0.5 * a_Si, 0.5 * a_Si)),
                ("Si", (0.5 * a_Si, 0.0, 0.5 * a_Si)),
                ("Si", (0.5 * a_Si, 0.5 * a_Si, 0.0)),
                ("Si", (0.25 * a_Si, 0.25 * a_Si, 0.25 * a_Si)),
                ("Si", (0.25 * a_Si, 0.75 * a_Si, 0.75 * a_Si)),
                ("Si", (0.75 * a_Si, 0.25 * a_Si, 0.75 * a_Si)),
                ("Si", (0.75 * a_Si, 0.75 * a_Si, 0.25 * a_Si)),
            ],
            "basis": "gth-dzvp",
            "pseudo": "gth-lda",
            "kmesh": [2, 2, 2],
            "mesh": [28, 28, 28],
            "smearing": 0.0,
            "has_nonlocal_pp": True,
        },
    ]


def _fft_hartree_cubic(rho_3d: np.ndarray, a_bohr: float) -> np.ndarray:
    nx, ny, nz = rho_3d.shape
    gx = 2.0 * np.pi * np.fft.fftfreq(nx, d=a_bohr / nx)
    gy = 2.0 * np.pi * np.fft.fftfreq(ny, d=a_bohr / ny)
    gz = 2.0 * np.pi * np.fft.fftfreq(nz, d=a_bohr / nz)
    GX, GY, GZ = np.meshgrid(gx, gy, gz, indexing="ij")
    G2 = GX ** 2 + GY ** 2 + GZ ** 2
    rho_g = np.fft.fftn(rho_3d)
    vh_g = np.zeros_like(rho_g, dtype=np.complex128)
    mask = G2 > 0.0
    vh_g[mask] = 4.0 * np.pi * rho_g[mask] / G2[mask]
    return np.real(np.fft.ifftn(vh_g))


def generate_periodic_3d(spec: dict, xc: str = "lda,vwn") -> tuple[dict[str, np.ndarray], dict]:
    t0 = time.perf_counter()
    a = float(spec["a_bohr"])
    mesh = list(spec["mesh"])

    cell = pbcgto.Cell()
    cell.a = np.eye(3) * a
    cell.atom = spec["atom"]
    cell.basis = spec["basis"]
    cell.pseudo = spec["pseudo"]
    cell.unit = "Bohr"
    cell.mesh = mesh
    cell.verbose = 0
    cell.build()

    kpts = cell.make_kpts(spec["kmesh"])
    kmf = pbcdft.KRKS(cell, kpts)
    kmf.xc = xc
    kmf.conv_tol = 1e-9
    kmf.max_cycle = 100
    if spec["smearing"] > 0.0:
        kmf = pbcscf.addons.smearing_(kmf, sigma=spec["smearing"], method="fermi")

    e_total = float(kmf.kernel())
    if not kmf.converged:
        raise RuntimeError(f"Gate 2 KRKS failed to converge for {spec['name']}")

    nk = len(kpts)
    wk = 1.0 / nk
    dm_k = kmf.make_rdm1()
    t_ao_k = cell.pbc_intor("int1e_kin", kpts=kpts)
    T_s_exact = float(
        np.real(sum(wk * np.einsum("ij,ji->", dm_k[ik], t_ao_k[ik]) for ik in range(nk)))
    )

    occ_energies = [
        e[occ > 0.5]
        for e, occ in zip(kmf.mo_energy, kmf.mo_occ)
        if np.any(occ > 0.5)
    ]
    mu_est = float(getattr(kmf, "fermi", max(float(np.max(x)) for x in occ_energies)))

    coords = cell.get_uniform_grids(mesh)
    npts = coords.shape[0]
    rho_flat = np.zeros(npts, dtype=np.float64)
    tau_flat = np.zeros(npts, dtype=np.float64)

    chunk = 8192
    for ik, kpt in enumerate(kpts):
        occ = np.asarray(kmf.mo_occ[ik], dtype=np.float64)
        mask = occ > 1e-12
        if not np.any(mask):
            continue
        c_occ = kmf.mo_coeff[ik][:, mask]
        f_occ = occ[mask]
        for start in range(0, npts, chunk):
            end = min(start + chunk, npts)
            ao = cell.pbc_eval_gto("GTOval_sph_deriv1", coords[start:end], kpt=kpt)
            psi = ao[0] @ c_occ
            rho_flat[start:end] += wk * np.sum(f_occ[None, :] * (np.abs(psi) ** 2), axis=1)
            for d in (1, 2, 3):
                dpsi = ao[d] @ c_occ
                tau_flat[start:end] += wk * 0.5 * np.sum(
                    f_occ[None, :] * (np.abs(dpsi) ** 2), axis=1
                )

    rho_flat = np.maximum(rho_flat, 0.0)
    rho_3d = rho_flat.reshape(mesh)
    tau_3d = tau_flat.reshape(mesh)
    dV = float(cell.vol / npts)

    # Periodic FFT Hartree and LDA XC potentials
    v_H = _fft_hartree_cubic(rho_3d, a)
    _, vxc_tuple, _, _ = dft.libxc.eval_xc(xc, rho_flat, spin=0)
    v_xc = np.asarray(vxc_tuple[0], dtype=np.float64).reshape(mesh)

    # Periodic FFT von Weizsacker energy density via u = sqrt(rho)
    u = np.sqrt(np.maximum(rho_3d, 0.0))
    nx, ny, nz = mesh
    gx = 2.0 * np.pi * np.fft.fftfreq(nx, d=a / nx)
    gy = 2.0 * np.pi * np.fft.fftfreq(ny, d=a / ny)
    gz = 2.0 * np.pi * np.fft.fftfreq(nz, d=a / nz)
    GX, GY, GZ = np.meshgrid(gx, gy, gz, indexing="ij")
    u_g = np.fft.fftn(u)
    du_dx = np.real(np.fft.ifftn(1j * GX * u_g))
    du_dy = np.real(np.fft.ifftn(1j * GY * u_g))
    du_dz = np.real(np.fft.ifftn(1j * GZ * u_g))
    tau_vw_3d = 0.5 * (du_dx ** 2 + du_dy ** 2 + du_dz ** 2)
    T_vw = float(np.sum(tau_vw_3d) * dV)

    nelec_exact = float(cell.nelectron)
    nelec_grid = float(np.sum(rho_3d) * dV)
    T_s_grid = float(np.sum(tau_3d) * dV)
    nelec_rel_err = abs(nelec_grid - nelec_exact) / max(nelec_exact, 1e-12)
    ts_rel_err = abs(T_s_grid - T_s_exact) / max(abs(T_s_exact), 1e-12)

    if nelec_rel_err > 5e-3 or ts_rel_err > 2e-2:
        raise RuntimeError(
            f"3D grid sanity check failed for {spec['name']}: "
            f"nelec_rel_err={nelec_rel_err:.3e}, ts_rel_err={ts_rel_err:.3e}"
        )

    arrays = {
        "system_name": np.array(spec["name"]),
        "kind": np.array("periodic_3d_grid"),
        "xc": np.array(xc),
        "basis": np.array(spec["basis"]),
        "pseudo": np.array(spec["pseudo"]),
        "periodic": np.array(True),
        "has_nonlocal_pp": np.array(bool(spec["has_nonlocal_pp"])),
        "cell_bohr": np.asarray(cell.a, dtype=np.float64),
        "grid_shape": np.asarray(mesh, dtype=np.int64),
        "dV": np.array(dV),
        "N_elec": np.array(nelec_exact),
        "rho": rho_3d,
        "tau_ks": tau_3d,
        "tau_vw": tau_vw_3d,
        "v_H": v_H,
        "v_xc": v_xc,
        "T_s": np.array(T_s_exact),
        "T_s_grid": np.array(T_s_grid),
        "T_vw": np.array(T_vw),
        "E_total": np.array(e_total),
        "mu": np.array(mu_est),
    }

    summary = {
        "name": spec["name"],
        "split": spec["split"],
        "N_elec": nelec_exact,
        "cell_a_bohr": a,
        "mesh": mesh,
        "kmesh": spec["kmesh"],
        "T_s": T_s_exact,
        "T_s_grid": T_s_grid,
        "T_vw": T_vw,
        "E_total": e_total,
        "mu": mu_est,
        "nelec_rel_error": nelec_rel_err,
        "T_s_grid_rel_error": ts_rel_err,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    return arrays, summary


# ---------------------------------------------------------------------------
# Integrity helpers
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(65536), b""):
            h.update(block)
    return h.hexdigest()


def lock_readonly(root: Path) -> None:
    """Remove write permissions on all generated files (leaves dirs traversable)."""
    for dirpath, _, filenames in os.walk(root):
        for fname in filenames:
            fpath = Path(dirpath) / fname
            mode = fpath.stat().st_mode
            fpath.chmod(mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate frozen KS-DFT references.")
    parser.add_argument("--out-dir", type=Path, default=Path("reference_data_bundle"))
    parser.add_argument("--xc", type=str, default="lda,vwn")
    parser.add_argument("--n-radial", type=int, default=401)
    parser.add_argument("--skip-gate2", action="store_true")
    parser.add_argument("--lock", action="store_true", help="chmod a-w all output files")
    args = parser.parse_args()

    train_dir = args.out_dir / "train"
    blind_dir = args.out_dir / "blind"
    train_dir.mkdir(parents=True, exist_ok=True)
    blind_dir.mkdir(parents=True, exist_ok=True)

    manifest = {
        "generator": "generate_ks_references.py",
        "xc": args.xc,
        "units": "atomic_units_bohr_hartree",
        "gate1": {},
        "gate2": {},
        "sha256": {},
    }

    print("=== Generating Gate 1 (3D Spherical Atoms on 1D Radial Grid) ===")
    for split, symbol, Z in GATE1_SYSTEMS:
        print(f"  [Gate 1 | {split:5s}] {symbol} (Z={Z})...", flush=True)
        arrays, summary = generate_radial_atom(symbol, Z, xc=args.xc, n_radial=args.n_radial)
        out_path = (train_dir if split == "train" else blind_dir) / f"gate1_{symbol}.npz"
        np.savez_compressed(out_path, **arrays)
        rel = str(out_path.relative_to(args.out_dir))
        manifest["gate1"][symbol] = {"split": split, "file": rel, **summary}
        manifest["sha256"][rel] = sha256_file(out_path)
        print(
            f"    done ({summary['elapsed_s']}s): T_s={summary['T_s']:.6f} Ha, "
            f"E={summary['E_total']:.6f} Ha, dN={summary['nelec_abs_error']:.2e}"
        )

    if not args.skip_gate2:
        print("\n=== Generating Gate 2 (Periodic 3D Valence Grids) ===")
        for spec in _gate2_specs():
            split = spec["split"]
            name = spec["name"]
            print(f"  [Gate 2 | {split:5s}] {name}...", flush=True)
            arrays, summary = generate_periodic_3d(spec, xc=args.xc)
            out_path = (train_dir if split == "train" else blind_dir) / f"gate2_{name}.npz"
            np.savez_compressed(out_path, **arrays)
            rel = str(out_path.relative_to(args.out_dir))
            manifest["gate2"][name] = {"file": rel, **summary}
            manifest["sha256"][rel] = sha256_file(out_path)
            print(
                f"    done ({summary['elapsed_s']}s): T_s={summary['T_s']:.6f} Ha, "
                f"dN_rel={summary['nelec_rel_error']:.2e}, dTs_rel={summary['T_s_grid_rel_error']:.2e}"
            )

    manifest_path = args.out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    if args.lock:
        lock_readonly(args.out_dir)
        print("\nLocked all generated reference files read-only (a-w).")

    print(f"\nFinished! Manifest written to: {manifest_path}")


if __name__ == "__main__":
    main()