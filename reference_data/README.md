# Frozen offline reference data

This directory is **read-only input** to the verifier.  No gate may invoke
Quantum ESPRESSO, PySCF, or any other orbital-diagonalizing Kohn-Sham solver.
All Kohn-Sham reference densities, kinetic energies, and potentials were
computed offline, frozen, and copied byte-for-byte into `train/` and `blind/`.
`manifest.json` records the SHA-256 digest of every `.npz`; the evaluator
checks all of them before any gate starts and fails immediately on mismatch,
missing files, or unlisted `.npz` files.

## Frozen bundle layout

The offline bundle uses these immutable filenames (both loaders also accept the
original `radial_<symbol>.npz` / `grid_<system>.npz` aliases):

- **Radial atom references (Gate 1):** `gate1_<Symbol>.npz`
  (`He`, `Be`, `Ne` in `train/`; `Mg`, `Ar` in `blind/`).  Stored keys include
  `r`, `rho`, `T_s`, `N_elec`, `Z`, `drho_dr`, `tau_ks`, `tau_vw`, `v_ext`,
  `v_H`, `v_xc`, `v_ks`, `v_P_exact`, `E_total`, `mu`.  The read-only loader
  maps `rho -> rho_radial`, `T_s -> T_ref`, `N_elec -> N`, and derives the
  kinetic Euler target as `v_s_ref = mu - v_ks` (where
  `v_ks = v_ext + v_H + v_xc`).  Arrays are never modified or overwritten.
- **3D grid references (Gate 2):** `gate2_<system>.npz`
  (`H2_box`, `Al_fcc_4atom` in `train/`; `Li_bcc_2atom`,
  `Si_diamond_8atom` in `blind/`).  Stored keys include `rho`, `T_s`,
  `T_s_grid`, `N_elec`, `cell_bohr`, `grid_shape`, `dV`, `periodic`, `v_H`,
  `v_xc`, `mu`, `tau_ks`, `tau_vw`, `E_total`.  The read-only loader maps
  `T_s -> T_ref`, `N_elec -> N`, derives cubic `spacing` and `cell` from
  `cell_bohr` + `grid_shape`, validates `dV`, and constructs the stored-field
  local Euler target `v_s_ref = mu - v_H - v_xc` (no separate local external
  potential is present in the periodic pseudopotential bundle).

If the relevant `.npz` files are absent, Gate 2 returns `SKIPPED_NO_REF_DATA`.
Do not write fabricated, rescaled, or externally generated placeholder data
into these directories.
