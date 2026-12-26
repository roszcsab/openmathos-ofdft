# Genuine Huang-Carter BLPS KS-DFT reference bundle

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
