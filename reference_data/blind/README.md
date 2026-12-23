# Blind split (aggregate-only reports)

Frozen Kohn-Sham files copied from the offline bundle:

- `gate1_Mg.npz`, `gate1_Ar.npz` for Gate 1.
- `gate2_Li_bcc_2atom.npz`, `gate2_Si_diamond_8atom.npz` for Gate 2.

See `../README.md` and `../manifest.json`.  For blind systems, verifier reports
and agent logs may contain only aggregate pass/fail and summary relative error.
Never print or write pointwise blind densities, individual densities, or
per-system residuals.  Do not edit any `.npz`.
