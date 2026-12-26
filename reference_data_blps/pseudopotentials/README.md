# Pseudopotentials

This directory archives the exact raw published Huang-Carter BLPS files used
for the KS-DFT reference calculations, with pinned provenance and SHA-256
checksums (see `PROVENANCE.json`).

- `recpot/`: the four reciprocal-space LDA BLPS tables (`al/li/mg/si.lda.recpot`)
  actually read by `generate_blps_ks_references.py`. They are byte-identical to
  PrincetonUniversity/BLPSLibrary commit `b3406622cd129478002ef16e53044e175321ad71` (LDA/reci) and
  Quantum-MultiScale/DFTpy commit `35e39032db3d839cd813dfdf84e18ae24e810a08` (examples/DATA).
- `real_lps/`: original real-space radial LDA BLPS grids (ABINIT `.lps`),
  archived for cross-checking only.
- `upf_ofpp/`: OFPP LDA `.upf` representations (corrected `functional="LDA"`,
  dummy zero nonlocal projector, no NLCC), archived for cross-checking only.
- `BLPSLibrary_README.md`, `BLPSLibrary_LICENSE.md`, `OFPP_EAC_README.md`:
  upstream notices/licenses. The BLPS files are CC BY-ND 4.0.

Conversion used by the generator (matching DFTpy's RECPOT reader):
`v[Ha*bohr^3] = raw[eV*Ang^3] / (27.2113834279111 * 0.5291772106712^3)`,
`q[bohr^-1] = linspace(0, gmax_header * 0.5291772106712, N)`,
`v_sr(q>0) = v(q) + 4*pi*Z/q^2`, `v_sr(0) = v(0)`.
