# Orbital-Free KEDF Obstructions and Helmholtz Verification

Reproduction repository for the manuscript **“Obstructions to globally positive
orbital-free kinetic functionals and tests of nonlocal Helmholtz constructions
on bulk-derived local pseudopotentials”** by Csaba Rosztóczy (Department of
Medical Physics and Informatics, University of Szeged; ORCID
`0009-0006-0945-422X`).

Repository: <https://github.com/Whitehead22/openmathos-ofdft>

## Contents

- `manuscript_prb/` — LaTeX source, compiled `main.pdf`, generated tables and
  figures, deterministic build script, strict numeric audit, journal-style
  linter, operator-domain check, DOI checklist, and verification ledgers.
- `verifier/` — four-gate orbital-free kinetic-energy-functional verification
  harness (exact laws, radial atoms, frozen-Kohn–Sham diagnostics, DFTpy SCF
  checks) and built-in controls.
- `reference_data/`, `reference_data_lpp/`, `reference_data_blps/` — frozen
  read-only reference datasets, including the bulk-derived local
  pseudopotential (BLPS) reference set and its provenance records.
- `reference_generator_scripts/` — archived Kohn–Sham reference generator
  sources. The BLPS generator
  `generate_blps_ks_references.py` has SHA-256
  `0d093d0817cee1fe5f02e5c5ab039e0aefdbcb9ede210c5412bf1fa11865800c`,
  matching `reference_data_blps/manifest.json:generator_sha256`.
- `external_validation_blps/` — zero-source-modification external validation
  runner, results, manifest/cache records, and logs.
- `round1_sr_mgga/` through `round9_nonlocal_breakthrough/` and `runs/` —
  archived theoretical verification records, candidate sources, and
  machine-generated reports used by the manuscript provenance ledger.
- `requirements.txt` — pinned Python dependencies (NumPy, SciPy, SymPy, DFTpy,
  ASE, xmltodict).

## Reproduce the manuscript and checks

From the repository root, with Python 3.12 and the pinned dependencies
installed:

```bash
python3 -B manuscript_prb/build_tables_and_figs.py
python3 -B manuscript_prb/check_operator_scope.py
cd manuscript_prb
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 -B audit_manuscript.py --strict
python3 -B check_journal_style.py
python3 -B validate_manuscript.py
python3 -B build_arxiv_package.py --out ../dist/arxiv_source.tar.gz
```

The last command writes a deterministic minimal arXiv upload archive containing
`main.tex`, `refs.bib`, `main.bbl`, `sections/*.tex`, `tables/*.tex`, and
`figs/*.pdf`.

`manuscript_prb/audit_manuscript.py --strict` regenerates the tables/figures in
an isolated temporary tree, rebuilds the PDF with `pdflatex`/`bibtex`, reruns
the archived analytical certificates, and checks numeric claims and SHA-256
provenance hashes against the frozen inputs. The separated
`manuscript_prb/check_solver.py` performs the $48^3$ C99/SciPy Helmholtz solver
comparison and writes `checks/solver_check.json`; its relative-$L^2$, symmetry,
and residual values are deterministic, while its timing medians are
host-specific, so rerun it only when refreshing the timing values quoted in the
manuscript.

The four-gate harness can be exercised independently:

```bash
python3 verifier/evaluate_candidate.py verifier/controls/tf_vw9.py --round control_selftest
python3 verifier/evaluate_candidate.py verifier/controls/ntf_r2_control.py --round control_selftest
```

The second command exits nonzero at Gate 0 on size consistency, as intended.
Gate 3 requires explicit `--allow-gate3`, DFTpy, cleared Gates 0–2, and a
persistent per-round budget slot.

## Provenance and third-party data

The Princeton BLPSLibrary pseudopotential commit is
`b3406622cd129478002ef16e53044e175321ad71`; the byte-identical DFTpy
`examples/DATA` mirror commit is
`35e39032db3d839cd813dfdf84e18ae24e810a08`. Full pseudopotential provenance
and license information are in
`reference_data_blps/pseudopotentials/PROVENANCE.json`. The BLPS
pseudopotentials retain their upstream Creative Commons
Attribution–NoDerivatives 4.0 license.

All 21 DOI records in `manuscript_prb/MANUAL_DOI_CHECKLIST.md` were manually
inspected by the author and marked `OK`; the build scripts record that flag but
do not re-derive the human inspection. Remaining scientific blockers are
listed in Appendix C of the manuscript.

## License and citation

Original project code, manuscript sources, build/audit scripts, and
documentation are licensed under the Apache License, Version 2.0 (see
`LICENSE`); third-party notices, including the CC BY-ND 4.0 terms of the BLPS
pseudopotential files, are recorded in `NOTICE` and the BLPS provenance file.
Citation metadata are provided in `CITATION.cff`.
