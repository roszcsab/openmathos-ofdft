# APS/PRB copy-editing log

## Scope and invariants

This pass was restricted to presentation, typography, acronym discipline, front/back
matter, bibliography style, and deterministic checking. Frozen candidates,
`verifier/`, `reference_data*`, `external_validation_blps/`, and all benchmark values
were left unchanged. No scientific result, limitation, equation, or numerical value
was altered.

## Editorial changes

1. **Abstract and acronyms.** Condensed the Abstract to 241 words with no citations
   or numbered cross-references. Removed single-use acronyms and expanded LKT at
   first use. Defined KS, DFT, OF-DFT, TF, vW, UEG, GEA2/GEA4, GGA/meta-GGA, WT,
   MGP/LMGP, LKT, BLPS, LDA-PZ, EOS, SCF, BM, FD4, FFT, RMS, PSD, FV, CD, NPZ,
   SHA-256, N/A, NC, and TO at first body occurrence, with local definitions in
   captions and table footnotes for self-contained reading.
2. **Scientific prose instead of workflow labels.** Replaced Round/Gate/Worker/Stage,
   `solids_v3`, Schema, Verifier, and R6/R8/R9 labels in the main narrative with
   exact-constraint checks, frozen-KS diagnostics, analytical-pseudopotential
   development, equilibrium/cluster benchmarks, and nonlocal-family descriptions.
   Preserved `synth_nl_a`, `w2_windowed_vw_reg`,
   `w1_coercive_q4_filteredconvex`, and `synth_a` as frozen artifact identifiers.
3. **APS typography.** Standardized compound-eponym en dashes, non-breaking unit and
   cross-reference spacing, lower-case `bohr`, upright `Ha`, `GPa`, and `meV/atom`,
   upright text subscripts/operators, differential notation, vector notation, display
   punctuation, and `\qedhere` placement. Enabled Roman table numbering and checked
   sentence-start versus mid-sentence cross-reference casing and citation order.
4. **Visuals.** Removed R6/R8 labels from figure legends, added self-contained
   caption/footnote definitions, removed repeated N/A/TO annotations, and made the
   periodic-array timeout and fit-review annotations explicit. All four figures and
   29 pages were rendered and inspected; five page contact sheets were retained.
5. **Front and back matter.** Added a sentence-case title without an acronym, clean
   author/affiliation placeholders, a Data Availability statement naming the archived
   scripts and hash ledgers, and an Acknowledgments placeholder.
6. **Bibliography.** Standardized author initials and ISO-4/APS journal abbreviations
   (`Phys. Rev. B`, `J. Chem. Phys.`, `J. Chem. Theory Comput.`,
   `Int. J. Quantum Chem.`, `Chem. Rev.`, etc.). Retained `n.d.` for date-less software
   records and produced no BibTeX warnings.
7. **Deterministic checks.** Added `check_journal_style.py` for acronym first use and
   redefinitions, eponym dashes, cross-reference casing, units, workflow jargon,
   Abstract constraints, display punctuation, bibliography style, and figure/table
   order. Updated textual audit anchors to the new scientific descriptions and ISO-4
   abbreviations without changing any numeric or bibliographic metadata check.

## Verification

- `python3 -B manuscript_prb/build_tables_and_figs.py` — 12 table fragments and four
  vector figures regenerated without warnings.
- `latexmk -pdf main.tex` — zero LaTeX errors, zero BibTeX warnings, zero undefined
  references/citations, and zero overfull boxes above 10 pt.
- `python3 -B manuscript_prb/check_journal_style.py` — **CLEAN, 488/488 checks**.
- `python3 -B manuscript_prb/audit_manuscript.py --strict` — **CLEAN, 485/485 checks**.
- `python3 -B manuscript_prb/validate_manuscript.py` — **57/57 checks passed**.
- Protected verifier/reference snapshots match; no `verifier/__pycache__` remains.

Final PDF: 29 pages. SHA-256:
`c1febe9333ed20ab7e391df813c9b48751b3dc8f82eaf683a5524b2c73e04d43`.


## Final surgical polish — Bucket-1 closure

### Exact fixes

1. **Smearing convention.** Inserted the identical sentence “Metallic solids and
   periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si
   uses fixed occupations with zero smearing” in `main.tex:59`,
   `sections/introduction.tex:30`, `sections/conclusions.tex:7`,
   `sections/protocol.tex:24`, `sections/limitations.tex:16`, and the generated phase
   note. The Abstract no longer contains undefined vW or RMS shorthand and is 246 words.
2. **Figure 3.** Removed the Si-diamond annotation from
   `build_tables_and_figs.py`; its fit-review information remains in the caption. The
   180-dpi render `checks/rendered/fig3_eos_curves.png` was visually inspected: every
   Si curve and marker is unobstructed. Figure data and fit decisions are unchanged.
3. **Identifiers, notation, and units.** Restored frozen `22Bohr`; changed phase labels
   to `bcc--fcc` and `Sn--CD`; unified the Pauli-potential gradient norm as $G_P$ (the
   raw machine key remains literal `vP_grad_L2`); added all missing non-breaking unit
   spaces and explicit paired-value units listed in the style audit.
4. **Workflow and statuses.** Removed narrative Round/Worker/W3/schema labels and the
   visible provenance-caption round label. Standardized timing wording to “All reported
   times are scheduling diagnostics from two concurrent worker processes on a single
   host, not controlled cost measurements.” Reserved N/A for protocol exclusions;
   failed/rejected EOS aggregates are FAIL and failed LMGP phase pairs are incomplete.
5. **Acronyms and definitions.** Defined KEDF and HC before use; replaced standalone OF
   with OF-DFT; removed VM; corrected NumPy ZIP archive (NPZ); defined CSV, DOI, and QE;
   identified ABINIT as a package; moved $V_0$, $B_0$, $E_0$, and $\Delta F$
   definitions to first protocol use; removed repeated UEG/LKT/SCF/TF/KS/EOS/BM/RMS/
   SHA-256/BLPS/CD/vW/WT/HC/LMGP/MGP/fcc/bcc expansions from later prose and tables.
   Author, affiliation, and acknowledgment placeholders remain explicitly reserved for
   human completion; no identity was invented.
6. **Programmatic enforcement.** Extended `check_journal_style.py` to enforce one
   definition per acronym, exact smearing/timing statements, status semantics,
   standalone-OF/VM bans, identifier and dash forms, unified $G_P$, unit attachments,
   workflow-label removal, and Figure 3 annotation removal. Updated three numeric-audit
   caption anchors without changing any audited number.

### Verification

- `build_tables_and_figs.py`: 12 table fragments and four figures regenerated.
- `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex`: 29 pages; zero LaTeX
  errors, BibTeX warnings, undefined references/citations, or overfull boxes above 10 pt.
- `audit_manuscript.py --strict`: **CLEAN, 485/485 PASS**.
- `check_journal_style.py`: **332/332 PASS**.
- `check_operator_scope.py`: **exit 0**; all screening/quadrature/cap assertions pass.
- `validate_manuscript.py`: **57/57 PASS**.
- Protected verifier/reference snapshots match; `verifier/__pycache__` is absent.
- Final PDF SHA-256: `dea212421a5fd6a749d7d7833b3f0daddf72cc3d0ea780e982af779094866f97`.

### Final Abstract — verbatim

```tex
\noindent
We prove obstructions to globally positive orbital-free kinetic functionals and evaluate three $\rho_0$-free Helmholtz constructions. An $\mathbb R^3$ packet theorem excludes simultaneous ordered-path positivity, two-electron singlet vanishing, fixed-gap size consistency, $\lambda^2$ scaling, thermodynamic Thomas--Fermi behavior, and packetwise lower semicontinuity. We also treat quartic curvature and planar screening-envelope non-attainment. The frozen modules \texttt{synth\_nl\_a}, \texttt{w2\_windowed\_vw\_reg}, and \texttt{w1\_coercive\_q4\_filteredconvex} have no fitted parameters and use six, four, and seven Helmholtz solves. The second has a strict positive-mass lower bound above the von Weizsäcker energy. Adjoints exclude nonperiodic, vacuum-masked, public-radial-$v_P$, and capped paths. Earlier model selection, an unverified custom Kohn--Sham generator, and restricted-spin periodic arrays preclude independent generalization or zero-temperature claims. Metallic solids and periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si uses fixed occupations with zero smearing. All-eight frozen-Kohn--Sham mean errors are $2.412\%$, $2.558\%$, and $4.100\%$, bulk self-consistent density errors are $2.319\%$, $2.539\%$, and $2.330\%$, and bulk mean absolute energy errors are $590.646$, $654.578$, and $593.303$~meV/atom. For \texttt{synth\_nl\_a}, all-eight energy error and one-shot mean wall time are $603.564$~meV/atom and $15.22$~s, versus $1526.605$~meV/atom and $1.67$~s for Luo--Karasiev--Trickey (LKT). The advantage is array-driven: bulk error exceeds LKT's $585.133$~meV/atom, Al-fcc bulk-modulus error is $+25.210\%$ versus $+6.605\%$, and Si $\beta$-Sn--diamond difference is $-747.589$ versus $+197.674$~meV/atom. Bulk-only Wang--Teter and gradient-free default Huang--Carter models give smaller bulk errors. Unbracketed, bound-active, or residual-inadequate fits are excluded from derived aggregates. Results are metric-specific diagnostics, not a general ranking.
```

### Final Conclusions — verbatim

```tex
We have established a set of scoped compatibility results for three-dimensional orbital-free kinetic functionals. The packet theorem identifies an exact conflict among one-sided positivity on the order-related affine paths of a specified cone, two-electron singlet vanishing, fixed-gap additivity, $\lambda^2$ scaling, thermodynamic TF, and packetwise lower semicontinuity. The quartic identity and Helmholtz adjoint analysis identify curvature and screening-sign mechanisms. The envelope analysis separates regular attained optimizer statements from planar reflection-symmetric non-attainment and leaves general set-valued extrema open; failed variable-field numerical certificates are not used as evidence.

The three frozen Helmholtz constructions do not demonstrate coexistence with A1--A6. w1 and w2 have strictly positive excess and therefore violate exact singlet vanishing for positive integrated $\rho_+$; synth's singlet behavior is not decided by its bound, and none supplies the required path positivity or packet topology. w2 has a strictly positive analytical $T_s-\TvW$ bound for positive integrated $\rho_+$, and \texttt{synth\_nl\_a} satisfies $T_s\ge\TTF/4+7\TvW/9$. Discrete-adjoint statements are limited to consistent periodic or radial operators on active positive cells. Masked-vacuum, nonperiodic, logarithmic radial public-$v_P$, and capped extreme-argument paths are not claimed as exact derivatives.

The external BLPS results remain mixed by metric and are stored-$E_{\mathrm{tot}}$ diagnostics under an unmatched-temperature internal-energy convention, not a matched-temperature ensemble or true zero-temperature KS ensemble. \texttt{synth\_nl\_a} has all-eight static error $2.412\%$ and all-eight SCF energy error $603.564$~meV/atom, compared with $6.302\%$ and $1526.605$~meV/atom for LKT, but its bulk energy error is $590.646$~meV/atom versus $585.133$~meV/atom for LKT, its Al-fcc $B_0$ error is $+25.210\%$ versus $+6.605\%$, its Si phase sign is wrong, and its one-shot mean wall time is $15.22$~s versus $1.67$~s. The $923.041$~meV/atom all-eight advantage decomposes into $-4.135$~meV/atom from six bulks and $+927.176$~meV/atom from two periodic arrays and is therefore entirely array-driven. WT and gradient-free default HC give smaller bulk density and energy errors but do not supply complete all-eight results. Diamond-Si WT/HC/MGP/TF+vW/9 fits are excluded because they are unbracketed or bound-active; earlier \texttt{synth\_a} is excluded by the diamond-Si RMS adequacy rule.

These outcomes are not an independent generalization test: model form was selected earlier, the custom KS generator is unavailable for independent validation, and the small systems are restricted-spin periodic arrays. Metallic solids and periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si uses fixed occupations with zero smearing. The available data support a constrained theorem map and metric-specific confirmation diagnostics, not a general materials accuracy, convergence, or cost ranking. Independently validated zero-$T$ references, controlled timings, and genuinely held-out systems remain necessary before making those broader claims.
```

## Publication-readiness polish

### Changes

1. **Front and back matter.** Populated the title block with Csaba Rosztóczy, Department of Medical Physics and Informatics, University of Szeged, ORCID 0009-0006-0945-422X, and corresponding email; added a tool/infrastructure Acknowledgment crediting the Open Math OS environment; added a neutral AI usage statement; added a DOI-status note; and added Appendix C, a concise Change Log and Remaining Blockers summary.
2. **Caveat de-duplication.** Kept the canonical smearing/timing conventions in Sec. IV.B/IV.C, and replaced repeated full statements in the Abstract, Introduction, Results captions, limitations, conclusions, tables, and Appendix B with concise cross-references. Condensed Sec. VI to six scoped items and moved ledger/hash mechanics into Appendix B.
3. **Notation, rendering, and diagnostics.** Normalized `$\rho_0$-free` notation (removing any `po-free` form), confirmed the scaling-error bound as `$5.06\times10^{-16}$`, converted visible `PASS`/`FAIL`/`TIMEOUT` status walls into physics-facing outcomes (`converged`, `nonconverged`, `120~s limit`, `accepted`, `rejected`, `excluded`), preserved boxed main equations with punctuation and `\qedhere` proof markers, and retained the `w1` symbolic-vs.-executed drift and `13/13 -> 11/13` quarantine in concise form.
4. **Verification.** Rebuilt all 12 tables and four vector figures, recompiled a 28-page PDF, and reran the numeric audit (`485/485`), journal-style checks (`344/344`), and final validation (`57/57`). All protected candidate/verifier/reference/external-validation trees remain unchanged.

Final PDF SHA-256: `8c99ee2ba87737ceb0b2575029b90ddf007924d9590336d8f2bfab2c513869fb`.

## Manual DOI check and archived generator integration

1. **DOI status.** Updated `MANUAL_DOI_CHECKLIST.md`, Data availability, AI usage statement, Appendix B, and Appendix C to record that all 21 DOI records were manually inspected by the author and marked `OK`. The build and audit scripts verify the presence of the `OK` flags but do not re-derive the human inspection.
2. **Archived generator sources.** Added `reference_generator_scripts/generate_blps_ks_references.py`, `reference_generator_scripts/generate_lpp_ks_references.py`, and `reference_generator_scripts/generate_ks_references.py`. The BLPS generator SHA-256 matches the `generator_sha256` entry in `reference_data_blps/manifest.json`; the LPP and gate manifests name their generators without recording source hashes. All three hashes are recomputed by the build and listed in Table XVI.
3. **Scope wording.** Replaced "unavailable custom Kohn--Sham generator" with "archived but independently unvalidated custom Kohn--Sham generator" throughout the Abstract, Introduction, Protocol, Limitations, Conclusions, Appendix B, and Change Log. The remaining blocker is now independent validation (including a QE/ABINIT cross-check), not source availability.
4. **Verification.** Regenerated 12 tables and four vector figures, recompiled a 28-page PDF, and reran the strict numeric audit (`489/489`), journal-style checks (`345/345`), and final validation (`60/60`). All protected candidate, verifier, reference, and external-validation values remain unchanged.

Final PDF SHA-256: `527fee2931650338d1ccc5eafe522c4e384d1237de7a0d5ac26555be4030a7d0`.

## Public repository availability

Added the public repository URL `https://github.com/roszcsab/openmathos-ofdft` (branch `main`) to the Data availability statement and the Change Log, and added a top-level `README.md` describing the manuscript, verifier harness, frozen reference sets, generator sources, external validation, and reproduction commands. Regenerated the 28-page PDF and reran the strict numeric audit (`489/489`), journal-style checks (`345/345`), and final validation (`61/61`). Duplicate frozen `*_bundle.zip` archives and the local `.skill/` directory are excluded from version control; the unpacked reference trees are canonical.

Final PDF SHA-256: `555875d54c3ee6bc9a1e42d0ee1af07c6c492467d666862494c561b7d1d5c2a4`.

## License, citation metadata, and arXiv package

Added the repository-level Apache-2.0 `LICENSE`, third-party `NOTICE` (retaining the upstream BLPS CC BY-ND 4.0 terms), and `CITATION.cff`. Added `manuscript_prb/build_arxiv_package.py`, which writes a deterministic minimal arXiv source archive containing only `main.tex`, `refs.bib`, `main.bbl`, `sections/*.tex`, `tables/*.tex`, and `figs/*.pdf`. The archive was extracted and compiled independently to a 28-page PDF with no overfull boxes. Repository documentation and `.gitignore` updated.

## Final typesetting and PDF-export audit

Fixed CR-control-character leakage in generated table notes that had produced `efsec:packet-theorem`, `efapp:repro`, and `ho_+` in Tables I and II; both cross-references and `\rho_+` now render correctly. Standardized `Si β-Sn` labels, fixed phase-pair en dashes inside math, widened Table XVI path cells (and renamed the uploaded gate generator to its manifest name `generate_ks_references.py` so its path renders without a lost space), kept journal names and DOIs unbroken, and added regression checks for control characters, mangled reference prefixes, table column consistency, Table III scaling/Lindhard alignment, and `\rho_+`/table-note integrity. Figure 2 heatmaps and colorbars are now fully vector (rectangular patches plus vector colorbar; `pdfimages -list` reports zero raster entries in the final PDF). Figure 1's y-axis label was moved outside the tick labels, and the near-crossover inset was moved to the left side below the legend, clear of the main data lines. Rebuilt all tables/figures and the 28-page PDF; `audit_manuscript.py --strict` = 489/489, `check_journal_style.py` = 355/355, `validate_manuscript.py` = 62/62.

Final PDF SHA-256: `3eb4bb3f2903a481c39c0579cc1979cb2e915e1d3ec4fcecf04a6af0b2f052c3`.
