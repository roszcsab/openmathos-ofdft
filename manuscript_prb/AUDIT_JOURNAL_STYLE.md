# Independent journal-style audit — locked tree

**Verdict: FAIL — the requested automated checks pass, but the independent formal review finds remaining APS/PRB style defects.**

## Scope and automated results

Reviewed the locked `main.tex` (SHA-256 `10a4fb9cc2ccaf8f7bb1dbfc13c856942d4587a06784018ff028c492f8bbc8b9`), all `sections/*.tex`, all `tables/*.tex`, and `refs.bib` (SHA-256 `e13036114d24c47e3be54605ba995f57d7394bfc7f2086ccbe1b4e9682ad9e0e`). The requested commands ran in an isolated mirror so no existing manuscript file was edited. Only this report was written in the project.

| Check | Result |
|---|---|
| `python3 -B manuscript_prb/audit_manuscript.py --strict` | **CLEAN, 485/485, exit 0** |
| `python3 -B manuscript_prb/check_journal_style.py` | **CLEAN, 488/488, exit 0** |
| Fresh scratch `latexmk -C main.tex` and `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex` | **Exit 0; 29 pages; zero LaTeX errors, BibTeX warnings, undefined references/citations, or overfull boxes over 10 pt (zero total)** |
| Independent numerical spot check | Headline values and the weighted `923.041` meV/atom decomposition agree with `external_validation_blps/results_blps.json` |

Audit hygiene: independent Python imports temporarily created three `verifier/__pycache__` files. Those audit-generated files were removed, the locked 18-file verifier tree was restored, and the final strict rerun is CLEAN. All three protected trees match their recorded hashes; no manuscript source changed during the audit.

The fresh compile diagnostics are zero LaTeX errors, zero undefined lines, zero overfull boxes, and zero `Warning--` lines. All 21 DOI records also resolve through Crossref; no remaining title/page mismatch was found beyond registry nuances such as missing volume data, online-first year versus issue year, and first-page-only records. Human DOI inspection remains pending.

## Independent defects missed by the linter

### Abstract and submission front matter

- **A01 — `main.tex:59`.** The Abstract uses `RMS-inadequate` before defining RMS (root-mean-square) anywhere in the Abstract. The Abstract also uses the `vW` macro in `$T_s-\TvW$` without expanding von Weizsäcker (vW) there. `LKT` is expanded correctly at first use; these two other acronym/notation uses are not covered by the linter's Abstract check.
- **A02 — `main.tex:51,81`; `sections/appendix_repro.tex:29`.** Author/affiliation and acknowledgment placeholders remain. The latter also says names are intentionally blank, which is inconsistent with the placeholders. These are submission blockers even though the style linter passes their presence.

### Acronyms, short forms, and repeated definitions

- **A03 — `main.tex:64,66`; `sections/introduction.tex:30`; `sections/obstructions.tex:267`.** `KEDF`/`KEDFs` is used without ever being expanded as “kinetic energy density functional (KEDF).”
- **A04 — `sections/protocol.tex:31`.** `HC` is used before the later `Huang--Carter (HC)` expansion on the same line. Table captions/footnotes also do not supply a local expansion, at `tables/tab_scf_details.tex:132,148`, `tables/tab_cross_metric.tex:19,22`, `tables/tab_phase.tex:20,23`, `tables/tab_static_summary.tex:19,22`, `tables/tab_static_systems.tex:19,22`, `tables/tab_scf_summary.tex:21,24`, `tables/tab_eos.tex:21,34,47,60,63`, and `tables/tab_failures.tex:16-17,22`.
- **A05 — `sections/protocol.tex:17,26,33,35-36`; `sections/limitations.tex:16-17`; `tables/tab_phase.tex:23`.** Standalone `OF` is used without a definition; defining `OF-DFT` does not define the short form `OF`.
- **A06 — `sections/protocol.tex:29`.** `VM` is used without expansion (`one-VM`). The timing scope also drifts between `one-VM`, `one computer` at `sections/limitations.tex:15`, and `two-worker` at `sections/results.tex:57` and `tables/tab_eos.tex:63`.
- **A07 — `sections/protocol.tex:24`.** `NumPy ZIP (NPZ)` is not a valid expansion of NPZ. Use “NumPy ZIP archive (NPZ)” or literal `.npz` archive terminology.
- **A08 — `sections/appendix_repro.tex:2,29`; `sections/protocol.tex:15`; `sections/limitations.tex:17`.** `CSV`, `DOI`, `QE`, and `ABINIT` are used without expansion. If these are proper package/name forms rather than acronyms, state that explicitly; otherwise expand them at first use.
- **A09 — `sections/protocol.tex:2,4,22,42`; `tables/tab_eos.tex:63`; `tables/tab_phase.tex:23`.** `V_0`, `B_0`, `E_0`, and `\Delta F` are used before their definitions. `\Delta F` first appears at `sections/protocol.tex:22` and is defined only later at `tables/tab_phase.tex:23`; the other three are defined only in the EOS footnote.
- **A10 — inconsistent `N/A` expansion and status semantics.** `sections/protocol.tex:31` says “not evaluated (N/A),” `sections/results.tex:22` says “Not evaluated (N/A) means no result,” and `tables/tab_cross_metric.tex:22`, `tables/tab_failures.tex:22`, and `tables/tab_scf_summary.tex:24` say “not available or not evaluated.” The detailed SCF captions at `tables/tab_scf_details.tex:4,36,68,100,132` use yet another wording. Standardize one expansion. Additionally, `tables/tab_phase.tex:18,23` and `tables/tab_cross_metric.tex:17` use `N/A` for LMGP calculations that actually failed; label them `FAIL` or explicitly `incomplete`, not `N/A`.

### Duplicate-definition inventory

These are repeated definitions, not necessarily first-use errors. A strict one-definition rule requires consolidation:

- **UEG:** `sections/introduction.tex:19` (two variants in one line), `sections/results.tex:5`, `tables/tab_response.tex:20`.
- **TF:** `sections/introduction.tex:9`, `sections/results.tex:5`, `tables/tab_response.tex:20`, `tables/tab_axiom_exit.tex:15`.
- **KS:** `sections/introduction.tex:1`, `sections/results.tex:41`, `tables/tab_eos.tex:63`, `tables/tab_phase.tex:23`, `tables/tab_static_summary.tex:22`, `tables/tab_static_systems.tex:22`, `tables/tab_cross_metric.tex:22`.
- **LKT:** `main.tex:59`, `sections/introduction.tex:28`, `sections/results.tex:5`, `tables/tab_response.tex:20`.
- **SCF:** `sections/introduction.tex:30`, `sections/results.tex:22`, `tables/tab_failures.tex:22`, `tables/tab_scf_details.tex:4,36,68,100,132`, `tables/tab_scf_summary.tex:24`, `tables/tab_cross_metric.tex:22`.
- **EOS:** `sections/introduction.tex:30`, `tables/tab_cross_metric.tex:22`, `tables/tab_failures.tex:22`, `tables/tab_eos.tex:63`.
- **BM:** `sections/protocol.tex:2`, `sections/results.tex:41`, `tables/tab_eos.tex:63`.
- **RMS:** `sections/protocol.tex:51`, `sections/results.tex:11`, `tables/tab_response.tex:20`.
- **SHA-256:** `main.tex:78`, `sections/limitations.tex:20`, `tables/tab_provenance.tex:24`.
- **BLPS:** `sections/introduction.tex:30`, `sections/protocol.tex:7`, `tables/tab_provenance.tex:24`.
- **CD:** `sections/protocol.tex:31`, `tables/tab_phase.tex:23`.
- **vW:** `sections/introduction.tex:9`, `tables/tab_static_summary.tex:22`.
- **WT:** `sections/introduction.tex:28`, `sections/results.tex:22,41,57`.
- **HC:** `sections/protocol.tex:31`, `sections/results.tex:22,41,57`.
- **LMGP:** `sections/introduction.tex:28`, `sections/results.tex:22,57`.
- **MGP:** `sections/introduction.tex:28`, `sections/results.tex:22` (variant expansion).
- **fcc/bcc:** `sections/protocol.tex:31`, `tables/tab_phase.tex:23`.

### Internal workflow jargon in scientific prose

- **W01 — `sections/results.tex:16`.** `Round-9` remains in the Results narrative.
- **W02 — `sections/obstructions.tex:2`.** `development schema` remains an internal workflow label.
- **W03 — `sections/obstructions.tex:263,267`; `sections/limitations.tex:6`.** `W3` and `Worker-3` preserve the internal Worker-3 identifier.
- **W04 — `sections/results.tex:57`; `sections/limitations.tex:13-14`; `tables/tab_eos.tex:63`.** `two-worker` scheduling language remains in scientific prose/captions.
- **W05 — `tables/tab_provenance.tex:4`.** The visible table caption says `Round-6 ledger`, another internal round label.
- **Provenance-only occurrences, listed separately rather than counted as main-scientific-prose defects:** `tables/tab_provenance.tex:10-15` contains `round9_nonlocal_breakthrough`, `round8_solids_v3`, and `verifier/controls` paths; `sections/appendix_repro.tex:2,14,16,24,29` contains Round/Gate/Verifier labels. These belong to the reproducibility/provenance record, but are relevant if the requested ban applies to every file rather than only narrative prose.

### Grammar, mathematics, units, and notation

- **T01 — `sections/results.tex:47`; `tables/tab_phase.tex:8`.** `bcc-fcc` and `Sn-CD` use a hyphen minus inside math labels. Use the en-dash forms `bcc--fcc` and `Sn--CD` (or spell out the phase pair).
- **T02 — `sections/protocol.tex:13`; `sections/obstructions.tex:269`.** Regular spaces remain after math before `meV/Ha` and `bohr`; use non-breaking `~` before the units.
- **T03 — `sections/results.tex:16`; `tables/tab_static_summary.tex:4,8,22`; `tables/tab_static_systems.tex:4,22`.** The notation drifts between `vP_{...}` and the defined physical potential `v_P`. Use one consistent notation or explicitly define the metric identifier.
- **T04 — `sections/appendix_repro.tex:14`.** The frozen check identifier was changed from `numeric_full_field_22Bohr_additivity_failure` to `numeric_full_field_22bohr_additivity_failure`. Restore the exact identifier; this is also a `bohr`/`Bohr` drift.
- **T05 — unit attachment is missing or ambiguous in paired values:**
  - `sections/results.tex:27`: `603.564` lacks `meV/atom` before “versus.”
  - `sections/results.tex:29`: `886.466` lacks `meV/atom` before “versus.”
  - `sections/results.tex:47`: KS `+84.583` and the first Si value `-747.589` lack `meV/atom`.
  - `sections/limitations.tex:12`: WT/HC energy pairs `169.215` and `113.309` lack `meV/atom`; `603.564` before “versus” also lacks it.
  - `sections/limitations.tex:14`: `52.73` lacks `s`.
  - `sections/conclusions.tex:5`: `590.646` lacks `meV/atom`, `15.22` lacks `s`, and the decomposition values `-4.135` and `+927.176` lack `meV/atom`.

### Scientific caveat and scope drift

- **C01 — `main.tex:59`; `sections/introduction.tex:30`; `sections/conclusions.tex:7`.** “Finite-smearing references”/“references are finite-smearing” overgeneralizes the reference set. `sections/protocol.tex:24` and `sections/limitations.tex:16` correctly state that diamond Si uses fixed occupations and zero smearing. Say that the set includes finite-smearing calculations, with the diamond-Si exception.
- **C02 — `sections/protocol.tex:29`; `sections/limitations.tex:15`; `sections/results.tex:57`; `tables/tab_eos.tex:63`.** The timing scope drifts among `one-VM`, `one computer`, and `two-worker` wording. Use one precise scope statement throughout.
- **C03 — `build_tables_and_figs.py:773-774`; `sections/protocol.tex:55`.** The Figure 3 annotation covers part of the Si diamond curve and markers in the 180-dpi render, contradicting “every point is visible.” Move or restyle the annotation. Figure 4's footnote is clean in the current render.

### Checks with no additional defect found

- Headline numeric values and the weighted decomposition were independently recomputed and agree with the source record.
- No display-equation trailing-punctuation defect was found in the independent scan.
- No broken `Fig./Figure`, `Eq./Equation`, `Table`/`Tab.`, or sentence-start/mid-sentence cross-reference casing defect was found; no duplicate labels were found.
- No promotional or anti-sensationalist tone drift was found in the Abstract or Conclusions. Promotional-term hits are directory names or negated/comparative uses.
- Current bibliography metadata resolves through Crossref without a remaining title/page mismatch beyond the registry nuances noted above. This does not mark any DOI as human-inspected.

## Final Abstract — verbatim from `main.tex:58-59`

```tex
\noindent
We prove obstructions to globally positive orbital-free kinetic functionals and evaluate three $\rho_0$-free Helmholtz constructions. An $\mathbb R^3$ packet theorem excludes simultaneous one-sided positivity on order-related affine paths of a specified cone, two-electron singlet vanishing, fixed-gap size consistency, $\lambda^2$ scaling, thermodynamic Thomas--Fermi behavior, and packetwise lower semicontinuity. We also treat quartic curvature and planar screening-envelope non-attainment. The frozen modules \texttt{synth\_nl\_a}, \texttt{w2\_windowed\_vw\_reg}, and \texttt{w1\_coercive\_q4\_filteredconvex} have no fitted parameters and use six, four, and seven Helmholtz solves. The second has a strict positive-mass $T_s-\TvW$ bound. Adjoints exclude nonperiodic, vacuum-masked, public-radial-$v_P$, and capped paths. Earlier model selection, an unverified custom Kohn--Sham generator, finite-smearing references, and restricted-spin periodic arrays preclude independent generalization or zero-temperature claims. Across them, all-eight frozen-Kohn--Sham mean errors are $2.412\%$, $2.558\%$, and $4.100\%$, bulk self-consistent density errors are $2.319\%$, $2.539\%$, and $2.330\%$, and bulk mean absolute energy errors are $590.646$, $654.578$, and $593.303$~meV/atom under that convention. For \texttt{synth\_nl\_a}, the all-eight energy error is $603.564$~meV/atom and one-shot mean wall time is $15.22$~s, compared with $1526.605$~meV/atom and $1.67$~s for Luo--Karasiev--Trickey (LKT). The advantage is entirely array-driven: its bulk error exceeds LKT's $585.133$~meV/atom, its Al-fcc bulk-modulus error is $+25.210\%$ versus $+6.605\%$, and its Si $\beta$-Sn--diamond difference is $-747.589$ versus $+197.674$~meV/atom. Bulk-only Wang--Teter and gradient-free default Huang--Carter models give smaller bulk errors. Unbracketed, bound-active, or RMS-inadequate fits are excluded from derived aggregates. Results are metric-specific diagnostics, not a general ranking.
```

## Final Conclusions — verbatim from `sections/conclusions.tex:1-7`

```tex
We have established a set of scoped compatibility results for three-dimensional orbital-free kinetic functionals. The packet theorem identifies an exact conflict among one-sided positivity on the order-related affine paths of a specified cone, two-electron singlet vanishing, fixed-gap additivity, $\lambda^2$ scaling, thermodynamic TF, and packetwise lower semicontinuity. The quartic identity and Helmholtz adjoint analysis identify curvature and screening-sign mechanisms. The envelope analysis separates regular attained optimizer statements from planar reflection-symmetric non-attainment and leaves general set-valued extrema open; failed variable-field numerical certificates are not used as evidence.

The three frozen Helmholtz constructions do not demonstrate coexistence with A1--A6. w1 and w2 have strictly positive excess and therefore violate exact singlet vanishing for positive integrated $\rho_+$; synth's singlet behavior is not decided by its bound, and none supplies the required path positivity or packet topology. w2 has a strictly positive analytical $T_s-\TvW$ bound for positive integrated $\rho_+$, and \texttt{synth\_nl\_a} satisfies $T_s\ge\TTF/4+7\TvW/9$. Discrete-adjoint statements are limited to consistent periodic or radial operators on active positive cells. Masked-vacuum, nonperiodic, logarithmic radial public-$v_P$, and capped extreme-argument paths are not claimed as exact derivatives.

The external BLPS results remain mixed by metric and are stored-$E_{\mathrm{tot}}$ diagnostics under an unmatched-temperature internal-energy convention, not a matched-temperature ensemble or true zero-temperature KS ensemble. \texttt{synth\_nl\_a} has all-eight static error $2.412\%$ and all-eight SCF energy error $603.564$~meV/atom, compared with $6.302\%$ and $1526.605$~meV/atom for LKT, but its bulk energy error is $590.646$ versus $585.133$~meV/atom for LKT, its Al-fcc $B_0$ error is $+25.210\%$ versus $+6.605\%$, its Si phase sign is wrong, and its one-shot mean wall time is $15.22$ versus $1.67$~s. The $923.041$~meV/atom all-eight advantage decomposes into $-4.135$ from six bulks and $+927.176$ from two periodic arrays and is therefore entirely array-driven. WT and gradient-free default HC give smaller bulk density and energy errors but do not supply complete all-eight results. Diamond-Si WT/HC/MGP/TF+vW/9 fits are excluded because they are unbracketed or bound-active; earlier \texttt{synth\_a} is excluded by the diamond-Si RMS adequacy rule.

These outcomes are not an independent generalization test: model form was selected earlier, the custom KS generator is unavailable for independent validation, references are finite-smearing, and the small systems are restricted-spin periodic arrays. The available data support a constrained theorem map and metric-specific confirmation diagnostics, not a general materials accuracy, convergence, or cost ranking. Independently validated zero-$T$ references, controlled timings, and genuinely held-out systems remain necessary before making those broader claims.
```
