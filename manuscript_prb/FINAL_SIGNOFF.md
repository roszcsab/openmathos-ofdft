# Final signoff — Step 1 clean re-verification

**Decision: NOT READY FOR JOURNAL SUBMISSION.**  
**Updated readiness grade: D — substantial repairs verified, but critical reference, validation, layout, and editorial issues remain open.**  
**The automated checks are clean; they are not, by themselves, a submission signoff.**

This report supersedes the earlier signoff snapshots and re-tests their named blockers. Only `FINAL_SIGNOFF.md` was updated. No scientific manuscript source, table, bibliography, figure, or frozen input was edited. The user reported that no other session was editing; hashes were stable throughout this re-verification. Ultramath was not started or resumed.

## 1. Current snapshot and automated checks

| Item | SHA-256 / result |
|---|---|
| `main.tex` | `10a4fb9cc2ccaf8f7bb1dbfc13c856942d4587a06784018ff028c492f8bbc8b9` |
| `sections/appendix_adjoints.tex` | `2a580117c1ec1d32a7b0229f6b962437c73dba97f65228d0f28ad291e3f5a46b` |
| `refs.bib` | `e13036114d24c47e3be54605ba995f57d7394bfc7f2086ccbe1b4e9682ad9e0e` |
| `audit_manuscript.py` | `79a3695f4e5bda06477900f7eb2f3efcc971cccb46be5ab2214aa068f6ac3754` |
| `check_journal_style.py` | `12ae3dc8468abfbf94e1f34897681171b6c8abb3b4f355fd8a4eced75ded725f` |
| `check_operator_scope.py` | `0029f0f11471fdd2554529c4158bcd7c4b9a22884576307b1d74aceb6ac5438d` |
| `build_tables_and_figs.py` | `e04e8f74d0128b029e2e559e98ac56b0250ad05576a2209502da1b2ab62de997` |

All commands ran in an isolated mirror with every protected input tree linked read-only.

| Check | Result |
|---|---|
| `python3 -B manuscript_prb/audit_manuscript.py --strict` | **CLEAN, 485/485, exit 0** |
| `python3 -B manuscript_prb/check_journal_style.py` | **CLEAN, 488/488, exit 0** |
| `python3 -B manuscript_prb/check_operator_scope.py` | **Exit 0**; corrected screening, quadrature, and cap checks pass |
| Fresh scratch `latexmk -C` and `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex` | **Exit 0; 29 pages; zero LaTeX errors, BibTeX warnings, undefined references/citations, or overfull boxes over 10 pt (zero total)** |

The numeric audit's embedded fresh Round-5 VSP check again returns **11/13**, not 13/13. The outer CLEAN verdict records that known discrepancy; it is not a fresh certificate pass.

## 2. Clean re-verification matrix

**Status:** **R** = resolved for the stated scope; **P** = partially resolved; **S** = scoped but underlying work remains open.

| Blocker | Status | Independent evidence and remaining qualification |
|---|---|---|
| **A-C01 — Appendix A math and quadratures** | **R** | `appendix_adjoints.tex:10-26` now defines cell weights, face weights, and the cell-inner-product variation; `:57-60` has $H_j=a_jq_j^2k_F^2\mathcal G=a_j\ell_j^4k_F^2\mathcal G$; `:131-137` has the corresponding $q_j^2$ factors in $A_R$. Independent tests gave cell/face error `0.0`, generic-variation error `1.19e-16`, w2 total-recomposition error `0.0`, and H errors below `1.4e-16`. The mirror operator JSON reports cell/face `9.61e-17`, variation `9.10e-17`, and w2 recomposition `0.0`. |
| **B-C01 — smeared internal energy versus 0 K wording** | **P** | The phase caption (`tables/tab_phase.tex:23`), protocol (`:17-24`), limitations (`:17`), and reproducibility appendix (`:22`) now explicitly describe an **unmatched-temperature internal-energy convention**, not a true zero-temperature KS ensemble; the old “internal 0 K” caption is gone. However, `main.tex:59`, `sections/introduction.tex:30`, and `sections/conclusions.tex:7` still say “finite-smearing references” without the diamond-Si fixed-occupation/zero-smearing exception stated at `protocol.tex:24` and `limitations.tex:16`. No converged zero-$T$ or matched-temperature replacement ensemble or custom-KS validation was supplied. |
| **B-C03 — BM fit adequacy / RMS** | **R** | `build_tables_and_figs.py:439-493` declares a uniform **1.0 meV/atom** RMS screen and applies identity, adequacy, bracketing, and bounds decisions. Independent recomputation of all **38 valid, fully converged** rows found no RMS or decision errors; the two incomplete LMGP rows remain unassessed. Earlier `synth_a` diamond Si is rejected at `1.457248 > 1.0`, w2 passes at `0.181515`, WT is rejected at `1.524706`, and MGP at `3.590107` meV/atom. Other exclusions still apply independently, e.g. TF+vW/9 passes RMS at `0.865654` but fails bracketing/bounds. The text correctly calls this a fit-quality screen, not an accuracy certification. |
| **Cap diagnostic — $dF/dx$ versus $dF/dz$** | **R** | `check_operator_scope.py` now uses high-precision `mpmath` and distinguishes uncapped $dF/dx$, uncapped $dF/dz$, returned $F_z$, and the true clamped derivative. Independent evaluation at $x=701$ gives $dF/dx=-7.254344594099045\times10^{-305}$, $dF/dz=-9.198725115357800\times10^{-308}$, returned $F_z=-2.500472732606694\times10^{-307}$, and true clamped $dF/dz=0$; $F_{\rm cap}/F_{\rm uncapped}=e$. The $x=700$ one-sided jump is also correct. `constructions.tex:44`, `limitations.tex:8`, and `appendix_adjoints.tex:32` now state this distinction accurately. |
| **Bibliography metadata** | **P** | `refs.bib:86` now has `Laricchia2014` pages `164--179`, and `:156` identifies the DFTpy commit as an `examples/DATA` recpot mirror, not a package-source release. All **21 DOI records** resolve through Crossref; no remaining title/page mismatch was found beyond registry nuances such as missing volume data, online-first year versus issue year, and first-page-only records. Earlier given-name problems are avoided by initials. **All 21 rows in `MANUAL_DOI_CHECKLIST.md` remain `PENDING HUMAN`**, so citation signoff is incomplete. |
| **Figure 4 layout** | **R** | The 180-dpi render shows the footnote wrapped into two lines below the axes with no collision or clipping. `build_tables_and_figs.py:827` places it at `y=0.035` with explicit line spacing; PASS-only row filtering remains in place. |
| **Figure 3 layout/caption** | **P** | `results.tex:41` now correctly says MGP and TF+vW/9 are not plotted, and the EOS/RMS review is visible. However, the annotation at `build_tables_and_figs.py:773-774` still covers part of the Si diamond curve and markers in the 180-dpi render, contradicting the “every point is visible” statement at `protocol.tex:55`. Move or restyle the annotation. |
| **`check_journal_style.py` presence** | **R** | The script exists, is referenced correctly at `main.tex:78`, and exits 0 with **488/488** checks. Its CLEAN result does not eliminate the independent style issues listed below. |
| **Fresh compile and numeric audit** | **R** | Fresh compilation and the strict numeric audit pass as listed above. These results do not close the VSP reproducibility issue or the semantic/style issues below. |

## 3. Remaining open issues

### 3.1 Reference and scientific validation

- **B-C01 wording and evidence:** correct the remaining shorthand at `main.tex:59`, `sections/introduction.tex:30`, and `sections/conclusions.tex:7` so it cannot be read as saying every reference is smeared. Preserve the explicit diamond-Si exception. A true zero-$T$ or matched-temperature ensemble, custom-KS generator/release record, and independent solver/convergence validation remain absent (`protocol.tex:15`, `limitations.tex:17`).
- **Previously critical code/data paths:** the current operator record still gives nonperiodic integration-by-parts residual `41.06757945787547`, radial public/internal $v_P$ mismatch `11.621811697856847`, and masked-vacuum zero with large step-dependent activation derivatives. The manuscript now scopes the claims appropriately, but the code/schema and regenerated metrics are not repaired.
- **Other open methodology:** controlled sequential timing, Euler-residual/alternative-optimizer assessment, nonzero-$\lambda$ HC and tuned baselines, periodic-image and restricted-spin error bars, and VSP version/optimizer reconciliation remain open. Both cluster NPZs still store `isolated_cluster=True` alongside periodic flags. w1's frozen symbolic string and exact/structural provenance remain uncorrected. General set-valued VSP extrema and constructive K/L-shell formation remain open.

### 3.2 Layout and formal style

- **Figure 3:** move the annotation at `build_tables_and_figs.py:773-774`; it obscures Si data despite `protocol.tex:55` saying every point is visible. Figure 4 is resolved.
- **Submission placeholders:** `main.tex:51,81` still contains author/affiliation and acknowledgment placeholders; `appendix_repro.tex:29` still says names are intentionally blank.
- **Acronyms and notation still requiring correction:** `KEDF` at `main.tex:64,66` and `sections/introduction.tex:30`; `HC` before expansion at `sections/protocol.tex:31` and in table captions; standalone `OF` at `protocol.tex:17,26,33,35-36` and `limitations.tex:16-17`; `VM` at `protocol.tex:29`; `NumPy ZIP (NPZ)` at `protocol.tex:24`; `CSV`/`DOI` at `appendix_repro.tex:2,29`; `QE`/`ABINIT` at `protocol.tex:15` and `limitations.tex:17`; late `V_0`/`B_0`/`E_0`/`\Delta F` definitions at `protocol.tex:2,4,22,42` versus `tables/tab_eos.tex:63` and `tables/tab_phase.tex:23`.
- **Workflow labels:** `Round-9` at `sections/results.tex:16`; `development schema` at `sections/obstructions.tex:2`; `Worker-3` and `W3` at `sections/obstructions.tex:263,267` and `sections/limitations.tex:6`; `two-worker` at `sections/results.tex:57`, `sections/limitations.tex:13-14`, and `tables/tab_eos.tex:63`. Provenance-only Round/Gate/Verifier paths in `tables/tab_provenance.tex:10-15` and `sections/appendix_repro.tex` are a separate reproducibility-scope decision, not silently treated as narrative prose.
- **Math, units, and identifiers:** `bcc-fcc` and `Sn-CD` at `sections/results.tex:47` and `tables/tab_phase.tex:8`; `vP_{...}` versus `v_P` at `sections/results.tex:16` and the static tables; `22bohr` instead of the frozen `22Bohr` identifier at `sections/appendix_repro.tex:14`; regular unit spaces at `sections/protocol.tex:13` and `sections/obstructions.tex:269`; missing/ambiguous unit attachment at `sections/results.tex:27,29,47`, `sections/limitations.tex:12,14`, and `sections/conclusions.tex:5`.
- **Acronym repetition and status semantics:** repeated definitions remain, including UEG at `sections/introduction.tex:19`, `sections/results.tex:5`, and `tables/tab_response.tex:20`; LKT at `main.tex:59`, `sections/introduction.tex:28`, `sections/results.tex:5`, and `tables/tab_response.tex:20`; SCF at `sections/introduction.tex:30`, `sections/results.tex:22`, and multiple table captions; TF/KS/EOS/BM/RMS/SHA-256/BLPS/CD/vW/WT/HC/LMGP/MGP/fcc/bcc in the locations inventoried in the previous style audit. `N/A` continues to vary between “not evaluated” and “not available or not evaluated” at `protocol.tex:31`, `results.tex:22`, and table footnotes, while `tables/tab_phase.tex:18,23` and `tables/tab_cross_metric.tex:17` use it for failed LMGP calculations instead of `FAIL`/`incomplete`.
- **Timing scope:** `protocol.tex:29` says `one-VM`, `limitations.tex:15` says `one computer`, and `results.tex:57`/`tables/tab_eos.tex:63` say `two-worker`; use one precise statement.

### 3.3 Human checks still required

- All **21 primary DOI inspections** remain `PENDING HUMAN` in `MANUAL_DOI_CHECKLIST.md`; no human inspection is claimed here. Full-text citation/claim review, including HC2010 and software/provenance records, remains necessary.
- Author names, affiliations, and acknowledgments must be supplied and verified. A human must inspect the regenerated full PDF and every table/figure after the remaining edits, especially Figure 3 and the phase/EOS captions.
- No Lean formalization was performed in this re-verification. Mathematical and computational reviewers must still assess the corrected Appendix A, the reference ensemble, EOS adequacy, and the open code/data paths.

## 4. Updated readiness grade

The rubric is unchanged:

- **A:** ready after routine human checks;
- **B:** only minor editorial gaps;
- **C:** substantial open work, but no known false central equation or contradictory critical claim;
- **D:** known critical mathematical/numerical defects or contradictory critical claims remain;
- **F:** central evidence is pervasively invalid.

**Grade D** is retained because B-C01 is only partially repaired and previously critical reference, code/data, and validation issues remain open, alongside submission placeholders and Figure 3/style defects. It is not F: A-C01, B-C03, the cap diagnostic, machine-checked bibliography metadata, Figure 4, script presence, and the fresh compile/numeric/style checks were independently verified and are genuine improvements.

**Required next actions:** correct the remaining Abstract/Introduction/Conclusions smearing shorthand; move the Figure 3 annotation; restore the exact `22Bohr` identifier; resolve the listed style and validation issues; then rerun the strict audits and complete the human DOI and full-PDF reviews before submission.
