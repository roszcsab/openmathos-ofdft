# Point-by-point response to Referee Report R1 and the numeric/code audit

**Manuscript:** `manuscript_prb/main.tex`  
**Revision scope:** No frozen candidate, verifier, reference dataset, or benchmark value was altered. No functional tuning or new KS/OF-DFT calculations were performed. Where the requested repair would require new research or frozen-code changes, the corresponding claim was withdrawn or narrowed rather than retained.

## Verification summary

The revised deterministic builder uses the executed BM formula, recomputes every printed hash, plots machine-reported response values, filters all timing rows to PASS calculations, and independently reviews EOS bracketing and optimizer bounds. `main.pdf` compiles with zero LaTeX errors, zero undefined references/citations, and zero overfull boxes. The full `audit_manuscript.py --strict` run returns **CLEAN, 485 checks, 0 failures**. The operator-scope diagnostics are in `checks/operator_scope.json`; pointwise BM identities are in `checks/bm_identity.json`.

---

## I. Automated defects in `AUDIT_NUMERIC_CODE.md`

### D01 — Hartree-to-meV conversion inconsistency
**Resolution:** The figure builder now uses the frozen runner value `HA_TO_MEV = 27211.386245988` for new meV conversions, while the archived recpot-only value `27.2113834279111` is preserved explicitly for its separate purpose. See `build_tables_and_figs.py:35` and Figure 3's use at `build_tables_and_figs.py:718`; the distinction is stated in Sec. IV.B, `sections/protocol.tex:10-13` and Eq. (`recpot-conversion`). Figure 3 was regenerated.

### D02 — Manuscript/figure BM equation differed from the executed fit
**Resolution:** Eq. (`bm-form`) is now exactly the runner's expression $r=(V_0/V)^{2/3}$, $\eta=r-1$, and $E_0+(9V_0B_0/16)[\eta^3B'+\eta^2(6-4r)]$. See `sections/protocol.tex:42-50` and `build_tables_and_figs.py:403-407`. Every valid, fully converged stored EOS fit is checked pointwise and its recomputed RMS compared with the stored RMS; the two incomplete LMGP rows do not receive that check. See `build_tables_and_figs.py` (`fit_assessment`) and `checks/bm_identity.json`.

### D03 — Provenance caption overstated hash recomputation
**Resolution:** The build now recomputes every printed candidate and runner hash and all seven response-report hashes. Six reports have archived report-file hashes that are checked against their ledgers. The Round-6 ledger has no report-file hash, so the build checks its report path and structural hash and records the recomputed file hash without claiming an archived comparison. See `build_tables_and_figs.py` (`REPORT_PATHS`, `report_provenance`), `checks/input_integrity.json`, generated `tables/tab_provenance.tex`, and Appendix B.A.

### D04 — Figure 1 mixed analytic and finite-grid response values
**Resolution:** The Round-9 curve and inset now use `RESPONSE["synth_nl_a"]["wavevectors"]` directly, including the $\eta=1$ annotation. See `build_tables_and_figs.py:617-621` and `:635-651`. The dense curve is used only for the separately labeled exact Lindhard reference. Caption values remain those in `sections/results.tex:5` and generated `tables/tab_response.tex`.

### D05 — Numerical caps were undisclosed
**Resolution:** The sech cap at 700, $Q$ cap at $\pm700$, and $\log X$ cap at $\pm700$ are disclosed. The corrected high-precision diagnostic distinguishes uncapped $dF/dx$, uncapped $dF/dz$, the nonzero returned $F_z$, and the zero true derivative of the clamped function for $x>700$; it also records the one-sided derivative jump at $x=700$. See `check_operator_scope.py`, `checks/operator_scope.json`, Sec. III.A, Appendix A.A, and Sec. VI, item “Numerical caps and switch order.” No global exact-expression or cap-invariance claim is made.

### D06 — Figure 4 included failed LMGP rows
**Resolution:** Every point in the timing figure now requires `status == "PASS"` and `converged == True`; the same rows determine both coordinates. See `build_tables_and_figs.py:735-741`. Open LMGP markers are labeled “PASS-only; incomplete” and the caption at `sections/results.tex:57` states four PASS rows only, not a complete-group mean.

### D07 — False “only Si$_2$” comparison
**Resolution:** The text now lists the actual five systems where w2 lowers $|\Delta E|$—Al fcc, Al bcc, Li bcc, Mg fcc, and Si$_2$—and the three where it does not, while retaining the correct all-eight difference of 23.132 meV/atom. See `sections/results.tex:29`.

### D08 — DFTpy author attribution was not supported by allowed provenance
**Resolution:** The unsupported `Pavanello Research Group` author field was removed and replaced only by the non-author sorting key `key = {DFTpy}` in `refs.bib:152-157`. No substitute author identity is asserted.

### D09 — Empty-year warning for DFTpy220
**Resolution:** The entry now explicitly uses `year = {n.d.}` to document a date-less record rather than inventing a release year. See `refs.bib:155`. BibTeX no longer emits an empty-year warning.

### D10 — Empty-year warning for BLPSLibrary
**Resolution:** The repository entry likewise uses `year = {n.d.}` at `refs.bib:162`. Its pinned commit, not an invented year, supplies provenance.

### D11 — Fresh Round-5 VSP certificate did not reproduce 13/13
**Resolution:** The archived 13/13 certificate is formally retired as current evidence, not merely reported beside a discrepancy. Appendix B.B at `sections/appendix_repro.tex:14` records the current 11/13 outcome, names both failed checks, and quarantines every value in them; `checks/vsp_quarantine/` preserves hashes, raw outputs, and operator controls. The v2 control reproduces the archived JSON byte-for-byte, while current and hybrid controls establish operator-version sensitivity. The scalar bound and analytical planar contradiction are retained independently. No 13/13 validity claim is made.

---

## II. Referee A — Mathematical DFT and functional analysis

### A-C01 — Wrong operator for variable-$\ell$ resolvents
**Resolution:** Appendix A now distinguishes the periodic spectral operator, the finite-volume array-$\ell$ operator, cell weights, face coefficients, and their respective quadratures. Equations (`app:w2-screening`) and (`app:screening-AR`) use the required $a_jq_j^2k_F^2\mathcal G$ and $a_jq_j^2\mathcal G$ factors with $q_j=\ell_j^2$. Direct small-grid checks verify the cell/face variation, both w2 $H_j$ terms, full w2 potential recomputation, and synth $A_R$ at $10^{-16}$ relative error in `checks/operator_scope.json`; the spectral/FV discrepancy remains separately recorded.

### A-C02 — Nonperiodic `-grid3d_div` was incorrectly called an adjoint
**Resolution:** All exact-adjoint claims are now explicitly restricted to consistent periodic or radial operators. Appendix A.A at `sections/appendix_adjoints.tex:28` states that nonperiodic `-grid3d_div` is not the weighted transpose and withdraws the nonperiodic derivative claim. The nonperiodic residual `41.06757945787547` is recorded in `checks/operator_scope.json`. Sec. VI, item “Operator and discretization scope,” `sections/limitations.tex:6`, repeats this boundary.

### A-C03 — Public radial $v_P$ slot was not the internal exact Pauli potential
**Resolution:** The manuscript no longer claims exactness for that slot. Appendix A.A at `sections/appendix_adjoints.tex:30` distinguishes the exact weighted radial transpose used in total $v_s$ from the different logarithmic public subtraction and withdraws all public-slot/total-variation/adversarial exactness claims. The measured public/internal mismatch is `11.621811697856847` in `checks/operator_scope.json`. Energies and total-$v_s$ adjoints are the only radial derivative statements retained.

### A-C04 — Vacuum masks were presented as Gâteaux derivatives
**Resolution:** The domain is now strictly positive active cells only. Sec. III.A at `sections/constructions.tex:2` and Appendix A.A at `sections/appendix_adjoints.tex:32` state that masked zeros are algebraic conventions, not derivatives, and that activation can be direction-dependent or divergent. `checks/operator_scope.json` records masked value `0.0` together with large step-dependent one-sided derivatives. No vacuum exactness claim remains.

### A-M01 — Incorrect switch-order statements
**Resolution:** Sec. III.C now states $Q=O(\varepsilon)$ (or $O(q^2\varepsilon)$ in long-wavelength bookkeeping), $Z=O(\varepsilon^2)$, and $X,\bar\lambda=O(\varepsilon^4)$ at `sections/constructions.tex:134`. Lines 146 and 161 state that the generic mixture is $O(\varepsilon^5)$, not sixth order, and explicitly rule out a fourth-order term while preserving the quadratic/GEA4 conclusion. The regulator alone remains $O(\varepsilon^6)$; special cancellations are not assumed.

### A-M02 — Caps alter extreme values and derivatives
**Resolution:** Corrected in the same locations as audit D05: `sections/constructions.tex:44`, `sections/appendix_adjoints.tex:32`, and `sections/limitations.tex:8`. The text now separates uncapped analytical formulas from capped execution and makes no extreme-argument or cap-invariance claim.

### A-M03 — Conflicting Nyquist $a_j$ conventions
**Resolution:** Eq. (`fv-symbol`) now uses Worker 3's distinct $\widetilde a_j$ and defines $\ell_{{\rm W3},j}^{-2}=(4/\widetilde a_j)k_F^2$, explicitly contrasting it with the main-module $a_j=4/\alpha_j$. See `sections/obstructions.tex:263-267` and Sec. VI, item “Operator and discretization scope,” `sections/limitations.tex:6`.

### A-M04 / B-M10 — A1 quantifier and missing Part I–II exit map
**Resolution:** The abstract at `main.tex:58` and Sec. VI, item “Packet-theorem topology and quantifiers,” `sections/limitations.tex:3`, now restrict A1 to one-sided positivity along order-related affine paths of the specified cone, not pointwise positivity for every density and coordinate. A1's full statement remains at `sections/obstructions.tex:42-45`. The generated Table `tab:axiom-exit` (`build_tables_and_figs.py:548-565`, included at `sections/constructions.tex:170`) reports A1–A6 per module: w1/w2 violate singlet vanishing by strict excess, synth's bound does not decide it, A3–A5 are finite checks only, and no module supplies A6. The conclusion at `sections/conclusions.tex:3` repeats that there is no coexistence claim.

### A-m01 — Strict w2 bound lacked a positive-mass quantifier
**Resolution:** Theorem (`thm:w2-bound`) now requires $N_+=\int\rho_+\,d^3r>0$ and states the masked-vacuum convention explicitly. See `sections/constructions.tex:74-80`. Sec. VI, item “Radial public $v_P$ and vacuum masks,” `sections/limitations.tex:7`, excludes signed nonzero inputs with zero positive part.

### A-m02 — No general 3D critical-point VSP non-attainment theorem
**Resolution:** The abstract at `main.tex:58` now claims only planar reflection-symmetric non-attainment. Sec. VI, item “Helmholtz and envelope regularity,” `sections/limitations.tex:5`, explicitly leaves arbitrary 3D critical points and non-attained, symmetry-broken, set-valued global suprema open. No stronger theorem is stated.

### A-m03 — Threshold was not a total-$v_P<0$ proof
**Resolution:** Sec. II.D at `sections/obstructions.tex:232` now states precisely that $p>a/(12b)$ is a screening-adjoint sign condition; negative total $v_P$ additionally requires aligned gradients and no offsetting $w$ or divergence term. The numerical pocket is retained only as an example. The abstract uses “screening-adjoint sign condition,” not a universal negativity claim.

### A-m04 — Quartic counterexample positivity was asserted without proof
**Resolution:** The short proof is now included immediately after the family in Sec. II.C, Eqs. (`quartic-positivity-condition`) and (`quartic-positivity-bound`), `sections/obstructions.tex:176-186`. It uses $t=r/\sigma$, bounds the ratio by $4e^{-2}/(1-\sigma^2)^2$, and shows positivity for fixed $|\varepsilon|/\rho_0<e^2/4$ at sufficiently small $\sigma$.

---

## III. Referee B — Computational OF-DFT and materials modeling

### B-C01 — Finite-smearing references were called zero-kelvin targets
**Resolution:** OF-DFT zero-temperature energies are compared with KS internal $E_{\mathrm{total}}=T_s+E_{\mathrm{loc}}+E_H+E_{\mathrm{xc}}+E_{\mathrm{ewald}}$ stored by $0.01$~Ha Fermi–Dirac-smeared KS calculations for metals and periodic-array clusters; diamond Si uses fixed occupations. This is explicitly an unmatched-temperature internal-energy convention, not a matched-temperature ensemble or true zero-temperature KS ensemble. Smeared $\Delta F$ is context only. The convention appears consistently in `sections/protocol.tex`, generated `tables/tab_phase.tex`, Results, Limitations, Conclusions, and Appendix B.C. No energy values were changed.

### B-C02 — BM equation and Figure 3 did not match the fit
**Resolution:** Corrected as described for audit D02: Eq. (`bm-form`) at `sections/protocol.tex:42-50`, `bm_energy` at `build_tables_and_figs.py:403-407`, and pointwise RMS identity checks in `checks/bm_identity.json`.

### B-C03 — Unbracketed/bound-active fits were accepted and plotted outside the data
**Resolution:** The independent fit review now checks the exact per-curve RMS in meV/atom, requires RMS at most $1.0$~meV/atom under a documented numerical fit-adequacy rule, and records `adequacy_pass` and `adequacy_reason` in `checks/bm_identity.json`. It also rejects unbracketed $V_0$ and active optimizer bounds. Failed rows are flagged in the EOS table and excluded from derived four-EOS aggregates. In particular, earlier `synth_a/Si_diamond` fails with $1.457248$~meV/atom, while w2 passes with $0.181515$~meV/atom. Figure 3 plots only computed points and its caption no longer claims that MGP or TF+vW/9 is plotted. See `build_tables_and_figs.py` (`fit_assessment`, EOS/cross-metric tables), `sections/protocol.tex`, and `sections/results.tex`.

### B-M01 — Custom KS generator and independent validation were missing
**Resolution:** The manuscript now explicitly identifies this as an unverified custom-solver confirmation dataset, not certified ground truth. Sec. IV.B at `sections/protocol.tex:15` states that the generator is absent from the repository and 64-member archive, that no QE/ABINIT cross-check or convergence study exists, and that residual identities establish only internal consistency. The same limitation appears in Appendix B.C at `sections/appendix_repro.tex:22` and Sec. VI, item “Custom KS generator and smearing mismatch.”

### B-M02 — Headline accuracy–cost benefit was driven by two boxes
**Resolution:** Bulk and periodic-array outcomes are now separated throughout. Results at `sections/results.tex:27` decomposes the 923.041 meV/atom advantage into $-4.135$ from six bulks and $+927.176$ from two arrays and labels it entirely array-driven. The same decomposition appears in the abstract, Sec. VI item “Aggregate advantage is periodic-array driven” (`sections/limitations.tex:13`), and Conclusions (`sections/conclusions.tex:5`). Bulk losses remain explicit.

### B-M03 — Timing was from one concurrent schedule
**Resolution:** The concurrent one-shot times have been replaced by a controlled isolated record from `external_validation_blps/benchmark_timing.py`. The protocol uses one fresh worker at a time on an otherwise idle host, fixed single-thread environment, one warm-up and three measured rounds in fixed order, and records processor model, available CPUs, per-trial load, DFTpy version, and input hashes. Per-system and per-round group means are reported as median [minimum,maximum]. `verify_timing_summary.py` independently checks the record before the deterministic builder and audits consume it; timeouts remain right-censored.

### B-M04 — Optimizer options and convergence claims did not match DFTpy
**Resolution:** Sec. IV.C at `sections/protocol.tex:27` now states the actual behavior: `maxfun` is not read, `ftol` is not an acceptance criterion, `check_converge` uses only energy history/econv/ncheck, and no Euler threshold exists. Timeouts are incomplete runs, not intrinsic divergence. The same limitation is repeated at `sections/limitations.tex:14`; no alternative-optimizer robustness is claimed.

### B-M05 — Default HC disabled its gradient term
**Resolution:** Sec. IV.C at `sections/protocol.tex:31` now discloses `params=None`, `hc_lambda=0`, and $F=1$, and distinguishes this exact gradient-free branch from published semiconductor HC. The original paper was added as `HuangCarterHC2010` in `refs.bib:145-151` and in `MANUAL_DOI_CHECKLIST.md:32`. All “default HC” comparisons are labeled gradient-free, including Results and Sec. VI, item “Default literature settings and reference domain” (`sections/limitations.tex:16`).

### B-M06 — Figure 4 averaged failed LMGP rows
**Resolution:** Corrected as described for audit D06: `build_tables_and_figs.py:735-741` enforces PASS/converged rows, and `sections/results.tex:57` states four PASS-only rows with incomplete coverage.

### B-M07 — Periodic restricted-spin boxes were used as isolated clusters
**Resolution:** The evidence is renamed “periodic arrays” throughout. Sec. IV.B at `sections/protocol.tex:24` explicitly rejects isolated-cluster interpretation, identifies the contradictory `isolated_cluster=True` NPZ flag as a metadata error, and makes no image-error or spin-polarized claim. The same caveat appears in Sec. VI, item “Clusters are periodic-box models” (`sections/limitations.tex:18`). Frozen NPZs were not edited.

### B-M08 — “Independent benchmark” overstated independence
**Resolution:** The manuscript now says “new-reference, zero-source-modification confirmation set,” not independent generalization. Sec. IV.A at `sections/protocol.tex:6` discloses the withdrawal of direct-six/filtered-four variants using internal accuracy/smoothness/cost and subsequent Gate-3 selection. The abstract, Introduction (`sections/introduction.tex:30`), and Sec. VI, item “Selection and symbolic provenance” (`sections/limitations.tex:20`), distinguish no direct constant fitting from model-form selection.

### B-M09 — Archived Round-5 13/13 VSP certificate failed afresh
**Resolution:** Addressed as for audit D11: the archived 13/13 certificate is formally retired as current evidence. Appendix B.B at `sections/appendix_repro.tex:14` records the current 11/13 outcome and exact failed identifiers; `sections/obstructions.tex:251`, `sections/limitations.tex`, and `checks/vsp_quarantine/` exclude all values in those checks. The analytical planar contradiction remains without using the failed optimizer evidence.

### B-M11 — w1 symbolic identity did not match execution and corrupted provenance
**Resolution:** The manuscript follows executed `_core`, namely $Z=\tau_{\rm vW}/(C_{\rm TF}U^{5/3})$ with $U=R_1\rho$ on active cells, whereas the frozen helper declares $Z=S_1(\tau_{\rm vW})/S_1(\tau_{\rm TF})$. Appendix B.C (`sections/appendix_repro.tex`), Sec. VI item “Symbolic and variable-field provenance” (`sections/limitations.tex`), the generated provenance table, `CITATION.cff`, and the Change Log now state the same quarantine. `checks/W1_SYMBOLIC_PROVENANCE.md` and its JSON companion record the full affected hashes and frozen-file identities. The exact/structural hashes are not semantic or deduplication evidence; only file-byte SHA-256 identity is retained. `_core` never calls the helper, so the mismatch alone does not invalidate numerical outputs. W1 was not evaluated in the structural-evaluation gate and no structural-evaluation budget or outcome change is demonstrated. Frozen records are unchanged and no replacement hashes are issued.

### B-m01 — False “only Si$_2$” comparison
**Resolution:** Corrected as for audit D07 at `sections/results.tex:29`, listing all five lower-error systems and all three higher-error systems.

### B-m02 — Figure 1 mixed analytic and machine response
**Resolution:** Corrected as for audit D04 at `build_tables_and_figs.py:617-621` and `:635-651`; only machine wavevectors represent Round-9.

### B-m03 — Hartree-to-meV constants differed
**Resolution:** Corrected as for audit D01 at `build_tables_and_figs.py:35,718` and `sections/protocol.tex:10-13`, with recpot and new-conversion constants kept separate and documented.

### B-m04 — Provenance caption claimed unperformed hash recomputation
**Resolution:** Corrected as for audit D03: every printed candidate, the runner, and all seven response reports are hashed directly, with the Round-6 missing report-file ledger hash explicitly scoped.

### B-m05 — Iteration cap was 199, not 200
**Resolution:** Sec. IV.C at `sections/protocol.tex:27` explicitly states the `range(1,maxiter)` behavior and actual cap of 199. The same statement appears in Sec. VI, item “Computational cost and optimizer acceptance,” `sections/limitations.tex:14`.

---

## Final statement

The R1 revision repaired the enumerated source-level defects available at that stage and narrowed claims that would otherwise require new reference calculations, candidate-code edits, regenerated symbolic hashes, or new convergence studies. The subsequent R2 corrections below address the independent signoff's remaining mathematical, evidence, metadata, and layout findings. Frozen-code and missing-evidence limitations remain open and are not represented as repaired.

---

## R2. Corrections following the independent final-signoff rejection

This section records the six mandatory repairs and the additional blockers in `FINAL_SIGNOFF.md`. No frozen candidate, verifier, reference dataset, external-validation result, or benchmark value was changed.

### R2.1 — A-C01: Appendix A powers and quadratures

- `sections/appendix_adjoints.tex:10-26` now defines cell-centered fields and weights, face-centered $\ell^2_{\rm face}$, the face finite-volume product, and why the cell-centered $\mathcal G$ is summed with cell weights. Equation (`app:generic-variation`) uses the cell inner product consistently.
- `sections/appendix_adjoints.tex:57-60` corrects Eq. (`app:w2-screening`) to $H_j=a_jq_j^2k_F^2\mathcal G(w_j,u_j)=a_j\ell_j^4k_F^2\mathcal G(w_j,u_j)$.
- `sections/appendix_adjoints.tex:131-140` corrects Eq. (`app:screening-AR`) to the corresponding $a_jq_j^2\mathcal G$ terms.
- `check_operator_scope.py:22-61,92-170` adds direct small-grid cell/face, variation, w2-$H_j$, full-w2-potential, and synth-$A_R$ tests. `checks/operator_scope.json` records relative errors of order $10^{-16}$; the maximum is below $5\times10^{-13}$. No frozen source was edited.

### R2.2 — B-C01: unmatched-temperature energy convention

- `sections/protocol.tex:17-22` now gives $E_{\rm total}=T_s+E_{\rm loc}+E_H+E_{\rm xc}+E_{\rm ewald}$ and explicitly names the unmatched-temperature internal-energy convention for the $0.01$ Ha-smeared metals and periodic arrays, with fixed occupations for diamond Si.
- `build_tables_and_figs.py:425-428` generates the same convention in `tables/tab_phase.tex:23`. Consistent wording also appears in `sections/results.tex:41`, `sections/limitations.tex:17`, `sections/conclusions.tex:5`, and `sections/appendix_repro.tex:22`.
- Smeared $\Delta F$ is context only. No energy value was changed, and no matched-temperature or true zero-temperature KS ensemble is claimed.

### R2.3 — B-C03: documented EOS RMS adequacy criterion

- `build_tables_and_figs.py:439-501` computes exact per-curve RMS in Ha and meV/atom, applies the declared uniform threshold of $1.0$ meV/atom, and writes `adequacy_pass`, `adequacy_reason`, and the threshold to `checks/bm_identity.json`.
- `build_tables_and_figs.py:504-520,547-571` excludes failures from derived aggregates and adds compact table flags and notes. Earlier `synth_a/Si_diamond` fails at $1.457248411871118$ meV/atom; w2 passes at $0.1815147563639458$ meV/atom. The rule is a numerical fit-quality screen, not an accuracy certification.
- `sections/protocol.tex:51-53`, `sections/results.tex:49`, `sections/limitations.tex:19`, and `sections/appendix_repro.tex:11` document the criterion and restrict BM identity checks to every valid, fully converged stored fit. The two incomplete LMGP rows are not represented as checked.

### R2.4 — Cap diagnostic: exact high-precision derivatives

- `check_operator_scope.py:182-238` replaces overflow-prone `sinh/cosh` evaluation with 100-digit `mpmath` calculations. It distinguishes uncapped $dF/dx$, uncapped $dF/dz$, implemented returned $F_z$, and the true derivative of the clamped function.
- At $x=701$, `checks/operator_scope.json` records uncapped $F=7.254344594099045\times10^{-305}$, $dF/dx=-7.254344594099045\times10^{-305}$, $dF/dz=-9.198725115357800\times10^{-308}$, returned $F_z=-2.500472732606694\times10^{-307}$, and $F_{\rm cap}/F_{\rm uncapped}=e$.
- For $x>700$, the true clamped derivative is zero while returned $F_z$ is nonzero. `check_operator_scope.py:216-237` also records the one-sided jump at $x=700$. Manuscript wording is corrected in `sections/constructions.tex:44`, `sections/appendix_adjoints.tex:32`, and `sections/limitations.tex:8`; returned $F_z$ is no longer called a clipped derivative.

### R2.5 — Bibliography and provenance

- `refs.bib:86` changes `Laricchia2014` to pages `164--179`, confirmed against the Crossref record for DOI `10.1021/ct400836s`; `audit_manuscript.py:1100` uses the corrected expected value.
- `refs.bib:90,97,104,111` consistently uses F. Sarcinella, and `refs.bib:139` retains B. Zhou. No unsupported given name was introduced.
- `refs.bib:156` identifies commit `35e39032db3d839cd813dfdf84e18ae24e810a08` specifically as the `examples/DATA` recpot mirror commit, not a package-source release identifier. The same scope appears in `sections/protocol.tex:7` and generated `tables/tab_provenance.tex`.
- All DOI entries remain `PENDING HUMAN`; the Crossref checks are not represented as human primary-DOI inspection. BibTeX completes with zero warnings.

### R2.6 — Figure 4 collision

- `build_tables_and_figs.py:783-786` increases the figure height and sets explicit margins, and `:825-827` places a two-line footnote in the reserved bottom margin. No plotted data or PASS/converged filter was changed.
- `figs/fig4_accuracy_time.pdf` was regenerated and rendered at 150 dpi to `checks/rendered/fig4_accuracy_time.png`. Visual inspection confirms separation between the footnote and both lower x-axis labels, with no clipping or overlap.

### Additional R2 blocker repairs

- All seven response reports are hashed in `build_tables_and_figs.py:42-50,178-205`. Six archived report-file hashes are checked; Round 6 has no report-file hash in its CSV, so only its ledgered report path and structural hash are checked and its actual file hash is recorded. See `checks/input_integrity.json` and `sections/appendix_repro.tex:2`.
- `sections/limitations.tex:9` labels nonperiodic/public-radial adversarial outputs as executed third-slot diagnostics, not derivative or positivity evidence.
- `sections/obstructions.tex:40` now says “off-shell, not restricted to Kohn–Sham ground-state densities.”
- `sections/results.tex:41` states explicitly that MGP and TF+vW/9 are not plotted in Figure 3; `sections/introduction.tex:28` fixes the semicolon capitalization.
- Author, affiliation, and acknowledgment fields remain intentional placeholders. No identity was invented.

### R2 final verification

- Strict numeric/code/provenance audit: **CLEAN; 485/485 PASS, 0 FAIL**.
- APS/PRB journal-style checks: **488/488 PASS**.
- Final manuscript validation: **57/57 PASS**.
- PDF: **29 pages**, with zero LaTeX errors, zero BibTeX warnings, zero undefined references/citations, and zero overfull boxes above 10 pt.
- Final PDF SHA-256: `3bd4120885e752b49822c34620b1568b9429c577f25606b742542970d5e98153`.
