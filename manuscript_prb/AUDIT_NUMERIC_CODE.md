# Manuscript numeric, code, provenance, and build audit

**Verdict: CLEAN**

Checks: 501 total; 501 PASS; 0 FAIL.

## Scope and method

- Audited every `.tex` and `.bib` file under `manuscript_prb/`, plus every `build_tables_and_figs.py` file there.
- Compared reported values with `external_validation_blps/results_blps.json`, `reference_data_blps/manifest.json`, `round9_nonlocal_breakthrough/summary_r9.csv`, the Round-9 machine reports, and `round6_constructive_3d/REPORT_R6.md`.
- Regenerated all tables/figures and ran a fresh pdflatex/bibtex build only in temporary `.scratch/` directories; no manuscript source, PDF, log, reference, report, or frozen candidate was edited.
- Numeric prose checks use the printed precision. A value is a rounding match only when it equals the source value at that precision; derived differences are recomputed from unrounded source values.
- Bibliographic metadata is checked against the archived literature audit and BLPS provenance. Manual DOI inspection is recorded separately in `MANUAL_DOI_CHECKLIST.md`; the build scripts do not re-derive that human check.

## Check summary by category

| Category | PASS | FAIL | Total |
|---|---:|---:|---:|
| anti_sensationalism | 19 | 0 | 19 |
| archived_verification | 10 | 0 | 10 |
| attribution_scope | 2 | 0 | 2 |
| bibliography | 25 | 0 | 25 |
| build_bibliography | 1 | 0 | 1 |
| build_layout | 14 | 0 | 14 |
| build_reproducibility | 15 | 0 | 15 |
| equation_code | 64 | 0 | 64 |
| inventory | 4 | 0 | 4 |
| numeric_aggregates | 143 | 0 | 143 |
| numeric_prose | 53 | 0 | 53 |
| numeric_units | 1 | 0 | 1 |
| provenance_hashes | 147 | 0 | 147 |
| quarantine | 3 | 0 | 3 |

## Defect log

No defects found.

## BM formula diagnostics (all EOS rows; N/A = invalid fit)

The runner formula is the standard third-order Birch–Murnaghan expression with `(V0/V)^(2/3)`. The manuscript/figure formula is shown for comparison. Differences are in meV/atom at the supplied volumes.

| Functional | System | max abs difference (meV/atom) | runner RMS (Ha/atom) | manuscript RMS (Ha/atom) |
|---|---|---:|---:|---:|
| synth_nl_a | Al_fcc | 0.000000 | 5.47376822e-07 | 5.47376822e-07 |
| synth_nl_a | Li_bcc | 0.000000 | 3.83007863e-07 | 3.83007863e-07 |
| synth_nl_a | Mg_fcc | 0.000000 | 5.52034754e-07 | 5.52034754e-07 |
| synth_nl_a | Si_diamond | 0.000000 | 4.54590849e-06 | 4.54590849e-06 |
| w2_windowed_vw_reg | Al_fcc | 0.000000 | 2.43493345e-06 | 2.43493345e-06 |
| w2_windowed_vw_reg | Li_bcc | 0.000000 | 3.50376038e-07 | 3.50376038e-07 |
| w2_windowed_vw_reg | Mg_fcc | 0.000000 | 1.00121341e-06 | 1.00121341e-06 |
| w2_windowed_vw_reg | Si_diamond | 0.000000 | 6.67054426e-06 | 6.67054426e-06 |
| w1_coercive_q4_filteredconvex | Al_fcc | 0.000000 | 5.80434315e-07 | 5.80434315e-07 |
| w1_coercive_q4_filteredconvex | Li_bcc | 0.000000 | 3.85622032e-07 | 3.85622032e-07 |
| w1_coercive_q4_filteredconvex | Mg_fcc | 0.000000 | 4.77964091e-07 | 4.77964091e-07 |
| w1_coercive_q4_filteredconvex | Si_diamond | 0.000000 | 4.36982015e-06 | 4.36982015e-06 |
| tf_vw9 | Al_fcc | 0.000000 | 7.49056108e-07 | 7.49056108e-07 |
| tf_vw9 | Li_bcc | 0.000000 | 5.94399882e-07 | 5.94399882e-07 |
| tf_vw9 | Mg_fcc | 0.000000 | 5.92719607e-07 | 5.92719607e-07 |
| tf_vw9 | Si_diamond | 0.000000 | 3.18122105e-05 | 3.18122105e-05 |
| lkt | Al_fcc | 0.000000 | 7.16253592e-07 | 7.16253592e-07 |
| lkt | Li_bcc | 0.000000 | 3.55457437e-07 | 3.55457437e-07 |
| lkt | Mg_fcc | 0.000000 | 5.05310057e-07 | 5.05310057e-07 |
| lkt | Si_diamond | 0.000000 | 4.2067971e-06 | 4.2067971e-06 |
| synth_a | Al_fcc | 0.000000 | 3.37574252e-06 | 3.37574252e-06 |
| synth_a | Li_bcc | 0.000000 | 1.82846876e-06 | 1.82846876e-06 |
| synth_a | Mg_fcc | 0.000000 | 3.38649321e-06 | 3.38649321e-06 |
| synth_a | Si_diamond | 0.000000 | 5.35528914e-05 | 5.35528914e-05 |
| WT | Al_fcc | 0.000000 | 1.68844781e-06 | 1.68844781e-06 |
| WT | Li_bcc | 0.000000 | 3.71681741e-07 | 3.71681741e-07 |
| WT | Mg_fcc | 0.000000 | 5.02496617e-08 | 5.02496617e-08 |
| WT | Si_diamond | 0.000000 | 5.60319264e-05 | 5.60319264e-05 |
| LMGP | Al_fcc | N/A | N/A | N/A |
| LMGP | Li_bcc | 0.000000 | 1.97068328e-06 | 1.97068328e-06 |
| LMGP | Mg_fcc | 0.000000 | 6.43995971e-06 | 6.43995971e-06 |
| LMGP | Si_diamond | N/A | N/A | N/A |
| MGP | Al_fcc | 0.000000 | 1.70341244e-06 | 1.70341244e-06 |
| MGP | Li_bcc | 0.000000 | 3.52234388e-07 | 3.52234388e-07 |
| MGP | Mg_fcc | 0.000000 | 2.76832754e-07 | 2.76832754e-07 |
| MGP | Si_diamond | 0.000000 | 0.000131934008 | 0.000131934008 |
| HC | Al_fcc | 0.000000 | 2.53745761e-06 | 2.53745761e-06 |
| HC | Li_bcc | 0.000000 | 4.61862175e-07 | 4.61862175e-07 |
| HC | Mg_fcc | 0.000000 | 7.1946222e-06 | 7.1946222e-06 |
| HC | Si_diamond | 0.000000 | 4.54724153e-06 | 4.54724153e-06 |

## Sensationalism raw hits and manual disposition

- **sensationalism:breakthrough — PASS:** {'hits': ['manuscript_prb/tables/tab_provenance.tex:10: synth\\_nl\\_a & \\path{round9_nonlocal_breakthrough/candidates/synth_nl_a.py} & \\texttt{299e5c6df549be3c\\allowbreak 15049476ea99969b\\allowbreak e87348444c67e7fe\\allowbreak 87395a5303c0d74f} \\\\', 'manuscript_prb/tables/tab_provenance.tex:11: w2 & \\path{round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py} & \\texttt{5ea07d657ab422c0\\allowbreak c17fa52f67287246\\allowbreak 0eaa6fd63c45777b\\allowbreak 2a259da9addf2605} \\\\', 'manuscript_prb/tables/tab_provenance.tex:12: w1 (file bytes only) & \\path{round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py} & \\texttt{6f6178b3f4a597a5\\allowbreak ee5d6b77fbfd07b6\\allowbreak 1605e55e3159b644\\allowbreak 6bb754bab8f3c214} \\\\']} Only frozen directory names in provenance paths; no promotional prose hit.
- **sensationalism:revolutionary — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:groundbreaking — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:unprecedented — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:dramatically — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:crushes — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:solves — PASS:** {'hits': ["manuscript_prb/main.tex:63: We prove obstructions to globally positive orbital-free kinetic functionals and evaluate three $\\rho_0$-free Helmholtz constructions. An $\\mathbb R^3$ packet theorem excludes simultaneous ordered-path positivity, two-electron singlet vanishing, fixed-gap size consistency, $\\lambda^2$ scaling, thermodynamic Thomas--Fermi behavior, and packetwise lower semicontinuity. We also treat quartic curvature and planar screening-envelope non-attainment. The frozen modules \\texttt{synth\\_nl\\_a}, \\texttt{w2\\_windowed\\_vw\\_reg}, and \\texttt{w1\\_coercive\\_q4\\_filteredconvex} have no fitted parameters and use six, four, and seven Helmholtz solves. The second has a strict positive-mass lower bound above the von Weizsäcker energy. Adjoints exclude nonperiodic, vacuum-masked, public-radial-$v_P$, and capped paths. Earlier selection, an unvalidated custom Kohn--Sham solver, and restricted-spin periodic arrays preclude independent generalization; the unmatched-temperature internal-energy convention has $0.01$~Ha smearing and nonzero entropy except for fixed-occupation, zero-smearing, zero-entropy diamond Si, and is neither matched-ensemble nor converged zero-temperature. All-eight frozen-Kohn--Sham mean errors are $2.412\\%$, $2.558\\%$, and $4.100\\%$, bulk self-consistent density errors are $2.319\\%$, $2.539\\%$, and $2.330\\%$, and bulk mean absolute energy errors are $590.646$, $654.578$, and $593.303$~meV/atom. For \\texttt{synth\\_nl\\_a}, all-eight energy error and controlled median fresh-process wall time are $603.564$~meV/atom and $16.75$~s, versus $1526.605$~meV/atom and $2.29$~s for Luo--Karasiev--Trickey (LKT). The advantage is array-driven: bulk error exceeds LKT's $585.133$~meV/atom, Al-fcc bulk-modulus error is $+25.210\\%$ versus $+6.605\\%$, and Si $\\beta$-Sn--diamond difference is $-747.589$ versus $+197.674$~meV/atom. Bulk-only Wang--Teter and gradient-free default Huang--Carter models give smaller bulk errors. Unbracketed, bound-active, or residual-inadequate fits are excluded from derived aggregates. Results are metric-specific diagnostics, not a general ranking.", "manuscript_prb/sections/appendix_adjoints.tex:49: The forward solves are $u_1=R_1\\rho$ and $u_2=R_2\\rho$. Let $u_{j+}=\\max(u_j,0)$, $\\Phi'=\\Phi'(z_A)$, and define", 'manuscript_prb/sections/appendix_adjoints.tex:57: These are the two adjoint solves. With $a_j=4/\\alpha_j$, $\\ell_j^{-2}=a_jk_F^2$, and $q_j=\\ell_j^2$, define', 'manuscript_prb/sections/appendix_adjoints.tex:122: The fifth and sixth solves are combined pole adjoints:', 'manuscript_prb/sections/appendix_adjoints.tex:156: For comparison, w1 omits Eqs.~\\eqref{app:jreg}--\\eqref{app:chi-adjoint} and the last flux in Eq.~\\eqref{app:synth-vp}, and splits $W$ into a bulk pole-1 solve and a separate $R_1j_U$ solve. This gives seven solves while preserving the same output-weight placement and $\\calG(d_{\\mathrm{eff}},\\bar\\lambda)$ screening pair.', "manuscript_prb/sections/constructions.tex:173: On strictly positive periodic cells, and on strictly positive radial cells for the total $v_s$, the modules place output weights inside their consistent discrete resolvent adjoints and square-root-density fluxes rather than multiplying completed potentials by local weights. The two forward pole solves and two weighted pole-adjoint solves give w2's four solves. w1 adds the forward weight filter, the switch adjoint, and the $U$ adjoint for a total of seven. The synthesis merges the pole-1 bulk adjoint, the switch adjoint, and the implicit-window adjoint by linearity into one solve; its six solves are $u_1,u_2,\\bar\\lambda,d_{\\mathrm{eff}},W,w_2$ in the notation of Appendix~\\ref{app:adjoints}. The merge does not approximate the energy or the total $v_s$ on that restricted domain. It does not repair the distinct logarithmic radial public-$v_P$ subtraction, nonperiodic quadrature transpose, capped extreme-argument branches, or masked-vacuum nondifferentiability, none of which is included in an exact-derivative claim.", 'manuscript_prb/sections/limitations.tex:5: \\item \\textbf{Discretization and potential scope.} Exact-adjoint statements are restricted to consistent periodic or radial operators on active positive cells. Spectral constant-coefficient and finite-volume array-$\\ell$ solves use different operators and face quadratures; nonperiodic \\texttt{grid3d\\_div} is not a weighted transpose; the logarithmic radial public-$v_P$ slot differs from the internal total-$v_s$ derivative; masked vacuum cells are algebraic conventions rather than G\\^ateaux derivatives; and the numerical caps at sech $700$, $Q=\\pm700$, and $\\log X=\\pm700$ change value or derivative at extreme arguments. No exact-derivative claim is made for those paths. The PSD crossover statement belongs to the tested quadratic family and multi-pole Nyquist convention $\\ell_{\\mathrm{poles},j}^{-2}=(4/\\widetilde a_j)k_F^2$, not to the main-module $a_j=4/\\alpha_j$ convention, and all Nyquist values and crossover-ratio Be/Ne peak counts remain finite-grid diagnostics. No constructive module is shown here to form atomic K/L shells: no atomic shell-structure claim is made, the three constructions are not presented as full shell-forming KEDFs, and even the $1.949\\%$ Lindhard-$L^2$ ratio functional remains unimodal in that test. The integrated lower bounds in Theorem~\\ref{thm:w2-bound}, Eq.~\\eqref{eq:w1-coercivity}, and Eq.~\\eqref{eq:synth-bound} do not imply $v_P\\ge0$ pointwise; all three modules disable that claim, and nonperiodic or public-radial adversarial outputs are executed third-slot diagnostics only. External $T_s\\ge\\TvW$ observations are integrated checks on evaluated grids only.']} All hits are noun uses such as 'Helmholtz solves' or 'forward solves', not a claim to solve a problem.
- **sensationalism:superior across — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:universal — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:gold standard — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:exact solution — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:novel — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:stronger — PASS:** {'hits': []} The sole 'stronger' claim is the explicitly scoped WT/HC bulk density/energy comparison.
- **sensationalism:best — PASS:** {'hits': []} Hits are negated ('best possible' / 'not the EOS leader').
- **sensationalism:leader — PASS:** {'hits': ["manuscript_prb/sections/results.tex:57: For \\texttt{synth\\_nl\\_a}, the four-EOS mean absolute errors are $3.732\\%$ in $V_0$, $9.669\\%$ in $B_0$, and $568.767$~meV/atom in $E_0$. LKT gives $4.589\\%$, $5.289\\%$, and $699.631$~meV/atom: \\texttt{synth\\_nl\\_a} is better on mean $V_0$ and $E_0$ but worse on mean $B_0$. w1 has slightly better EOS volume and curvature means, $3.628\\%$ and $9.111\\%$, but larger all-eight energy error $1034.444$~meV/atom and larger controlled all-eight median wall time $22.43$~s versus $16.75$~s. w2 gives $6.529\\%$, $20.058\\%$, and $658.947$~meV/atom and is not the EOS leader among the three. No four-EOS aggregate is assigned to TF+vW/9, WT, MGP, or HC: their diamond-Si $V_0$ values are unbracketed, WT and TF+vW/9 also have $B'=20$ at the upper bound, and MGP has $V_0=1.8V_{\\max}$ at its upper bound. TF+vW/9 additionally fails bracketing for Al fcc. Earlier \\texttt{synth\\_a} receives no four-EOS aggregate because its diamond-Si RMS is $1.457248$~meV/atom, above the declared $1.0$~meV/atom adequacy threshold; w2's corresponding $0.181515$~meV/atom passes. LMGP has no complete four-EOS aggregate because one point failed in each of the Al-fcc and diamond-Si scans. Stored fit values for these models remain visible only as diagnostics and are not used to claim an EOS advantage."]} Hits are negated ('best possible' / 'not the EOS leader').

## Complete PASS/FAIL ledger

Every automated check is listed. `PASS` means the stated check passed; it does not imply that unrelated claims are validated.

| # | Status | Category | Check | Location |
|---:|---|---|---|---|
| 1 | PASS | inventory | inventory_required_files | manuscript_prb |
| 2 | PASS | inventory | inventory_counts | manuscript_prb |
| 3 | PASS | inventory | inventory_main_inputs | manuscript_prb/main.tex |
| 4 | PASS | provenance_hashes | hash_manifest:Al4_cluster_box.npz | reference_data_blps/manifest.json:sha256.Al4_cluster_box.npz |
| 5 | PASS | provenance_hashes | hash_manifest:Al_bcc.npz | reference_data_blps/manifest.json:sha256.Al_bcc.npz |
| 6 | PASS | provenance_hashes | hash_manifest:Al_fcc_eos.json | reference_data_blps/manifest.json:sha256.Al_fcc_eos.json |
| 7 | PASS | provenance_hashes | hash_manifest:Al_fcc_eq.npz | reference_data_blps/manifest.json:sha256.Al_fcc_eq.npz |
| 8 | PASS | provenance_hashes | hash_manifest:Al_fcc_v0.850.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v0.850.npz |
| 9 | PASS | provenance_hashes | hash_manifest:Al_fcc_v0.900.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v0.900.npz |
| 10 | PASS | provenance_hashes | hash_manifest:Al_fcc_v0.950.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v0.950.npz |
| 11 | PASS | provenance_hashes | hash_manifest:Al_fcc_v1.000.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v1.000.npz |
| 12 | PASS | provenance_hashes | hash_manifest:Al_fcc_v1.050.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v1.050.npz |
| 13 | PASS | provenance_hashes | hash_manifest:Al_fcc_v1.100.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v1.100.npz |
| 14 | PASS | provenance_hashes | hash_manifest:Al_fcc_v1.150.npz | reference_data_blps/manifest.json:sha256.Al_fcc_v1.150.npz |
| 15 | PASS | provenance_hashes | hash_manifest:Li_bcc_eos.json | reference_data_blps/manifest.json:sha256.Li_bcc_eos.json |
| 16 | PASS | provenance_hashes | hash_manifest:Li_bcc_eq.npz | reference_data_blps/manifest.json:sha256.Li_bcc_eq.npz |
| 17 | PASS | provenance_hashes | hash_manifest:Li_bcc_v0.850.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v0.850.npz |
| 18 | PASS | provenance_hashes | hash_manifest:Li_bcc_v0.900.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v0.900.npz |
| 19 | PASS | provenance_hashes | hash_manifest:Li_bcc_v0.950.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v0.950.npz |
| 20 | PASS | provenance_hashes | hash_manifest:Li_bcc_v1.000.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v1.000.npz |
| 21 | PASS | provenance_hashes | hash_manifest:Li_bcc_v1.050.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v1.050.npz |
| 22 | PASS | provenance_hashes | hash_manifest:Li_bcc_v1.100.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v1.100.npz |
| 23 | PASS | provenance_hashes | hash_manifest:Li_bcc_v1.150.npz | reference_data_blps/manifest.json:sha256.Li_bcc_v1.150.npz |
| 24 | PASS | provenance_hashes | hash_manifest:Mg_fcc_eos.json | reference_data_blps/manifest.json:sha256.Mg_fcc_eos.json |
| 25 | PASS | provenance_hashes | hash_manifest:Mg_fcc_eq.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_eq.npz |
| 26 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v0.850.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v0.850.npz |
| 27 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v0.900.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v0.900.npz |
| 28 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v0.950.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v0.950.npz |
| 29 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v1.000.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v1.000.npz |
| 30 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v1.050.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v1.050.npz |
| 31 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v1.100.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v1.100.npz |
| 32 | PASS | provenance_hashes | hash_manifest:Mg_fcc_v1.150.npz | reference_data_blps/manifest.json:sha256.Mg_fcc_v1.150.npz |
| 33 | PASS | provenance_hashes | hash_manifest:README.md | reference_data_blps/manifest.json:sha256.README.md |
| 34 | PASS | provenance_hashes | hash_manifest:Si2_dimer_box.npz | reference_data_blps/manifest.json:sha256.Si2_dimer_box.npz |
| 35 | PASS | provenance_hashes | hash_manifest:Si_betaSn.npz | reference_data_blps/manifest.json:sha256.Si_betaSn.npz |
| 36 | PASS | provenance_hashes | hash_manifest:Si_diamond_eos.json | reference_data_blps/manifest.json:sha256.Si_diamond_eos.json |
| 37 | PASS | provenance_hashes | hash_manifest:Si_diamond_eq.npz | reference_data_blps/manifest.json:sha256.Si_diamond_eq.npz |
| 38 | PASS | provenance_hashes | hash_manifest:Si_diamond_v0.850.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v0.850.npz |
| 39 | PASS | provenance_hashes | hash_manifest:Si_diamond_v0.900.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v0.900.npz |
| 40 | PASS | provenance_hashes | hash_manifest:Si_diamond_v0.950.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v0.950.npz |
| 41 | PASS | provenance_hashes | hash_manifest:Si_diamond_v1.000.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v1.000.npz |
| 42 | PASS | provenance_hashes | hash_manifest:Si_diamond_v1.050.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v1.050.npz |
| 43 | PASS | provenance_hashes | hash_manifest:Si_diamond_v1.100.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v1.100.npz |
| 44 | PASS | provenance_hashes | hash_manifest:Si_diamond_v1.150.npz | reference_data_blps/manifest.json:sha256.Si_diamond_v1.150.npz |
| 45 | PASS | provenance_hashes | hash_manifest:pseudopotentials/BLPSLibrary_LICENSE.md | reference_data_blps/manifest.json:sha256.pseudopotentials/BLPSLibrary_LICENSE.md |
| 46 | PASS | provenance_hashes | hash_manifest:pseudopotentials/BLPSLibrary_README.md | reference_data_blps/manifest.json:sha256.pseudopotentials/BLPSLibrary_README.md |
| 47 | PASS | provenance_hashes | hash_manifest:pseudopotentials/OFPP_EAC_README.md | reference_data_blps/manifest.json:sha256.pseudopotentials/OFPP_EAC_README.md |
| 48 | PASS | provenance_hashes | hash_manifest:pseudopotentials/PROVENANCE.json | reference_data_blps/manifest.json:sha256.pseudopotentials/PROVENANCE.json |
| 49 | PASS | provenance_hashes | hash_manifest:pseudopotentials/README.md | reference_data_blps/manifest.json:sha256.pseudopotentials/README.md |
| 50 | PASS | provenance_hashes | hash_manifest:pseudopotentials/real_lps/al.lda.lps | reference_data_blps/manifest.json:sha256.pseudopotentials/real_lps/al.lda.lps |
| 51 | PASS | provenance_hashes | hash_manifest:pseudopotentials/real_lps/li.lda.lps | reference_data_blps/manifest.json:sha256.pseudopotentials/real_lps/li.lda.lps |
| 52 | PASS | provenance_hashes | hash_manifest:pseudopotentials/real_lps/mg.lda.lps | reference_data_blps/manifest.json:sha256.pseudopotentials/real_lps/mg.lda.lps |
| 53 | PASS | provenance_hashes | hash_manifest:pseudopotentials/real_lps/si.lda.lps | reference_data_blps/manifest.json:sha256.pseudopotentials/real_lps/si.lda.lps |
| 54 | PASS | provenance_hashes | hash_manifest:pseudopotentials/recpot/al.lda.recpot | reference_data_blps/manifest.json:sha256.pseudopotentials/recpot/al.lda.recpot |
| 55 | PASS | provenance_hashes | hash_manifest:pseudopotentials/recpot/li.lda.recpot | reference_data_blps/manifest.json:sha256.pseudopotentials/recpot/li.lda.recpot |
| 56 | PASS | provenance_hashes | hash_manifest:pseudopotentials/recpot/mg.lda.recpot | reference_data_blps/manifest.json:sha256.pseudopotentials/recpot/mg.lda.recpot |
| 57 | PASS | provenance_hashes | hash_manifest:pseudopotentials/recpot/si.lda.recpot | reference_data_blps/manifest.json:sha256.pseudopotentials/recpot/si.lda.recpot |
| 58 | PASS | provenance_hashes | hash_manifest:pseudopotentials/upf_ofpp/al.lda.upf | reference_data_blps/manifest.json:sha256.pseudopotentials/upf_ofpp/al.lda.upf |
| 59 | PASS | provenance_hashes | hash_manifest:pseudopotentials/upf_ofpp/li.lda.upf | reference_data_blps/manifest.json:sha256.pseudopotentials/upf_ofpp/li.lda.upf |
| 60 | PASS | provenance_hashes | hash_manifest:pseudopotentials/upf_ofpp/mg.lda.upf | reference_data_blps/manifest.json:sha256.pseudopotentials/upf_ofpp/mg.lda.upf |
| 61 | PASS | provenance_hashes | hash_manifest:pseudopotentials/upf_ofpp/si.lda.upf | reference_data_blps/manifest.json:sha256.pseudopotentials/upf_ofpp/si.lda.upf |
| 62 | PASS | provenance_hashes | hash_provenance:BLPSLibrary_LICENSE.md | reference_data_blps/pseudopotentials/PROVENANCE.json:files.BLPSLibrary_LICENSE.md |
| 63 | PASS | provenance_hashes | hash_provenance:BLPSLibrary_README.md | reference_data_blps/pseudopotentials/PROVENANCE.json:files.BLPSLibrary_README.md |
| 64 | PASS | provenance_hashes | hash_provenance:OFPP_EAC_README.md | reference_data_blps/pseudopotentials/PROVENANCE.json:files.OFPP_EAC_README.md |
| 65 | PASS | provenance_hashes | hash_provenance:real_lps/al.lda.lps | reference_data_blps/pseudopotentials/PROVENANCE.json:files.real_lps/al.lda.lps |
| 66 | PASS | provenance_hashes | hash_provenance:real_lps/li.lda.lps | reference_data_blps/pseudopotentials/PROVENANCE.json:files.real_lps/li.lda.lps |
| 67 | PASS | provenance_hashes | hash_provenance:real_lps/mg.lda.lps | reference_data_blps/pseudopotentials/PROVENANCE.json:files.real_lps/mg.lda.lps |
| 68 | PASS | provenance_hashes | hash_provenance:real_lps/si.lda.lps | reference_data_blps/pseudopotentials/PROVENANCE.json:files.real_lps/si.lda.lps |
| 69 | PASS | provenance_hashes | hash_provenance:recpot/al.lda.recpot | reference_data_blps/pseudopotentials/PROVENANCE.json:files.recpot/al.lda.recpot |
| 70 | PASS | provenance_hashes | hash_provenance:recpot/li.lda.recpot | reference_data_blps/pseudopotentials/PROVENANCE.json:files.recpot/li.lda.recpot |
| 71 | PASS | provenance_hashes | hash_provenance:recpot/mg.lda.recpot | reference_data_blps/pseudopotentials/PROVENANCE.json:files.recpot/mg.lda.recpot |
| 72 | PASS | provenance_hashes | hash_provenance:recpot/si.lda.recpot | reference_data_blps/pseudopotentials/PROVENANCE.json:files.recpot/si.lda.recpot |
| 73 | PASS | provenance_hashes | hash_provenance:upf_ofpp/al.lda.upf | reference_data_blps/pseudopotentials/PROVENANCE.json:files.upf_ofpp/al.lda.upf |
| 74 | PASS | provenance_hashes | hash_provenance:upf_ofpp/li.lda.upf | reference_data_blps/pseudopotentials/PROVENANCE.json:files.upf_ofpp/li.lda.upf |
| 75 | PASS | provenance_hashes | hash_provenance:upf_ofpp/mg.lda.upf | reference_data_blps/pseudopotentials/PROVENANCE.json:files.upf_ofpp/mg.lda.upf |
| 76 | PASS | provenance_hashes | hash_provenance:upf_ofpp/si.lda.upf | reference_data_blps/pseudopotentials/PROVENANCE.json:files.upf_ofpp/si.lda.upf |
| 77 | PASS | provenance_hashes | hash_recpot:Al | reference_data_blps/pseudopotentials/recpot/al.lda.recpot |
| 78 | PASS | provenance_hashes | hash_recpot:Li | reference_data_blps/pseudopotentials/recpot/li.lda.recpot |
| 79 | PASS | provenance_hashes | hash_recpot:Mg | reference_data_blps/pseudopotentials/recpot/mg.lda.recpot |
| 80 | PASS | provenance_hashes | hash_recpot:Si | reference_data_blps/pseudopotentials/recpot/si.lda.recpot |
| 81 | PASS | provenance_hashes | hash_candidate:lkt | verifier/controls/lkt.py and external_validation_blps/results_blps.json:provenance.candidates.lkt |
| 82 | PASS | provenance_hashes | hash_candidate:synth_a | round8_solids_v3/candidates/synth_a.py and external_validation_blps/results_blps.json:provenance.candidates.synth_a |
| 83 | PASS | provenance_hashes | hash_candidate:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py and external_validation_blps/results_blps.json:provenance.candidates.synth_nl_a |
| 84 | PASS | provenance_hashes | hash_candidate:tf_vw9 | verifier/controls/tf_vw9.py and external_validation_blps/results_blps.json:provenance.candidates.tf_vw9 |
| 85 | PASS | provenance_hashes | hash_candidate:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py and external_validation_blps/results_blps.json:provenance.candidates.w1_coercive_q4_filteredconvex |
| 86 | PASS | provenance_hashes | hash_candidate:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py and external_validation_blps/results_blps.json:provenance.candidates.w2_windowed_vw_reg |
| 87 | PASS | provenance_hashes | hash_round9_report:1:synth_nl_a | runs/round9/synth_nl_a_report.json |
| 88 | PASS | provenance_hashes | hash_round9_report:2:synth_nl_b | runs/round9/synth_nl_b_report.json |
| 89 | PASS | provenance_hashes | hash_round9_report:3:w1_coercive_purekf_ratio | runs/round9/w1_coercive_purekf_ratio_report.json |
| 90 | PASS | provenance_hashes | hash_round9_report:4:w1_coercive_q4_convexmix | runs/round9/w1_coercive_q4_convexmix_report.json |
| 91 | PASS | provenance_hashes | hash_round9_report:5:w1_coercive_q4_filteredconvex | runs/round9/w1_coercive_q4_filteredconvex_report.json |
| 92 | PASS | provenance_hashes | hash_round9_report:6:w1_coercive_ratio_floor | runs/round9/w1_coercive_ratio_floor_report.json |
| 93 | PASS | provenance_hashes | hash_round9_report:7:w2_windowed_vw_reg | runs/round9/w2_windowed_vw_reg_report.json |
| 94 | PASS | provenance_hashes | hash_round9_report:8:w3_pos2sq_floor16 | runs/round9/w3_pos2sq_floor16_report.json |
| 95 | PASS | provenance_hashes | hash_round9_report:9:w3_pos2sq_floor16_convex | runs/round9/w3_pos2sq_floor16_convex_report.json |
| 96 | PASS | provenance_hashes | hash_round9_report:10:w3_pos2sq_floor16_floor35 | runs/round9/w3_pos2sq_floor16_floor35_report.json |
| 97 | PASS | provenance_hashes | hash_round9_report:11:w3_pos2sq_floor16_singlet | runs/round9/w3_pos2sq_floor16_singlet_report.json |
| 98 | PASS | provenance_hashes | hash_round9_report:12:tf_vw9 | runs/verifier_v3_1_check/tf_vw9_report.json |
| 99 | PASS | provenance_hashes | hash_round9_report:13:lkt | runs/verifier_v3_1_check/lkt_report.json |
| 100 | PASS | provenance_hashes | hash_validation_runner | external_validation_blps/run_blps_validation.py |
| 101 | PASS | provenance_hashes | hash_manifest_self | reference_data_blps/manifest.json |
| 102 | PASS | provenance_hashes | hash_blps_generator_manifest | reference_generator_scripts/generate_blps_ks_references.py |
| 103 | PASS | provenance_hashes | hash_input_integrity:external_validation_blps/results_blps.json | external_validation_blps/results_blps.json |
| 104 | PASS | provenance_hashes | hash_input_integrity:external_validation_blps/timing_controlled/prb_v1/summary.json | external_validation_blps/timing_controlled/prb_v1/summary.json |
| 105 | PASS | provenance_hashes | hash_input_integrity:reference_data_blps/manifest.json | reference_data_blps/manifest.json |
| 106 | PASS | provenance_hashes | hash_input_integrity:reference_data_blps/pseudopotentials/PROVENANCE.json | reference_data_blps/pseudopotentials/PROVENANCE.json |
| 107 | PASS | provenance_hashes | hash_input_integrity:reference_generator_scripts/generate_blps_ks_references.py | reference_generator_scripts/generate_blps_ks_references.py |
| 108 | PASS | provenance_hashes | hash_input_integrity:reference_generator_scripts/generate_ks_references.py | reference_generator_scripts/generate_ks_references.py |
| 109 | PASS | provenance_hashes | hash_input_integrity:reference_generator_scripts/generate_lpp_ks_references.py | reference_generator_scripts/generate_lpp_ks_references.py |
| 110 | PASS | provenance_hashes | hash_input_integrity:round9_nonlocal_breakthrough/summary_r9.csv | round9_nonlocal_breakthrough/summary_r9.csv |
| 111 | PASS | provenance_hashes | hash_input_report:lkt | runs/verifier_v3_1_check/lkt_report.json |
| 112 | PASS | provenance_hashes | hash_input_report:synth_nl_a | runs/round9/synth_nl_a_report.json |
| 113 | PASS | provenance_hashes | hash_input_report:tf_vw9 | runs/verifier_v3_1_check/tf_vw9_report.json |
| 114 | PASS | provenance_hashes | hash_input_report:w1_coercive_q4_filteredconvex | runs/round9/w1_coercive_q4_filteredconvex_report.json |
| 115 | PASS | provenance_hashes | hash_input_report:w2_windowed_vw_reg | runs/round9/w2_windowed_vw_reg_report.json |
| 116 | PASS | provenance_hashes | hash_input_recpot:Al | pseudopotentials/recpot/al.lda.recpot |
| 117 | PASS | provenance_hashes | hash_input_recpot:Li | pseudopotentials/recpot/li.lda.recpot |
| 118 | PASS | provenance_hashes | hash_input_recpot:Mg | pseudopotentials/recpot/mg.lda.recpot |
| 119 | PASS | provenance_hashes | hash_input_recpot:Si | pseudopotentials/recpot/si.lda.recpot |
| 120 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig1_ueg_response.pdf | manuscript_prb/figs/fig1_ueg_response.pdf |
| 121 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig2_scf_metrics.pdf | manuscript_prb/figs/fig2_scf_metrics.pdf |
| 122 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig3_eos_curves.pdf | manuscript_prb/figs/fig3_eos_curves.pdf |
| 123 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig4_accuracy_time.pdf | manuscript_prb/figs/fig4_accuracy_time.pdf |
| 124 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_axiom_exit.tex | manuscript_prb/tables/tab_axiom_exit.tex |
| 125 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_cross_metric.tex | manuscript_prb/tables/tab_cross_metric.tex |
| 126 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_eos.tex | manuscript_prb/tables/tab_eos.tex |
| 127 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_failures.tex | manuscript_prb/tables/tab_failures.tex |
| 128 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_gate0.tex | manuscript_prb/tables/tab_gate0.tex |
| 129 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_phase.tex | manuscript_prb/tables/tab_phase.tex |
| 130 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_provenance.tex | manuscript_prb/tables/tab_provenance.tex |
| 131 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_response.tex | manuscript_prb/tables/tab_response.tex |
| 132 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_scf_details.tex | manuscript_prb/tables/tab_scf_details.tex |
| 133 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_scf_summary.tex | manuscript_prb/tables/tab_scf_summary.tex |
| 134 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_static_summary.tex | manuscript_prb/tables/tab_static_summary.tex |
| 135 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_static_systems.tex | manuscript_prb/tables/tab_static_systems.tex |
| 136 | PASS | provenance_hashes | protected_tree:verifier | verifier |
| 137 | PASS | provenance_hashes | protected_tree:reference_data | reference_data |
| 138 | PASS | provenance_hashes | protected_tree:reference_data_lpp | reference_data_lpp |
| 139 | PASS | provenance_hashes | protected_candidate:lkt | verifier/controls/lkt.py |
| 140 | PASS | provenance_hashes | protected_candidate:synth_a | round8_solids_v3/candidates/synth_a.py |
| 141 | PASS | provenance_hashes | protected_candidate:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 142 | PASS | provenance_hashes | protected_candidate:tf_vw9 | verifier/controls/tf_vw9.py |
| 143 | PASS | provenance_hashes | protected_candidate:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 144 | PASS | provenance_hashes | protected_candidate:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 145 | PASS | provenance_hashes | w1_archived_digests_reproduced_but_quarantined | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py:68-77,154-158; runs/round9/w1_coercive_q4_filteredconvex_report.json; round9_nonlocal_breakthrough/summary_r9.csv |
| 146 | PASS | provenance_hashes | w1_symbolic_quarantine_sidecars_complete | manuscript_prb/checks/W1_SYMBOLIC_PROVENANCE.{md,json} |
| 147 | PASS | provenance_hashes | w1_symbolic_vs_executed_code_and_prose | W1 candidate; sections/constructions.tex; sections/appendix_repro.tex; sections/limitations.tex |
| 148 | PASS | provenance_hashes | w1_provenance_table_byte_identity_only | build_tables_and_figs.py provenance caption/rows; tables/tab_provenance.tex |
| 149 | PASS | provenance_hashes | w1_citation_and_change_log_quarantine | CITATION.cff abstract; manuscript_prb/main.tex Change Log |
| 150 | PASS | archived_verification | w1_gate3_no_outcome_change_overclaim | runs/round9/gate3_budget.json; summary_r9.csv; sections/appendix_repro.tex |
| 151 | PASS | numeric_aggregates | aggregate_scf:synth_nl_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.synth_nl_a.bulk_6 |
| 152 | PASS | numeric_aggregates | aggregate_scf:synth_nl_a/all_8 | external_validation_blps/results_blps.json:aggregates.scf.synth_nl_a.all_8 |
| 153 | PASS | numeric_aggregates | aggregate_scf:w2_windowed_vw_reg/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.w2_windowed_vw_reg.bulk_6 |
| 154 | PASS | numeric_aggregates | aggregate_scf:w2_windowed_vw_reg/all_8 | external_validation_blps/results_blps.json:aggregates.scf.w2_windowed_vw_reg.all_8 |
| 155 | PASS | numeric_aggregates | aggregate_scf:w1_coercive_q4_filteredconvex/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.w1_coercive_q4_filteredconvex.bulk_6 |
| 156 | PASS | numeric_aggregates | aggregate_scf:w1_coercive_q4_filteredconvex/all_8 | external_validation_blps/results_blps.json:aggregates.scf.w1_coercive_q4_filteredconvex.all_8 |
| 157 | PASS | numeric_aggregates | aggregate_scf:tf_vw9/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.tf_vw9.bulk_6 |
| 158 | PASS | numeric_aggregates | aggregate_scf:tf_vw9/all_8 | external_validation_blps/results_blps.json:aggregates.scf.tf_vw9.all_8 |
| 159 | PASS | numeric_aggregates | aggregate_scf:lkt/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.lkt.bulk_6 |
| 160 | PASS | numeric_aggregates | aggregate_scf:lkt/all_8 | external_validation_blps/results_blps.json:aggregates.scf.lkt.all_8 |
| 161 | PASS | numeric_aggregates | aggregate_scf:synth_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.synth_a.bulk_6 |
| 162 | PASS | numeric_aggregates | aggregate_scf:synth_a/all_8 | external_validation_blps/results_blps.json:aggregates.scf.synth_a.all_8 |
| 163 | PASS | numeric_aggregates | aggregate_scf:WT/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.WT.bulk_6 |
| 164 | PASS | numeric_aggregates | aggregate_scf:WT/all_8 | external_validation_blps/results_blps.json:aggregates.scf.WT.all_8 |
| 165 | PASS | numeric_aggregates | aggregate_scf:LMGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.LMGP.bulk_6 |
| 166 | PASS | numeric_aggregates | aggregate_scf:LMGP/all_8 | external_validation_blps/results_blps.json:aggregates.scf.LMGP.all_8 |
| 167 | PASS | numeric_aggregates | aggregate_scf:MGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.MGP.bulk_6 |
| 168 | PASS | numeric_aggregates | aggregate_scf:MGP/all_8 | external_validation_blps/results_blps.json:aggregates.scf.MGP.all_8 |
| 169 | PASS | numeric_aggregates | aggregate_scf:HC/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.HC.bulk_6 |
| 170 | PASS | numeric_aggregates | aggregate_scf:HC/all_8 | external_validation_blps/results_blps.json:aggregates.scf.HC.all_8 |
| 171 | PASS | numeric_aggregates | aggregate_static:synth_nl_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.synth_nl_a.bulk_6 |
| 172 | PASS | numeric_aggregates | aggregate_static:synth_nl_a/all_8 | external_validation_blps/results_blps.json:aggregates.static.synth_nl_a.all_8 |
| 173 | PASS | numeric_aggregates | aggregate_static:w2_windowed_vw_reg/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.w2_windowed_vw_reg.bulk_6 |
| 174 | PASS | numeric_aggregates | aggregate_static:w2_windowed_vw_reg/all_8 | external_validation_blps/results_blps.json:aggregates.static.w2_windowed_vw_reg.all_8 |
| 175 | PASS | numeric_aggregates | aggregate_static:w1_coercive_q4_filteredconvex/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.w1_coercive_q4_filteredconvex.bulk_6 |
| 176 | PASS | numeric_aggregates | aggregate_static:w1_coercive_q4_filteredconvex/all_8 | external_validation_blps/results_blps.json:aggregates.static.w1_coercive_q4_filteredconvex.all_8 |
| 177 | PASS | numeric_aggregates | aggregate_static:tf_vw9/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.tf_vw9.bulk_6 |
| 178 | PASS | numeric_aggregates | aggregate_static:tf_vw9/all_8 | external_validation_blps/results_blps.json:aggregates.static.tf_vw9.all_8 |
| 179 | PASS | numeric_aggregates | aggregate_static:lkt/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.lkt.bulk_6 |
| 180 | PASS | numeric_aggregates | aggregate_static:lkt/all_8 | external_validation_blps/results_blps.json:aggregates.static.lkt.all_8 |
| 181 | PASS | numeric_aggregates | aggregate_static:synth_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.synth_a.bulk_6 |
| 182 | PASS | numeric_aggregates | aggregate_static:synth_a/all_8 | external_validation_blps/results_blps.json:aggregates.static.synth_a.all_8 |
| 183 | PASS | numeric_aggregates | aggregate_static:WT/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.WT.bulk_6 |
| 184 | PASS | numeric_aggregates | aggregate_static:WT/all_8 | external_validation_blps/results_blps.json:aggregates.static.WT.all_8 |
| 185 | PASS | numeric_aggregates | aggregate_static:LMGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.LMGP.bulk_6 |
| 186 | PASS | numeric_aggregates | aggregate_static:LMGP/all_8 | external_validation_blps/results_blps.json:aggregates.static.LMGP.all_8 |
| 187 | PASS | numeric_aggregates | aggregate_static:MGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.MGP.bulk_6 |
| 188 | PASS | numeric_aggregates | aggregate_static:MGP/all_8 | external_validation_blps/results_blps.json:aggregates.static.MGP.all_8 |
| 189 | PASS | numeric_aggregates | aggregate_static:HC/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.HC.bulk_6 |
| 190 | PASS | numeric_aggregates | aggregate_static:HC/all_8 | external_validation_blps/results_blps.json:aggregates.static.HC.all_8 |
| 191 | PASS | numeric_aggregates | eos_status:synth_nl_a/Al_fcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Al_fcc |
| 192 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Al_fcc | eos.synth_nl_a.Al_fcc.metrics |
| 193 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Al_fcc | eos.synth_nl_a.Al_fcc.fit_rms_Ha |
| 194 | PASS | numeric_aggregates | eos_status:synth_nl_a/Li_bcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Li_bcc |
| 195 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Li_bcc | eos.synth_nl_a.Li_bcc.metrics |
| 196 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Li_bcc | eos.synth_nl_a.Li_bcc.fit_rms_Ha |
| 197 | PASS | numeric_aggregates | eos_status:synth_nl_a/Mg_fcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Mg_fcc |
| 198 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Mg_fcc | eos.synth_nl_a.Mg_fcc.metrics |
| 199 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Mg_fcc | eos.synth_nl_a.Mg_fcc.fit_rms_Ha |
| 200 | PASS | numeric_aggregates | eos_status:synth_nl_a/Si_diamond | external_validation_blps/results_blps.json:eos.synth_nl_a.Si_diamond |
| 201 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Si_diamond | eos.synth_nl_a.Si_diamond.metrics |
| 202 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Si_diamond | eos.synth_nl_a.Si_diamond.fit_rms_Ha |
| 203 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Al_fcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Al_fcc |
| 204 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Al_fcc | eos.w2_windowed_vw_reg.Al_fcc.metrics |
| 205 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Al_fcc | eos.w2_windowed_vw_reg.Al_fcc.fit_rms_Ha |
| 206 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Li_bcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Li_bcc |
| 207 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Li_bcc | eos.w2_windowed_vw_reg.Li_bcc.metrics |
| 208 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Li_bcc | eos.w2_windowed_vw_reg.Li_bcc.fit_rms_Ha |
| 209 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Mg_fcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Mg_fcc |
| 210 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Mg_fcc | eos.w2_windowed_vw_reg.Mg_fcc.metrics |
| 211 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Mg_fcc | eos.w2_windowed_vw_reg.Mg_fcc.fit_rms_Ha |
| 212 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Si_diamond | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Si_diamond |
| 213 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Si_diamond | eos.w2_windowed_vw_reg.Si_diamond.metrics |
| 214 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Si_diamond | eos.w2_windowed_vw_reg.Si_diamond.fit_rms_Ha |
| 215 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Al_fcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Al_fcc |
| 216 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Al_fcc | eos.w1_coercive_q4_filteredconvex.Al_fcc.metrics |
| 217 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Al_fcc | eos.w1_coercive_q4_filteredconvex.Al_fcc.fit_rms_Ha |
| 218 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Li_bcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Li_bcc |
| 219 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Li_bcc | eos.w1_coercive_q4_filteredconvex.Li_bcc.metrics |
| 220 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Li_bcc | eos.w1_coercive_q4_filteredconvex.Li_bcc.fit_rms_Ha |
| 221 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Mg_fcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Mg_fcc |
| 222 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Mg_fcc | eos.w1_coercive_q4_filteredconvex.Mg_fcc.metrics |
| 223 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Mg_fcc | eos.w1_coercive_q4_filteredconvex.Mg_fcc.fit_rms_Ha |
| 224 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Si_diamond | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Si_diamond |
| 225 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Si_diamond | eos.w1_coercive_q4_filteredconvex.Si_diamond.metrics |
| 226 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Si_diamond | eos.w1_coercive_q4_filteredconvex.Si_diamond.fit_rms_Ha |
| 227 | PASS | numeric_aggregates | eos_status:tf_vw9/Al_fcc | external_validation_blps/results_blps.json:eos.tf_vw9.Al_fcc |
| 228 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Al_fcc | eos.tf_vw9.Al_fcc.metrics |
| 229 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Al_fcc | eos.tf_vw9.Al_fcc.fit_rms_Ha |
| 230 | PASS | numeric_aggregates | eos_status:tf_vw9/Li_bcc | external_validation_blps/results_blps.json:eos.tf_vw9.Li_bcc |
| 231 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Li_bcc | eos.tf_vw9.Li_bcc.metrics |
| 232 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Li_bcc | eos.tf_vw9.Li_bcc.fit_rms_Ha |
| 233 | PASS | numeric_aggregates | eos_status:tf_vw9/Mg_fcc | external_validation_blps/results_blps.json:eos.tf_vw9.Mg_fcc |
| 234 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Mg_fcc | eos.tf_vw9.Mg_fcc.metrics |
| 235 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Mg_fcc | eos.tf_vw9.Mg_fcc.fit_rms_Ha |
| 236 | PASS | numeric_aggregates | eos_status:tf_vw9/Si_diamond | external_validation_blps/results_blps.json:eos.tf_vw9.Si_diamond |
| 237 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Si_diamond | eos.tf_vw9.Si_diamond.metrics |
| 238 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Si_diamond | eos.tf_vw9.Si_diamond.fit_rms_Ha |
| 239 | PASS | numeric_aggregates | eos_status:lkt/Al_fcc | external_validation_blps/results_blps.json:eos.lkt.Al_fcc |
| 240 | PASS | numeric_aggregates | eos_metrics:lkt/Al_fcc | eos.lkt.Al_fcc.metrics |
| 241 | PASS | equation_code | eos_fit_rms_runner:lkt/Al_fcc | eos.lkt.Al_fcc.fit_rms_Ha |
| 242 | PASS | numeric_aggregates | eos_status:lkt/Li_bcc | external_validation_blps/results_blps.json:eos.lkt.Li_bcc |
| 243 | PASS | numeric_aggregates | eos_metrics:lkt/Li_bcc | eos.lkt.Li_bcc.metrics |
| 244 | PASS | equation_code | eos_fit_rms_runner:lkt/Li_bcc | eos.lkt.Li_bcc.fit_rms_Ha |
| 245 | PASS | numeric_aggregates | eos_status:lkt/Mg_fcc | external_validation_blps/results_blps.json:eos.lkt.Mg_fcc |
| 246 | PASS | numeric_aggregates | eos_metrics:lkt/Mg_fcc | eos.lkt.Mg_fcc.metrics |
| 247 | PASS | equation_code | eos_fit_rms_runner:lkt/Mg_fcc | eos.lkt.Mg_fcc.fit_rms_Ha |
| 248 | PASS | numeric_aggregates | eos_status:lkt/Si_diamond | external_validation_blps/results_blps.json:eos.lkt.Si_diamond |
| 249 | PASS | numeric_aggregates | eos_metrics:lkt/Si_diamond | eos.lkt.Si_diamond.metrics |
| 250 | PASS | equation_code | eos_fit_rms_runner:lkt/Si_diamond | eos.lkt.Si_diamond.fit_rms_Ha |
| 251 | PASS | numeric_aggregates | eos_status:synth_a/Al_fcc | external_validation_blps/results_blps.json:eos.synth_a.Al_fcc |
| 252 | PASS | numeric_aggregates | eos_metrics:synth_a/Al_fcc | eos.synth_a.Al_fcc.metrics |
| 253 | PASS | equation_code | eos_fit_rms_runner:synth_a/Al_fcc | eos.synth_a.Al_fcc.fit_rms_Ha |
| 254 | PASS | numeric_aggregates | eos_status:synth_a/Li_bcc | external_validation_blps/results_blps.json:eos.synth_a.Li_bcc |
| 255 | PASS | numeric_aggregates | eos_metrics:synth_a/Li_bcc | eos.synth_a.Li_bcc.metrics |
| 256 | PASS | equation_code | eos_fit_rms_runner:synth_a/Li_bcc | eos.synth_a.Li_bcc.fit_rms_Ha |
| 257 | PASS | numeric_aggregates | eos_status:synth_a/Mg_fcc | external_validation_blps/results_blps.json:eos.synth_a.Mg_fcc |
| 258 | PASS | numeric_aggregates | eos_metrics:synth_a/Mg_fcc | eos.synth_a.Mg_fcc.metrics |
| 259 | PASS | equation_code | eos_fit_rms_runner:synth_a/Mg_fcc | eos.synth_a.Mg_fcc.fit_rms_Ha |
| 260 | PASS | numeric_aggregates | eos_status:synth_a/Si_diamond | external_validation_blps/results_blps.json:eos.synth_a.Si_diamond |
| 261 | PASS | numeric_aggregates | eos_metrics:synth_a/Si_diamond | eos.synth_a.Si_diamond.metrics |
| 262 | PASS | equation_code | eos_fit_rms_runner:synth_a/Si_diamond | eos.synth_a.Si_diamond.fit_rms_Ha |
| 263 | PASS | numeric_aggregates | eos_status:WT/Al_fcc | external_validation_blps/results_blps.json:eos.WT.Al_fcc |
| 264 | PASS | numeric_aggregates | eos_metrics:WT/Al_fcc | eos.WT.Al_fcc.metrics |
| 265 | PASS | equation_code | eos_fit_rms_runner:WT/Al_fcc | eos.WT.Al_fcc.fit_rms_Ha |
| 266 | PASS | numeric_aggregates | eos_status:WT/Li_bcc | external_validation_blps/results_blps.json:eos.WT.Li_bcc |
| 267 | PASS | numeric_aggregates | eos_metrics:WT/Li_bcc | eos.WT.Li_bcc.metrics |
| 268 | PASS | equation_code | eos_fit_rms_runner:WT/Li_bcc | eos.WT.Li_bcc.fit_rms_Ha |
| 269 | PASS | numeric_aggregates | eos_status:WT/Mg_fcc | external_validation_blps/results_blps.json:eos.WT.Mg_fcc |
| 270 | PASS | numeric_aggregates | eos_metrics:WT/Mg_fcc | eos.WT.Mg_fcc.metrics |
| 271 | PASS | equation_code | eos_fit_rms_runner:WT/Mg_fcc | eos.WT.Mg_fcc.fit_rms_Ha |
| 272 | PASS | numeric_aggregates | eos_status:WT/Si_diamond | external_validation_blps/results_blps.json:eos.WT.Si_diamond |
| 273 | PASS | numeric_aggregates | eos_metrics:WT/Si_diamond | eos.WT.Si_diamond.metrics |
| 274 | PASS | equation_code | eos_fit_rms_runner:WT/Si_diamond | eos.WT.Si_diamond.fit_rms_Ha |
| 275 | PASS | numeric_aggregates | eos_status:LMGP/Al_fcc | external_validation_blps/results_blps.json:eos.LMGP.Al_fcc |
| 276 | PASS | numeric_aggregates | eos_invalid_metrics:LMGP/Al_fcc | eos.LMGP.Al_fcc.metrics |
| 277 | PASS | numeric_aggregates | eos_status:LMGP/Li_bcc | external_validation_blps/results_blps.json:eos.LMGP.Li_bcc |
| 278 | PASS | numeric_aggregates | eos_metrics:LMGP/Li_bcc | eos.LMGP.Li_bcc.metrics |
| 279 | PASS | equation_code | eos_fit_rms_runner:LMGP/Li_bcc | eos.LMGP.Li_bcc.fit_rms_Ha |
| 280 | PASS | numeric_aggregates | eos_status:LMGP/Mg_fcc | external_validation_blps/results_blps.json:eos.LMGP.Mg_fcc |
| 281 | PASS | numeric_aggregates | eos_metrics:LMGP/Mg_fcc | eos.LMGP.Mg_fcc.metrics |
| 282 | PASS | equation_code | eos_fit_rms_runner:LMGP/Mg_fcc | eos.LMGP.Mg_fcc.fit_rms_Ha |
| 283 | PASS | numeric_aggregates | eos_status:LMGP/Si_diamond | external_validation_blps/results_blps.json:eos.LMGP.Si_diamond |
| 284 | PASS | numeric_aggregates | eos_invalid_metrics:LMGP/Si_diamond | eos.LMGP.Si_diamond.metrics |
| 285 | PASS | numeric_aggregates | eos_status:MGP/Al_fcc | external_validation_blps/results_blps.json:eos.MGP.Al_fcc |
| 286 | PASS | numeric_aggregates | eos_metrics:MGP/Al_fcc | eos.MGP.Al_fcc.metrics |
| 287 | PASS | equation_code | eos_fit_rms_runner:MGP/Al_fcc | eos.MGP.Al_fcc.fit_rms_Ha |
| 288 | PASS | numeric_aggregates | eos_status:MGP/Li_bcc | external_validation_blps/results_blps.json:eos.MGP.Li_bcc |
| 289 | PASS | numeric_aggregates | eos_metrics:MGP/Li_bcc | eos.MGP.Li_bcc.metrics |
| 290 | PASS | equation_code | eos_fit_rms_runner:MGP/Li_bcc | eos.MGP.Li_bcc.fit_rms_Ha |
| 291 | PASS | numeric_aggregates | eos_status:MGP/Mg_fcc | external_validation_blps/results_blps.json:eos.MGP.Mg_fcc |
| 292 | PASS | numeric_aggregates | eos_metrics:MGP/Mg_fcc | eos.MGP.Mg_fcc.metrics |
| 293 | PASS | equation_code | eos_fit_rms_runner:MGP/Mg_fcc | eos.MGP.Mg_fcc.fit_rms_Ha |
| 294 | PASS | numeric_aggregates | eos_status:MGP/Si_diamond | external_validation_blps/results_blps.json:eos.MGP.Si_diamond |
| 295 | PASS | numeric_aggregates | eos_metrics:MGP/Si_diamond | eos.MGP.Si_diamond.metrics |
| 296 | PASS | equation_code | eos_fit_rms_runner:MGP/Si_diamond | eos.MGP.Si_diamond.fit_rms_Ha |
| 297 | PASS | numeric_aggregates | eos_status:HC/Al_fcc | external_validation_blps/results_blps.json:eos.HC.Al_fcc |
| 298 | PASS | numeric_aggregates | eos_metrics:HC/Al_fcc | eos.HC.Al_fcc.metrics |
| 299 | PASS | equation_code | eos_fit_rms_runner:HC/Al_fcc | eos.HC.Al_fcc.fit_rms_Ha |
| 300 | PASS | numeric_aggregates | eos_status:HC/Li_bcc | external_validation_blps/results_blps.json:eos.HC.Li_bcc |
| 301 | PASS | numeric_aggregates | eos_metrics:HC/Li_bcc | eos.HC.Li_bcc.metrics |
| 302 | PASS | equation_code | eos_fit_rms_runner:HC/Li_bcc | eos.HC.Li_bcc.fit_rms_Ha |
| 303 | PASS | numeric_aggregates | eos_status:HC/Mg_fcc | external_validation_blps/results_blps.json:eos.HC.Mg_fcc |
| 304 | PASS | numeric_aggregates | eos_metrics:HC/Mg_fcc | eos.HC.Mg_fcc.metrics |
| 305 | PASS | equation_code | eos_fit_rms_runner:HC/Mg_fcc | eos.HC.Mg_fcc.fit_rms_Ha |
| 306 | PASS | numeric_aggregates | eos_status:HC/Si_diamond | external_validation_blps/results_blps.json:eos.HC.Si_diamond |
| 307 | PASS | numeric_aggregates | eos_metrics:HC/Si_diamond | eos.HC.Si_diamond.metrics |
| 308 | PASS | equation_code | eos_fit_rms_runner:HC/Si_diamond | eos.HC.Si_diamond.fit_rms_Ha |
| 309 | PASS | numeric_aggregates | phase_reference_values | phase_ordering.reference |
| 310 | PASS | numeric_aggregates | phase:synth_nl_a/Al_bcc_minus_fcc | phase_ordering.functionals.synth_nl_a.Al_bcc_minus_fcc |
| 311 | PASS | numeric_aggregates | phase:synth_nl_a/Si_betaSn_minus_diamond | phase_ordering.functionals.synth_nl_a.Si_betaSn_minus_diamond |
| 312 | PASS | numeric_aggregates | phase:w2_windowed_vw_reg/Al_bcc_minus_fcc | phase_ordering.functionals.w2_windowed_vw_reg.Al_bcc_minus_fcc |
| 313 | PASS | numeric_aggregates | phase:w2_windowed_vw_reg/Si_betaSn_minus_diamond | phase_ordering.functionals.w2_windowed_vw_reg.Si_betaSn_minus_diamond |
| 314 | PASS | numeric_aggregates | phase:w1_coercive_q4_filteredconvex/Al_bcc_minus_fcc | phase_ordering.functionals.w1_coercive_q4_filteredconvex.Al_bcc_minus_fcc |
| 315 | PASS | numeric_aggregates | phase:w1_coercive_q4_filteredconvex/Si_betaSn_minus_diamond | phase_ordering.functionals.w1_coercive_q4_filteredconvex.Si_betaSn_minus_diamond |
| 316 | PASS | numeric_aggregates | phase:tf_vw9/Al_bcc_minus_fcc | phase_ordering.functionals.tf_vw9.Al_bcc_minus_fcc |
| 317 | PASS | numeric_aggregates | phase:tf_vw9/Si_betaSn_minus_diamond | phase_ordering.functionals.tf_vw9.Si_betaSn_minus_diamond |
| 318 | PASS | numeric_aggregates | phase:lkt/Al_bcc_minus_fcc | phase_ordering.functionals.lkt.Al_bcc_minus_fcc |
| 319 | PASS | numeric_aggregates | phase:lkt/Si_betaSn_minus_diamond | phase_ordering.functionals.lkt.Si_betaSn_minus_diamond |
| 320 | PASS | numeric_aggregates | phase:synth_a/Al_bcc_minus_fcc | phase_ordering.functionals.synth_a.Al_bcc_minus_fcc |
| 321 | PASS | numeric_aggregates | phase:synth_a/Si_betaSn_minus_diamond | phase_ordering.functionals.synth_a.Si_betaSn_minus_diamond |
| 322 | PASS | numeric_aggregates | phase:WT/Al_bcc_minus_fcc | phase_ordering.functionals.WT.Al_bcc_minus_fcc |
| 323 | PASS | numeric_aggregates | phase:WT/Si_betaSn_minus_diamond | phase_ordering.functionals.WT.Si_betaSn_minus_diamond |
| 324 | PASS | numeric_aggregates | phase:LMGP/Al_bcc_minus_fcc | phase_ordering.functionals.LMGP.Al_bcc_minus_fcc |
| 325 | PASS | numeric_aggregates | phase:LMGP/Si_betaSn_minus_diamond | phase_ordering.functionals.LMGP.Si_betaSn_minus_diamond |
| 326 | PASS | numeric_aggregates | phase:MGP/Al_bcc_minus_fcc | phase_ordering.functionals.MGP.Al_bcc_minus_fcc |
| 327 | PASS | numeric_aggregates | phase:MGP/Si_betaSn_minus_diamond | phase_ordering.functionals.MGP.Si_betaSn_minus_diamond |
| 328 | PASS | numeric_aggregates | phase:HC/Al_bcc_minus_fcc | phase_ordering.functionals.HC.Al_bcc_minus_fcc |
| 329 | PASS | numeric_aggregates | phase:HC/Si_betaSn_minus_diamond | phase_ordering.functionals.HC.Si_betaSn_minus_diamond |
| 330 | PASS | numeric_prose | controlled_timing_record | external_validation_blps/timing_controlled/prb_v1/summary.json |
| 331 | PASS | numeric_prose | prose_abstract | manuscript_prb/main.tex:63 |
| 332 | PASS | numeric_prose | prose_conclusions | manuscript_prb/sections/conclusions.tex:5 |
| 333 | PASS | numeric_prose | prose_conclusions_bound | manuscript_prb/sections/conclusions.tex:3 |
| 334 | PASS | numeric_prose | prose_repro_build | manuscript_prb/sections/appendix_repro.tex:2 |
| 335 | PASS | numeric_prose | prose_repro_render | manuscript_prb/sections/appendix_repro.tex:20 |
| 336 | PASS | numeric_prose | prose_repro_certificates | manuscript_prb/sections/appendix_repro.tex:23 |
| 337 | PASS | numeric_prose | prose_repro_gate0 | manuscript_prb/sections/appendix_repro.tex:25 |
| 338 | PASS | numeric_prose | prose_solver_appendix | manuscript_prb/sections/appendix_repro.tex:28 |
| 339 | PASS | numeric_prose | prose_protocol_harness | manuscript_prb/sections/protocol.tex:2 |
| 340 | PASS | numeric_prose | prose_protocol_internal_reference | manuscript_prb/sections/protocol.tex:4 |
| 341 | PASS | numeric_prose | protocol_internal_phase_sign | sections/protocol.tex:4 and runs/round9/synth_nl_a_report.json |
| 342 | PASS | numeric_prose | prose_protocol_commits | manuscript_prb/sections/protocol.tex:7 |
| 343 | PASS | numeric_prose | prose_protocol_conversion | manuscript_prb/sections/protocol.tex:10 |
| 344 | PASS | numeric_prose | prose_protocol_v0 | manuscript_prb/sections/protocol.tex:13 |
| 345 | PASS | numeric_prose | prose_protocol_counts | manuscript_prb/sections/protocol.tex:13 |
| 346 | PASS | numeric_prose | prose_protocol_grids | manuscript_prb/sections/protocol.tex:24 |
| 347 | PASS | numeric_prose | prose_protocol_optimizer | manuscript_prb/sections/protocol.tex:29 |
| 348 | PASS | numeric_prose | prose_protocol_builtins | manuscript_prb/sections/protocol.tex:33 |
| 349 | PASS | numeric_prose | prose_protocol_limits | manuscript_prb/sections/protocol.tex:41 |
| 350 | PASS | numeric_prose | prose_protocol_eos_points | manuscript_prb/sections/protocol.tex:44 |
| 351 | PASS | numeric_prose | prose_response_caption | manuscript_prb/sections/results.tex:5 |
| 352 | PASS | numeric_prose | prose_response_metrics | manuscript_prb/sections/results.tex:11 |
| 353 | PASS | numeric_prose | prose_static_results | manuscript_prb/sections/results.tex:18 |
| 354 | PASS | numeric_prose | prose_scf_caption | manuscript_prb/sections/results.tex:24 |
| 355 | PASS | numeric_prose | prose_scf_results | manuscript_prb/sections/results.tex:31 |
| 356 | PASS | numeric_prose | prose_tradeoffs | manuscript_prb/sections/results.tex:33 |
| 357 | PASS | numeric_prose | prose_builtin_results | manuscript_prb/sections/results.tex:35 |
| 358 | PASS | numeric_prose | prose_eos_caption | manuscript_prb/sections/results.tex:45 |
| 359 | PASS | numeric_prose | prose_phase_results | manuscript_prb/sections/results.tex:53 |
| 360 | PASS | numeric_prose | prose_eos_means | manuscript_prb/sections/results.tex:57 |
| 361 | PASS | numeric_prose | prose_time_caption | manuscript_prb/sections/results.tex:65 |
| 362 | PASS | numeric_prose | prose_time_results | manuscript_prb/sections/results.tex:69 |
| 363 | PASS | numeric_prose | prose_protocol_controlled_timing | manuscript_prb/sections/protocol.tex:31 |
| 364 | PASS | numeric_prose | controlled_timing_slowest_synth | sections/results.tex:Accuracy--time caption |
| 365 | PASS | numeric_prose | controlled_timing_comparative_ordering | sections/results.tex and sections/conclusions.tex |
| 366 | PASS | numeric_prose | prose_limitations_response | manuscript_prb/sections/limitations.tex:5 |
| 367 | PASS | numeric_prose | prose_limitations_al | manuscript_prb/sections/limitations.tex:7 |
| 368 | PASS | numeric_prose | prose_limitations_phase | manuscript_prb/sections/limitations.tex:7 |
| 369 | PASS | numeric_prose | prose_limitations_bulk | manuscript_prb/sections/limitations.tex:7 |
| 370 | PASS | numeric_prose | prose_limitations_cost | manuscript_prb/sections/limitations.tex:7 |
| 371 | PASS | numeric_prose | prose_limitations_discretization | manuscript_prb/sections/limitations.tex:5 |
| 372 | PASS | numeric_prose | prose_limitations_reference | manuscript_prb/sections/limitations.tex:6 |
| 373 | PASS | numeric_prose | prose_limitations_clusters | manuscript_prb/sections/limitations.tex:6 |
| 374 | PASS | numeric_prose | prose_construction_min_tp | manuscript_prb/sections/constructions.tex:168 |
| 375 | PASS | numeric_prose | prose_construction_solver | manuscript_prb/sections/constructions.tex:175 |
| 376 | PASS | numeric_prose | prose_helmholtz_example | manuscript_prb/sections/obstructions.tex:232 |
| 377 | PASS | numeric_prose | prose_envelope_values | manuscript_prb/sections/obstructions.tex:251 |
| 378 | PASS | quarantine | prose_vsp_quarantine | manuscript_prb primary TeX plus checks/vsp_quarantine/quarantine.json |
| 379 | PASS | numeric_prose | prose_round6_diagnostic | manuscript_prb/sections/obstructions.tex:269 |
| 380 | PASS | numeric_prose | prose_packet_R | manuscript_prb/sections/obstructions.tex:40 |
| 381 | PASS | numeric_prose | prose_packet_H | manuscript_prb/sections/obstructions.tex:100 |
| 382 | PASS | numeric_prose | prose_quartic_family | manuscript_prb/sections/obstructions.tex:173 |
| 383 | PASS | numeric_prose | prose_gea4_value | manuscript_prb/sections/obstructions.tex:190 |
| 384 | PASS | equation_code | symbolic_lindhard_series | sections/introduction.tex:19-26 |
| 385 | PASS | equation_code | symbolic_two_pole_response | sections/constructions.tex:11-53 |
| 386 | PASS | equation_code | symbolic_gea4_gqq | sections/obstructions.tex:175-178 |
| 387 | PASS | equation_code | symbolic_singlet_floor | sections/constructions.tex:18-34 and all three frozen floor implementations |
| 388 | PASS | equation_code | symbolic_w2_bound | sections/constructions.tex:72-106 |
| 389 | PASS | equation_code | symbolic_w2_flux_extrema | sections/constructions.tex:108-116 and appendix_adjoints.tex:55-62 |
| 390 | PASS | equation_code | symbolic_switch_cap | sections/constructions.tex:120-144 and appendix_adjoints.tex:73-93 |
| 391 | PASS | equation_code | symbolic_synth_a_reduced_gradient | round8_solids_v3/candidates/synth_a.py:58-69,136-180 |
| 392 | PASS | equation_code | symbolic_helmholtz_sign | sections/obstructions.tex:207-216 |
| 393 | PASS | equation_code | symbolic_fixed_kernel_degree | sections/obstructions.tex:31-37 |
| 394 | PASS | equation_code | code_common_constants:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 395 | PASS | equation_code | code_common_constants:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 396 | PASS | equation_code | code_common_constants:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 397 | PASS | equation_code | code_w2_regulator | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 398 | PASS | equation_code | code_w2_poles | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 399 | PASS | equation_code | code_floor_sech:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 400 | PASS | equation_code | code_floor_sech:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 401 | PASS | equation_code | code_synth_window_adjoint | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 402 | PASS | equation_code | code_synth_a_chain_rule | round8_solids_v3/candidates/synth_a.py |
| 403 | PASS | equation_code | code_solve_count:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 404 | PASS | equation_code | code_solve_count:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 405 | PASS | equation_code | code_solve_count:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 406 | PASS | equation_code | equation_bm_runner_internal_match | external_validation_blps/run_blps_validation.py:639-642 and verifier/lpp_common.py:467-472 |
| 407 | PASS | numeric_units | unit_hartree_to_mev_consistency | build_tables_and_figs.py:639,641; external_validation_blps/run_blps_validation.py:50; verifier/lpp_common.py:28-29; reference_data_blps/manifest.json:dftpy_constants |
| 408 | PASS | equation_code | equation_bm_manuscript_vs_executed | sections/protocol.tex:36-40; build_tables_and_figs.py:607-608,641; external_validation_blps/run_blps_validation.py:639-642; verifier/lpp_common.py:467-472 |
| 409 | PASS | provenance_hashes | provenance_caption_overclaim | build_tables_and_figs.py:159-176,475-480 and tables/tab_provenance.tex:4 |
| 410 | PASS | equation_code | figure_response_curve_vs_machine_reports | build_tables_and_figs.py:526-531,548; sections/results.tex:5; runs/round9/synth_nl_a_report.json |
| 411 | PASS | equation_code | equation_undisclosed_numerical_caps | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py:94,164-172; round9_nonlocal_breakthrough/candidates/synth_nl_a.py:101,191-199; round8_solids_v3/candidates/synth_a.py:76; sections/appendix_adjoints.tex:93; sections/constructions.tex:36-44 |
| 412 | PASS | numeric_aggregates | figure4_lmgp_nonconverged_average | build_tables_and_figs.py:656-680; sections/results.tex:57; figs/fig4_accuracy_time.pdf |
| 413 | PASS | numeric_aggregates | figure4_controlled_timing_source | build_tables_and_figs.py:scf_point and figs/fig4_accuracy_time.pdf |
| 414 | PASS | anti_sensationalism | prose_w2_si2_only_comparison | sections/results.tex:29 |
| 415 | PASS | bibliography | bibliography_citation_keys | main.tex + sections + refs.bib |
| 416 | PASS | bibliography | bibliography_entry:HuangCarterHC2010 | refs.bib:HuangCarterHC2010 |
| 417 | PASS | bibliography | bibliography_entry:MiReview2023 | refs.bib:MiReview2023 |
| 418 | PASS | bibliography | bibliography_entry:LevyOuYang1988 | refs.bib:LevyOuYang1988 |
| 419 | PASS | bibliography | bibliography_entry:Lieb1983 | refs.bib:Lieb1983 |
| 420 | PASS | bibliography | bibliography_entry:KraislerSchild2020 | refs.bib:KraislerSchild2020 |
| 421 | PASS | bibliography | bibliography_entry:Kvaal2014 | refs.bib:Kvaal2014 |
| 422 | PASS | bibliography | bibliography_entry:WangTeter1992 | refs.bib:WangTeter1992 |
| 423 | PASS | bibliography | bibliography_entry:BlancCances2005 | refs.bib:BlancCances2005 |
| 424 | PASS | bibliography | bibliography_entry:Karasiev2009 | refs.bib:Karasiev2009 |
| 425 | PASS | bibliography | bibliography_entry:KarasievTrickey2015 | refs.bib:KarasievTrickey2015 |
| 426 | PASS | bibliography | bibliography_entry:LuoLKT2018 | refs.bib:LuoLKT2018 |
| 427 | PASS | bibliography | bibliography_entry:PerdewConstantin2007 | refs.bib:PerdewConstantin2007 |
| 428 | PASS | bibliography | bibliography_entry:Laricchia2014 | refs.bib:Laricchia2014 |
| 429 | PASS | bibliography | bibliography_entry:ConstantinDSLP2025 | refs.bib:ConstantinDSLP2025 |
| 430 | PASS | bibliography | bibliography_entry:Sarcinella2021 | refs.bib:Sarcinella2021 |
| 431 | PASS | bibliography | bibliography_entry:Sarcinella2023 | refs.bib:Sarcinella2023 |
| 432 | PASS | bibliography | bibliography_entry:Fabiano2022 | refs.bib:Fabiano2022 |
| 433 | PASS | bibliography | bibliography_entry:MiMGP2018 | refs.bib:MiMGP2018 |
| 434 | PASS | bibliography | bibliography_entry:MiLMGP2019 | refs.bib:MiLMGP2019 |
| 435 | PASS | bibliography | bibliography_entry:HuangCarterBLPS2008 | refs.bib:HuangCarterBLPS2008 |
| 436 | PASS | bibliography | bibliography_entry:ZhouWangCarter2004 | refs.bib:ZhouWangCarter2004 |
| 437 | PASS | bibliography | bibliography_dftpy_version_commit | refs.bib:DFTpy220 |
| 438 | PASS | bibliography | bibliography_blps_commit_license | refs.bib:BLPSLibrary |
| 439 | PASS | bibliography | bibliography_dftpy_author_unverified | refs.bib:DFTpy220:146 |
| 440 | PASS | attribution_scope | attribution_gga_background_scope | sections/obstructions.tex:19-29 |
| 441 | PASS | attribution_scope | attribution_kernel_c corollary_scope | sections/obstructions.tex:31-37 |
| 442 | PASS | anti_sensationalism | sensationalism:breakthrough | manuscript_prb/main.tex + sections + tables |
| 443 | PASS | anti_sensationalism | sensationalism:revolutionary | manuscript_prb/main.tex + sections + tables |
| 444 | PASS | anti_sensationalism | sensationalism:groundbreaking | manuscript_prb/main.tex + sections + tables |
| 445 | PASS | anti_sensationalism | sensationalism:unprecedented | manuscript_prb/main.tex + sections + tables |
| 446 | PASS | anti_sensationalism | sensationalism:dramatically | manuscript_prb/main.tex + sections + tables |
| 447 | PASS | anti_sensationalism | sensationalism:crushes | manuscript_prb/main.tex + sections + tables |
| 448 | PASS | anti_sensationalism | sensationalism:solves | manuscript_prb/main.tex + sections + tables |
| 449 | PASS | anti_sensationalism | sensationalism:superior across | manuscript_prb/main.tex + sections + tables |
| 450 | PASS | anti_sensationalism | sensationalism:universal | manuscript_prb/main.tex + sections + tables |
| 451 | PASS | anti_sensationalism | sensationalism:gold standard | manuscript_prb/main.tex + sections + tables |
| 452 | PASS | anti_sensationalism | sensationalism:exact solution | manuscript_prb/main.tex + sections + tables |
| 453 | PASS | anti_sensationalism | sensationalism:novel | manuscript_prb/main.tex + sections + tables |
| 454 | PASS | anti_sensationalism | sensationalism:stronger | manuscript_prb/main.tex + sections + tables |
| 455 | PASS | anti_sensationalism | sensationalism:best | manuscript_prb/main.tex + sections + tables |
| 456 | PASS | anti_sensationalism | sensationalism:leader | manuscript_prb/main.tex + sections + tables |
| 457 | PASS | anti_sensationalism | superiority_scope:prose_builtin_results | manuscript_prb/sections/results.tex:Bulk-only WT and default HC give smaller bulk reference errors |
| 458 | PASS | anti_sensationalism | superiority_scope:prose_eos_means | manuscript_prb/sections/results.tex:w1 has slightly better EOS volume |
| 459 | PASS | anti_sensationalism | superiority_scope:prose_eos_means | manuscript_prb/sections/results.tex:synth\_nl\_a is better on mean |
| 460 | PASS | build_reproducibility | build_regeneration_exit | manuscript_prb/build_tables_and_figs.py |
| 461 | PASS | build_reproducibility | build_tables_inventory | /workspace/nucleus/work/projects/p-c81752497e19498ca2c83c8c9e58eecd/repo/manuscript_prb/tables |
| 462 | PASS | build_reproducibility | build_tables_tab_axiom_exit.tex_byte_identical | manuscript_prb/tables/tab_axiom_exit.tex |
| 463 | PASS | build_reproducibility | build_tables_tab_cross_metric.tex_byte_identical | manuscript_prb/tables/tab_cross_metric.tex |
| 464 | PASS | build_reproducibility | build_tables_tab_eos.tex_byte_identical | manuscript_prb/tables/tab_eos.tex |
| 465 | PASS | build_reproducibility | build_tables_tab_failures.tex_byte_identical | manuscript_prb/tables/tab_failures.tex |
| 466 | PASS | build_reproducibility | build_tables_tab_gate0.tex_byte_identical | manuscript_prb/tables/tab_gate0.tex |
| 467 | PASS | build_reproducibility | build_tables_tab_phase.tex_byte_identical | manuscript_prb/tables/tab_phase.tex |
| 468 | PASS | build_reproducibility | build_tables_tab_provenance.tex_byte_identical | manuscript_prb/tables/tab_provenance.tex |
| 469 | PASS | build_reproducibility | build_tables_tab_response.tex_byte_identical | manuscript_prb/tables/tab_response.tex |
| 470 | PASS | build_reproducibility | build_tables_tab_scf_details.tex_byte_identical | manuscript_prb/tables/tab_scf_details.tex |
| 471 | PASS | build_reproducibility | build_tables_tab_scf_summary.tex_byte_identical | manuscript_prb/tables/tab_scf_summary.tex |
| 472 | PASS | build_reproducibility | build_tables_tab_static_summary.tex_byte_identical | manuscript_prb/tables/tab_static_summary.tex |
| 473 | PASS | build_reproducibility | build_tables_tab_static_systems.tex_byte_identical | manuscript_prb/tables/tab_static_systems.tex |
| 474 | PASS | build_reproducibility | build_figures_inventory | /workspace/nucleus/work/projects/p-c81752497e19498ca2c83c8c9e58eecd/repo/manuscript_prb/figures |
| 475 | PASS | build_layout | tex_fresh_build_exit | isolated copy of manuscript_prb |
| 476 | PASS | build_layout | tex_fresh_main_log:errors | .scratch/manuscript_tex_gtn6qgyv/main.log |
| 477 | PASS | build_layout | tex_fresh_main_log:undefined | .scratch/manuscript_tex_gtn6qgyv/main.log |
| 478 | PASS | build_layout | tex_fresh_main_log:overfull_hbox_gt10 | .scratch/manuscript_tex_gtn6qgyv/main.log |
| 479 | PASS | build_layout | tex_figure_present:fig1_ueg_response.pdf | sections/results.tex and figs/fig1_ueg_response.pdf |
| 480 | PASS | build_layout | tex_figure_present:fig2_scf_metrics.pdf | sections/results.tex and figs/fig2_scf_metrics.pdf |
| 481 | PASS | build_layout | tex_figure_present:fig3_eos_curves.pdf | sections/results.tex and figs/fig3_eos_curves.pdf |
| 482 | PASS | build_layout | tex_figure_present:fig4_accuracy_time.pdf | sections/results.tex and figs/fig4_accuracy_time.pdf |
| 483 | PASS | build_layout | tex_fresh_pdf_pages | isolated main.pdf |
| 484 | PASS | build_layout | tex_fresh_pdf_no_unresolved | isolated main.pdf |
| 485 | PASS | build_layout | tex_shipped_pdf_text_matches_fresh | manuscript_prb/main.pdf |
| 486 | PASS | build_layout | tex_existing_main_log:errors | manuscript_prb/main.log |
| 487 | PASS | build_layout | tex_existing_main_log:undefined | manuscript_prb/main.log |
| 488 | PASS | build_layout | tex_existing_main_log:overfull_hbox_gt10 | manuscript_prb/main.log |
| 489 | PASS | build_bibliography | tex_existing_blg_no_other_warnings | manuscript_prb/main.blg |
| 490 | PASS | archived_verification | certificate:round3_symbolic | round3_size_consistent_3d/m8_verify_obstructions.py |
| 491 | PASS | archived_verification | certificate:round5_packet | round5_closing/verify_theorem_r5.py |
| 492 | PASS | archived_verification | certificate:round3_counterexamples | round3_size_consistent_3d/m8_counterexamples.py |
| 493 | PASS | archived_verification | certificate:round4_danskin_record | round4_targeted_3d/worker2_danskin/m2_verification.json |
| 494 | PASS | archived_verification | certificate:round5_packet_record | round5_closing/worker2_theorem/VERIFICATION_R5.json |
| 495 | PASS | quarantine | quarantine:round5_vsp_archive | round5_closing/worker1_vsp/vsp_verification.json plus checks/vsp_quarantine/quarantine.json |
| 496 | PASS | archived_verification | certificate:round6_report_values | round6_constructive_3d/REPORT_R6.md |
| 497 | PASS | archived_verification | certificate:fresh_round4_danskin | fresh scratch rerun of round4_targeted_3d/worker2_danskin/m2_verify_danskin.py |
| 498 | PASS | quarantine | quarantine:fresh_round5_vsp_current | fresh scratch rerun of round5_closing/worker1_vsp/verify_vsp_r5.py plus checks/vsp_quarantine/ |
| 499 | PASS | archived_verification | certificate:round9_appendix_bounds | round9_nonlocal_breakthrough/summary_r9.csv |
| 500 | PASS | archived_verification | certificate:round9_gate3_slots | runs/round9/gate3_budget.json + summary_r9.csv |
| 501 | PASS | inventory | source_snapshot_stable | manuscript sources and frozen inputs |

## Build and scope notes

- Fresh TeX diagnostics and all raw hits are represented in the ledger above. BibTeX warnings are reported separately from LaTeX errors and layout defects.
- Numerical clipping guards in frozen code are audited explicitly; they are not silently treated as exact real-arithmetic formulas.
- Manual DOI inspection is recorded in `MANUAL_DOI_CHECKLIST.md` and is not re-derived by the build scripts. Archived Crossref/arXiv verification in `LITERATURE_AUDIT.md` remains the machine metadata source.

Audit script: `manuscript_prb/audit_manuscript.py`. Report generated by that script.
