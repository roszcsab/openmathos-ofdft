# Manuscript numeric, code, provenance, and build audit

**Verdict: CLEAN**

Checks: 485 total; 485 PASS; 0 FAIL.

## Scope and method

- Audited every `.tex` and `.bib` file under `manuscript_prb/`, plus every `build_tables_and_figs.py` file there.
- Compared reported values with `external_validation_blps/results_blps.json`, `reference_data_blps/manifest.json`, `round9_nonlocal_breakthrough/summary_r9.csv`, the Round-9 machine reports, and `round6_constructive_3d/REPORT_R6.md`.
- Regenerated all tables/figures and ran a fresh pdflatex/bibtex build only in temporary `.scratch/` directories; no manuscript source, PDF, log, reference, report, or frozen candidate was edited.
- Numeric prose checks use the printed precision. A value is a rounding match only when it equals the source value at that precision; derived differences are recomputed from unrounded source values.
- Bibliographic metadata is checked against the archived literature audit and BLPS provenance. `PENDING HUMAN` remains a human-verification limitation, not a claim of human DOI inspection.

## Check summary by category

| Category | PASS | FAIL | Total |
|---|---:|---:|---:|
| anti_sensationalism | 19 | 0 | 19 |
| archived_verification | 12 | 0 | 12 |
| attribution_scope | 2 | 0 | 2 |
| bibliography | 25 | 0 | 25 |
| build_bibliography | 1 | 0 | 1 |
| build_layout | 14 | 0 | 14 |
| build_reproducibility | 15 | 0 | 15 |
| equation_code | 64 | 0 | 64 |
| inventory | 4 | 0 | 4 |
| numeric_aggregates | 142 | 0 | 142 |
| numeric_prose | 49 | 0 | 49 |
| numeric_units | 1 | 0 | 1 |
| provenance_hashes | 137 | 0 | 137 |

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

- **sensationalism:breakthrough — PASS:** {'hits': ['manuscript_prb/tables/tab_provenance.tex:10: synth\\_nl\\_a & \\path{round9_nonlocal_breakthrough/candidates/synth_nl_a.py} & \\texttt{299e5c6df549be3c\\allowbreak 15049476ea99969b\\allowbreak e87348444c67e7fe\\allowbreak 87395a5303c0d74f} \\\\', 'manuscript_prb/tables/tab_provenance.tex:11: w2 & \\path{round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py} & \\texttt{5ea07d657ab422c0\\allowbreak c17fa52f67287246\\allowbreak 0eaa6fd63c45777b\\allowbreak 2a259da9addf2605} \\\\', 'manuscript_prb/tables/tab_provenance.tex:12: w1 & \\path{round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py} & \\texttt{6f6178b3f4a597a5\\allowbreak ee5d6b77fbfd07b6\\allowbreak 1605e55e3159b644\\allowbreak 6bb754bab8f3c214} \\\\']} Only frozen directory names in provenance paths; no promotional prose hit.
- **sensationalism:revolutionary — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:groundbreaking — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:unprecedented — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:dramatically — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:crushes — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:solves — PASS:** {'hits': ["manuscript_prb/main.tex:59: We prove obstructions to globally positive orbital-free kinetic functionals and evaluate three $\\rho_0$-free Helmholtz constructions. An $\\mathbb R^3$ packet theorem excludes simultaneous ordered-path positivity, two-electron singlet vanishing, fixed-gap size consistency, $\\lambda^2$ scaling, thermodynamic Thomas--Fermi behavior, and packetwise lower semicontinuity. We also treat quartic curvature and planar screening-envelope non-attainment. The frozen modules \\texttt{synth\\_nl\\_a}, \\texttt{w2\\_windowed\\_vw\\_reg}, and \\texttt{w1\\_coercive\\_q4\\_filteredconvex} have no fitted parameters and use six, four, and seven Helmholtz solves. The second has a strict positive-mass lower bound above the von Weizsäcker energy. Adjoints exclude nonperiodic, vacuum-masked, public-radial-$v_P$, and capped paths. Earlier model selection, an unverified custom Kohn--Sham generator, and restricted-spin periodic arrays preclude independent generalization or zero-temperature claims. Metallic solids and periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si uses fixed occupations with zero smearing. All-eight frozen-Kohn--Sham mean errors are $2.412\\%$, $2.558\\%$, and $4.100\\%$, bulk self-consistent density errors are $2.319\\%$, $2.539\\%$, and $2.330\\%$, and bulk mean absolute energy errors are $590.646$, $654.578$, and $593.303$~meV/atom. For \\texttt{synth\\_nl\\_a}, all-eight energy error and one-shot mean wall time are $603.564$~meV/atom and $15.22$~s, versus $1526.605$~meV/atom and $1.67$~s for Luo--Karasiev--Trickey (LKT). The advantage is array-driven: bulk error exceeds LKT's $585.133$~meV/atom, Al-fcc bulk-modulus error is $+25.210\\%$ versus $+6.605\\%$, and Si $\\beta$-Sn--diamond difference is $-747.589$ versus $+197.674$~meV/atom. Bulk-only Wang--Teter and gradient-free default Huang--Carter models give smaller bulk errors. Unbracketed, bound-active, or residual-inadequate fits are excluded from derived aggregates. Results are metric-specific diagnostics, not a general ranking.", "manuscript_prb/sections/appendix_adjoints.tex:49: The forward solves are $u_1=R_1\\rho$ and $u_2=R_2\\rho$. Let $u_{j+}=\\max(u_j,0)$, $\\Phi'=\\Phi'(z_A)$, and define", 'manuscript_prb/sections/appendix_adjoints.tex:57: These are the two adjoint solves. With $a_j=4/\\alpha_j$, $\\ell_j^{-2}=a_jk_F^2$, and $q_j=\\ell_j^2$, define', 'manuscript_prb/sections/appendix_adjoints.tex:122: The fifth and sixth solves are combined pole adjoints:', 'manuscript_prb/sections/appendix_adjoints.tex:156: For comparison, w1 omits Eqs.~\\eqref{app:jreg}--\\eqref{app:chi-adjoint} and the last flux in Eq.~\\eqref{app:synth-vp}, and splits $W$ into a bulk pole-1 solve and a separate $R_1j_U$ solve. This gives seven solves while preserving the same output-weight placement and $\\calG(d_{\\mathrm{eff}},\\bar\\lambda)$ screening pair.', "manuscript_prb/sections/constructions.tex:173: On strictly positive periodic cells, and on strictly positive radial cells for the total $v_s$, the modules place output weights inside their consistent discrete resolvent adjoints and square-root-density fluxes rather than multiplying completed potentials by local weights. The two forward pole solves and two weighted pole-adjoint solves give w2's four solves. w1 adds the forward weight filter, the switch adjoint, and the $U$ adjoint for a total of seven. The synthesis merges the pole-1 bulk adjoint, the switch adjoint, and the implicit-window adjoint by linearity into one solve; its six solves are $u_1,u_2,\\bar\\lambda,d_{\\mathrm{eff}},W,w_2$ in the notation of Appendix~\\ref{app:adjoints}. The merge does not approximate the energy or the total $v_s$ on that restricted domain. It does not repair the distinct logarithmic radial public-$v_P$ subtraction, nonperiodic quadrature transpose, capped extreme-argument branches, or masked-vacuum nondifferentiability, none of which is included in an exact-derivative claim.", 'manuscript_prb/sections/limitations.tex:6: \\item \\textbf{Operator and discretization scope.} The PSD crossover statement belongs to the tested quadratic family and multi-pole Nyquist convention $\\ell_{\\mathrm{poles},j}^{-2}=(4/\\widetilde a_j)k_F^2$, not the main-module $a_j=4/\\alpha_j$ convention. It is not a continuum law. Spectral constant-coefficient and finite-volume array-$\\ell$ solves use different operators and face quadratures; nonperiodic \\texttt{grid3d\\_div} is not a weighted transpose. Exact-adjoint statements are restricted to consistent periodic or radial operators on active positive cells. The crossover-ratio Be/Ne peak counts and all exact-constraint Nyquist values remain finite-grid diagnostics. No constructive module here is shown to form atomic K/L shells; even the $1.949\\%$ Lindhard-$L^2$ ratio functional remains unimodal in that test.', 'manuscript_prb/sections/limitations.tex:14: \\item \\textbf{Computational cost and optimizer acceptance.} The all-eight mean wall time is $15.22$~s for six-solve \\texttt{synth\\_nl\\_a} and $1.67$~s for LKT. On Si$_2$, the times are $52.73$~s and $3.72$~s. w2 uses four solves and averages $13.41$~s; w1 uses seven and averages $20.35$~s, with $71.58$~s on Si$_2$. Gradient-free default HC and LMGP reach 120~s on both 18~bohr arrays. All reported times are scheduling diagnostics from two concurrent worker processes on a single host, not controlled cost measurements. No alternating repetitions, hardware/load record, spread, or setup decomposition is available. The actual iteration cap is 199; \\texttt{maxfun} and \\texttt{ftol} are not enforced by the unwrapped optimizer, and \\texttt{check\\_converge} uses only energy history, \\texttt{econv}, and \\texttt{ncheck}. No Euler-stationarity or alternative-optimizer conclusion is made, and timeouts are incomplete runs rather than intrinsic nonconvergence.']} All hits are noun uses such as 'Helmholtz solves' or 'forward solves', not a claim to solve a problem.
- **sensationalism:superior across — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:universal — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:gold standard — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:exact solution — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:novel — PASS:** {'hits': []} No promotional prose hit.
- **sensationalism:stronger — PASS:** {'hits': ["manuscript_prb/sections/results.tex:31: Bulk-only WT and default HC set stronger bulk reference errors only in the limited numerical sense of smaller stored-$E_{\\mathrm{tot}}$ errors; here default HC is gradient-free: \\texttt{synth\\_nl\\_a}'s $2.319\\%/590.646$~meV/atom compare with $1.268\\%/169.215$~meV/atom for WT and $1.117\\%/113.309$~meV/atom for HC. MGP gives $1.966\\%/477.642$~meV/atom on bulk but $4805.531$~meV/atom over all eight, so its bulk and periodic-array behavior must not be merged into a blanket accuracy claim."]} The sole 'stronger' claim is the explicitly scoped WT/HC bulk density/energy comparison.
- **sensationalism:best — PASS:** {'hits': ['manuscript_prb/sections/limitations.tex:16: \\item \\textbf{Default literature settings and reference domain.} WT, HC, LMGP, and MGP were run with unadjusted built-in defaults, not material-tuned parameters. In particular, HC has \\texttt{params=None} and \\texttt{hc\\_lambda=0}, disabling its gradient term; it is not the published gradient-dependent semiconductor HC model \\cite{HuangCarterHC2010}. WT is bulk-only by protocol. Comparisons therefore do not measure the best possible performance of those families. The references themselves are restricted-spin BLPS LDA-PZ calculations on finite FFT grids, with seven EOS volumes and finite $k$ meshes. Metallic solids and periodic-array clusters use $0.01$~Ha Fermi--Dirac smearing, whereas diamond Si uses fixed occupations with zero smearing. KS $\\Delta F$ is contextual rather than the OF-DFT target.']} Hits are negated ('best possible' / 'not the EOS leader').
- **sensationalism:leader — PASS:** {'hits': ["manuscript_prb/sections/results.tex:49: For \\texttt{synth\\_nl\\_a}, the four-EOS mean absolute errors are $3.732\\%$ in $V_0$, $9.669\\%$ in $B_0$, and $568.767$~meV/atom in $E_0$. LKT gives $4.589\\%$, $5.289\\%$, and $699.631$~meV/atom: \\texttt{synth\\_nl\\_a} is better on mean $V_0$ and $E_0$ but worse on mean $B_0$. w1 has slightly better EOS volume and curvature means, $3.628\\%$ and $9.111\\%$, but larger all-eight energy error $1034.444$~meV/atom and larger mean wall time $20.35$~s versus $15.22$~s. w2 gives $6.529\\%$, $20.058\\%$, and $658.947$~meV/atom and is not the EOS leader among the three. No four-EOS aggregate is assigned to TF+vW/9, WT, MGP, or HC: their diamond-Si $V_0$ values are unbracketed, WT and TF+vW/9 also have $B'=20$ at the upper bound, and MGP has $V_0=1.8V_{\\max}$ at its upper bound. TF+vW/9 additionally fails bracketing for Al fcc. Earlier \\texttt{synth\\_a} receives no four-EOS aggregate because its diamond-Si RMS is $1.457248$~meV/atom, above the declared $1.0$~meV/atom adequacy threshold; w2's corresponding $0.181515$~meV/atom passes. LMGP has no complete four-EOS aggregate because one point failed in each of the Al-fcc and diamond-Si scans. Stored fit values for these models remain visible only as diagnostics and are not used to claim an EOS advantage."]} Hits are negated ('best possible' / 'not the EOS leader').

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
| 102 | PASS | provenance_hashes | hash_input_integrity:external_validation_blps/results_blps.json | external_validation_blps/results_blps.json |
| 103 | PASS | provenance_hashes | hash_input_integrity:reference_data_blps/manifest.json | reference_data_blps/manifest.json |
| 104 | PASS | provenance_hashes | hash_input_integrity:reference_data_blps/pseudopotentials/PROVENANCE.json | reference_data_blps/pseudopotentials/PROVENANCE.json |
| 105 | PASS | provenance_hashes | hash_input_integrity:round9_nonlocal_breakthrough/summary_r9.csv | round9_nonlocal_breakthrough/summary_r9.csv |
| 106 | PASS | provenance_hashes | hash_input_report:lkt | runs/verifier_v3_1_check/lkt_report.json |
| 107 | PASS | provenance_hashes | hash_input_report:synth_nl_a | runs/round9/synth_nl_a_report.json |
| 108 | PASS | provenance_hashes | hash_input_report:tf_vw9 | runs/verifier_v3_1_check/tf_vw9_report.json |
| 109 | PASS | provenance_hashes | hash_input_report:w1_coercive_q4_filteredconvex | runs/round9/w1_coercive_q4_filteredconvex_report.json |
| 110 | PASS | provenance_hashes | hash_input_report:w2_windowed_vw_reg | runs/round9/w2_windowed_vw_reg_report.json |
| 111 | PASS | provenance_hashes | hash_input_recpot:Al | pseudopotentials/recpot/al.lda.recpot |
| 112 | PASS | provenance_hashes | hash_input_recpot:Li | pseudopotentials/recpot/li.lda.recpot |
| 113 | PASS | provenance_hashes | hash_input_recpot:Mg | pseudopotentials/recpot/mg.lda.recpot |
| 114 | PASS | provenance_hashes | hash_input_recpot:Si | pseudopotentials/recpot/si.lda.recpot |
| 115 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig1_ueg_response.pdf | manuscript_prb/figs/fig1_ueg_response.pdf |
| 116 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig2_scf_metrics.pdf | manuscript_prb/figs/fig2_scf_metrics.pdf |
| 117 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig3_eos_curves.pdf | manuscript_prb/figs/fig3_eos_curves.pdf |
| 118 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/figs/fig4_accuracy_time.pdf | manuscript_prb/figs/fig4_accuracy_time.pdf |
| 119 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_axiom_exit.tex | manuscript_prb/tables/tab_axiom_exit.tex |
| 120 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_cross_metric.tex | manuscript_prb/tables/tab_cross_metric.tex |
| 121 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_eos.tex | manuscript_prb/tables/tab_eos.tex |
| 122 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_failures.tex | manuscript_prb/tables/tab_failures.tex |
| 123 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_gate0.tex | manuscript_prb/tables/tab_gate0.tex |
| 124 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_phase.tex | manuscript_prb/tables/tab_phase.tex |
| 125 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_provenance.tex | manuscript_prb/tables/tab_provenance.tex |
| 126 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_response.tex | manuscript_prb/tables/tab_response.tex |
| 127 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_scf_details.tex | manuscript_prb/tables/tab_scf_details.tex |
| 128 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_scf_summary.tex | manuscript_prb/tables/tab_scf_summary.tex |
| 129 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_static_summary.tex | manuscript_prb/tables/tab_static_summary.tex |
| 130 | PASS | provenance_hashes | hash_output_ledger:manuscript_prb/tables/tab_static_systems.tex | manuscript_prb/tables/tab_static_systems.tex |
| 131 | PASS | provenance_hashes | protected_tree:verifier | verifier |
| 132 | PASS | provenance_hashes | protected_tree:reference_data | reference_data |
| 133 | PASS | provenance_hashes | protected_tree:reference_data_lpp | reference_data_lpp |
| 134 | PASS | provenance_hashes | protected_candidate:lkt | verifier/controls/lkt.py |
| 135 | PASS | provenance_hashes | protected_candidate:synth_a | round8_solids_v3/candidates/synth_a.py |
| 136 | PASS | provenance_hashes | protected_candidate:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 137 | PASS | provenance_hashes | protected_candidate:tf_vw9 | verifier/controls/tf_vw9.py |
| 138 | PASS | provenance_hashes | protected_candidate:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 139 | PASS | provenance_hashes | protected_candidate:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 140 | PASS | numeric_aggregates | aggregate_scf:synth_nl_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.synth_nl_a.bulk_6 |
| 141 | PASS | numeric_aggregates | aggregate_scf:synth_nl_a/all_8 | external_validation_blps/results_blps.json:aggregates.scf.synth_nl_a.all_8 |
| 142 | PASS | numeric_aggregates | aggregate_scf:w2_windowed_vw_reg/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.w2_windowed_vw_reg.bulk_6 |
| 143 | PASS | numeric_aggregates | aggregate_scf:w2_windowed_vw_reg/all_8 | external_validation_blps/results_blps.json:aggregates.scf.w2_windowed_vw_reg.all_8 |
| 144 | PASS | numeric_aggregates | aggregate_scf:w1_coercive_q4_filteredconvex/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.w1_coercive_q4_filteredconvex.bulk_6 |
| 145 | PASS | numeric_aggregates | aggregate_scf:w1_coercive_q4_filteredconvex/all_8 | external_validation_blps/results_blps.json:aggregates.scf.w1_coercive_q4_filteredconvex.all_8 |
| 146 | PASS | numeric_aggregates | aggregate_scf:tf_vw9/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.tf_vw9.bulk_6 |
| 147 | PASS | numeric_aggregates | aggregate_scf:tf_vw9/all_8 | external_validation_blps/results_blps.json:aggregates.scf.tf_vw9.all_8 |
| 148 | PASS | numeric_aggregates | aggregate_scf:lkt/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.lkt.bulk_6 |
| 149 | PASS | numeric_aggregates | aggregate_scf:lkt/all_8 | external_validation_blps/results_blps.json:aggregates.scf.lkt.all_8 |
| 150 | PASS | numeric_aggregates | aggregate_scf:synth_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.synth_a.bulk_6 |
| 151 | PASS | numeric_aggregates | aggregate_scf:synth_a/all_8 | external_validation_blps/results_blps.json:aggregates.scf.synth_a.all_8 |
| 152 | PASS | numeric_aggregates | aggregate_scf:WT/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.WT.bulk_6 |
| 153 | PASS | numeric_aggregates | aggregate_scf:WT/all_8 | external_validation_blps/results_blps.json:aggregates.scf.WT.all_8 |
| 154 | PASS | numeric_aggregates | aggregate_scf:LMGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.LMGP.bulk_6 |
| 155 | PASS | numeric_aggregates | aggregate_scf:LMGP/all_8 | external_validation_blps/results_blps.json:aggregates.scf.LMGP.all_8 |
| 156 | PASS | numeric_aggregates | aggregate_scf:MGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.MGP.bulk_6 |
| 157 | PASS | numeric_aggregates | aggregate_scf:MGP/all_8 | external_validation_blps/results_blps.json:aggregates.scf.MGP.all_8 |
| 158 | PASS | numeric_aggregates | aggregate_scf:HC/bulk_6 | external_validation_blps/results_blps.json:aggregates.scf.HC.bulk_6 |
| 159 | PASS | numeric_aggregates | aggregate_scf:HC/all_8 | external_validation_blps/results_blps.json:aggregates.scf.HC.all_8 |
| 160 | PASS | numeric_aggregates | aggregate_static:synth_nl_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.synth_nl_a.bulk_6 |
| 161 | PASS | numeric_aggregates | aggregate_static:synth_nl_a/all_8 | external_validation_blps/results_blps.json:aggregates.static.synth_nl_a.all_8 |
| 162 | PASS | numeric_aggregates | aggregate_static:w2_windowed_vw_reg/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.w2_windowed_vw_reg.bulk_6 |
| 163 | PASS | numeric_aggregates | aggregate_static:w2_windowed_vw_reg/all_8 | external_validation_blps/results_blps.json:aggregates.static.w2_windowed_vw_reg.all_8 |
| 164 | PASS | numeric_aggregates | aggregate_static:w1_coercive_q4_filteredconvex/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.w1_coercive_q4_filteredconvex.bulk_6 |
| 165 | PASS | numeric_aggregates | aggregate_static:w1_coercive_q4_filteredconvex/all_8 | external_validation_blps/results_blps.json:aggregates.static.w1_coercive_q4_filteredconvex.all_8 |
| 166 | PASS | numeric_aggregates | aggregate_static:tf_vw9/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.tf_vw9.bulk_6 |
| 167 | PASS | numeric_aggregates | aggregate_static:tf_vw9/all_8 | external_validation_blps/results_blps.json:aggregates.static.tf_vw9.all_8 |
| 168 | PASS | numeric_aggregates | aggregate_static:lkt/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.lkt.bulk_6 |
| 169 | PASS | numeric_aggregates | aggregate_static:lkt/all_8 | external_validation_blps/results_blps.json:aggregates.static.lkt.all_8 |
| 170 | PASS | numeric_aggregates | aggregate_static:synth_a/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.synth_a.bulk_6 |
| 171 | PASS | numeric_aggregates | aggregate_static:synth_a/all_8 | external_validation_blps/results_blps.json:aggregates.static.synth_a.all_8 |
| 172 | PASS | numeric_aggregates | aggregate_static:WT/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.WT.bulk_6 |
| 173 | PASS | numeric_aggregates | aggregate_static:WT/all_8 | external_validation_blps/results_blps.json:aggregates.static.WT.all_8 |
| 174 | PASS | numeric_aggregates | aggregate_static:LMGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.LMGP.bulk_6 |
| 175 | PASS | numeric_aggregates | aggregate_static:LMGP/all_8 | external_validation_blps/results_blps.json:aggregates.static.LMGP.all_8 |
| 176 | PASS | numeric_aggregates | aggregate_static:MGP/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.MGP.bulk_6 |
| 177 | PASS | numeric_aggregates | aggregate_static:MGP/all_8 | external_validation_blps/results_blps.json:aggregates.static.MGP.all_8 |
| 178 | PASS | numeric_aggregates | aggregate_static:HC/bulk_6 | external_validation_blps/results_blps.json:aggregates.static.HC.bulk_6 |
| 179 | PASS | numeric_aggregates | aggregate_static:HC/all_8 | external_validation_blps/results_blps.json:aggregates.static.HC.all_8 |
| 180 | PASS | numeric_aggregates | eos_status:synth_nl_a/Al_fcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Al_fcc |
| 181 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Al_fcc | eos.synth_nl_a.Al_fcc.metrics |
| 182 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Al_fcc | eos.synth_nl_a.Al_fcc.fit_rms_Ha |
| 183 | PASS | numeric_aggregates | eos_status:synth_nl_a/Li_bcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Li_bcc |
| 184 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Li_bcc | eos.synth_nl_a.Li_bcc.metrics |
| 185 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Li_bcc | eos.synth_nl_a.Li_bcc.fit_rms_Ha |
| 186 | PASS | numeric_aggregates | eos_status:synth_nl_a/Mg_fcc | external_validation_blps/results_blps.json:eos.synth_nl_a.Mg_fcc |
| 187 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Mg_fcc | eos.synth_nl_a.Mg_fcc.metrics |
| 188 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Mg_fcc | eos.synth_nl_a.Mg_fcc.fit_rms_Ha |
| 189 | PASS | numeric_aggregates | eos_status:synth_nl_a/Si_diamond | external_validation_blps/results_blps.json:eos.synth_nl_a.Si_diamond |
| 190 | PASS | numeric_aggregates | eos_metrics:synth_nl_a/Si_diamond | eos.synth_nl_a.Si_diamond.metrics |
| 191 | PASS | equation_code | eos_fit_rms_runner:synth_nl_a/Si_diamond | eos.synth_nl_a.Si_diamond.fit_rms_Ha |
| 192 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Al_fcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Al_fcc |
| 193 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Al_fcc | eos.w2_windowed_vw_reg.Al_fcc.metrics |
| 194 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Al_fcc | eos.w2_windowed_vw_reg.Al_fcc.fit_rms_Ha |
| 195 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Li_bcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Li_bcc |
| 196 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Li_bcc | eos.w2_windowed_vw_reg.Li_bcc.metrics |
| 197 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Li_bcc | eos.w2_windowed_vw_reg.Li_bcc.fit_rms_Ha |
| 198 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Mg_fcc | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Mg_fcc |
| 199 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Mg_fcc | eos.w2_windowed_vw_reg.Mg_fcc.metrics |
| 200 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Mg_fcc | eos.w2_windowed_vw_reg.Mg_fcc.fit_rms_Ha |
| 201 | PASS | numeric_aggregates | eos_status:w2_windowed_vw_reg/Si_diamond | external_validation_blps/results_blps.json:eos.w2_windowed_vw_reg.Si_diamond |
| 202 | PASS | numeric_aggregates | eos_metrics:w2_windowed_vw_reg/Si_diamond | eos.w2_windowed_vw_reg.Si_diamond.metrics |
| 203 | PASS | equation_code | eos_fit_rms_runner:w2_windowed_vw_reg/Si_diamond | eos.w2_windowed_vw_reg.Si_diamond.fit_rms_Ha |
| 204 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Al_fcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Al_fcc |
| 205 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Al_fcc | eos.w1_coercive_q4_filteredconvex.Al_fcc.metrics |
| 206 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Al_fcc | eos.w1_coercive_q4_filteredconvex.Al_fcc.fit_rms_Ha |
| 207 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Li_bcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Li_bcc |
| 208 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Li_bcc | eos.w1_coercive_q4_filteredconvex.Li_bcc.metrics |
| 209 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Li_bcc | eos.w1_coercive_q4_filteredconvex.Li_bcc.fit_rms_Ha |
| 210 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Mg_fcc | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Mg_fcc |
| 211 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Mg_fcc | eos.w1_coercive_q4_filteredconvex.Mg_fcc.metrics |
| 212 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Mg_fcc | eos.w1_coercive_q4_filteredconvex.Mg_fcc.fit_rms_Ha |
| 213 | PASS | numeric_aggregates | eos_status:w1_coercive_q4_filteredconvex/Si_diamond | external_validation_blps/results_blps.json:eos.w1_coercive_q4_filteredconvex.Si_diamond |
| 214 | PASS | numeric_aggregates | eos_metrics:w1_coercive_q4_filteredconvex/Si_diamond | eos.w1_coercive_q4_filteredconvex.Si_diamond.metrics |
| 215 | PASS | equation_code | eos_fit_rms_runner:w1_coercive_q4_filteredconvex/Si_diamond | eos.w1_coercive_q4_filteredconvex.Si_diamond.fit_rms_Ha |
| 216 | PASS | numeric_aggregates | eos_status:tf_vw9/Al_fcc | external_validation_blps/results_blps.json:eos.tf_vw9.Al_fcc |
| 217 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Al_fcc | eos.tf_vw9.Al_fcc.metrics |
| 218 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Al_fcc | eos.tf_vw9.Al_fcc.fit_rms_Ha |
| 219 | PASS | numeric_aggregates | eos_status:tf_vw9/Li_bcc | external_validation_blps/results_blps.json:eos.tf_vw9.Li_bcc |
| 220 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Li_bcc | eos.tf_vw9.Li_bcc.metrics |
| 221 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Li_bcc | eos.tf_vw9.Li_bcc.fit_rms_Ha |
| 222 | PASS | numeric_aggregates | eos_status:tf_vw9/Mg_fcc | external_validation_blps/results_blps.json:eos.tf_vw9.Mg_fcc |
| 223 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Mg_fcc | eos.tf_vw9.Mg_fcc.metrics |
| 224 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Mg_fcc | eos.tf_vw9.Mg_fcc.fit_rms_Ha |
| 225 | PASS | numeric_aggregates | eos_status:tf_vw9/Si_diamond | external_validation_blps/results_blps.json:eos.tf_vw9.Si_diamond |
| 226 | PASS | numeric_aggregates | eos_metrics:tf_vw9/Si_diamond | eos.tf_vw9.Si_diamond.metrics |
| 227 | PASS | equation_code | eos_fit_rms_runner:tf_vw9/Si_diamond | eos.tf_vw9.Si_diamond.fit_rms_Ha |
| 228 | PASS | numeric_aggregates | eos_status:lkt/Al_fcc | external_validation_blps/results_blps.json:eos.lkt.Al_fcc |
| 229 | PASS | numeric_aggregates | eos_metrics:lkt/Al_fcc | eos.lkt.Al_fcc.metrics |
| 230 | PASS | equation_code | eos_fit_rms_runner:lkt/Al_fcc | eos.lkt.Al_fcc.fit_rms_Ha |
| 231 | PASS | numeric_aggregates | eos_status:lkt/Li_bcc | external_validation_blps/results_blps.json:eos.lkt.Li_bcc |
| 232 | PASS | numeric_aggregates | eos_metrics:lkt/Li_bcc | eos.lkt.Li_bcc.metrics |
| 233 | PASS | equation_code | eos_fit_rms_runner:lkt/Li_bcc | eos.lkt.Li_bcc.fit_rms_Ha |
| 234 | PASS | numeric_aggregates | eos_status:lkt/Mg_fcc | external_validation_blps/results_blps.json:eos.lkt.Mg_fcc |
| 235 | PASS | numeric_aggregates | eos_metrics:lkt/Mg_fcc | eos.lkt.Mg_fcc.metrics |
| 236 | PASS | equation_code | eos_fit_rms_runner:lkt/Mg_fcc | eos.lkt.Mg_fcc.fit_rms_Ha |
| 237 | PASS | numeric_aggregates | eos_status:lkt/Si_diamond | external_validation_blps/results_blps.json:eos.lkt.Si_diamond |
| 238 | PASS | numeric_aggregates | eos_metrics:lkt/Si_diamond | eos.lkt.Si_diamond.metrics |
| 239 | PASS | equation_code | eos_fit_rms_runner:lkt/Si_diamond | eos.lkt.Si_diamond.fit_rms_Ha |
| 240 | PASS | numeric_aggregates | eos_status:synth_a/Al_fcc | external_validation_blps/results_blps.json:eos.synth_a.Al_fcc |
| 241 | PASS | numeric_aggregates | eos_metrics:synth_a/Al_fcc | eos.synth_a.Al_fcc.metrics |
| 242 | PASS | equation_code | eos_fit_rms_runner:synth_a/Al_fcc | eos.synth_a.Al_fcc.fit_rms_Ha |
| 243 | PASS | numeric_aggregates | eos_status:synth_a/Li_bcc | external_validation_blps/results_blps.json:eos.synth_a.Li_bcc |
| 244 | PASS | numeric_aggregates | eos_metrics:synth_a/Li_bcc | eos.synth_a.Li_bcc.metrics |
| 245 | PASS | equation_code | eos_fit_rms_runner:synth_a/Li_bcc | eos.synth_a.Li_bcc.fit_rms_Ha |
| 246 | PASS | numeric_aggregates | eos_status:synth_a/Mg_fcc | external_validation_blps/results_blps.json:eos.synth_a.Mg_fcc |
| 247 | PASS | numeric_aggregates | eos_metrics:synth_a/Mg_fcc | eos.synth_a.Mg_fcc.metrics |
| 248 | PASS | equation_code | eos_fit_rms_runner:synth_a/Mg_fcc | eos.synth_a.Mg_fcc.fit_rms_Ha |
| 249 | PASS | numeric_aggregates | eos_status:synth_a/Si_diamond | external_validation_blps/results_blps.json:eos.synth_a.Si_diamond |
| 250 | PASS | numeric_aggregates | eos_metrics:synth_a/Si_diamond | eos.synth_a.Si_diamond.metrics |
| 251 | PASS | equation_code | eos_fit_rms_runner:synth_a/Si_diamond | eos.synth_a.Si_diamond.fit_rms_Ha |
| 252 | PASS | numeric_aggregates | eos_status:WT/Al_fcc | external_validation_blps/results_blps.json:eos.WT.Al_fcc |
| 253 | PASS | numeric_aggregates | eos_metrics:WT/Al_fcc | eos.WT.Al_fcc.metrics |
| 254 | PASS | equation_code | eos_fit_rms_runner:WT/Al_fcc | eos.WT.Al_fcc.fit_rms_Ha |
| 255 | PASS | numeric_aggregates | eos_status:WT/Li_bcc | external_validation_blps/results_blps.json:eos.WT.Li_bcc |
| 256 | PASS | numeric_aggregates | eos_metrics:WT/Li_bcc | eos.WT.Li_bcc.metrics |
| 257 | PASS | equation_code | eos_fit_rms_runner:WT/Li_bcc | eos.WT.Li_bcc.fit_rms_Ha |
| 258 | PASS | numeric_aggregates | eos_status:WT/Mg_fcc | external_validation_blps/results_blps.json:eos.WT.Mg_fcc |
| 259 | PASS | numeric_aggregates | eos_metrics:WT/Mg_fcc | eos.WT.Mg_fcc.metrics |
| 260 | PASS | equation_code | eos_fit_rms_runner:WT/Mg_fcc | eos.WT.Mg_fcc.fit_rms_Ha |
| 261 | PASS | numeric_aggregates | eos_status:WT/Si_diamond | external_validation_blps/results_blps.json:eos.WT.Si_diamond |
| 262 | PASS | numeric_aggregates | eos_metrics:WT/Si_diamond | eos.WT.Si_diamond.metrics |
| 263 | PASS | equation_code | eos_fit_rms_runner:WT/Si_diamond | eos.WT.Si_diamond.fit_rms_Ha |
| 264 | PASS | numeric_aggregates | eos_status:LMGP/Al_fcc | external_validation_blps/results_blps.json:eos.LMGP.Al_fcc |
| 265 | PASS | numeric_aggregates | eos_invalid_metrics:LMGP/Al_fcc | eos.LMGP.Al_fcc.metrics |
| 266 | PASS | numeric_aggregates | eos_status:LMGP/Li_bcc | external_validation_blps/results_blps.json:eos.LMGP.Li_bcc |
| 267 | PASS | numeric_aggregates | eos_metrics:LMGP/Li_bcc | eos.LMGP.Li_bcc.metrics |
| 268 | PASS | equation_code | eos_fit_rms_runner:LMGP/Li_bcc | eos.LMGP.Li_bcc.fit_rms_Ha |
| 269 | PASS | numeric_aggregates | eos_status:LMGP/Mg_fcc | external_validation_blps/results_blps.json:eos.LMGP.Mg_fcc |
| 270 | PASS | numeric_aggregates | eos_metrics:LMGP/Mg_fcc | eos.LMGP.Mg_fcc.metrics |
| 271 | PASS | equation_code | eos_fit_rms_runner:LMGP/Mg_fcc | eos.LMGP.Mg_fcc.fit_rms_Ha |
| 272 | PASS | numeric_aggregates | eos_status:LMGP/Si_diamond | external_validation_blps/results_blps.json:eos.LMGP.Si_diamond |
| 273 | PASS | numeric_aggregates | eos_invalid_metrics:LMGP/Si_diamond | eos.LMGP.Si_diamond.metrics |
| 274 | PASS | numeric_aggregates | eos_status:MGP/Al_fcc | external_validation_blps/results_blps.json:eos.MGP.Al_fcc |
| 275 | PASS | numeric_aggregates | eos_metrics:MGP/Al_fcc | eos.MGP.Al_fcc.metrics |
| 276 | PASS | equation_code | eos_fit_rms_runner:MGP/Al_fcc | eos.MGP.Al_fcc.fit_rms_Ha |
| 277 | PASS | numeric_aggregates | eos_status:MGP/Li_bcc | external_validation_blps/results_blps.json:eos.MGP.Li_bcc |
| 278 | PASS | numeric_aggregates | eos_metrics:MGP/Li_bcc | eos.MGP.Li_bcc.metrics |
| 279 | PASS | equation_code | eos_fit_rms_runner:MGP/Li_bcc | eos.MGP.Li_bcc.fit_rms_Ha |
| 280 | PASS | numeric_aggregates | eos_status:MGP/Mg_fcc | external_validation_blps/results_blps.json:eos.MGP.Mg_fcc |
| 281 | PASS | numeric_aggregates | eos_metrics:MGP/Mg_fcc | eos.MGP.Mg_fcc.metrics |
| 282 | PASS | equation_code | eos_fit_rms_runner:MGP/Mg_fcc | eos.MGP.Mg_fcc.fit_rms_Ha |
| 283 | PASS | numeric_aggregates | eos_status:MGP/Si_diamond | external_validation_blps/results_blps.json:eos.MGP.Si_diamond |
| 284 | PASS | numeric_aggregates | eos_metrics:MGP/Si_diamond | eos.MGP.Si_diamond.metrics |
| 285 | PASS | equation_code | eos_fit_rms_runner:MGP/Si_diamond | eos.MGP.Si_diamond.fit_rms_Ha |
| 286 | PASS | numeric_aggregates | eos_status:HC/Al_fcc | external_validation_blps/results_blps.json:eos.HC.Al_fcc |
| 287 | PASS | numeric_aggregates | eos_metrics:HC/Al_fcc | eos.HC.Al_fcc.metrics |
| 288 | PASS | equation_code | eos_fit_rms_runner:HC/Al_fcc | eos.HC.Al_fcc.fit_rms_Ha |
| 289 | PASS | numeric_aggregates | eos_status:HC/Li_bcc | external_validation_blps/results_blps.json:eos.HC.Li_bcc |
| 290 | PASS | numeric_aggregates | eos_metrics:HC/Li_bcc | eos.HC.Li_bcc.metrics |
| 291 | PASS | equation_code | eos_fit_rms_runner:HC/Li_bcc | eos.HC.Li_bcc.fit_rms_Ha |
| 292 | PASS | numeric_aggregates | eos_status:HC/Mg_fcc | external_validation_blps/results_blps.json:eos.HC.Mg_fcc |
| 293 | PASS | numeric_aggregates | eos_metrics:HC/Mg_fcc | eos.HC.Mg_fcc.metrics |
| 294 | PASS | equation_code | eos_fit_rms_runner:HC/Mg_fcc | eos.HC.Mg_fcc.fit_rms_Ha |
| 295 | PASS | numeric_aggregates | eos_status:HC/Si_diamond | external_validation_blps/results_blps.json:eos.HC.Si_diamond |
| 296 | PASS | numeric_aggregates | eos_metrics:HC/Si_diamond | eos.HC.Si_diamond.metrics |
| 297 | PASS | equation_code | eos_fit_rms_runner:HC/Si_diamond | eos.HC.Si_diamond.fit_rms_Ha |
| 298 | PASS | numeric_aggregates | phase_reference_values | phase_ordering.reference |
| 299 | PASS | numeric_aggregates | phase:synth_nl_a/Al_bcc_minus_fcc | phase_ordering.functionals.synth_nl_a.Al_bcc_minus_fcc |
| 300 | PASS | numeric_aggregates | phase:synth_nl_a/Si_betaSn_minus_diamond | phase_ordering.functionals.synth_nl_a.Si_betaSn_minus_diamond |
| 301 | PASS | numeric_aggregates | phase:w2_windowed_vw_reg/Al_bcc_minus_fcc | phase_ordering.functionals.w2_windowed_vw_reg.Al_bcc_minus_fcc |
| 302 | PASS | numeric_aggregates | phase:w2_windowed_vw_reg/Si_betaSn_minus_diamond | phase_ordering.functionals.w2_windowed_vw_reg.Si_betaSn_minus_diamond |
| 303 | PASS | numeric_aggregates | phase:w1_coercive_q4_filteredconvex/Al_bcc_minus_fcc | phase_ordering.functionals.w1_coercive_q4_filteredconvex.Al_bcc_minus_fcc |
| 304 | PASS | numeric_aggregates | phase:w1_coercive_q4_filteredconvex/Si_betaSn_minus_diamond | phase_ordering.functionals.w1_coercive_q4_filteredconvex.Si_betaSn_minus_diamond |
| 305 | PASS | numeric_aggregates | phase:tf_vw9/Al_bcc_minus_fcc | phase_ordering.functionals.tf_vw9.Al_bcc_minus_fcc |
| 306 | PASS | numeric_aggregates | phase:tf_vw9/Si_betaSn_minus_diamond | phase_ordering.functionals.tf_vw9.Si_betaSn_minus_diamond |
| 307 | PASS | numeric_aggregates | phase:lkt/Al_bcc_minus_fcc | phase_ordering.functionals.lkt.Al_bcc_minus_fcc |
| 308 | PASS | numeric_aggregates | phase:lkt/Si_betaSn_minus_diamond | phase_ordering.functionals.lkt.Si_betaSn_minus_diamond |
| 309 | PASS | numeric_aggregates | phase:synth_a/Al_bcc_minus_fcc | phase_ordering.functionals.synth_a.Al_bcc_minus_fcc |
| 310 | PASS | numeric_aggregates | phase:synth_a/Si_betaSn_minus_diamond | phase_ordering.functionals.synth_a.Si_betaSn_minus_diamond |
| 311 | PASS | numeric_aggregates | phase:WT/Al_bcc_minus_fcc | phase_ordering.functionals.WT.Al_bcc_minus_fcc |
| 312 | PASS | numeric_aggregates | phase:WT/Si_betaSn_minus_diamond | phase_ordering.functionals.WT.Si_betaSn_minus_diamond |
| 313 | PASS | numeric_aggregates | phase:LMGP/Al_bcc_minus_fcc | phase_ordering.functionals.LMGP.Al_bcc_minus_fcc |
| 314 | PASS | numeric_aggregates | phase:LMGP/Si_betaSn_minus_diamond | phase_ordering.functionals.LMGP.Si_betaSn_minus_diamond |
| 315 | PASS | numeric_aggregates | phase:MGP/Al_bcc_minus_fcc | phase_ordering.functionals.MGP.Al_bcc_minus_fcc |
| 316 | PASS | numeric_aggregates | phase:MGP/Si_betaSn_minus_diamond | phase_ordering.functionals.MGP.Si_betaSn_minus_diamond |
| 317 | PASS | numeric_aggregates | phase:HC/Al_bcc_minus_fcc | phase_ordering.functionals.HC.Al_bcc_minus_fcc |
| 318 | PASS | numeric_aggregates | phase:HC/Si_betaSn_minus_diamond | phase_ordering.functionals.HC.Si_betaSn_minus_diamond |
| 319 | PASS | numeric_prose | prose_abstract | manuscript_prb/main.tex:59 |
| 320 | PASS | numeric_prose | prose_conclusions | manuscript_prb/sections/conclusions.tex:5 |
| 321 | PASS | numeric_prose | prose_conclusions_bound | manuscript_prb/sections/conclusions.tex:3 |
| 322 | PASS | numeric_prose | prose_repro_build | manuscript_prb/sections/appendix_repro.tex:2 |
| 323 | PASS | numeric_prose | prose_repro_render | manuscript_prb/sections/appendix_repro.tex:11 |
| 324 | PASS | numeric_prose | prose_repro_certificates | manuscript_prb/sections/appendix_repro.tex:14 |
| 325 | PASS | numeric_prose | prose_repro_gate0 | manuscript_prb/sections/appendix_repro.tex:16 |
| 326 | PASS | numeric_prose | prose_solver_appendix | manuscript_prb/sections/appendix_repro.tex:19 |
| 327 | PASS | numeric_prose | prose_protocol_harness | manuscript_prb/sections/protocol.tex:2 |
| 328 | PASS | numeric_prose | prose_protocol_internal_reference | manuscript_prb/sections/protocol.tex:4 |
| 329 | PASS | numeric_prose | protocol_internal_phase_sign | sections/protocol.tex:4 and runs/round9/synth_nl_a_report.json |
| 330 | PASS | numeric_prose | prose_protocol_commits | manuscript_prb/sections/protocol.tex:7 |
| 331 | PASS | numeric_prose | prose_protocol_conversion | manuscript_prb/sections/protocol.tex:10 |
| 332 | PASS | numeric_prose | prose_protocol_v0 | manuscript_prb/sections/protocol.tex:13 |
| 333 | PASS | numeric_prose | prose_protocol_counts | manuscript_prb/sections/protocol.tex:13 |
| 334 | PASS | numeric_prose | prose_protocol_grids | manuscript_prb/sections/protocol.tex:24 |
| 335 | PASS | numeric_prose | prose_protocol_optimizer | manuscript_prb/sections/protocol.tex:27 |
| 336 | PASS | numeric_prose | prose_protocol_builtins | manuscript_prb/sections/protocol.tex:31 |
| 337 | PASS | numeric_prose | prose_protocol_limits | manuscript_prb/sections/protocol.tex:39 |
| 338 | PASS | numeric_prose | prose_protocol_eos_points | manuscript_prb/sections/protocol.tex:42 |
| 339 | PASS | numeric_prose | prose_response_caption | manuscript_prb/sections/results.tex:5 |
| 340 | PASS | numeric_prose | prose_response_metrics | manuscript_prb/sections/results.tex:11 |
| 341 | PASS | numeric_prose | prose_static_results | manuscript_prb/sections/results.tex:16 |
| 342 | PASS | numeric_prose | prose_scf_caption | manuscript_prb/sections/results.tex:22 |
| 343 | PASS | numeric_prose | prose_scf_results | manuscript_prb/sections/results.tex:27 |
| 344 | PASS | numeric_prose | prose_tradeoffs | manuscript_prb/sections/results.tex:29 |
| 345 | PASS | numeric_prose | prose_builtin_results | manuscript_prb/sections/results.tex:31 |
| 346 | PASS | numeric_prose | prose_eos_caption | manuscript_prb/sections/results.tex:41 |
| 347 | PASS | numeric_prose | prose_phase_results | manuscript_prb/sections/results.tex:47 |
| 348 | PASS | numeric_prose | prose_eos_means | manuscript_prb/sections/results.tex:49 |
| 349 | PASS | numeric_prose | prose_time_caption | manuscript_prb/sections/results.tex:57 |
| 350 | PASS | numeric_prose | prose_time_results | manuscript_prb/sections/results.tex:61 |
| 351 | PASS | numeric_prose | prose_limitations_response | manuscript_prb/sections/limitations.tex:6 |
| 352 | PASS | numeric_prose | prose_limitations_al | manuscript_prb/sections/limitations.tex:10 |
| 353 | PASS | numeric_prose | prose_limitations_phase | manuscript_prb/sections/limitations.tex:11 |
| 354 | PASS | numeric_prose | prose_limitations_bulk | manuscript_prb/sections/limitations.tex:12 |
| 355 | PASS | numeric_prose | prose_limitations_cost | manuscript_prb/sections/limitations.tex:14 |
| 356 | PASS | numeric_prose | prose_limitations_solver | manuscript_prb/sections/limitations.tex:15 |
| 357 | PASS | numeric_prose | prose_limitations_reference | manuscript_prb/sections/limitations.tex:16 |
| 358 | PASS | numeric_prose | prose_limitations_clusters | manuscript_prb/sections/limitations.tex:18 |
| 359 | PASS | numeric_prose | prose_construction_min_tp | manuscript_prb/sections/constructions.tex:168 |
| 360 | PASS | numeric_prose | prose_construction_solver | manuscript_prb/sections/constructions.tex:175 |
| 361 | PASS | numeric_prose | prose_helmholtz_example | manuscript_prb/sections/obstructions.tex:232 |
| 362 | PASS | numeric_prose | prose_envelope_values | manuscript_prb/sections/obstructions.tex:251 |
| 363 | PASS | archived_verification | prose_vsp_quarantine | manuscript_prb/sections/obstructions.tex |
| 364 | PASS | numeric_prose | prose_round6_diagnostic | manuscript_prb/sections/obstructions.tex:269 |
| 365 | PASS | numeric_prose | prose_packet_R | manuscript_prb/sections/obstructions.tex:40 |
| 366 | PASS | numeric_prose | prose_packet_H | manuscript_prb/sections/obstructions.tex:100 |
| 367 | PASS | numeric_prose | prose_quartic_family | manuscript_prb/sections/obstructions.tex:173 |
| 368 | PASS | numeric_prose | prose_gea4_value | manuscript_prb/sections/obstructions.tex:190 |
| 369 | PASS | equation_code | symbolic_lindhard_series | sections/introduction.tex:19-26 |
| 370 | PASS | equation_code | symbolic_two_pole_response | sections/constructions.tex:11-53 |
| 371 | PASS | equation_code | symbolic_gea4_gqq | sections/obstructions.tex:175-178 |
| 372 | PASS | equation_code | symbolic_singlet_floor | sections/constructions.tex:18-34 and all three frozen floor implementations |
| 373 | PASS | equation_code | symbolic_w2_bound | sections/constructions.tex:72-106 |
| 374 | PASS | equation_code | symbolic_w2_flux_extrema | sections/constructions.tex:108-116 and appendix_adjoints.tex:55-62 |
| 375 | PASS | equation_code | symbolic_switch_cap | sections/constructions.tex:120-144 and appendix_adjoints.tex:73-93 |
| 376 | PASS | equation_code | symbolic_synth_a_reduced_gradient | round8_solids_v3/candidates/synth_a.py:58-69,136-180 |
| 377 | PASS | equation_code | symbolic_helmholtz_sign | sections/obstructions.tex:207-216 |
| 378 | PASS | equation_code | symbolic_fixed_kernel_degree | sections/obstructions.tex:31-37 |
| 379 | PASS | equation_code | code_common_constants:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 380 | PASS | equation_code | code_common_constants:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 381 | PASS | equation_code | code_common_constants:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 382 | PASS | equation_code | code_w2_regulator | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 383 | PASS | equation_code | code_w2_poles | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 384 | PASS | equation_code | code_floor_sech:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 385 | PASS | equation_code | code_floor_sech:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 386 | PASS | equation_code | code_synth_window_adjoint | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 387 | PASS | equation_code | code_synth_a_chain_rule | round8_solids_v3/candidates/synth_a.py |
| 388 | PASS | equation_code | code_solve_count:w2_windowed_vw_reg | round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py |
| 389 | PASS | equation_code | code_solve_count:w1_coercive_q4_filteredconvex | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py |
| 390 | PASS | equation_code | code_solve_count:synth_nl_a | round9_nonlocal_breakthrough/candidates/synth_nl_a.py |
| 391 | PASS | equation_code | equation_bm_runner_internal_match | external_validation_blps/run_blps_validation.py:639-642 and verifier/lpp_common.py:467-472 |
| 392 | PASS | numeric_units | unit_hartree_to_mev_consistency | build_tables_and_figs.py:639,641; external_validation_blps/run_blps_validation.py:50; verifier/lpp_common.py:28-29; reference_data_blps/manifest.json:dftpy_constants |
| 393 | PASS | equation_code | equation_bm_manuscript_vs_executed | sections/protocol.tex:36-40; build_tables_and_figs.py:607-608,641; external_validation_blps/run_blps_validation.py:639-642; verifier/lpp_common.py:467-472 |
| 394 | PASS | provenance_hashes | provenance_caption_overclaim | build_tables_and_figs.py:159-176,475-480 and tables/tab_provenance.tex:4 |
| 395 | PASS | equation_code | figure_response_curve_vs_machine_reports | build_tables_and_figs.py:526-531,548; sections/results.tex:5; runs/round9/synth_nl_a_report.json |
| 396 | PASS | equation_code | equation_undisclosed_numerical_caps | round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py:94,164-172; round9_nonlocal_breakthrough/candidates/synth_nl_a.py:101,191-199; round8_solids_v3/candidates/synth_a.py:76; sections/appendix_adjoints.tex:93; sections/constructions.tex:36-44 |
| 397 | PASS | numeric_aggregates | figure4_lmgp_nonconverged_average | build_tables_and_figs.py:656-680; sections/results.tex:57; figs/fig4_accuracy_time.pdf |
| 398 | PASS | anti_sensationalism | prose_w2_si2_only_comparison | sections/results.tex:29 |
| 399 | PASS | bibliography | bibliography_citation_keys | main.tex + sections + refs.bib |
| 400 | PASS | bibliography | bibliography_entry:HuangCarterHC2010 | refs.bib:HuangCarterHC2010 |
| 401 | PASS | bibliography | bibliography_entry:MiReview2023 | refs.bib:MiReview2023 |
| 402 | PASS | bibliography | bibliography_entry:LevyOuYang1988 | refs.bib:LevyOuYang1988 |
| 403 | PASS | bibliography | bibliography_entry:Lieb1983 | refs.bib:Lieb1983 |
| 404 | PASS | bibliography | bibliography_entry:KraislerSchild2020 | refs.bib:KraislerSchild2020 |
| 405 | PASS | bibliography | bibliography_entry:Kvaal2014 | refs.bib:Kvaal2014 |
| 406 | PASS | bibliography | bibliography_entry:WangTeter1992 | refs.bib:WangTeter1992 |
| 407 | PASS | bibliography | bibliography_entry:BlancCances2005 | refs.bib:BlancCances2005 |
| 408 | PASS | bibliography | bibliography_entry:Karasiev2009 | refs.bib:Karasiev2009 |
| 409 | PASS | bibliography | bibliography_entry:KarasievTrickey2015 | refs.bib:KarasievTrickey2015 |
| 410 | PASS | bibliography | bibliography_entry:LuoLKT2018 | refs.bib:LuoLKT2018 |
| 411 | PASS | bibliography | bibliography_entry:PerdewConstantin2007 | refs.bib:PerdewConstantin2007 |
| 412 | PASS | bibliography | bibliography_entry:Laricchia2014 | refs.bib:Laricchia2014 |
| 413 | PASS | bibliography | bibliography_entry:ConstantinDSLP2025 | refs.bib:ConstantinDSLP2025 |
| 414 | PASS | bibliography | bibliography_entry:Sarcinella2021 | refs.bib:Sarcinella2021 |
| 415 | PASS | bibliography | bibliography_entry:Sarcinella2023 | refs.bib:Sarcinella2023 |
| 416 | PASS | bibliography | bibliography_entry:Fabiano2022 | refs.bib:Fabiano2022 |
| 417 | PASS | bibliography | bibliography_entry:MiMGP2018 | refs.bib:MiMGP2018 |
| 418 | PASS | bibliography | bibliography_entry:MiLMGP2019 | refs.bib:MiLMGP2019 |
| 419 | PASS | bibliography | bibliography_entry:HuangCarterBLPS2008 | refs.bib:HuangCarterBLPS2008 |
| 420 | PASS | bibliography | bibliography_entry:ZhouWangCarter2004 | refs.bib:ZhouWangCarter2004 |
| 421 | PASS | bibliography | bibliography_dftpy_version_commit | refs.bib:DFTpy220 |
| 422 | PASS | bibliography | bibliography_blps_commit_license | refs.bib:BLPSLibrary |
| 423 | PASS | bibliography | bibliography_dftpy_author_unverified | refs.bib:DFTpy220:146 |
| 424 | PASS | attribution_scope | attribution_gga_background_scope | sections/obstructions.tex:19-29 |
| 425 | PASS | attribution_scope | attribution_kernel_c corollary_scope | sections/obstructions.tex:31-37 |
| 426 | PASS | anti_sensationalism | sensationalism:breakthrough | manuscript_prb/main.tex + sections + tables |
| 427 | PASS | anti_sensationalism | sensationalism:revolutionary | manuscript_prb/main.tex + sections + tables |
| 428 | PASS | anti_sensationalism | sensationalism:groundbreaking | manuscript_prb/main.tex + sections + tables |
| 429 | PASS | anti_sensationalism | sensationalism:unprecedented | manuscript_prb/main.tex + sections + tables |
| 430 | PASS | anti_sensationalism | sensationalism:dramatically | manuscript_prb/main.tex + sections + tables |
| 431 | PASS | anti_sensationalism | sensationalism:crushes | manuscript_prb/main.tex + sections + tables |
| 432 | PASS | anti_sensationalism | sensationalism:solves | manuscript_prb/main.tex + sections + tables |
| 433 | PASS | anti_sensationalism | sensationalism:superior across | manuscript_prb/main.tex + sections + tables |
| 434 | PASS | anti_sensationalism | sensationalism:universal | manuscript_prb/main.tex + sections + tables |
| 435 | PASS | anti_sensationalism | sensationalism:gold standard | manuscript_prb/main.tex + sections + tables |
| 436 | PASS | anti_sensationalism | sensationalism:exact solution | manuscript_prb/main.tex + sections + tables |
| 437 | PASS | anti_sensationalism | sensationalism:novel | manuscript_prb/main.tex + sections + tables |
| 438 | PASS | anti_sensationalism | sensationalism:stronger | manuscript_prb/main.tex + sections + tables |
| 439 | PASS | anti_sensationalism | sensationalism:best | manuscript_prb/main.tex + sections + tables |
| 440 | PASS | anti_sensationalism | sensationalism:leader | manuscript_prb/main.tex + sections + tables |
| 441 | PASS | anti_sensationalism | superiority_scope:prose_builtin_results | manuscript_prb/sections/results.tex:Bulk-only WT and default HC set stronger |
| 442 | PASS | anti_sensationalism | superiority_scope:prose_eos_means | manuscript_prb/sections/results.tex:w1 has slightly better EOS volume |
| 443 | PASS | anti_sensationalism | superiority_scope:prose_eos_means | manuscript_prb/sections/results.tex:synth\_nl\_a is better on mean |
| 444 | PASS | build_reproducibility | build_regeneration_exit | manuscript_prb/build_tables_and_figs.py |
| 445 | PASS | build_reproducibility | build_tables_inventory | /workspace/nucleus/work/projects/p-c81752497e19498ca2c83c8c9e58eecd/repo/manuscript_prb/tables |
| 446 | PASS | build_reproducibility | build_tables_tab_axiom_exit.tex_byte_identical | manuscript_prb/tables/tab_axiom_exit.tex |
| 447 | PASS | build_reproducibility | build_tables_tab_cross_metric.tex_byte_identical | manuscript_prb/tables/tab_cross_metric.tex |
| 448 | PASS | build_reproducibility | build_tables_tab_eos.tex_byte_identical | manuscript_prb/tables/tab_eos.tex |
| 449 | PASS | build_reproducibility | build_tables_tab_failures.tex_byte_identical | manuscript_prb/tables/tab_failures.tex |
| 450 | PASS | build_reproducibility | build_tables_tab_gate0.tex_byte_identical | manuscript_prb/tables/tab_gate0.tex |
| 451 | PASS | build_reproducibility | build_tables_tab_phase.tex_byte_identical | manuscript_prb/tables/tab_phase.tex |
| 452 | PASS | build_reproducibility | build_tables_tab_provenance.tex_byte_identical | manuscript_prb/tables/tab_provenance.tex |
| 453 | PASS | build_reproducibility | build_tables_tab_response.tex_byte_identical | manuscript_prb/tables/tab_response.tex |
| 454 | PASS | build_reproducibility | build_tables_tab_scf_details.tex_byte_identical | manuscript_prb/tables/tab_scf_details.tex |
| 455 | PASS | build_reproducibility | build_tables_tab_scf_summary.tex_byte_identical | manuscript_prb/tables/tab_scf_summary.tex |
| 456 | PASS | build_reproducibility | build_tables_tab_static_summary.tex_byte_identical | manuscript_prb/tables/tab_static_summary.tex |
| 457 | PASS | build_reproducibility | build_tables_tab_static_systems.tex_byte_identical | manuscript_prb/tables/tab_static_systems.tex |
| 458 | PASS | build_reproducibility | build_figures_inventory | /workspace/nucleus/work/projects/p-c81752497e19498ca2c83c8c9e58eecd/repo/manuscript_prb/figures |
| 459 | PASS | build_layout | tex_fresh_build_exit | isolated copy of manuscript_prb |
| 460 | PASS | build_layout | tex_fresh_main_log:errors | .scratch/manuscript_tex_wfms7q0x/main.log |
| 461 | PASS | build_layout | tex_fresh_main_log:undefined | .scratch/manuscript_tex_wfms7q0x/main.log |
| 462 | PASS | build_layout | tex_fresh_main_log:overfull_hbox_gt10 | .scratch/manuscript_tex_wfms7q0x/main.log |
| 463 | PASS | build_layout | tex_figure_present:fig1_ueg_response.pdf | sections/results.tex and figs/fig1_ueg_response.pdf |
| 464 | PASS | build_layout | tex_figure_present:fig2_scf_metrics.pdf | sections/results.tex and figs/fig2_scf_metrics.pdf |
| 465 | PASS | build_layout | tex_figure_present:fig3_eos_curves.pdf | sections/results.tex and figs/fig3_eos_curves.pdf |
| 466 | PASS | build_layout | tex_figure_present:fig4_accuracy_time.pdf | sections/results.tex and figs/fig4_accuracy_time.pdf |
| 467 | PASS | build_layout | tex_fresh_pdf_pages | isolated main.pdf |
| 468 | PASS | build_layout | tex_fresh_pdf_no_unresolved | isolated main.pdf |
| 469 | PASS | build_layout | tex_shipped_pdf_text_matches_fresh | manuscript_prb/main.pdf |
| 470 | PASS | build_layout | tex_existing_main_log:errors | manuscript_prb/main.log |
| 471 | PASS | build_layout | tex_existing_main_log:undefined | manuscript_prb/main.log |
| 472 | PASS | build_layout | tex_existing_main_log:overfull_hbox_gt10 | manuscript_prb/main.log |
| 473 | PASS | build_bibliography | tex_existing_blg_no_other_warnings | manuscript_prb/main.blg |
| 474 | PASS | archived_verification | certificate:round3_symbolic | round3_size_consistent_3d/m8_verify_obstructions.py |
| 475 | PASS | archived_verification | certificate:round5_packet | round5_closing/verify_theorem_r5.py |
| 476 | PASS | archived_verification | certificate:round3_counterexamples | round3_size_consistent_3d/m8_counterexamples.py |
| 477 | PASS | archived_verification | certificate:round4_danskin_record | round4_targeted_3d/worker2_danskin/m2_verification.json |
| 478 | PASS | archived_verification | certificate:round5_packet_record | round5_closing/worker2_theorem/VERIFICATION_R5.json |
| 479 | PASS | archived_verification | certificate:round5_vsp_record | round5_closing/worker1_vsp/vsp_verification.json |
| 480 | PASS | archived_verification | certificate:round6_report_values | round6_constructive_3d/REPORT_R6.md |
| 481 | PASS | archived_verification | certificate:fresh_round4_danskin | fresh scratch rerun of round4_targeted_3d/worker2_danskin/m2_verify_danskin.py |
| 482 | PASS | archived_verification | certificate:fresh_round5_vsp | manuscript_prb/sections/appendix_repro.tex:14; round5_closing/worker1_vsp/verify_vsp_r5.py:419-420,467-468 (fresh scratch rerun) |
| 483 | PASS | archived_verification | certificate:round9_appendix_bounds | round9_nonlocal_breakthrough/summary_r9.csv |
| 484 | PASS | archived_verification | certificate:round9_gate3_slots | runs/round9/gate3_budget.json + summary_r9.csv |
| 485 | PASS | inventory | source_snapshot_stable | manuscript sources and frozen inputs |

## Build and scope notes

- Fresh TeX diagnostics and all raw hits are represented in the ledger above. BibTeX warnings are reported separately from LaTeX errors and layout defects.
- Numerical clipping guards in frozen code are audited explicitly; they are not silently treated as exact real-arithmetic formulas.
- No external DOI was represented as human-inspected. Archived Crossref/arXiv verification in `LITERATURE_AUDIT.md` is the evidence used for journal metadata.

Audit script: `manuscript_prb/audit_manuscript.py`. Report generated by that script.
