# Referee Report R1 — `manuscript_prb/main.tex`

**Editorial recommendation: REJECT in present form.**  
**Severity totals: 7 CRITICAL, 14 MAJOR, 9 MINOR.**

The central reference ensemble, EOS evidence, and discrete-adjoint claims are not reliable as written. These are not problems that can be repaired by copyediting. Resubmission requires new reference calculations and a rebuilt EOS/benchmark record, followed by correction of the mathematical and code documentation.

## 0. Verification provenance, severity scale, and limits

- **CRITICAL** means must fix or the paper is unpublishable. **MAJOR** means required for acceptance. **MINOR** means a lesser correction or clarification.
- Referee B's computational report (`.ultramath/smy4li7cx/m2/REFEREE_B_COMPUTATIONAL.md`) was accepted only after independent reruns of its numerical checks, independent EOS refits, and inspection of the installed DFTpy 2.2.0 source. Referee A's swarm track ended without a submission; the Referee A section below is therefore the coordinator's independent mathematical audit, not an accepted swarm report.
- `main.tex` and all manuscript sources were left unchanged. Checks used read-only source inspection, independent Python/NumPy/SymPy calculations, small independent grids, and scratch copies. No new KS-DFT, OF-DFT SCF, QE, ABINIT, PySCF, zero-smearing, finite-temperature OF-DFT, tuned-baseline, isolated-box, or repeated timing calculation was run.
- The original Huang–Carter semiconductor paper was checked through its official APS abstract and Crossref record, not through a paywalled full-text equation-by-equation review. Its abstract explicitly confirms two adjustable parameters and their sensitivity to local crystal structure.

## 1. Referee A — Mathematical DFT and functional analysis

### A-C01 — CRITICAL: Appendix A defines the resolvent with the wrong operator for variable-$\ell$ solves

**Locations.** `sections/appendix_adjoints.tex:2-15`, especially Eqs. (`app:resolvent`) and (`app:generic-variation`); `verifier/operators.py:530-589` (spectral `grid3d_grad`/`grid3d_div`), `802-959` (finite-volume array-$\ell$ solver), and `962-994` (`grid3d_helmholtz_grad_dot`); candidate solve calls in `round9_nonlocal_breakthrough/candidates/synth_nl_a.py:156-158,247-248` and the corresponding w1/w2 lines.

**Evidence.** Appendix A writes $L_j=I+\mathbb G^*\ell_j^2\mathbb G$ and says that, periodically, $\mathbb G^*$ is the negative spectral divergence. The executed array-$\ell$ solve instead uses a seven-point finite-volume operator and face products. On an independent random $4^3$ grid with spacings $(0.7,0.8,0.9)$, the spectral and finite-volume operators had relative $L^2$ difference **0.6411856**; Referee A's independent random-grid check gave **0.7906093**. Smooth periodic candidate FD can still pass because the implementation uses its own finite-volume adjoint consistently; that does not make the printed equation correct.

**Required fix.** Define separate spectral and finite-volume gradients, quadratures, and adjoints. Write the resolvent actually solved, $L_{\rm FV}$, and derive every screening variation from that operator and its face quadrature. Correct all of Appendix A and add direct operator-identity tests. Do not describe the spectral divergence as the adjoint of the finite-volume solve.

### A-C02 — CRITICAL: nonperiodic `-grid3d_div` is not the quadrature adjoint, so the nonperiodic potentials are not exact derivatives

**Locations.** `sections/appendix_adjoints.tex:2,17-27`; `verifier/operators.py:557-589`; the nonperiodic adjoint lambdas in `synth_nl_a.py`, `w2_windowed_vw_reg.py`, and `w1_coercive_q4_filteredconvex.py`.

**Evidence.** `grid3d_div` documents the negative-transpose identity only for periodic grids. On nonperiodic grids it applies the same finite-difference derivative, not the weighted transpose with boundary terms. An independent random-grid integration-by-parts test gave residual **−28.2585**. Referee A's candidate FD mismatch was **$2.60\times10^{-4}$** and stable under step refinement, so this is not merely roundoff. The periodic FD4 test does not exercise this code path.

**Required fix.** Implement the exact nonperiodic quadrature transpose, including boundary weights, or restrict the candidates and Appendix A explicitly to periodic and radial grids. Add nonperiodic directional-derivative tests and withdraw the exact-adjoint claim for the current nonperiodic path.

### A-C03 — CRITICAL: the public radial $v_P$ slot is not the exact discrete Pauli potential used in $v_s$

**Locations.** `w2_windowed_vw_reg.py:195`, `w1_coercive_q4_filteredconvex.py:272`, and `synth_nl_a.py:304`; `verifier/schema.py:108-130` (logarithmic `vw_potential_radial`); `verifier/operators.py:236-246` (exact radial transpose); `verifier/gate0_exact_laws.py:300-326` (checks against the same logarithmic form).

**Evidence.** The candidates compute $v_s$ with the exact radial transpose but return the third slot as $v_s-\texttt{vw\_potential\_radial}$, whose strictly positive branch uses a different logarithmic discretization. On an independent smooth radial grid, the public third slot differed from the internal `_core` Pauli potential by **5.8495017** maximum absolute value; Referee A's case gave **7.1904767**. The internal `_core` value agreed with $v_s-v_{\rm vW}^{\rm exact\ transpose}$ to **$8.88\times10^{-16}$**. The Gate-0 check compares against the same logarithmic form and therefore masks the inconsistency.

**Required fix.** Return the internal `_core` `v_p` as the third slot, or subtract the exact radial-transpose vW potential. Correct the schema and Gate-0/Gate-1 checks, then regenerate all radial $v_P$, total-variation, and adversarial-positivity metrics. Total $v_s$ and energies are not thereby shown wrong; the reported radial $v_P$ diagnostics are.

### A-C04 — CRITICAL as written: vacuum masks are not Gâteaux derivatives, and the exact-adjoint claim has no valid vacuum domain

**Locations.** `sections/appendix_adjoints.tex:17-27`; `sections/constructions.tex:2-6`; active masks in `w2_windowed_vw_reg.py:69-70,131-145`, `w1_coercive_q4_filteredconvex.py:110-121`, and `synth_nl_a.py:139-150`.

**Evidence.** On an independent $4^3$ periodic grid with one exact zero cell, all tested modules returned zero potential in that cell, while activation produced nonzero and step-growing energy derivatives. Referee A's compact-bump right derivative tends to **3.2386** while the masked prediction is zero; its one-cell-hole vW derivative diverges. Thus the masked zero is a convention, not a Gâteaux derivative. The manuscript's positive-density FD4 test avoids this singular case and cannot validate it.

**Required fix.** State explicitly that these functionals are not Gâteaux differentiable at $\rho=0$, restrict every adjoint identity to active/strictly positive cells, and document the one-sided and direction-dependent vacuum behavior. Do not use masked zero potentials as derivatives in any exactness claim or test. If the intended domain is strictly positive densities only, say so in the theorem statements, abstract, Appendix A, and verifier protocol.

### A-M01 — MAJOR: the switch-order claims are wrong: $Q$ is first order and the mixture is generically fifth order, not sixth

**Locations.** `sections/constructions.tex:121-144`, especially lines 132 and 144, and the repeated claim at lines 147-159.

**Evidence.** At fixed wavevector, $U=R_1\rho$ differs from $\rho$ at first order in the perturbation amplitude, so

$$
Q=1-\rho/U=O(\varepsilon),\qquad Z=O(\varepsilon^2),\qquad X,\bar\lambda=O(\varepsilon^4).
$$

The channel difference has a first-order nonlocal part:

$$
e_B-e_A=\frac53C_{\rm TF}\rho^{2/3}\left[2(\rho-u_1)+(u_2-\rho)\right]+O(\varepsilon^2)=O(\varepsilon).
$$

Consequently $\bar\lambda(e_B-e_A)=O(\varepsilon^5)$ generically, not $O(\varepsilon^6)$. The independent multi-mode probe has a nonzero integrated fifth-order coefficient and pointwise ratio approaching **0.97** as $\varepsilon$ decreases. A specially symmetric single mode can cancel the integrated fifth-order term and appear sixth order; that is not a general proof.

**Required fix.** Correct line 132 to $Q=O(\varepsilon)$ (or $O(q^2\varepsilon)$ in the long-wavelength bookkeeping) and lines 144 and 159 to a generic $O(\varepsilon^5)$ mixture, noting any special cancellations separately. Prove that no fourth-order term exists before retaining the GEA4 statement. The narrower conclusion that the quadratic Lindhard response is unchanged remains valid because the correction is higher than second order.

### A-M02 — MAJOR: numerical caps change the executed formulas and derivatives in extreme regimes

**Locations.** `w1_coercive_q4_filteredconvex.py:94,164-172`; `synth_nl_a.py:101,191-199`; `round8_solids_v3/candidates/synth_a.py:76`; `sections/appendix_adjoints.tex:93`; `sections/constructions.tex:36-44`.

**Evidence.** These are not inert overflow guards. At $x=701$, implemented $F$ is **$e$ times** the uncapped value; at $x=750$, the ratio is **$5.18\times10^{21}$**. The derivative of the capped $F$ with respect to $z$ is zero beyond the cap while the uncapped derivative is nonzero. `soft_q` returns **700** for $Q=1000$, and the logistic branch at `logX=-1000` differs by many orders of magnitude from the exact value.

**Required fix.** Implement stable uncapped or asymptotically correct branches and test them at extreme arguments. Otherwise explicitly restrict the domain of every formula and withdraw the global exact-expression claim. The present text cannot call these operations exact without qualification.

### A-M03 — MAJOR: the finite-volume Nyquist symbol uses an undefined and conflicting $a_j$ convention

**Locations.** `sections/obstructions.tex:243-252`, Eq. (`fv-symbol`); `sections/constructions.tex:11-15`, Eq. (`pole-constants`); `round9_nonlocal_breakthrough/worker3_nyquist/REPORT_W3.md:61-64,94`.

**Evidence.** The printed symbol is correct for Worker 3's convention $\ell_j^{-2}=(4/a_j)k_F^2$:

$$
R_j=\left[1+\frac{a_j}{4k_F^2}\sum_\alpha\frac{4\sin^2(q_\alpha h/2)}{h^2}\right]^{-1}.
$$

The three main modules instead use $\ell_j^{-2}=a_jk_F^2$ with $a_j=4/\alpha_j$. The manuscript does not define which convention applies in the obstruction section, so the equation is ambiguous and can be wrong when read with the main-module convention.

**Required fix.** Define the local screening convention explicitly and use a distinct symbol for the Worker-3 constants, or harmonize the definitions. Recheck the response moments after the edit. The PSD algebra itself is correctly scoped to the tested discrete family and is not a continuum law.

### A-M04 / B-M10 — MAJOR: A1's quantifier and the Part I–II hypothesis-exit map are inadequate

**Locations.** `sections/obstructions.tex:40-69`, especially A1 at lines 42-47 and A2 at line 48; `main.tex:58`; `sections/conclusions.tex:1-3`; `sections/limitations.tex:3,7`; `sections/constructions.tex:72-105,134-143`.

**Evidence.** A1 is an integral condition on specified affine paths, not a pointwise statement that $v_P[\rho](x)\ge0$ for every $x$ and every density. The proof uses order-related paths, so the exact assumption is one-sided positivity on those paths over the specified cone, not unrestricted global positivity in the abstract's unqualified sense. In addition, w1 and w2 prove strictly positive excess and therefore cannot satisfy A2's two-electron singlet vanishing; `synth_nl_a`'s singlet behavior is not proved by its weaker bound. All three disclaim unrestricted A1 positivity, but no per-module A1–A6 compliance/exit table explains the constructive narrative.

**Required fix.** Rewrite A1 and the abstract/conclusions with exact path, order, and domain quantifiers. Add an A1–A6 table for every construction, including domain, topology, and singlet behavior. Distinguish “violated” from “not proved”; do not imply that UEG/GEA/scaling/additivity checks establish coexistence with the full packet hypotheses.

### A-m01 — MINOR: the strict w2 bound needs a positive-mass quantifier

**Location.** `sections/constructions.tex:72-80`, Theorem (`thm:w2-bound`).

**Evidence.** The algebra proves $T_s-T_{\rm vW}\ge cT_{\rm TF}$ with $c=1/2-5\sqrt3/18>0$. If a signed nonzero input has $\rho_+=0$ everywhere, then $T_{\rm TF}=0$ and the displayed strict inequality fails. Physical nonzero positive mass is clearly intended but not stated.

**Required fix.** Say “for every density with nonzero positive part/positive integrated $\rho_+$” and define the vacuum convention explicitly.

### A-m02 — MINOR: no general 3D critical-point VSP non-attainment theorem is supplied

**Locations.** `sections/obstructions.tex:227-240`; `sections/limitations.tex:5`; `round5_closing/REPORT_R5.md:69-100`.

**Evidence.** The proof covers a uniform density and a smooth reflection-symmetric planar vacuum midplane. It does not prove non-attainment at an arbitrary 3D critical point or for a non-attained, symmetry-broken, set-valued global supremum. The limitations section correctly leaves that general case open.

**Required fix.** Keep that limitation explicit in the theorem statement and abstract. Do not upgrade the planar reflection argument into a general 3D critical-point law; supply a new proof if such a claim is desired.

### A-m03 — MINOR: $p>a/(12b)$ is a screening-term sign condition, not a standalone proof that total $v_P<0$

**Locations.** `sections/obstructions.tex:207-220`; `main.tex:58`.

**Evidence.** The derivative algebra giving $\ell^2_\rho>0\iff p>a/(12b)$ is correct. A negative total potential additionally requires $\nabla w\cdot\nabla u>0$ and no offsetting $w$ or divergence term. The numerical pocket supports existence for the tested parameters; it is not a general negativity theorem for every $a,b$ and density.

**Required fix.** Describe the threshold precisely as the sign condition for the screening-adjoint contribution. Retain the numerical example as an example, not as a universal proof.

### A-m04 — MINOR: the quartic counterexample's positivity assertion needs its short proof

**Locations.** `sections/obstructions.tex:167-177`, especially the family at lines 169-173.

**Evidence.** The family and $\nabla^4\rho_\sigma(0)=-60\rho_0+120\varepsilon\sigma^{-4}$ are correct, and positivity can be proved. For $\varepsilon<0$ and $0<\sigma<1$, putting $t=r/\sigma$ gives

$$
\frac{|\varepsilon|}{\rho_0}\frac{t^4e^{-(1-\sigma^2)t^2}}{1+\sigma^2t^2}
\le \frac{|\varepsilon|}{\rho_0}\frac{4e^{-2}}{(1-\sigma^2)^2}.
$$

Thus a fixed $|\varepsilon|/\rho_0<e^2/4$ preserves positivity for sufficiently small $\sigma$. The manuscript asserts this without showing it.

**Required fix.** Include this bound or an equivalent positivity proof. The inflection coefficient and GEA4 value themselves are correct.

## 2. Referee B — Computational OF-DFT and materials modeling

### B-C01 — CRITICAL: finite-smearing references are mislabeled and used as zero-kelvin OF targets

**Locations.** `sections/protocol.tex:15-22` (especially line 17 and Eq. (`internal-energy`)), `28-36`; `sections/results.tex:27-31,47-49`; `sections/limitations.tex:13`; `external_validation_blps/run_blps_validation.py:596-597,699-711`.

**Evidence.** Every smeared reference has fractional occupations. Stored $TS$ is **67.267–100.901 meV/atom** for the smeared bulk systems, **388.244** for Al$_4$, and **519.091** for Si$_2$; diamond Si alone has zero smearing. The OF calculation has no matching electronic entropy, yet line 17 calls $E_{\rm total}$ the “stored internal zero-kelvin quantity.” Refitting the same volumes with $F=E-TS$ changes reference $B_0$ by **−2.334% (Al), −6.321% (Li), and −4.231% (Mg)**, and $E_0$ by **−87.597, −74.433, and −101.322 meV/atom**. Bulk mean $|\Delta E|$ for `synth_nl_a`/LKT changes from **590.646/585.133** against $E$ to **652.200/561.170 meV/atom** against $F$. These are sensitivity diagnostics, not a valid zero-$T$ repair.

**Required fix.** Generate converged zero-temperature KS densities and internal energies, including smearing extrapolation, and use those same zero-$T$ densities for $D_0$. Alternatively implement finite-temperature OF-DFT with identical entropy and compare free energies at the same temperature. Recompute every SCF, phase, and EOS table. Do not merely substitute $F$ for $E$ and continue calling the target zero-K.

### B-C02 — CRITICAL: the printed BM equation and Figure 3 are not the executed fit

**Locations.** `sections/protocol.tex:36-40`; `build_tables_and_figs.py:607-608,638-643`; `external_validation_blps/run_blps_validation.py:639-673`; `verifier/lpp_common.py:467-472`; `sections/results.tex:38-45`.

**Evidence.** The manuscript/builder uses $E_0+B_0V/B'[(V_0/V)^{B'}/(B'-1)+1]-B_0V_0/(B'-1)$. The runner uses $\mathrm{ratio}=(V_0/V)^{2/3}$, $\eta=\mathrm{ratio}-1$, and $E_0+(9V_0B_0/16)[\eta^3B'+\eta^2(6-4\mathrm{ratio})]$. Independent evaluation gives discrepancies up to **27,337.320 meV/atom** for WT diamond Si and **1,666,860.932 meV/atom** for TF+vW/9 diamond Si.

**Required fix.** Replace Eq. (`bm-form`) and `bm_energy` with the exact runner expression, regenerate Figure 3 and all derived plots, and add identity tests at every stored EOS point.

### B-C03 — CRITICAL: BM `PASS` accepts unbracketed and bound-active extrapolations, and Figure 3 clips or extrapolates the evidence

**Locations.** `external_validation_blps/run_blps_validation.py:645-673,686-713`; `build_tables_and_figs.py:610-645`; `sections/protocol.tex:2,36-42`; `sections/results.tex:41-49`; `tables/tab_eos.tex:57-60`.

**Evidence.** Validity checks only optimizer success, finite values, and positive $V_0,B_0$; they do not require a bracketed minimum, inactive bounds, or adequate fit quality.

- **WT diamond Si:** `PASS`, $V_0=1536.418$ bohr$^3$/cell versus data **909.621–1230.663**, with $B'=20$ at the upper bound. Independent refit gives `active_mask=[0,0,0,1]`. Actual $V/V_0=0.592$–0.801, outside Figure 3's $[0.84,1.16]$, while the dense curve at **1298.273–1779.173** lies entirely above the data.
- **HC diamond Si:** $V_0=1283.200$ exceeds the data maximum; actual $x=0.709$–0.959, so low-volume points are clipped and the curve extrapolates.
- **MGP diamond Si:** $V_0=2215.194=1.8V_{\max}$, exactly the upper bound; independent refit gives `active_mask=[0,1,0,0]`.
- **TF+vW/9 diamond Si:** $V_0=1977.891$, $B'=20$, with independent `active_mask=[0,0,0,1]`.

**Required fix.** Mark unbracketed, bound-active, or inadequate fits invalid rather than `PASS`. Plot physical volume over the computed interval with every point visible, and do not normalize by an extrapolated $V_0$ to compare curvature. Refit and regenerate all EOS conclusions, especially WT/HC/MGP/TF+vW/9 diamond Si.

### B-M01 — MAJOR: the custom KS generator and independent reference validation are missing

**Locations.** `sections/protocol.tex:7-15,24`; `reference_data_blps/manifest.json:2-51`; `reference_data_blps/README.md:18-29`; `sections/appendix_repro.tex:1-16`; `reference_data_blps_bundle.zip`.

**Evidence.** The manifest names `generate_blps_ks_references.py` and a hash, but that file is absent from the repository root and all **64** members of the frozen zip. No QE/ABINIT cross-validation is recorded. All 58 payload hashes match and all 36 stored references pass internal residual and orbital-identity checks; those establish internal consistency, not eigensolver correctness or FFT/cutoff/$k$-mesh/band/smearing convergence.

**Required fix.** Release the exact generator, inputs, dependency lockfile, and execution record. Cross-check representative densities, eigenvalues, energies, EOS, and phase differences against QE or ABINIT under identical conventions, and publish full numerical convergence studies. Until then call this an unverified custom-solver benchmark, not independent ground truth.

### B-M02 — MAJOR: the headline accuracy–cost benefit is created by two periodic boxes, not by bulk performance

**Locations.** `main.tex:58`; `sections/results.tex:27-31,53-61`; `sections/limitations.tex:10-11`; `sections/conclusions.tex:5`.

**Evidence.** The `synth_nl_a`/LKT mean-time ratios are **4.6095×** on six bulks, **12.3485×** on two boxes, and **9.0933×** on all eight. The all-eight $|\Delta E|$ improvement is **923.041 meV/atom**; the two boxes contribute **+927.176**, while the six bulks contribute **−4.135**. On bulk, `synth_nl_a` has worse mean $|\Delta E|$ (**590.646 versus 585.133**), worse four-EOS mean $B_0$ error (**9.669% versus 5.289%**), worse Al-fcc $B_0$ error (**+25.210% versus +6.605%**), and the wrong Si phase sign.

**Required fix.** Lead with separate bulk and periodic-array results and withdraw any general materials accuracy–cost justification. Show per-system wins and losses and state explicitly that the aggregate energy win is entirely cluster-driven. Do not average six solids and two boxes into one materials figure of merit.

### B-M03 — MAJOR: wall times come from one concurrent two-worker schedule, not a controlled benchmark

**Locations.** `sections/protocol.tex:24,34`; `sections/results.tex:53-61`; `external_validation_blps/run_blps_validation.py:761-770,897-940`; `external_validation_blps/logs/full_run.log:1,79-170`.

**Evidence.** The record says `jobs=2` and uses a `ThreadPoolExecutor`. Candidates and controls run in different pairs, with one elapsed time per task and no alternating repeats, medians, spread, CPU model, thread environment, or load record. Solve-count and implementation effects are not separated from contention.

**Required fix.** Use sequential isolated alternating-order repetitions with warm-up and fixed CPU/thread settings. Report median, spread, hardware, setup cost, and per-iteration cost. Treat current times as one-VM diagnostics, not general $9\times$–$13\times$ functional costs.

### B-M04 — MAJOR: optimizer options and convergence claims do not match DFTpy 2.2.0; timeouts are not intrinsic nonconvergence

**Locations.** `sections/protocol.tex:24,34`; `external_validation_blps/run_blps_validation.py:563-568,591-605,761-784`; installed `dftpy/optimization/optimization.py:64-81,105,282-405,527-540`; the four HC/LMGP cluster logs.

**Evidence.** Unwrapped `optimize_rho` never reads `ftol` or `maxfun`; `maxfun` occurs only in the separate TN direction loop at line 105. `check_converge` uses only energy history, `econv`, and `ncheck`, with no Euler-residual threshold. Thus the printed `ftol=10^{-11}` and 200-function-evaluation cap are not enforced as written. LMGP Al-fcc ends with $|dE|=3.840\times10^{-6}$ Ha above `econv=1.2e-6`; Si $\beta$-Sn fails by line search despite $|dE|=4.637\times10^{-7}$ below `econv=1.6e-6`. HC/LMGP cluster logs were still descending at 120 s (steps 44/42/41/39), so timeout is not evidence of divergence or intrinsic nonconvergence.

**Required fix.** Correct the protocol to the options actually enforced, add and record an Euler-residual criterion, and checkpoint partial histories on timeout with last $dE$/residual/iteration. Test documented alternative optimizers and longer or normalized budgets before drawing convergence or accuracy–time conclusions.

### B-M05 — MAJOR: default HC silently sets `hc_lambda=0`, disabling its gradient term; family-level comparisons are unfair

**Locations.** `sections/protocol.tex:26`; `sections/results.tex:16,31,49,61`; `sections/limitations.tex:13`; `sections/conclusions.tex:5`; `refs.bib`; `external_validation_blps/run_blps_validation.py:103-120,288-291`; installed `dftpy/functional/kedf/hc.py:122-130,308-378`.

**Evidence.** The runner supplies no HC `params`. Installed `one_point_potential_energy` defaults `params=None` and lines 126-130 set `hc_lambda=0.0`, hence $F=1+\lambda s^2=1$: the defining reduced-gradient dependence is disabled. The original Huang–Carter paper, Phys. Rev. B **81**, 045206 (2010), DOI `10.1103/PhysRevB.81.045206`, describes a gradient-dependent kernel with two adjustable, locally structure-sensitive parameters and is not cited. The other printed WT/LMGP/MGP/HC class defaults were independently checked and match; the specific defect is HC's missing `params`, not a blanket mismatch in every printed setting.

**Required fix.** Disclose `params=None` and `hc_lambda=0` wherever “default HC” appears, and do not present it as published semiconductor HC. Log explicit options and run published nonzero-$\lambda$ HC and appropriate LMGP parameter sets, or restrict every statement to these exact defaults. Add the original HC citation and any revised parameterization actually used.

### B-M06 — MAJOR: Figure 4 averages failed LMGP calculations and uses a different row set from the PASS-only summaries

**Locations.** `build_tables_and_figs.py:652-695`; `sections/results.tex:53-61`; `tables/tab_scf_summary.tex:24`; frozen LMGP aggregates.

**Evidence.** `scf_point` accepts every finite row without requiring `PASS`. Six bulk rows include failed Al-fcc and Si-$\beta$-Sn:

| Metric | All six finite rows (plotted) | Four PASS rows only |
|---|---:|---:|
| $D_0$ (%) | 1.117866 | 1.167205 |
| $|\Delta E|$ (meV/atom) | 79.925567 | 81.648641 |
| Time (s) | 30.456600 | 25.410383 |

“Available only” does not disclose inclusion of failed SCFs and conflicts with the table's complete-mean policy.

**Required fix.** Filter every metric to `status=PASS` and `converged=True`, or explicitly label the point as including failures and remove it from accuracy–time ranking. Use identical rows for $x$ and $y$.

### B-M07 — MAJOR: periodic restricted-spin boxes cannot support isolated-cluster claims, and the frozen metadata contradict the text

**Locations.** `sections/protocol.tex:15`; `sections/limitations.tex:14`; `sections/results.tex:22,27,57`; `main.tex:58`; both cluster NPZs' `periodic`, `periodic_boundary`, `isolated_cluster`, `occs`, and `TS_Ha` fields; `external_validation_blps/run_blps_validation.py:64-65,881-886`.

**Evidence.** Both NPZs store `periodic=True`, `periodic_boundary=True`, **and** `isolated_cluster=True`. The manuscript correctly says these are not isolated systems, so the frozen flag is wrong. Al$_4$/Si$_2$ have nearest image distances **14.890/13.8 bohr**, boundary/peak density ratios **0.001995/0.001010**, and **1.245%/0.386%** of electrons within 2 bohr of a face. They also have restricted spin and large fractional occupations/entropy. These boxes supply **+927.176 meV/atom** of aggregate benefit. Boundary diagnostics do not measure image-interaction error.

**Required fix.** Correct `isolated_cluster` to false and add consistency checks. Rename the evidence as periodic-array results and remove it from isolated-vacuum claims; do not discard the accurately labeled periodic-box evidence itself. For isolated claims, perform box-size/Coulomb-cutoff convergence and appropriate spin-polarized ground-state calculations with an image-error bar.

### B-M08 — MAJOR: “independent benchmark” overstates independence after `solids_v3` model-form selection

**Locations.** `main.tex:58`; `sections/introduction.tex:30`; `sections/protocol.tex:4`; `round9_nonlocal_breakthrough/stage2_synthesis/synth_nl_a_notes.md:275-304`; `round9_nonlocal_breakthrough/REPORT_R9.md:23-42,162-194`; `round8_solids_v3/stage2_synthesis/synth_a_notes.md:250-273`.

**Evidence.** The notes explicitly withdraw direct6/filtered4 variants for Gate-1/2 accuracy, smoothness, and cost, followed by coordinator Gate-3 selection. External BLPS repeats Al fcc/bcc, Si diamond, and Al$_4$. New pseudopotentials and frozen source do not create an independent holdout for model-form selection. No evidence shows direct fitting of numerical constants to benchmark densities; this is not an allegation of direct constant fitting.

**Required fix.** Call BLPS a new-reference, zero-source-modification confirmation set, not independent validation of generalization. Disclose the form-selection history and evaluate genuinely held-out chemistries, structures, and cluster sizes. Keep “no fitted constants” distinct from “no benchmark-guided model selection.”

### B-M09 — MAJOR: the archived Round-5 13/13 VSP certificate fails afresh and its failed numerical evidence remains in use

**Locations.** `sections/appendix_repro.tex:13-16`; `sections/obstructions.tex:238-240`; `round5_closing/REPORT_R5.md:85-102`; `round5_closing/worker1_vsp/verify_vsp_r5.py:402-474`; archived `vsp_verification.json`.

**Evidence.** A byte-identical script copy exits 1 with **11/13**. Failed checks are `numeric_full_field_22Bohr_additivity_failure` and `numeric_midplane_ell_growth_under_refinement`. Base A/B/AB optimizers hit 600 iterations with `success=False`; reflection errors reach 10.884. Midplane $\ell$ is **30.291 → 289.327 → 265.689**, with $n=64,128$ unsuccessful, unlike archived monotone **30.291 → 47.789 → 77.430**. Original and copy SHA-256 are identical: `57af4bfa86aa1177c5e4cf525401c8ece87853c06d9d52e1668b70c50f938f54`.

**Required fix.** Pin and reconcile operator and optimizer versions, publish the current failure beside the archive, and quarantine the affected numerical values. Do not present 13/13 as currently reproducible. This does not disprove the analytical midplane contradiction.

### B-M11 — MAJOR: w1's frozen canonical symbolic identity does not match its executed formula, corrupting exact/structural provenance

**Locations.** `w1_coercive_q4_filteredconvex.py:68-76` versus `151-158`; `verifier/schema.py:21-24,211-249`; `verifier/evaluate_candidate.py:228-268`; Round-9 w1 report `symbolic`; `summary_r9.csv`; `external_validation_blps/run_blps_validation.py:77-95,341-376`; `tables/tab_provenance.tex:12`.

**Evidence.** `sympy_expression()` declares `Z=S1(tau_vW)/S1(tau_TF)`. Executed `_core` instead computes `U53=TF_C3*max(U,0)^(5/3)` and `Z=w_vw/U53_safe`, with $U=R_1(\rho)$, matching manuscript Eq. (`switch-ZQ`). The wrong string is recorded verbatim as `canonical_expr` and determines `exact_sha256=51079a2b...` and `structural_sha256=c94282f2...`, which the schema and Gate-3 deduplication use. Numerical `_core` does not call `sympy_expression`, so this does not assert that the numerical energies are wrong. w1 was not assigned a Gate-3 slot, so no current budget-outcome change is demonstrated; the provenance itself is nevertheless wrong.

**Required fix.** Correct the canonical expression to `Z=tau_vW/(C_TF*U^(5/3))`, `U=R1(rho)`; regenerate exact/structural hashes and every dependent summary, runner expectation, provenance table, and Gate-3 dedup/budget record. Recheck whether any dedup decision changes. Do not alter `_core` to match the erroneous string.

### B-m01 — MINOR: the “only Si$_2$” comparison is false

**Location.** `sections/results.tex:29`.

**Evidence.** w2 lowers $|\Delta E|$ relative to `synth_nl_a` on **Al fcc, Al bcc, Li bcc, Mg fcc, and Si$_2$**, not only Si$_2$. The all-eight mean statement in the same paragraph is correct.

**Required fix.** Delete the “only if restricted to Si$_2$” clause or name the actual subset explicitly.

### B-m02 — MINOR: Figure 1 mixes analytic and finite-grid curves under one finite-grid caption

**Locations.** `build_tables_and_figs.py:514-550`; `sections/results.tex:5,11`; `tables/tab_response.tex:4,20`.

**Evidence.** At $\eta=1$, analytic **3.131120226** versus machine **3.135277119**; at $\eta=3$, analytic **27.003255898** versus machine **27.003839548**. The table uses machine values while the dense curve uses the analytic formula.

**Required fix.** Plot the machine-report wavevectors for the Round-9 modules, or label the dense analytic curve separately as continuum theory and reconcile caption, annotation, and table.

### B-m03 — MINOR: Hartree-to-meV constants differ between runner and figure builder

**Locations.** `external_validation_blps/run_blps_validation.py:50-51`; `build_tables_and_figs.py:639-641`; `sections/protocol.tex:9-10`; manifest conversion fields.

**Evidence.** Runner **27211.386245988** versus builder **27211.3834279111 meV/Ha**, a difference of **0.0028180769 meV/Ha** (relative $1.0356\times10^{-7}$). The effect is only **0.0000625 meV** at 603.564 meV and causes no printed-rounding change, but the conventions are inconsistent. The archived recpot conversion must also be preserved explicitly rather than silently rewritten.

**Required fix.** Use one documented constant for newly reported conversions and regenerate affected outputs, while labeling the archived constant used for frozen recpot/reference data.

### B-m04 — MINOR: the provenance caption claims hash recomputation that the build does not perform

**Locations.** `tables/tab_provenance.tex:4,24`; `build_tables_and_figs.py:159-176,198-207,473-490`; `sections/appendix_repro.tex:2`.

**Evidence.** The report-hash loop is `FUNCTIONALS[:3]`, and the runner hash is copied from `D['runner']['sha256']`, while the caption says candidate, report, manifest, runner-record, and recpot hashes are recomputed. Independent recomputation found the printed candidate and runner hashes correct; this is a build-scope/caption defect, not a hash mismatch.

**Required fix.** Recompute every hash covered by the caption, including all tabulated candidates and the runner, or narrow the caption and appendix to the exact checks performed.

### B-m05 — MINOR: the stated 200-iteration cap is actually 199 DFTpy iterations

**Locations.** `sections/protocol.tex:24`; installed `dftpy/optimization/optimization.py:357`.

**Evidence.** The loop is `for it in range(1, self.optimization_options["maxiter"])`; with `maxiter=200`, it executes at most 199 iterations, not 200.

**Required fix.** State the actual cap of 199, or change the loop if 200 was intended. Coordinate this correction with B-M04's option audit.

## 3. Mathematical claims that survived the audit

The following points were checked and should not be misrepresented as defects.

- **Packet theorem (`obstructions.tex:40-143`).** The Gaussian $Q=\sigma+c\phi$ is noncompact, but it is used only for the A2 singlet majorization, not for A3 additivity. The packet majorants themselves are compactly supported. The dilation algebra gives any-gap additivity, including equality at gap $R$, and finite-array iteration is valid. The constructed sequence converges in every finite $L^r$, including $L^{5/3}$ and $L^1$. A6 is a custom one-sided packet-lsc assumption, not general continuity. The trench lower bound demonstrates the $H^1$ escape. No compact-support/Gaussian or scaling contradiction was found.
- **Quartic meta-GGA (`obstructions.tex:146-180`).** The Euler–Lagrange expression, symmetric-inflection coefficient, explicit $\nabla^4\rho$ evaluation, and GEA4 value $0.5671573334$ are correct. The only required addition is the short positivity proof in A-m04.
- **Helmholtz adjoint and envelopes (`obstructions.tex:186-240`).** The variation, adjoint identity, $\ell^2_\rho$ derivative, fixed-screening positivity, Jensen homogenization, TF-excess pinning, and planar midplane contradiction are algebraically correct under their stated regularity and boundary assumptions. The general set-valued case remains open, as the text says.
- **PSD/Nyquist algebra (`obstructions.tex:243-252`).** Exact crossover requires $\widehat{\mathcal K}(1)=-3/5$, and a mode floor $c_0>1/5$ implies $K_s(1)/K_{\rm TF}>3$. The claim is explicitly limited to the tested quadratic/discrete family, subject only to the notation correction in A-M03.
- **Energy bounds (`constructions.tex:72-166`).** The floor inequality, $\tau_{\rm vW}=(5S/3)\tau_{\rm TF}$, the maximum $3\sqrt3/16$, the strict w2 excess bound, the flux extrema $0.6630775038$ and $1.0488566526$, the w1 quarter-TF bound, and the synthesis $T_{\rm TF}/4+7T_{\rm vW}/9$ bound are correct, subject to A-m01's positive-mass wording and A-M01's separate switch-order correction.
- **Attribution.** D2a(i) is explicitly presented as background rather than a new principal theorem, and D2b as a positivity-by-construction corollary with literature overlap. Levy–Ou-Yang's physical-domain restriction, Kraisler–Schild's integer discontinuity, Blanc–Cancès's signed-kernel instability, and Sarcinella et al.'s asymmetric yGGA kernel are distinguished appropriately. No priority overclaim was found in those passages.

These are analytical checks, not a Lean formalization.

## 4. Required reconstruction before any resubmission

1. Replace the reference ensemble with converged zero-$T$ KS data or implement a matching finite-temperature OF treatment; regenerate all densities, energies, phases, and EOS tables.
2. Correct the BM equation and fit-validity criteria, refit every curve, and plot the actual computed domains without clipping or extrapolated normalization.
3. Correct Appendix A's spectral/FV/nonperiodic/radial operator definitions and the candidates' public return slots; add vacuum, nonperiodic, radial, and extreme-argument tests.
4. Correct the switch orders, numerical caps, Nyquist notation, A1 quantifiers, and per-module A1–A6 exit map.
5. Release and independently validate the KS generator; disclose selection history; use genuinely held-out systems and fair, explicitly logged literature baselines.
6. Repeat timing under controlled sequential conditions and reconcile the current VSP failure with the archived certificate before using its numerical values.

## 5. Remaining uncertainty and checks not performed

- True zero-$T$ errors and rankings are unknown. Switching from $E$ to $F$ is only a sensitivity diagnostic, not a zero-$T$ correction.
- Periodic-image and restricted-spin errors have not been quantified by box-size or Coulomb-cutoff convergence.
- Material-tuned HC/LMGP parameters and alternative optimizers could change baseline rankings; no such runs were performed.
- Two-worker contention may affect absolute times; direction and magnitude are unknown.
- The unavailable custom KS eigensolver may have basis, $k$-point, band-count, or implementation errors. Internal residual identities cannot exclude them.
- No general non-attained, symmetry-broken, set-valued VSP supremum result is proved, and no general 3D critical-point non-attainment theorem was supplied.
