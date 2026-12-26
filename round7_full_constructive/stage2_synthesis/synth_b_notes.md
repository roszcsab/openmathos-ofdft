# Stage-2 synthesis `synth_b` — result and nearest-miss diagnostics

## Verdict

**Retained candidate: Gate 0 PASS; Gate 1 FAIL; diagnostic Gate 2 FAIL; Gate 3 NOT_RUN. Overall FAIL.** No machine PASS is claimed and no Gate-3 evaluation was made. The candidate is a static near miss on Be/Ne/H2, but not a convergence, density, blind, smoothness, or shell-structure near miss.

- Candidate: `round7_full_constructive/candidates/synth_b.py`
- Authentic retained CLI report: `runs/round7/synth_b_report.json`
- Command used: `python3 verifier/evaluate_candidate.py round7_full_constructive/candidates/synth_b.py --round round7` (no `--allow-gate3`)
- Structural SHA-256: `b49f18f13f6073a93547f0fa11ee83aba31ae45d57b1a9901b384ad96dfe5cf4`
- Retained source SHA-256: `e5a96f728f555ac317c8399372309c6f7ae5f39a767a049308bbd04cb29091ac`
- `empirical_parameters=[]` (0), `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, Schema 2.0 four-tuple.
- `operator_import_check=OK`; all differential, integration, Helmholtz and adjoint operators come from `verifier.operators`; both Schema vW potentials are imported. The structural SHA is not the prohibited baseline SHA.

Two structurally different, fixed-constant constructions were tried, with no parameter sweep. Trial 1 is retained because it has complete Gate-1 diagnostics and is uniformly closer. Trial 2 failed immediately in Gate 1. After trial 2, the byte-identical trial-1 source and its authentic original machine JSON were restored; trial 2's report is archived separately in `.ultramath/smy1n1d3i/m2/stage2_second_report.json`.

## 1. Construction and exact-response argument

Let $t=C_{TF}\rho^{5/3}$, $q_b=1-\rho/u$, $u=S_b\rho$, and

$$\ell_b^{-2}=\frac4\alpha k_F^2+2|\nabla\log\rho|^2,\qquad
Y(q_b)=e^{cq_b+dq_b^2}.$$

The Worker-4 constants are unchanged:

$$\alpha=\frac{5+2\sqrt6}{3},\qquad c=\frac{56(5-2\sqrt6)}{15},\qquad
d=\frac{28(48-20\sqrt6)}{45}.$$

Worker 3's zero-fit inverse-vW odds channel uses $S=s^2$, $q_g=1-\rho/z_g$, $D=S^2e^{-q_g}+q_g^4/(1+e^{q_g})$, $h_0=e^{-3\pi^2D}$, $x=1-S_w(1-h_0)$, and $H_8(x)=64x^2/(1+63x^2)$. Its screens are $\ell_g^{-2}=4k_F^2+|\nabla\log\rho|^2$ and $\ell_w^{-2}=(k_F^2+|\nabla\log\rho|^2)/9$. The retained Pauli functional is the **single** envelope

$$E_P=\int tF(Y(q_b)H_8(x))\,d^3r,\qquad F(y)=\frac{25y-4y^{5/2}}{21}.$$

There is no added TF or GEA term to double count. About every UEG, $D=O(\varepsilon^4)$ and $H_8(x)=1+O(\varepsilon^4)$; hence $YH_8=Y+O(\varepsilon^4)$ and the complete Worker-4 quadratic response, including exact GEA2/GEA4, is unchanged. In the single-orbital limit $H_8\to0$, $F(YH_8)\to0$, giving pure vW. The coefficient 8 is inherited from the inverse exact vW gradient coefficient $1/8$, not fitted here.

For the adjoint, write $\lambda=tF_yY$, $B=S_w(\lambda H_{8,x})$, $Q=Bh_{0,q}$, $p=S_g(Q\rho/z_g^2)$, $p_q=tF_yH_8Y_q$, and $h_q=S_b(p_q\rho/u^2)$. The implementation includes the direct terms $h_q-p_q/u-Q/z_g+p$, the reduced-gradient $S$ chain, and all three variable-screen face terms $R_b,R_g,R_w$. Radial fluxes use `radial_grad_adjoint`; periodic fluxes use `-grid3d_div`. The radial vW energy is $T_{vW}=\frac12\int|G\sqrt\rho|^2$ and its resolved-region potential is the actual discrete adjoint $G^*(G\sqrt\rho)/(2\sqrt\rho)$, not Stage 1's incompatible Schema-potential substitution. Worker 3's smooth relative-$10^{-18}$ roundoff guard is used only in the potential tail; consequently exactness is claimed in the energy-resolved region, not for a globally guard-modified derivative.

## 2. Retained machine Gate 0

| Check | Machine result |
|---|---:|
| Coordinate scaling max relative error | $3.37092518117\times10^{-16}$ |
| 21-Bohr size-consistency absolute error | 0 |
| Functional-derivative FD4 relative error | $3.83089492319\times10^{-14}$ |
| UEG energy / potential max relative error | $5.34190603191\times10^{-16}$ / $6.83763972084\times10^{-16}$ |
| Lindhard relative $L^2$ | **0.0418830946442** |
| Low-q / crossover / high-q errors | 0.147648693027 / 0.185025388553 / 0.00903131954930 |
| $\min K_s/K_{TF}$ | 1.01865433881 |
| Gate 0 | **PASS** |

Independent nonzero-mean checks (`synth_b_adjoint_checks.json`) give radial FD4 $5.45134445423\times10^{-11}$ on the 120-point, 8-Bohr test and periodic-3D FD4 $2.68128403499\times10^{-12}$. A harsher 300-point, 25-Bohr radial stress gives $1.02627799281\times10^{-10}$, honestly just above $10^{-10}$; it is not presented as passing that stress threshold.

## 3. Retained Gate 1: exact nearest-miss and decisive failures

| Train atom | Static $T_s$ error | Static $T_P$ (Ha) | Static $vP_{TV}$ | SCF status (iterations) | SCF $vP_{TV}$ | Normalized density error |
|---|---:|---:|---:|---|---:|---:|
| He | **0.000697962%** | $1.94768\times10^{-5}$ | 0.447390 | FAIL (1500) | $1.12954\times10^6$ | 0.0183576 |
| Be | **3.6653125%** | 0.420543683 | 584.566241 | gate `converged=True` at evaluation limit (1471) | $7.50912\times10^5$ | 1.6020960 |
| Ne | **3.1538635%** | 34.1486173 | 3437.400591 | FAIL (1487) | $5.91912\times10^6$ | 6.7237515 |

Thus Be and Ne miss the 3% static ceiling by only 0.6653 and 0.1539 percentage points, respectively. Nevertheless, all-train convergence fails and mean normalized train density error is **2.78140169352 > 1**. The blind aggregate also fails: mean static relative error **0.0685284338515** and mean SCF density $L^2$ **1.52421646619 > 0.230409557740** (aggregate data only). $\min T_P=1.94767958561\times10^{-5}$ Ha, so the evaluated energy lower bound holds everywhere.

## 4. Retained diagnostic Gate 2

| Train system | Static error | $T_P$ (Ha) | $vP_{\rm grad}\,L^2$ | $\min v_P$ | Result |
|---|---:|---:|---:|---:|---|
| Al_fcc_4atom | **2.54454383683%** | 3.10352249145 | 913.094027459 | -2.59788278686 | PASS, beats baseline |
| H2_box | **2.95176380751%** | 0.03032505158 | 3401.27165927 | -280.324601233 | FAIL; baseline is 2.15981682990% |

Al remains accurate but is rougher than the bare Worker-4 envelope. H2 misses the baseline by 0.79195 percentage points. Blind aggregate summary relative error is **0.736221568088** (aggregate only). $\min T_P=0.03032505158$ Ha. Gate 2 is **FAIL (diagnostic_after_gate1_fail)**.

## 5. Train-only Be/Ne $4\pi r^2\rho_{SCF}$ peaks

The diagnostic in `synth_b_shell_analysis.json` uses the same prominence rule as Stage 1 ($10^{-4}$ of the maximum). Be has 34 sampled extrema, dominated by $(r,n)=(0.3001686,5.9034040)$; Ne has 90, dominated by $(0.1110504,23.6235906)$. These are oscillatory/nonconverged fields, not physical K/L pairs. References have Be peaks $(0.2695091,3.9226284)$ and $(2.0431027,0.8005146)$, and Ne peaks $(0.1034445,10.8277488)$ and $(0.6523037,7.8760862)$. **No physical shell formation is claimed.** Be's gate convergence flag at the function-evaluation limit does not make its ripples shell evidence; Ne is nonconverged.

## 6. Rejected structural trial 2 (no further tuning)

Trial 2 made $H_8$ an explicit gapless fraction, $E_P=\int tH_8F(Y)$, and replaced radial vW by the continuum-equivalent symmetric form $-\frac12\int\psi L\psi$ with exact potential $-(L\psi+L^*\psi)/(4\psi)$. Its independent radial/3D FD4 errors were $7.54217684411\times10^{-12}$ and $3.34555434977\times10^{-13}$, and Gate 0 passed with structural SHA `a2d96af213e3a4a58c661ed3b7441df12fbb3defee9bbdb505de253f205b7845`. However, Gate 1 terminated with `LinAlgError: singular matrix`. Diagnostic Gate 2 still failed (Al 2.64527%, H2 2.64128%, blind aggregate 0.724937506150). This repair is therefore rejected rather than hidden behind the better trial-1 result.

## 7. Reproducibility artifacts

- `synth_b_adjoint_checks.json`: independent FD4 values and operator audit.
- `synth_b_shell_analysis.json`: full train-only peak lists and convergence statuses.
- Member scripts and both trial reports: `.ultramath/smy1n1d3i/m2/`.

No verifier/reference edits, Stage-1 overwrites, benchmark fitting, parameter sweeps, blind pointwise inspection, KS solver, `/tmp`/`/dev/shm`, or Gate-3 run was used.
