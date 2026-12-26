# Round 8 Worker 3 — two-fluid / curvature-envelope KEDFs

## 0. Verdict

Four zero-fit, structurally distinct candidates were evaluated through the required Verifier v3.0 `--suite solids_v3` CLI. **None is an overall success or Gate-3 eligible.** All pass Gate 0 with Lindhard relative $L^2\simeq0.041883$ and exact size consistency. The unregulated port fails Gate 1. The other three pass Gate 1 and beat both static-energy baselines, but every candidate fails Gate 2 DFTpy SCF. No `--allow-gate3` run was made.

The strongest frozen-density result is `w3_twofluid_kinetic`: train mean static $T_s$ error **3.908344%**, blind aggregate **3.655103%**, with positive $T_P$ on all systems. This is a useful Stage-2 mechanism, not a converged KEDF: its Gate-2 bulk SCFs hit 199 iterations, its cluster times out, and its blind aggregate Euler residual is large. `w3_twofluid_qs4` is the second static candidate (train **4.213245%**, blind **4.349034%**), but also fails SCF.

Machine-generated reports are in `runs/round8/`; extracted report-only values are in `machine_summary.json`. No blind reference file was opened or inspected.

## 1. Common analytical construction

### 1.1 Attained two-fluid envelope

For fixed dimensionless orthogonality cost $P$, split $\rho$ into fractions $f\rho$ and $(1-f)\rho$ and minimize the bulk TF/orthogonality model. With $y=P/P_0$, the attained fraction and energy envelope are

$$f=1-\frac25y^{3/2},\qquad F(y)=\frac{25y-4y^{5/2}}{21}.$$

Thus

$$T_s[\rho]=T_{\rm vW}[\rho]+C_{\rm TF}\int \rho^{5/3}F(y[\rho])\,d^3r,$$

with

$$F(1)=1,\qquad F_y(1)=\frac57,\qquad F_{yy}(1)=-\frac57.$$

The identity $F_{yy}(1)=-F_y(1)$ cancels the $c^2q^2$ term in quadratic response.

Define $u=R\rho$, $R=(1-\nabla\!\cdot\ell^2\nabla)^{-1}$, and

$$q=1-\frac{\rho}{u},\qquad \ell^{-2}=\frac4\alpha k_F^2+2|\nabla\ln\rho|^2,\qquad Y(q)=e^{cq+dq^2}.$$

For a UEG perturbation, $q=(R_q-1)\delta\rho/\rho_0+O(\delta\rho^2)$, where $R_q=(1+\alpha\eta^2)^{-1}$ and $\eta=q_{\rm wave}/(2k_F)$. The exact total response is

$$\frac{K_s}{K_{\rm TF}}=1+3\eta^2+\frac{15c}{7}(R_q-1)+\frac{9d}{7}(R_q-1)^2.$$

Exact UEG/GEA2, GEA4, high-$q$ vW, and the exact high-$q$ constant $-3/5$ impose

$$c\alpha=\frac{56}{45},\qquad 15c+9d=\frac{56}{45\alpha^2},\qquad 1-\frac{15c}{7}+\frac{9d}{7}=-\frac35.$$

The positive large-$\alpha$ branch gives the exact constants used unchanged in all four modules:

$$\alpha=\frac{5+2\sqrt6}{3},\qquad c=\frac{56}{15}(5-2\sqrt6),\qquad d=\frac{28}{45}(48-20\sqrt6).$$

The response is strictly positive for $x=\eta^2\ge0$:

$$\frac{K_s}{K_{\rm TF}}-1=\frac{x\left[\frac13+\left(\frac8{45}+\frac{2\alpha}{3}\right)x+3\alpha^2x^2\right]}{(1+\alpha x)^2}>0\quad(x>0).$$

### 1.2 Four structural regulators

All regulators are smooth, use $O(1)$ exponents, and differ from $Y(q)$ only at quartic or higher order about a UEG. Consequently all four retain the complete quadratic Lindhard response above.

- **Port:** $y=Y(q)$.
- **Algebraic $s^4$:** with $S=|\nabla\ln\rho|^2/(4k_F^2)$ and $\gamma=3\pi^2$,

  $$y=Y(q)h(S),\qquad h(S)=(1+\gamma S^2)^{-1/4}.$$

  Since $S=O(\varepsilon^2)$, $h=1+O(\varepsilon^4)$. In steep single-orbital tails $h\to0$, giving pure vW smoothly.

- **Curvature-modulated $s^4$:**

  $$D=S^2e^{-q}+\frac{q^4}{1+e^q},\qquad y=Y(q)(1+\gamma D)^{-1/4}.$$

  Both terms of $D$ are $O(\varepsilon^4)$. Negative-curvature maxima enhance one-orbital suppression; positive-curvature interstitial regions reduce the $S$ penalty.

- **Bounded kinetic overlap:** with $\tau_{\rm vW}=|\nabla\sqrt\rho|^2/2$, $\tau_{\rm TF}=C_{\rm TF}\rho^{5/3}$,

  $$z=\frac{R\tau_{\rm vW}}{\tau_{\rm TF}},\qquad y=\frac{e^{cq+dq^2-16q^4}}{1+z^2}.$$

  Here $z=O(\varepsilon^2)$ and $q^4=O(\varepsilon^4)$. The $16q^4=(2q)^4$ factor is the inherited filtered-packet scale $|q|=1/2$, not a fitted constant.

Since $d<0$, $\log Y$ has maximum $-c^2/(4d)$, so all four constructions satisfy

$$0<y\le y_{\max}=e^{-c^2/(4d)}=1.05943742197.$$

Hence $F(y)>0$ and $T_P=T_s-T_{\rm vW}\ge0$. For the algebraic regulators the effective vW coefficient is exactly one. For the kinetic overlap,

$$\left|\frac{d}{dz}(1+z^2)^{-1}\right|=\left|\frac{2z}{(1+z^2)^2}\right|\le\frac{3\sqrt3}{8},$$

and positivity/constant preservation of $R$ give the rigorous local coefficient bound

$$C_{\rm vW}\ge1-\frac{25}{21}y_{\max}\frac{3\sqrt3}{8}=0.1808038204>0.$$

There is no global $\rho_0=N/V$. Exact vacuum has $\ell^2=0$, so separated compact supports decouple. All modules declare `empirical_parameters=[]`, `claims_vP_nonnegative=False`, and `claims_vTF_excess_nonnegative=False`.

### 1.3 Exact discrete adjoints and radial repair

Every differential, integration, Helmholtz, face-gradient, and adjoint operation comes from `verifier.operators`; TF and standardized vW helpers come from `verifier.schema`. No custom stencil, spline, quadrature, `np.gradient`, or trapezoidal integration appears in a candidate.

Round 7 integrated the $\sqrt\rho$ radial vW energy but substituted the standardized logarithmic potential into $v_s$, causing a $1.7\%$ independent radial FD mismatch. Here $v_s$ uses the actual discrete $\sqrt\rho$ energy adjoint in radial and 3D evaluation. The standardized vW potential is used only to form the required physical Pauli slot $v_P=v_s-v_{\rm vW}$; on periodic grids the two vW potentials coincide.

Independent nonzero-mean radial FD4 checks (`adjoint_checks.json`) give:

| Candidate | Radial FD4 relative error |
|---|---:|
| port | $1.17143\times10^{-11}$ |
| algebraic $s^4$ | $5.32794\times10^{-11}$ |
| curvature $s^4$ | $2.40553\times10^{-11}$ |
| kinetic overlap | $7.44924\times10^{-11}$ |

Thus the inherited radial log/sqrt defect is removed. A train-grid diagnostic on algebraic $s^4$ also gave 3D directional-adjoint residuals $1.20$–$3.76\times10^{-11}$ on Al fcc/bcc/Si and $1.99\times10^{-11}$ on Al$_4$; the SCF failures are not explained by a simple frozen-grid adjoint error.

## 2. Gate 0 machine results

All reports have reference integrity `OK (40/40)`, `operator_import_check: OK`, zero empirical parameters, exact UEG/TF, and structural SHAs distinct from all three prohibited baseline SHAs.

| Candidate | Structural SHA-256 | Scaling | Size error | 3D FD4 | Lindhard $L^2$ | Low / cross / high | min $K_s/K_{\rm TF}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| port | `d7b2c015bc30e51008e1af0c8faeeef8d23b42d5db0d0cf87c5054a0c0f58930` | $5.0564\times10^{-16}$ | 0 | $1.18199\times10^{-12}$ | 0.0418831030 | 0.147649 / 0.185025 / 0.00903135 | 1.0186543 |
| algebraic $s^4$ | `f9e91b96c1cb8250c464b38ffee0c80e49c3b16fba168b0d2e1457ba4b1d308f` | $5.0564\times10^{-16}$ | 0 | $2.63936\times10^{-13}$ | 0.0418830368 | 0.147649 / 0.185025 / 0.00903109 | 1.0186543 |
| curvature $s^4$ | `7f933b5ca2f7c6ea730f048c63b197cc8258ca798a982a761cfe34d8f8e842bd` | $5.0564\times10^{-16}$ | 0 | $2.98291\times10^{-13}$ | 0.0418830348 | 0.147649 / 0.185025 / 0.00903109 | 1.0186543 |
| kinetic overlap | `e02f4399b7af1b126ffeebccdcc36b4d545f5d4019eeb6a104ebebd617a0733c` | $5.0564\times10^{-16}$ | 0 | $1.47932\times10^{-12}$ | 0.0418830780 | 0.147649 / 0.185025 / 0.00903128 | 1.0186543 |

All pass the binding $10^{-10}$ FD tolerance. Algebraic and curvature $s^4$ also meet the campaign's stretch $10^{-12}$ target; port and kinetic narrowly exceed that stretch target and this is not hidden. The common adversarial nonperiodic scan logs a sampled $\inf v_P\approx-1.7672\times10^6$ and $\inf v_{\rm TF\ excess}\approx-1.7682\times10^6$. No positivity is claimed, so Gate 0 passes, but this extreme-grid behavior is a remaining numerical/physical limitation. It is not used as evidence of smoothness.

## 3. Gate 1 frozen local-PP static results

Thresholds are train/blind mean static error below 6.466562% / 6.532225% (tf_vw9); LKT's corresponding values are 6.432198% / 6.615171%. Blind entries below are aggregate scalars only.

| Candidate | Gate 1 | Train mean | Blind mean | Train Euler $L^2$ | Blind Euler $L^2$ | min $T_P$ (Ha) |
|---|---|---:|---:|---:|---:|---:|
| port | **FAIL** | 11.087301% | 9.803252% | 3.89767 | 105.87384 | +0.207098 |
| algebraic $s^4$ | **PASS** | 4.445052% | 4.707443% | 7.32838 | 436.62307 | +0.205608 |
| curvature $s^4$ | **PASS** | 4.213245% | 4.349034% | 7.67241 | 440.09341 | +0.205715 |
| kinetic overlap | **PASS** | **3.908344%** | **3.655103%** | 4.32365 | 261.58253 | +0.206787 |

The static passes do **not** imply good Euler potentials: all blind aggregate Euler residuals are much larger than LKT's 6.98647. This is an important nearest-miss limitation.

### 3.1 Train per-system diagnostics

Each cell is static $T_s$ relative error / exact local Euler $L^2$ / $vP_{\rm grad}\,L^2$.

| Candidate | Al fcc | Al bcc | Si diamond | Al$_4$ cluster |
|---|---|---|---|---|
| port | 1.849220% / 1.49974 / 2.05916 | 2.030239% / 1.01002 / 1.52147 | 16.784008% / 9.17101 / 10.15956 | 23.685738% / 3.90990 / 8.79382 |
| algebraic $s^4$ | 0.556117% / 2.87984 / 22.71976 | 0.402163% / 1.72364 / 13.60823 | 5.586802% / 8.20576 / 30.65626 | 11.235128% / 16.50429 / 136.40412 |
| curvature $s^4$ | 0.843353% / 3.03007 / 23.19920 | 0.728690% / 1.84060 / 14.05908 | 4.681850% / 8.46530 / 31.58890 | 10.599089% / 17.35366 / 144.40537 |
| kinetic overlap | **0.510429%** / 1.65541 / 6.90272 | **0.374321%** / 1.19503 / 5.31849 | **4.362488%** / 8.98545 / 29.97033 | **10.386140%** / 5.45868 / 30.81364 |

The local algebraic penalties improve static energies but make cluster potentials much rougher. The kinetic overlap cuts Al$_4$ $vP_{\rm grad}\,L^2$ from 144.41 to 30.81 and its Euler residual from 17.35 to 5.46, explaining why it is the more useful Stage-2 mechanism despite its SCF failure.

## 4. Gate 2 DFTpy 2.2.0 results

Each train cell is signed $\Delta E_{\rm tot}$ in meV/atom / $D_0$ (%) / iterations / machine outcome. `flag1` and `flag2` denote nonconverged DFTpy optimizer flags, not verifier edits. A timeout has no density or energy metric.

| Candidate | Al fcc | Al bcc | Si diamond | Al$_4$ cluster |
|---|---|---|---|---|
| port | -30862.96 / 86.1938 / 199 / flag2 | **+241.32 / 2.7811 / 34 / PASS** | -40742.29 / 85.6601 / 199 / flag2 | timeout |
| algebraic $s^4$ | -993.47 / 18.1200 / 20 / flag1 | -18476.77 / 53.8096 / 52 / flag1 | -2491.12 / 14.2806 / 10 / flag1 | +2577.22 / 9.8510 / 2 / flag1 |
| curvature $s^4$ | -2152.41 / 26.2513 / 20 / flag1 | -16456.73 / 48.8521 / 54 / flag1 | -992.43 / 8.2509 / 10 / flag1 | +2148.95 / 8.7939 / 3 / flag1 |
| kinetic overlap | -15658.46 / 51.3649 / 199 / flag2 | -19276.72 / 48.1208 / 199 / flag2 | -41255.81 / 83.2917 / 199 / flag2 | timeout |

All listed train energies are monotone. Only the unregulated port's Al bcc run converges. Aggregate metrics are:

| Candidate | Gate 2 | Train mean $D_0$ / mean $|\Delta E|$ | Blind mean $D_0$ / mean $|\Delta E|$ | Blind convergence / monotonicity |
|---|---|---:|---:|---|
| port | **FAIL (diagnostic after Gate 1)** | undefined (cluster timeout) | undefined | false / false |
| algebraic $s^4$ | **FAIL** | 24.0153% / 6134.64 meV/atom | 18.3013% / 3557.03 meV/atom | false / true |
| curvature $s^4$ | **FAIL** | 23.0371% / 5437.63 meV/atom | 23.0505% / 5273.36 meV/atom | false / true |
| kinetic overlap | **FAIL** | undefined (cluster timeout) | undefined | false / false |

These are far from the required LKT bars (train $D_0<4.3319%$, $|\Delta E|<1259.07$ meV/atom; blind $D_0<3.3058%$, $|\Delta E|<1764.35$ meV/atom), quite apart from nonconvergence. Gate 3 is `NOT_RUN (halted_by_failed_gate)` for every candidate.

## 5. Failure diagnosis and Stage-2 disposition

1. **Unregulated curvature is insufficient on semiconductors/clusters.** The port retains too much TF-like Pauli energy on Si and Al$_4$ (static errors 16.78% and 23.69%) and collapses in SCF.
2. **Local $s^4$ suppression fixes frozen energies, not stability.** Algebraic and curvature-modulated regulators pass Gate 1, but early flag1 line-search exits and large final density errors show that static accuracy does not regularize the optimization landscape. Curvature modulation improves means but not convergence.
3. **A positive vW floor is necessary, not sufficient.** The kinetic overlap has a proven coefficient floor $0.1808$ and markedly smoother frozen potentials than local $s^4$, yet bulk SCFs still run to 199 iterations with large density contraction/collapse. One cannot attribute this failure to an anti-diffusive vW sign or to a frozen-grid adjoint mismatch.
4. **Euler residual remains the key warning.** Even the best static candidate has blind aggregate Euler $L^2=261.58$, far above LKT. Stage 2 should optimize the potential/response mechanism, not merely interpolate static energies.
5. **Recommended mechanisms only:** `w3_twofluid_kinetic` for its static accuracy and relatively smooth Al$_4$ potential; `w3_twofluid_qs4` for its independent smooth algebraic channel. Neither should be presented as a passing functional or sent directly to Gate 3.

### Withdrawal list

- `w3_twofluid_port` is withdrawn as a standalone Stage-2 candidate (Gate 1 and Gate 2 fail); it remains the faithful analytical control.
- All three Gate-1-passing candidates are withdrawn from **strict-success/Gate-3 consideration** because Gate 2 fails. They are retained only as zero-fit synthesis mechanisms.
- No prototype was retained with benchmark-fitted or otherwise non-defensible constants, and no numerical parameter sweep was performed.

## 6. Reproducibility and compliance

Candidate paths and authentic reports:

- `round8_solids_v3/candidates/w3_twofluid_port.py` → `runs/round8/w3_twofluid_port_report.json`
- `round8_solids_v3/candidates/w3_twofluid_s4.py` → `runs/round8/w3_twofluid_s4_report.json`
- `round8_solids_v3/candidates/w3_twofluid_qs4.py` → `runs/round8/w3_twofluid_qs4_report.json`
- `round8_solids_v3/candidates/w3_twofluid_kinetic.py` → `runs/round8/w3_twofluid_kinetic_report.json`

Each was run as:

```bash
python3 verifier/evaluate_candidate.py round8_solids_v3/candidates/<stem>.py --round round8 --suite solids_v3
```

No verifier/control/reference file or prior-round directory was edited; no custom DFTpy/KS solver was created; no blind file was read; no Gate-3 flag was passed; no `/tmp` or `/dev/shm` file was used. `check_adjoints.py`, `adjoint_checks.json`, `extract_metrics.py`, and `machine_summary.json` are the Worker-3 diagnostic artifacts. One initial kinetic CLI invocation was cut off by an outer 300 s command limit before producing a report; the cited report is from the subsequent complete invocation under the verifier's unchanged per-system limits.
