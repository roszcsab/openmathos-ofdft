# Stage-2 synthesis B — minimax bulk / rational single-orbital tail

## 0. Final status and artifacts

**Final machine result: Gate 0 PASS, Gate 1 PASS, Gate 2 FAIL (one aggregate only).** All four train and all four blind DFTpy SCFs converged monotonically. Train mean energy error and both blind aggregates pass. The only failed LKT comparison is train mean $D_0$: $4.4775788251\%$ versus the required $4.3319215780\%$. This is an honest nearest miss, not a strict-success claim. Gate 3 is `NOT_RUN (halted_by_failed_gate)` and the Gate-3 budget remains untouched.

Final files:

- candidate: `round8_solids_v3/candidates/synth_b.py`
- machine report: `runs/round8/synth_b_report.json`
- notes: `round8_solids_v3/stage2_synthesis/synth_b_notes.md`

The final evaluation was exactly

```bash
python3 verifier/evaluate_candidate.py round8_solids_v3/candidates/synth_b.py --round round8 --suite solids_v3
```

No `--allow-gate3` flag was used. Reference integrity is `OK (40/40)` and `operator_import_check.status == "OK"`. The candidate has `empirical_parameters=[]`, `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, and `is_baseline_control=False`. It returns the Schema-2.0 tuple $(T_s,v_s,v_s-v_{\rm vW},v_s-v_{\rm TF})$. All differential, divergence, integration, and adjoint operations are imported from `verifier.operators`; TF/vW helpers are imported from `verifier.schema`. There are no custom stencils, splines, quadratures, or Helmholtz solves.

Fingerprints reproduced from both the final module and machine JSON:

- structural SHA-256: **`ac6a3c1d7092cb8dbed3da80ce60052a768ae7371193f74875f79522942e3223`**
- exact symbolic-expression SHA-256: **`ef1e8fb00e62c81064f314d8489b5218eb3e2e51a51bcca21793cd71f92cb8a7`**
- neither structural SHA duplicates tf_vw9, LKT, or WT.

No blind reference file was opened. Every blind number below is an aggregate scalar from the final machine JSON. No constant or exponent was chosen by a train/blind threshold sweep.

## 1. Analytic construction

Define

$$
C_F=(3\pi^2)^{2/3},\qquad C_{\rm TF}=\frac{3}{10}C_F,\qquad
S=s^2=\frac{|\nabla\sqrt\rho|^2}{C_F\rho^{5/3}},
$$

$$
z=\frac{\tau_{\rm vW}}{\tau_{\rm TF}}=\frac{5S}{3},\qquad
w(z)=\frac1{1+z^2},\qquad G(S)=(1+3\pi^2S^2)^{-1/8}.
$$

The functional is

$$
T_s[\rho]=\frac12\int|\nabla\sqrt\rho|^2\,d^3r+
\int\tau_{\rm TF}F(S)\,d^3r,
$$

with

$$
F(S)=G(S)\left[w\,H_*(S)+(1-w)R(S)\right],
$$

$$
H_*(S)=\operatorname{sech}(a_*\sqrt S),\qquad
R(S)=\left(1+\frac{80}{27}S\right)^{-1/2}
=\left(1+\frac{16}{9}z\right)^{-1/2}.
$$

The tail bridge is centered at the exact single-orbital crossover $z=1$, not at a benchmark-derived density or material threshold. Since $1-w=O(S^2)$ and $G-1=O(S^2)$, $F=H_*+O(S^2)$ about a UEG and the bridge/tail factors do not change its quadratic response.

### 1.1 Exact minimax Lindhard constant

For $H=1+c_1S+O(S^2)$, the quadratic response is $K_s/K_{\rm TF}=1+B\eta^2$ with $B=3+1.8c_1$. For $H_*=\operatorname{sech}(a_*\sqrt S)$,

$$
B=3-0.9a_*^2.
$$

Let $K(\eta)=1/F_{\rm Lind}(\eta)$. The absolute-minimax linear-response approximation balances the errors at $\eta=1$ and $\eta=3$. Since $K(1)=2$ and $K(3)=[1/2-(2/3)\log2]^{-1}$,

$$
B_*-1=-(1+9B_*-K(3))
\quad\Longrightarrow\quad
\boxed{B_*=\frac{K(3)}{10}
=\frac1{10(1/2-(2/3)\log2)}
=2.6383915780669254}.
$$

Therefore

$$
\boxed{a_*=\sqrt{(3-B_*)/0.9}=0.6338668120995088}.
$$

This uses exact Lindhard response only. The resulting machine Lindhard relative $L^2$ is $0.0894295783$.

### 1.2 GEA2 and single-orbital tail

The rational factor is $R(z)=(1+16z/9)^{-1/2}$, so $R_z(0)=-8/9$. In $\tau_{\rm vW}$ units, the explicit gradient coefficient is $1+R_z=1/9$, the exact GEA2 vW coefficient. Substitution of $z=5S/3$ gives the coefficient $80/27$ in $R(S)$; it is not fitted. At large $S$, $w\to0$ and $F\sim GR$, giving a smooth algebraic single-orbital tail without a sharp cliff or a Nyquist-only $Q^4$ switch.

The integrated Pauli energy is nonnegative because $G,w,H_*,R>0$. No pointwise potential positivity is claimed. An independent 250000-point scan over $S\in[10^{-10},10^{14}]$ of

$$
C_\psi=\frac12+\frac3{10}F_S
$$

gave a strictly positive sampled minimum $0.21842623795304394$ at $S=0.19708845210360534$.

The implemented Pauli potential is the derivative of the same discrete energy:

$$
v_P=v_{\rm TF}(F-SF_S)+\frac{G_{\psi}^*(0.6F_S\nabla\sqrt\rho)}{2\sqrt\rho},
$$

where $G_{\psi}^*$ is `radial_grad_adjoint` radially and `-grid3d_div` on periodic 3D grids. The vW energy uses the actual discrete sqrt-density expression and its matching radial/periodic adjoint.

## 2. Independent adjoint checks

These are independent of Gate 0. Each uses the centered fourth-order stencil

$$
D_4E=\frac{E(-2h)-8E(-h)+8E(h)-E(2h)}{12h}
$$

with a nonzero-mean variation and standardized integration weights.

| check | $h$ | $D_4E$ | $\int v_s\eta$ | relative error |
|---|---:|---:|---:|---:|
| radial | $2\times10^{-6}$ | 256.19725209728256 | 256.1972521061273 | $3.45231\times10^{-11}$ |
| periodic 3D | $10^{-5}$ | 643.72692046390500 | 643.72692046317930 | $1.12728\times10^{-12}$ |

The radial test used 72 logarithmic points on $[0.02,15]$, $\rho=e^{-r}[1+0.15\cos^2(0.7r)]+0.02e^{-0.3r}$, and $\eta=0.3+0.2\sin(0.8r)e^{-0.1r}$. The periodic test used an anisotropic $9\times10\times11$ grid with smooth nonzero-mean trigonometric density and variation. The final official Gate-0 FD4 error is smaller: $1.64553\times10^{-13}$.

## 3. Gate 0 machine results

All seven checks pass.

| check | final machine result |
|---|---|
| coordinate scaling | PASS, max relative error $6.73768\times10^{-16}$ |
| 21-Bohr size consistency | PASS, absolute error 0 |
| FD4 functional derivative | PASS, relative error $1.64553\times10^{-13}$ |
| Schema-2.0 decomposition | PASS |
| exact UEG/TF limit | PASS |
| Lindhard positive response | PASS, relative $L^2=0.0894295783$, $\min K_s/K_{\rm TF}=1.0263839165$ |
| adversarial logging | PASS; sampled $\inf v_P=-6.8110894108$, $\inf v_{\rm TF\ excess}=-983.7071796061$; both claims are `False` |

Lindhard low-$q$, crossover, and high-$q$ relative errors are respectively $0.3224260423$, $0.3327616609$, and $0.0520548779$.

## 4. Gate 1 machine results

**PASS.** Train mean static error is $0.06421675315132633$, strictly below tf_vw9 ($0.0646656155$) and LKT ($0.0643219818$). Blind aggregate mean is $0.061573081929959965$, also below the required $0.0653222502$. Train mean Euler residual is $3.8547096667$; blind aggregate Euler residual is $7.4634365175$. All potentials are finite and every evaluated system satisfies $T_s\ge T_{\rm vW}$; $\min T_P=0.205737$ Ha.

Train per-system values:

| system | static $T$ error % | Euler $L^2$ | `vP_grad_L2` | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 0.9861281 | 2.2163789 | 15.2986586 | 2.3841773 |
| Al_bcc | 1.1945146 | 1.5892680 | 11.3315481 | 1.1864214 |
| Si_diamond | 9.5731574 | 7.2856916 | 22.7590263 | 9.8295209 |
| Al4_cluster_box | 13.9329012 | 4.3275002 | 18.8160946 | 1.8679175 |

## 5. Gate 2 machine results and exact miss

Every train and blind system is finite, converged, and energy-monotone.

| train system | $D_0$ % | signed $dE$ (meV/atom) | iterations | converged / monotone |
|---|---:|---:|---:|---|
| Al_fcc | 2.6488634 | +62.6533762 | 28 | yes / yes |
| Al_bcc | 2.6435027 | +100.7876755 | 31 | yes / yes |
| Si_diamond | 6.3843063 | +2660.9544310 | 29 | yes / yes |
| Al4_cluster_box | 6.2336429 | +2042.2332983 | 69 | yes / yes |
| **mean** | **4.4775788251** | **mean $|dE|$ 1216.6571953** | | all / all |

Blind **aggregate only**: four systems evaluated, all converged and monotone, mean $D_0=3.2575166747\%$, mean $|dE|=1634.4046106485$ meV/atom.

Against the strict LKT bars:

- train $D_0$: **FAIL**, $4.4775788251>4.3319215780$%, a miss of $0.1456572471$ percentage points;
- train mean $|dE|$: PASS, $1216.6571953<1259.0739473$ meV/atom;
- blind $D_0$: PASS, $3.2575166747<3.3057953112$%;
- blind mean $|dE|$: PASS, $1634.4046106<1764.3492193$ meV/atom.

All aggregate comparisons against tf_vw9 pass. The Al phase ordering remains wrong: bcc-minus-fcc is $+19.8270918$ meV/atom versus reference $-18.3072075$ meV/atom (absolute error $38.1342993$ meV/atom). This is disclosed and is not used as evidence of Gate-3 readiness.

## 6. Withdrawal and failure list

No withdrawn file remains in `candidates/`; the only synthesis modules there are `synth_a.py` and `synth_b.py`. Diagnostic report copies and withdrawn code are under `.ultramath/smy35vw9j/m2/`, outside the candidate directory.

1. **Vacuum-mask implementation error** — the first nonlocal prototype left $\Phi(0)=1/2$ times `safe=1` unmasked in exact vacuum. Gate 0 failed size consistency before Gates 1/2. The active-density mask was fixed and independently checked on two compact bumps. Preserved report: `synth_b_mask_failure_report.json`.
2. **Always-on $G/9$ two-pole screen** — Gate 0/1 PASS, Lindhard $0.0584413$, train/blind static $0.0119353/0.0289567$. Gate 2 failed: fcc $D_0=12.1075\%$, bcc $56.4144\%$, Si converged at $4.5065\%$ but with large energy error, Al4 timeout. Preserved report: `synth_b_screened_mix_report.json`.
3. **$\lambda$-gated $G/9$ screen** — Gate 0/1 PASS, Lindhard $0.0584413$, train/blind static $0.0119208/0.0287499$. Gate 2 failed with fcc $12.4184\%$, bcc $47.4292\%$, Si $34.9463\%$, and Al4 timeout. Preserved report: `synth_b_gated_screen_report.json`.
4. **Re-solved $1/9$ response floor** — raised train-Al Nyquist response from $0.00517$ to $0.22642$ and Gate-0 Lindhard to $0.0473334$; Gate 1 passed at $0.0119051/0.0303186$. Nevertheless fcc converged to a wrong $46.5949\%$ minimum, bcc reached $46.3122\%$, Si $10.8572\%$, and Al4 timed out. Preserved report: `synth_b_response_floor_1over9_report.json`.
5. **Unified singlet $1/2$ response floor** — Nyquist $1.00149$, Lindhard $0.17034$, Gate 1 PASS at $0.0134316/0.0362049$. Si improved to $D_0=3.81509\%$, but fcc/bcc were $10.8283\%/21.2313\%$ and Al4 timed out. Withdrawn for metallic minima and vacuum failure. Preserved report: `synth_b_singlet_floor_report.json`.
6. **Direct global-$L^2$ sech substitution** — all eight SCFs converged, proving that removing $Q^4$ repairs convergence, but Gate 1 failed ($0.0819848/0.0744867$) and Gate 2 aggregates also failed: train $D_0=4.95025\%$, blind $D_0=3.49663\%$. Preserved report: `synth_b_global_l2_report.json`.
7. **Early-activated rational tail using the $\gamma S^2$ bridge** — Gate 0/1 PASS, all eight SCFs converged, and energy aggregates improved, but both density aggregates failed: train $D_0=4.89709\%$, blind $D_0=3.40532\%$. Preserved report: `synth_b_rational_tail_report.json`.
8. **Rational factor applied without the uniform inverse-vW envelope** — rejected in train-only preflight at $0.0651428$ mean static error; no CLI evaluation was run. The final construction applies $G$ to the whole bridge and moves the tail crossover to the analytic $z=1$ condition.

The final $z=1$ rational-tail module is therefore retained as the best robust accuracy candidate, but it is **not** Gate-3 eligible because its train mean $D_0$ remains above the strict bar.
