# Round 7 constructive campaign report: five Stage-1 tracks, two Stage-2 syntheses, and Gate 0–2 synthesis

## 0. Scope, compliance, and bottom line

Round 7 followed `ULTRAMATH_RULES.md` (Schema 2.0, Verifier v2.1) with five Stage-1
workers and a 2-worker Stage-2 synthesis pass on `moonshotai/kimi-k3.1-pro`
(maximum reasoning effort). `verifier/` and `reference_data/` were read-only;
`reference_integrity` is `OK (9/9 files)`. No worker passed `--allow-gate3`, no
runtime Kohn–Sham solver was used, and blind results are quoted only as
aggregates.

**Bottom line:** all **24 evaluated candidate modules** pass Gate 0
(`operator_import_check: OK`, `empirical_parameters=[]` declared on every
module, none duplicating the `tf_vw9` structural SHA). Of these, **17 are
submitted zero-fit candidates** (4 Worker 1, 2 Worker 2, 3 Worker 3, 2 Worker 4,
4 Worker 5, and 2 Stage-2 syntheses) and **7 are traceability prototypes**
retained alongside them: two pre-repair Worker-2 prototypes
(`m2_qcurv_tanh.py`, `m2_longscreen_quartic.py`, symbolically the same
families as their repaired versions), two Worker-4 prototypes
(`m4_twofluid_envelope.py`, `m4_twofluid_quadratic.py`), and three Worker-3
prototypes explicitly **withdrawn as not defensibly zero-fit**
(`worker3_jgm_oddgap.py`, `worker3_jgm_odds.py`, `worker3_jgm_varfloor.py`).
None of the 17 submitted zero-fit candidates passes Gate 1 and Gate 2
together, so **Gate 3 was not run** and `runs/round7/gate3_budget.json` remains
`entries: []` (`0 / 3` used).
The campaign produced strong analytic mechanisms and clear nearest misses—
notably exact multi-pole Lindhard response, exact two-fluid GEA4 response, and
large frozen-3D gains—but no functional simultaneously achieved atomic Gate-1
convergence/accuracy, blind transfer, smooth `v_P`, and physical K/L shells.

Machine reports are in `runs/round7/*_report.json`; the 25-row aggregate table
(24 candidates plus `tf_vw9`) with report paths, report hashes, full structural
SHA-256s, and metrics is `round7_full_constructive/summary_r7.csv`.

## 1. Stage-1 analytical derivations and outcomes

### 1.1 Worker 1 — exact damped three-pole quadratic Lindhard kernel

Final candidates: `m1_damped3_bare.py`, `m1_damped3_algebraic.py`,
`m1_damped3_decoupled.py`, `m1_damped3_sech_tail.py`.

For a source $f=\rho^{5/6}\phi(S)$ and self-adjoint
$R=(1-\nabla\!\cdot\ell^2\nabla)^{-1}$,

$$T_s=T_{\rm vW}+C_{\rm TF}\int f\,(C_1R+C_2R^2+C_3R^3)f\,d^3r.$$

With $D(x)=(1+\alpha x)^3$, $x=\eta^2$, the rational symbol is

$$\widehat K(x)=\frac{1-(3\alpha-32/15)x+(3\alpha^2+32/225-3\alpha(32/15))x^2}{D(x)}.$$

Exact conditions $\widehat K(0)=1$, UEG/GEA2, GEA4, and
$\widehat K(1)=-3/5$ yield the cubic
$-\frac35\alpha^3-\frac{24}{5}\alpha^2+\frac85\alpha+\frac{88}{225}=0$ with
unique positive root $\alpha=0.4761291249010596$ and
$(C_1,C_2,C_3)=(-9.81437,18.14816,-7.33379)$. SymPy proves
$K_s/K_{\rm TF}\ge1$ for all $\eta\ge0$. The kernel is signed (global
$T_P\ge0$ is not claimed), and the repeated-resolvent adjoint uses exact
`verifier.operators` grad-dot products.

Best retained candidate `m1_damped3_algebraic`:
- Gate 0 PASS; Lindhard `rel_L2 = 0.08110` (vs. `tf_vw9` `0.82840`),
  scaling $5.06\times10^{-16}$, size error 0, FD4 $2.07\times10^{-12}$.
- Gate 1: all train SCFs converge monotonically, mean normalized train density
  `0.8284 < 1`, $T_P\ge0.2916$ Ha, static He/Be/Ne
  `10.53% / 5.32% / 10.73%`, blind static `14.16%`, blind density `0.3115`
  vs. baseline `0.2304`; Gate 1 FAIL.
- Gate 2: `Al 11.04%`, `H2 15.24%`, blind `22.45%`; `Al vP_grad_L2 = 1.92e4`;
  no Be/Ne L-shell peaks.
The `bare` variant gives `Al 4.35%`; the decoupled-screen variant cuts `H2` to
`3.09%` but hits a radial `LinAlgError`; the sech/tail variant violates
$T_P\ge0$.

### 1.2 Worker 2 — Helmholtz curvature $\tilde q$ and screened-$s$ filtered-TF

Final candidates: `m2_qcurv_filtered_tf.py`,
`m2_longscreen_quartic_filtered_tf.py`.

The repaired energy uses filtered densities rather than local $t$:

$$T_s=T_{\rm vW}+\int B\,F(A/B)\,d^3r,\qquad
A=S_\ell w,\quad B=S_\ell t,\quad w=\tau_{\rm vW},\quad t=\tau_{\rm TF}.$$

With $G=F-F_zz$, ratio adjoints are $H=S(F_z)$ and $J=S(G)$, giving
$C_w=1+H\ge1-b$ whenever $-b\le F_z\le0$ (analytic $1/81$ floor for the
curvature gate). Exact log-density adjoints are used throughout.

- `m2_qcurv_filtered_tf`: screen
  $\ell^{-2}=k_F^2+2|\nabla\ln\rho|^2$, $u=S\rho$, $\tilde q=1-\rho/u$;
  $\delta=\delta_0e^{\tilde q}$, $F=(1-\tanh[k(\delta)z-\delta])/(1+\tanh\delta)$
  with $k=b(1+\tanh\delta)$ and $b=80/81$.
- `m2_longscreen_quartic_filtered_tf`: long tail-decoupled screen
  $\ell^2=(120/k_F^2)/(1+(z_0/z_c)^2)$, $z_0=w/t$, $z_c=9/8$; quartic gate
  $F(z)=(b/k)T(kz-\delta_0)$ with $T(x)=\int_x^\infty e^{-y^4}dy$,
  $T$ constants fixed solely by $a=8/9,b=80/81$.

Results: both Gate 0 PASS, independent radial FD4 $3.0\times10^{-12}$ and
$1.9\times10^{-11}$. Long-screen gives He/Be/Ne static
`2.66% / 1.08% / 6.42%`, `Al 10.93%`, `H2 3.20%`, blind static `5.80%`, blind
density `22.94%` (near baseline `23.04%`) and train density `0.668`, but all
train SCFs hit `maxiter` and `vP_TV` is large. Curvature variant gives best
blind density `15.62%` and `Al 9.78%` but worse train static. Both fail Gates
1–2. Two negative findings matter: $F(z)\ge1-bz$ plus strict ellipticity still
forces positive TF remainder in small-$z$ cores, and $\tilde q$ is nearly
identical in He and Ne cores, so curvature alone does not distinguish
single-orbital from multi-shell regions.

### 1.3 Worker 3 — real-space self-adjoint JGM/reduced-Laplacian candidates

Final candidates: `worker3_jgm_q4.py`, `worker3_jgm_exp.py`,
`worker3_jgm_odds8.py`.

With $S=s^2=|\nabla\ln\rho|^2/(4k_F^2)$, screen
$\ell_g^{-2}=4k_F^2+|\nabla\ln\rho|^2$, $z_g=L_g^{-1}\rho$, $q=1-\rho/z_g$,
define $D=S^2e^{-q}+q^4/(1+e^q)$. The two-pole Lindhard base is
$T_{\rm vW}+2\Phi_1-\Phi_2$ with exact Round-6 pole constants, driven by source
$\rho h(S,q)$:

- `q4`: $h=(1+3\pi^2D)^{-1/4}$;
- `exp`: $h=e^{-3\pi^2D}$;
- `odds8`: $h_0=e^{-3\pi^2D}$, $\bar w=L_w^{-1}(1-h_0)$ with
  $\ell_w^{-2}=(k_F^2+|\nabla\ln\rho|^2)/9$, $x=1-\bar w$,
  $h=64x^2/(1+63x^2)$.

All three pass Gate 0 with Lindhard `rel_L2 = 0.05842`, distinct SHAs, exact
size/scaling, and independent FD checks $\le3.6\times10^{-11}$. None passes
Gate 1; `odds8` passes both Gate-2 train systems (`Al 3.31%`, `H2 0.407%`, He
static essentially exact) but fails blind grid `50.86%`, blind density `1.823`,
and Ne `22.0%`. `q4`/`exp` directly measure the one-orbital/multi-shell
trade-off: algebraic $q^4$ is too weak on He/H2; exponential fixes He but
over-suppresses Ne and blinds. Withdrawn larger-odds/floor prototypes are not
claimed as zero-fit.

### 1.4 Worker 4 — exact convex variational two-fluid curvature envelope

Final candidates: `m4_twofluid_lindhard.py`, `m4_twofluid_curvature.py`;
evaluated prototypes `m4_twofluid_envelope.py`, `m4_twofluid_quadratic.py`.

For fraction $\rho_1=f\rho$, $\rho_2=(1-f)\rho$ and dimensionless overlap cost
$P$, minimizing
$J(f)=\frac{C_{\rm TF}\rho^{5/3}}{A_0}[(1-f)^{5/3}+Pf]$ gives
$f=1-\frac25y^{3/2}$, $y=P/P_0$, and
$F(y)=(25y-4y^{5/2})/21$, with $F(1)=1$, $F_y(1)=5/7$, $F_{yy}(1)=-5/7$.
Using $q=1-\rho/S_\ell\rho$, $y=e^{cq+dq^2}$ and
$\ell^{-2}=(4/\alpha)k_F^2+2|\nabla\ln\rho|^2$, exact GEA2/GEA4/high-q
conditions yield

$$\alpha=\frac{5+2\sqrt6}{3},\quad
c=\frac{56}{15}(5-2\sqrt6),\quad
d=\frac{28}{45}(48-20\sqrt6),$$

with exact positive total response $K_s/K_{\rm TF}>1$ (min `1.01865`) and
Lindhard `rel_L2 = 0.04188`. Gate 0 PASS, independent FD4
$\sim10^{-12}$ (except radial FD caveat below). The response candidate
converges all train SCFs and gives low train `vP_TV` `8.1/31.4/130.1` and
`Al 2.283%`, but static He/Be/Ne is `78.1/72.7/52.1%`, `H2 80.7%`, blind
`77.8%`, and no shells. The stable radial version uses
`vw_potential_radial` plus correction adjoints and has a reported 1.7%
independent radial FD mismatch; the exact $\sqrt{\rho}$ version is SCF
unstable. Thus this is a Stage-2 mechanism, not a compliant final KEDF.

### 1.5 Worker 5 — screened kinetic-ratio fixed-point functionals

Final candidates: `m5_ratio_cinfty.py`, `m5_ratio_critical.py`,
`m5_ratio_erfc.py`, `m5_ratio_fixedpoint.py`.

With $A=S_\ell\tau_{\rm vW}$, $B=S_\ell\tau_{\rm TF}$, $z=A/B$,
$\ell^{-2}=k_F^2+2|\nabla\ln\rho|^2$, the energy is
$T_s=T_{\rm vW}+\int B F(z)\,d^3r$, with $F=e^{-az}$ ($a=8/9$),
$F=e^{-az-a^2z^2/2}$, $F=\operatorname{erfc}(a\sqrt{\pi}z/2)$, or the fixed-point
two-channel gate. The construction proves
$-8/9\le F'\le0\Rightarrow 1/9\le C_w\le1$, $T_P\ge0$, and the slope bound
$F(z)\ge1-\frac89z$. It also proves that a self-adjoint constant-preserving
filter has the same integrated quadratic response as local `tf_vw9`, so
Lindhard `rel_L2` remains `0.8284`. Best `m5_ratio_erfc`: mean normalized
train density `0.811`, blind density `0.2077`, `Al 9.38%`, but train SCFs hit
`maxiter`, static He/Be/Ne `27.7/23.2/8.1%`, `H2 33.8%`, Al/bulk roughness.

## 2. Stage-2 targeted syntheses

Artifacts: `round7_full_constructive/stage2_synthesis/synth_a_notes.md`,
`synth_a_independent_checks.json`, `synth_a_shell_peaks.json`,
`synth_b_notes.md`, `synth_b_adjoint_checks.json`, `synth_b_shell_analysis.json`.

### 2.1 `synth_a.py` — multi-pole bulk + BF channel via linear odds

Let $h=z_0/(1+z_0)$, $z_0=\tau_{\rm vW}/\tau_{\rm TF}$,
$U=C_1u_1+C_2u_2+C_3u_3$ from the exact damped three-pole kernel, and
$(A,B)$ from the long-screen BF channel. The local Pauli energy is

$$e_P=(1-h)C_{\rm TF}fU_+ + hB_+F(A/B),$$

with positive-part masks inactive near UEG. Both channels agree at UEG and at
GEA2; the interpolation is $O(\varepsilon^4)$ in quadratic response, so the
exact bulk UEG/GEA2/GEA4/Lindhard response is retained without double counting.
Output-weighted discrete adjoints are used. Gate 0 PASS, Lindhard `0.08110`,
scaling $3.37\times10^{-16}$, size 0, FD4 $6.50\times10^{-14}$, independent
radial FD4 $7.37\times10^{-11}/7.39\times10^{-12}$. Gate 1 FAIL: all train SCFs
hit 1500 iterations, static He/Be/Ne `8.03/4.60/2.52%`, mean train density
`0.847`, blind static `4.73%`, blind density `0.3138`; Gate 2 `Al 8.89%`
passes baseline, `H2 12.09%`, blind `13.31%`; Al `vP_grad_L2=1.19e4`;
nonconverged profiles have hundreds of optimizer ripples (not shells).

### 2.2 `synth_b.py` — two-fluid curvature envelope × zero-fit H8 channel

$$E_P=\int t\,F(Y(q_b)H_8(x))\,d^3r,$$

where $Y=e^{cq_b+dq_b^2}$ has the Worker-4 exact constants,
$q_b=1-\rho/S_b\rho$, and $H_8(x)=64x^2/(1+63x^2)$ is the Worker-3
response-invisible inverse-vW odds channel. Since $H_8=1+O(\varepsilon^4)$
near UEG, the exact two-fluid quadratic response, GEA2, GEA4, and crossing are
preserved. Gate 0 PASS with Lindhard `0.041883`, scaling $3.37\times10^{-16}$,
size 0, FD4 $3.83\times10^{-14}$, independent radial FD4 $5.45\times10^{-11}$
(300-point stress $1.03\times10^{-10}$); `operator_import_check=OK`,
`empirical_parameters=[]`, distinct SHA. Gate 1 FAIL: He/Ne hit 1500 iterations,
static He/Be/Ne `0.0007% / 3.665% / 3.154%`, mean train density `2.781`, blind
static `6.85%`, blind density `1.524`; Gate 2 `Al 2.545%` PASS, `H2 2.952%`
FAIL, blind `73.62%`, Al `vP_grad_L2=913`, nonconverged Be/Ne ripples not
shells. A second structurally different trial with explicit gapless fraction
hit a radial singular matrix and is archived honestly.

## 3. Exact UEG Lindhard linear-response table ($\eta\in[0.1,3.0]$)

Values are $K_s(\eta)/K_{\rm TF}$ from machine Gate-0 reports. Exact row is
computed by the verifier; all candidate reports sample the same $\eta$ grid.

| $\eta$ | 0.10 | 0.25 | 0.50 | 0.75 | 1.00 | 1.25 | 1.50 | 2.00 | 2.50 | 3.00 | `rel_L2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Exact Lindhard** | 1.0034 | 1.0216 | 1.0965 | 1.2759 | 2.0000 | 3.9555 | 6.0716 | 11.3610 | 18.1262 | 26.3839 | 0 |
| `tf_vw9` | 1.0033 | 1.0208 | 1.0833 | 1.1875 | 1.3333 | 1.5208 | 1.7500 | 2.3333 | 3.0833 | 4.0000 | 0.8284 |
| `m1_damped3_algebraic` | 1.0040 | 1.0256 | 1.1244 | 1.4002 | 2.0292 | 3.1600 | 4.8519 | 9.8420 | 16.6926 | 25.1625 | 0.0811 |
| `m2_qcurv_filtered_tf` | 1.0033 | 1.0208 | 1.0833 | 1.1875 | 1.3333 | 1.5208 | 1.7500 | 2.3333 | 3.0833 | 4.0000 | 0.8284 |
| `worker3_jgm_q4` | 1.0040 | 1.0310 | 1.2640 | 1.9531 | 3.1352 | 4.7594 | 6.7905 | 12.0151 | 18.7567 | 27.0034 | 0.0584 |
| `synth_a` | 1.0040 | 1.0256 | 1.1244 | 1.4002 | 2.0292 | 3.1600 | 4.8519 | 9.8420 | 16.6926 | 25.1625 | 0.0811 |
| `synth_b` | 1.0187 | 1.0973 | 1.3513 | 1.9486 | 3.0094 | 4.5289 | 6.4797 | 11.6004 | 18.2831 | 26.4944 | 0.0419 |

## 4. Complete Gate 0–2 comparison (machine reports)

All 24 evaluated candidate modules pass Gate 0 (17 submitted zero-fit
candidates plus the 7 traceability prototypes described in §0). Representative
rows (full 25-row table including every evaluated prototype is in
`summary_r7.csv`):

| Candidate | Lindhard L2 | Gate 1 conv / He-Be-Ne static | Blind T / density | Al / H2 / blind G2 | Overall |
|---|---:|---|---:|---|---:|
| `tf_vw9` (baseline) | 0.8284 | T / 0.12–1.42% | 0.53% / 23.04% | 10.50% / 2.16% / 8.07% | **PASS** |
| `m1_damped3_algebraic` | 0.0811 | T / 5.3–10.7% | 14.16% / 31.15% | 11.04% / 15.24% / 22.45% | FAIL |
| `m2_qcurv_filtered_tf` | 0.8284 | F / 18.2–22.7% | 1.30% / 15.62% | 9.78% / 29.42% / 23.35% | FAIL |
| `m2_longscreen_quartic_filtered_tf` | 0.8284 | F / 1.08–6.42% | 5.80% / 22.94% | 10.93% / 3.20% / 10.31% | FAIL |
| `m4_twofluid_lindhard` | 0.0419 | T / 52–78% | 45.77% / 56.01% | 2.28% / 80.74% / 77.78% | FAIL |
| `m5_ratio_erfc` | 0.8284 | F / 8.06–27.7% | 5.52% / 20.77% | 9.38% / 33.84% / 27.90% | FAIL |
| `worker3_jgm_odds8` | 0.0584 | F / 0.000/6.4/22.0% | 18.66% / 182.27% | 3.31% / 0.407% / 50.86% | FAIL |
| `synth_a` | 0.0811 | F / 2.52–8.03% | 4.73% / 31.38% | 8.89% / 12.09% / 13.31% | FAIL |
| `synth_b` | 0.0419 | F / 0.0007/3.67/3.15% | 6.85% / 152.42% | 2.54% / 2.95% / 73.62% | FAIL |

Three Worker-3 modules (`worker3_jgm_oddgap`, `worker3_jgm_odds8`,
`worker3_jgm_varfloor`) reach `PASS (diagnostic_after_gate1_fail)` on Gate 2
train (e.g. `oddgap` Al `1.74%`, H2 `0.199%`; `varfloor` Al `1.22%`, H2 `1.30%`)
but have blind grid errors `37–51%` and fail Gate 1 heavily. Only `odds8` is a
submitted zero-fit candidate; `oddgap` and `varfloor` are withdrawn prototypes
(§0), so none is Gate-3 eligible.

## 5. Physical $v_P$ smoothness diagnostics

| Candidate | Gate-1 SCF `vP_TV` He / Be / Ne | Gate-2 Al `vP_grad_L2` / min $v_P$ | Gate-2 H2 `vP_grad_L2` / min $v_P$ | min $T_P$ G1 |
|---|---:|---:|---:|---:|
| `tf_vw9` | 23,499 / 11,635 / 39,673 | 95.9 / +0.023 | 7,929 / −51.05 | −0.0033 (violates) |
| `m1_damped3_algebraic` | 675 / 1,584 / 4,146 | 19,231 / −6099 | 2,649 / −385 | +0.292 |
| `m2_longscreen_quartic_filtered_tf` | 2.22e6 / 1.94e5 / 9.78e4 | 547 / +0.134 | 35.9 / −3.21 | +0.0737 |
| `m2_qcurv_filtered_tf` | 6.25e5 / 1.20e5 / 7.56e4 | 7,001 / −34.4 | 89.9 / −17.7 | +0.628 |
| `m4_twofluid_lindhard` | **8.1 / 31.4 / 130.1** | 523 / −2.88 | 258 / −52.4 | +2.163 |
| `worker3_jgm_odds8` | 1.89e6 / 1.22e5 / 3.97e5 | 3,458 / −12.9 | 423 / −35.7 | +6.2e−9 |
| `synth_a` | 1.69e6 / 6.42e6 / 1.49e7 | 11,872 / −34.7 | 695 / −90.4 | +0.222 |
| `synth_b` | 1.13e6 / 7.51e5 / 5.92e6 | 913 / −2.60 | 3,401 / −280 | +1.95e−5 |

All candidates keep $T_P\ge0$ where machine-evaluated, unlike `tf_vw9` on He.
However, radial SCF convergence and potential smoothness remain a major
bottleneck: no candidate combines low `vP_TV` with converged Gate 1 and smooth
Gate 2 potential. `m4_twofluid_lindhard` has by far the smoothest radial SCF
potentials, while `m2_longscreen_quartic_filtered_tf` has the best Al/H2
`vP_grad_L2` among candidates that also improve H2 energy.

## 6. Be/Ne radial shell structure ($4\pi r^2\rho_{\rm SCF}(r)$, train only)

Reference KS peaks: Be $(0.2695,3.9226)$ and $(2.0431,0.8005)$; Ne
$(0.1034,10.8277)$ and $(0.6523,7.8761)$. All converged or nonconverged
candidate SCF profiles were inspected for interior local maxima.

| Candidate / system | Result |
|---|---|
| `m1_damped3_algebraic` Be / Ne | single peak $(0.3333,3.634)$ / $(0.1560,12.545)$; no L peak |
| `m2_longscreen_quartic_filtered_tf` Be / Ne | main $(0.3081)$ / $(0.1602)$ plus nonconverged ripples; no reference L peak |
| `m4_twofluid_lindhard` Be / Ne | single peak $(0.5625,2.251)$ / $(0.3002,8.307)$; no K/L pair |
| `worker3_jgm_odds8` Be / Ne | over-contracted core $(0.3002,6.077)$ and tiny $(2.0275,0.040)$; Ne core $(0.1140,26.35)$; not physical L shell |
| `synth_a` Be / Ne | nonconverged; global $(0.3002,4.284)$ / $(0.1644,14.946)$ with 94/103 optimizer ripples; no shell claim |
| `synth_b` Be / Ne | nonconverged; global $(0.3002,5.903)$ / $(0.1111,23.624)$ with 34/90 ripples; no shell claim |

No Round-7 candidate produces distinct physical K/L shell peaks on Be or Ne.
This remains true even when the UEG Lindhard response is matched to `1.95%`
(`worker3_jgm_odds8`/`q4` family) or when the exact two-fluid GEA4 envelope is
used (`synth_b`).

## 7. Honest synthesis and recommendation

1. **What succeeded analytically:** exact multi-pole Lindhard kernels with
   all-order UEG response and positive total response; exact two-fluid GEA4
   envelope with positive-total response and low `Al` error; zero-fit
   Helmholtz-curvature/long-screen filtered-TF constructions with exact
   discrete log adjoints; and response-invisible Stage-2 couplings that combine
   channels without double counting GEA2/GEA4.
2. **What remains unsolved:** (a) radial SCF convergence/stiffness —
   most candidates hit `maxiter` with huge `vP_TV` even when static energies
   are good; (b) one-orbital versus multi-shell discrimination — local $s$,
   $q$, and Helmholtz $\tilde q$ all fail to separate He/H2 from Ne/blind atoms
   consistently; (c) no K/L shell splitting; (d) blind transfer is poor for
   every candidate even when train Gate 2 is excellent (e.g. `odds8`).
3. **Gate 3 decision:** none of the 17 submitted zero-fit candidates strictly
   passes Gates 0, 1, and 2 simultaneously (nor does any of the 7 traceability
   prototypes); Gate 3 budget remains **0 / 3** with no DFTpy SCF claim.
4. **Nearest misses worth preserving for future work:** `synth_b` static
   near-miss (He `0.0007%`, Be `3.67%`, Ne `3.15%`, Al `2.55%`) with exact
   Lindhard `0.0419`; `m4_twofluid_lindhard` smoothest radial potentials and
   `Al 2.283%`; `m2_qcurv_filtered_tf` best blind density `15.62%`; and the
   zero-fit `worker3_jgm_odds8` Gate-2 train performance (`Al 3.31%`,
   `H2 0.407%`) that fails on blind systems. These are verified building
   blocks for a future architecture, not publishable successes.

## 8. Reproducibility

Every candidate was evaluated only through:

```bash
python3 verifier/evaluate_candidate.py round7_full_constructive/candidates/<name>.py --round round7
```

Reports are in `runs/round7/<name>_report.json`; the complete aggregate table is
`round7_full_constructive/summary_r7.csv`, rebuilt by
`round7_full_constructive/build_summary_r7.py`. Stage-2 synthesis notes and
independent FD/shell JSONs are in `round7_full_constructive/stage2_synthesis/`.
No verifier or reference-data file was modified, no candidate duplicates the
`tf_vw9` structural SHA, and every module declares `empirical_parameters=[]`;
the seven traceability prototypes are listed in §0, with the three Worker-3
prototypes explicitly withdrawn as not defensibly zero-fit.
