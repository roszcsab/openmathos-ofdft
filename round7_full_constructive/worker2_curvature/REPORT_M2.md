# Round 7 Worker 2 — Helmholtz curvature and screened-$s$ bridge

## Outcome and compliance

Two repaired, structurally distinct candidates are final. Both have `empirical_parameters=[]`, `claims_vP_nonnegative=False`, Schema-2.0 four-tuples, `operator_import_check: OK`, zero prohibited-SHA duplicates, exact Gate 0, positive $T_P$ on every evaluated density, and strictly positive measured effective vW coefficients. Both fail Gate 1 and diagnostic Gate 2 as a complete acceptance criterion. All three train atoms reach maxiter for both candidates and the blind aggregate is nonconverged; neither is recommended for Gate 3. No `--allow-gate3` flag or runtime KS solver was used. Blind information below is aggregate only.

| final candidate | structural SHA-256 | Gate 0 | Gate 1 | Gate 2 |
|---|---|---|---|---|
| `m2_qcurv_filtered_tf.py` | `53a92c7eaef47d9d1184f1dca86bef0e6f92f41aa401ced5df17bd500242e3fd` | PASS | FAIL | FAIL diagnostic |
| `m2_longscreen_quartic_filtered_tf.py` | `0732939978a3303f90aeb5a216ce688f8b5a83060c9e0f20b18026b0ddb83465` | PASS | FAIL | FAIL diagnostic |

Machine reports: `runs/round7/m2_qcurv_filtered_tf_report.json` and `runs/round7/m2_longscreen_quartic_filtered_tf_report.json`.

## Exact constructions

Let $w=\tau_{\rm vW}$, $t=\tau_{\rm TF}$, $S_\ell=(1-\nabla\!\cdot\ell^2\nabla)^{-1}$, $A=S_\ell w$, $B=S_\ell t$, and $z=A/B$. The key repaired energy is

$$T_s=T_{\rm vW}+\int B F(z,\delta)\,d^3r,$$

not $\int tF$. With $G=F-F_z z$, the ratio adjoints are $H=S(F_z)$ and $K=S(G)$. If screening is independent of $w$, then $C_w=1+H\ge1-b$ whenever $-b\le F_z\le0$, because $S$ is positivity preserving and $S1=1$. This removes the negative nonlocal vW coefficient of the pre-repair $tF$ versions. Exact UEG, scaling, size consistency, and GEA2 are retained.

### 1. `m2_qcurv_filtered_tf`

Here $\ell^{-2}=k_F^2+2|\nabla\ln\rho|^2$, $u=S\rho$, $R=\rho/u$, $\widetilde q=1-R=(u-\rho)/u$, and $\delta=\delta_0e^{\widetilde q}$ with $\delta_0=\operatorname{artanh}(1/\sqrt{10})$. With $a=8/9$ and $b=80/81=1-(1/9)^2$,

$$F(z,\delta)=\frac{1-\tanh[k(\delta)z-\delta]}{1+\tanh\delta},\qquad k(\delta)=b(1+\tanh\delta).$$

Thus $F>0$, $F(0,\delta)=1$, $-b\le F_z\le0$, and $F_z(0,\delta_0)=-a$. Since $\widetilde q=O(\varepsilon)$ and $z=O(\varepsilon^2)$ about UEG, curvature first enters at third order and leaves the quadratic response unchanged. The $R$ overflow cap and identity screening below $10^{-30}$ density are numerical tail guards only.

### 2. `m2_longscreen_quartic_filtered_tf`

The long-core/tail-decoupled screen is

$$\ell^2=\frac{120}{k_F^2}\frac{1}{1+(z_0/z_c)^2},\qquad z_0=w/t,\quad z_c=9/8.$$

At UEG the damping differs from unity only at $O(\varepsilon^4)$. In an exponential tail, $\ell^2\sim k_F^2/|\nabla\ln\rho|^4\to0$; hence the core screen remains long while far-tail fluxes decouple. The factor 120 is inherited from exact GEA4 and $z_c$ is the exact GEA2 zero.

For $T(x)=\int_x^\infty e^{-y^4}dy$, define

$$\delta_0=[\ln(b/a)]^{1/4},\qquad k=bT(-\delta_0),\qquad F(z)=\frac{b}{k}T(kz-\delta_0).$$

Numerically $\delta_0=0.5697305029$ and $k=1.4463906633$, both determined solely by $a,b$. Then $F>0$, $F(0)=1$, and $F_z=-b e^{-(kz-\delta_0)^4}\in[-b,0]$, with $F_z(0)=-a$. This $C^\infty$ gate has no cutoff or high-power density cliff. The full adjoint includes $\partial\ell^2/\partial w$, $\partial\ell^2/\partial t$, and all face terms.

Both responses have Gate-0 Lindhard $L^2\approx0.828401$ and $\min K_s/K_{\rm TF}\approx1.003333$; the bridge preserves rather than improves the baseline response.

## Machine Gate 0 and independent adjoints

| candidate | scaling max rel. | size abs. | Gate-0 FD4 rel. | independent radial FD4 rel. |
|---|---:|---:|---:|---:|
| qcurv filtered TF | $5.06\times10^{-16}$ | 0 | $2.17\times10^{-13}$ | $3.02\times10^{-12}$ |
| longscreen quartic filtered TF | $5.06\times10^{-16}$ | 0 | $5.25\times10^{-13}$ | $1.91\times10^{-11}$ |

The independent synthetic nonzero-mean radial checks are in `adjoint_checks.json` (`verify_adjoints.py`). Static train $C_w$ minima for old/long are respectively He $0.269/0.716$, Be $0.235/0.540$, Ne $0.200/0.0924$. The old candidate has the analytic $1/81$ floor for every density. Long-screen final-SCF $C_w$ minima are He $0.794$, Be $0.404$, Ne $0.159$ (`scf_cw_checks.json`): maxiter is therefore not caused by a negative-vW coefficient.

## Gate 1 machine results

All train atoms `converged=False`, `iterations=1500` for both candidates. Static $T$ errors are relative; vP-TV triples are He/Be/Ne.

| candidate | He static | Be static | Ne static | static vP-TV He/Be/Ne | SCF vP-TV He/Be/Ne |
|---|---:|---:|---:|---|---|
| qcurv filtered TF | 22.6826% | 18.1823% | **2.18795%** | 6313 / 1495 / 17730 | 625081 / 119879 / 75574 |
| longscreen quartic filtered TF | **2.66093%** | **1.07884%** | 6.42085% | 6229 / 894 / 18829 | 2223713 / 193829 / 97821 |

| candidate | min $T_P$ | mean normalized train density | aggregate blind static | aggregate blind density | blind baseline density |
|---|---:|---:|---:|---:|---:|
| qcurv filtered TF | 0.628001 | **0.679072** | **0.0129985** | **0.156225** | 0.230410 |
| longscreen quartic filtered TF | 0.0736717 | **0.667938** | 0.0580046 | **0.229371** | 0.230410 |

Both beat the baseline train-density functional and the aggregate blind-density threshold, but fail convergence and at least one static-energy condition. The long-screen blind-density margin is small and does not rescue its blind static error.

## Diagnostic Gate 2 machine results

| candidate | system | $T$ rel. err. | $T_P$ | vP grad $L^2$ | min physical $v_P$ |
|---|---|---:|---:|---:|---:|
| qcurv filtered TF | Al | **9.77968%** | 2.84615 | 7000.59 | -34.4160 |
| qcurv filtered TF | H2 | 29.4214% | 0.321717 | 89.9279 | -17.7030 |
| longscreen quartic filtered TF | Al | 10.9348% | 2.80506 | 547.207 | **+0.133683** |
| longscreen quartic filtered TF | H2 | 3.20436% | 0.0331057 | 35.9213 | -3.20612 |

Aggregate blind Gate-2 relative errors are 0.233506 and 0.103111 respectively (baseline 0.080677). Every $T_P$ is positive. The long candidate is close on H2 (baseline 2.15982%) and Al (10.5039%) but does not strictly beat either; the old candidate beats Al only.

## Train-only Be/Ne shell analysis

`shell_analysis.json` (generated by `shell_analysis.py`) uses $4\pi r^2\rho_{\rm SCF}$ and the standard interior peak rule. Reference Be has K/L maxima at $(0.2695,2.0431)$ Bohr; reference Ne at $(0.1034,0.6523)$ Bohr.

- qcurv: Be main maximum $0.3333$ Bohr plus core grid ripples; Ne main maximum $0.1602$ Bohr plus core ripples. No reference-like L maximum.
- longscreen: Be main maximum $0.3081$ Bohr and no L peak. Ne has a core maximum at $0.1602$ and remote nonconverged maxima from $1.48$–$3.25$ Bohr, not an L maximum at $0.6523$.

Because every SCF is at maxiter, none of these small extra maxima is claimed as physical shell structure.

## Rejected prototypes and synthesis guidance

The two pre-repair $tF$ modules are retained only under `prototypes/` with their machine reports in `runs/round7/`. Their measured static $C_w$ was negative; they are not final candidates. The curvature-only bell shift $\delta=\delta_0+z/4$ and a joint $G(d)$ switch were tested analytically on train fields and rejected because they worsened the energies or acted in the wrong ($B>t$) region. No constants were fitted to these outcomes.

Two rigorous negative findings matter for Stage 2:

1. For any positive gate with $F(0)=1$ and $F_z\ge-b$, $F(z)\ge1-bz$. On the old screen, core $z\approx0.36$–$0.43$ prevents removal of the He energy under strict ellipticity. Even on the long screen, the global lower bound leaves at least 6.9% He and 13.2% Be static error with the local-$t$ source. Filtered-TF sourcing, not another gate tweak, is what removed this barrier.
2. $\widetilde q=1-\rho/S\rho$ is nearly identical in He and Ne cores for the tested screens and did not produce the predicted positive Ne K/L trough. Curvature alone is not a shell-forming or one-orbital/multi-shell discriminator.

Recommended Stage-2 ingredients are the $BF(A/B)$ adjoint form, the long tail-decoupled screen, and the quartic gate. A successful synthesis must restore Ne/blind energy without losing He/Be/H2, improve the Lindhard response through a separate bulk channel, and reduce nonlocal potential stiffness. Do not revert to local-$t$ sourcing or infer shell formation from nonconverged ripples.
