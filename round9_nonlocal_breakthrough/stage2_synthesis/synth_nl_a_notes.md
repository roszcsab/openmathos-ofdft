# Stage-2 synthesis `synth_nl_a`: filtered-window smoothness/energy hybrid

## 0. Final outcome and artifacts

**Final machine result: strict Gate 0 + Gate 1 + Gate 2 PASS.** All four train
and all four blind DFTpy SCFs converged with finite monotone energies. The
candidate is a genuine real-space nonlocal Helmholtz KEDF, not a semilocal GGA.
Gate 3 was not requested or run (`SKIPPED_DISABLED`, budget 0/3).

- Final module: `round9_nonlocal_breakthrough/candidates/synth_nl_a.py`
- Authoritative machine report: `runs/round9/synth_nl_a_report.json`
- Symbolic structural SHA-256: **`29913de212d091aa3747d2ac98969578b78d5eb1c87f42b118d517eb3b0a3eb6`**
- Exact symbolic-expression SHA-256: `eb3686d01f067ace98db6e69fc490badb0e38d9ef1234588a8c420941f99aca6`
- Final source-file SHA-256: `299e5c6df549be3c15049476ea99969be87348444c67e7fe87395a5303c0d74f`
- `METADATA`: `locality="nonlocal"`, `empirical_parameters=[]`,
  `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`.
- Machine `operator_import_check.status="OK"`; reference integrity `OK (40/40)`.
- Six Helmholtz solves per 3D evaluation. This improves w1's seven solves but
  misses the aspirational at-most-five target by one. A strict-pass four-solve
  alternative was evaluated and withdrawn below because its accuracy is weaker.

The only full evaluation command used was

```bash
python3 verifier/evaluate_candidate.py round9_nonlocal_breakthrough/candidates/synth_nl_a.py --round round9 --suite solids_v3
```

No `--allow-gate3`, custom DFTpy driver, runtime KS/orbital solver, custom
finite-difference/spline/quadrature stencil, blind-file access, or edit to any
verifier/reference/Stage-1 file was used. Blind values below are aggregate
scalars from machine JSON only.

## 1. Analytic functional and constants

Let $C_F=(3\pi^2)^{2/3}$, $C_{\rm TF}=(3/10)C_F$,
$k_F^2=C_F\rho^{2/3}$, $\tau_{\rm TF}=C_{\rm TF}\rho^{5/3}$, and
$\tau_{\rm vW}=|\nabla\sqrt\rho|^2/2$. The pole constants are unchanged from
the exact-UEG/GEA2/GEA4 two-pole construction:

$$
\delta=\sqrt{116/135},\qquad \alpha_1=4/3+\delta,\qquad
\alpha_2=\alpha_1+\delta,\qquad a_j=4/\alpha_j.
$$

With $\ell_j^{-2}=a_jk_F^2$ and
$R_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}$, define $u_j=R_j\rho$ and $U=u_1$.
The floored bulk density is $e_A=C_{\rm TF}\rho^{5/3}\Phi(z)$, where

$$
z=2(u_1/\rho)^{5/3}-(u_2/\rho)^{5/3},\qquad
\Phi(z)=\begin{cases}
1/2,&z\le0,\\
1/2+z^3-z^4/2,&0<z<1,\\
z,&z\ge1.
\end{cases}
$$

$\Phi$ is $C^2$, monotone, equals $z$ to second order at the UEG point $z=1$,
and satisfies $\Phi\ge\max(z,1/2)$. The other mixture density is
$e_B=\tau_{\rm TF}\operatorname{sech}(4\sqrt{\tau_{\rm vW}/\tau_{\rm TF}}/3)$.

The original w1 switch is retained. With $Z=\tau_{\rm vW}/(C_{\rm TF}U^{5/3})$
and $Q=1-\rho/U$,

$$
X=\frac{27\pi^2}{25}Z^2e^{-Q}+\frac{3\pi^2Q^4}{1+e^Q},
\qquad \lambda_*=\frac{X}{1+2X},\qquad \bar\lambda=R_1\lambda_*.
$$

The synthesis changes only the argument of the w2 partition window. Define
$\chi=\sqrt U$ and

$$
S_U=\frac{|\nabla\chi|^2}{C_FU^{5/3}},\qquad
W(S_U)=\frac{S_U^2}{(1+S_U^2)^2}.
$$

The final functional is

$$
\boxed{T_s=T_{\rm vW}+\int[(1-\bar\lambda)e_A+\bar\lambda e_B]
-\frac89\int\tau_{\rm vW}W(S_U).}
$$

Thus the energy weight in the regulator remains the original $\tau_{\rm vW}$;
only its partition coordinate is filtered through an already available pole.
No new constant or solve is introduced. The coefficient $8/9$ is the exact
GEA2/single-orbital vW reduction. The $1/2$ cap is the closed-shell singlet
envelope, $27\pi^2/25=3\pi^2(3/5)^2$ is the reduced-gradient conversion, and
$3\pi^2$ is the dimensional curvature normalization. All pole/window/switch
constants were inherited analytically; none was fitted to a Gate-1/2 outcome.
The numerical Helmholtz tolerance $10^{-11}$ is a solver tolerance, not a
functional parameter.

### No double counting and unchanged response

For a UEG perturbation of amplitude $\epsilon$, $\tau_{\rm vW}=O(\epsilon^2)$,
$Z=O(\epsilon^2)$, and $Q=O(\epsilon)$ (and $Q$ carries an additional $q^2$
in the long-wavelength expansion). Hence $X,\bar\lambda=O(\epsilon^4)$ and the
mixture change $\bar\lambda(e_B-e_A)=O(\epsilon^6)$. Also $S_U=O(\epsilon^2)$,
so $W(S_U)=O(\epsilon^4)$ and the regulator is $O(\epsilon^6)$. The two
corrections therefore do not add another UEG, GEA2, GEA4, or quadratic-response
term. The complete quadratic and Nyquist symbols remain those of the unmodified
floored two-pole channel:

$$
\frac{K_s}{K_{\rm TF}}=3\eta^2+\frac{2}{(1+\alpha_1\eta^2)^2}
-\frac1{(1+\alpha_2\eta^2)^2}.
$$

This is an order-by-order non-double-counting statement, not a claim that the
two higher-order corrections are identical or that either improves Lindhard
response.

### Coercivity and window bounds

Positive constant-preserving $R_1$ gives $0\le\bar\lambda\le1/2$. Since
$e_A\ge\tau_{\rm TF}/2$ and $e_B\ge0$, the mixture Pauli density is at least
$(1-\bar\lambda)\tau_{\rm TF}/2\ge\tau_{\rm TF}/4$. Independently,
$0\le W\le1/4$, so the negative regulator is bounded by $2T_{\rm vW}/9$.
Consequently

$$
T_s\ge \frac14T_{\rm TF}+\frac79T_{\rm vW}.
$$

This rigorous bound is not misrepresented as a universal $T_s\ge T_{\rm vW}$
proof. The verifier separately checked the latter on every reference system;
it holds with $\min T_P=0.2068460678$ Ha. No pointwise $v_P$ positivity claim is
made. The explicit rho flux of the window has coefficient
$1-(8/9)W\ge7/9$; because there is also an implicit $U$-adjoint, no stronger
global ellipticity assertion is needed or claimed.

## 2. Exact discrete adjoints and solve reduction

All differential, integration, resolvent, divergence, and face-gradient
operations come from `verifier.operators`; TF/vW helpers come from
`verifier.schema`. Every mixture weight is inside its corresponding adjoint
source or flux.

For the mixture, $d=e_B-e_A$ and $d_{\rm eff}=R_1d$ is the exact adjoint of
$\bar\lambda=R_1\lambda_*$. If $\mu=d\lambda_*/d\log X$, the switch derivatives
use $d_{\rm eff}$, not the unfiltered $d$. In particular, the screening pair is
$\operatorname{grad\_dot}(d_{\rm eff},\bar\lambda)$.

For the new window, let $e_S=-(8/9)\tau_{\rm vW}W_S(S_U)$. Its explicit rho
flux is $-(8/9)W(S_U)\nabla\sqrt\rho$. Its implicit $U$ terms are

$$
j_{\rm reg}=-\frac53\frac{e_SS_U}{U},\qquad
\Phi_\chi=\frac{2e_S\nabla\chi}{C_FU^{5/3}},
$$

followed by the standardized discrete adjoint
$\mathcal A_\chi(\Phi_\chi)/(2\chi)$. These terms are included in the pole-1
adjoint source before its solve. This placement is essential: multiplying a
completed potential by a local weight would not be the functional derivative.

The original w1 pole-1 bulk adjoint $w_1=R_1(A)$ and switch adjoint
$S_U=R_1(j_U)$ are merged exactly as $W=R_1(A+j_U+j_{\rm reg}+\mathcal A_U)$.
Then $W=w_1+S_U$ and

$$
\operatorname{grad\_dot}(W,U)=
\operatorname{grad\_dot}(w_1,U)+\operatorname{grad\_dot}(S_U,U).
$$

The full screening sensitivity is

$$
A_1\ell_1^2[\operatorname{grad\_dot}(W,U)
+\operatorname{grad\_dot}(d_{\rm eff},\bar\lambda)]
+A_2\ell_2^2\operatorname{grad\_dot}(w_2,u_2).
$$

The six solves are $u_1,u_2,\bar\lambda,d_{\rm eff},W,w_2$. An independent
instrumented evaluation counted exactly six calls. With the original local
window and the regulator disabled, the merged implementation was also checked
against seven-solve w1: energy difference 0, periodic $v_s$ relative $L^2$
$4.96\times10^{-16}$, and radial $v_s$ relative $L^2$ $6.84\times10^{-16}$.

Independent finite-contrast checks on the final module, using nonzero-mean
directions and the standardized quadrature, are:

| grid | step | $\int v_s\eta$ | centered FD4 | relative error |
|---|---:|---:|---:|---:|
| periodic | $2\times10^{-4}$ | 370.4451983961302 | 370.4451983956384 | $1.32762\times10^{-12}$ |
| periodic | $2\times10^{-3}$ | 370.4451983961302 | 370.4451983959227 | $5.60232\times10^{-13}$ |
| radial | $2\times10^{-4}$ | 746.9748405814370 | 746.9748405825763 | $1.52531\times10^{-12}$ |
| radial | $2\times10^{-3}$ | 746.9748405814370 | 746.9748405815153 | $1.04863\times10^{-13}$ |

Check artifacts are `.ultramath/smy3ip531/m1/final_adjoint.json` and
`.ultramath/smy3ip531/m1/check_adjoint_generic.py`.

## 3. Final Gate 0 machine metrics

**PASS**, process time 5.223003 s. Coordinate-scaling maximum relative error
is $5.05921\times10^{-16}$. Size-consistency absolute/relative errors are
$2.25526\times10^{-11}$ / $5.38160\times10^{-12}$, below the absolute
$10^{-10}$ blocker. Official FD4 relative error is
$3.51087\times10^{-13}$. Exact UEG maximum energy/potential errors are
$3.56127\times10^{-16}$ / $7.42408\times10^{-16}$; maximum absolute TF-excess
is $1.06581\times10^{-14}$. Schema decomposition and adversarial checks pass.

| response diagnostic | final value |
|---|---:|
| legacy Lindhard relative $L^2$ | 0.0584413293049 |
| pointwise-relative RMS | 0.2622762699295 |
| maximum relative error, $\eta\le1$ | 0.5676385593898 |
| low-$q$ relative $L^2$ | 0.0930042894326 |
| crossover relative $L^2$ | 0.2225614348270 |
| high-$q$ relative $L^2$ | 0.0323939484650 |
| minimum scan $K_s/K_{\rm TF}$ | 1.0039864589702 |
| minimum high-$q$/Nyquist $K_s/K_{\rm TF}$ | 0.03186896198277 |

The four high-$q$ ratios are 5.3831040691 (odd axial), 15.6864856008 (odd
corner), 0.1611090866 (even axial Nyquist), and 0.03186896198 (even corner
Nyquist). The stretch misses are explicit: pointwise RMS is above 0.25,
max-error is above 0.35, and Nyquist is below 0.05. This synthesis preserves,
rather than upgrades, the strict-pass response curve.

## 4. Final Gate 1 machine metrics

**PASS**, process time 0.835665 s. Train mean static error is **3.2100090%**
and train mean Euler $L^2$ is **2.1948263**. Blind aggregate static error is
**2.5378334%** and Euler $L^2$ is **6.5661860**. All potentials are finite and
all eight systems satisfy $T_s\ge T_{\rm vW}$; $\min T_P=0.2068460678$ Ha.

| train system | static $T$ error (%) | Euler $L^2$ | `vP_grad_L2` | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 1.6617251 | 1.0697469 | 3.1497343 | 2.4020138 |
| Al_bcc | 2.0335363 | 0.7931545 | 2.1334216 | 1.1974401 |
| Si_diamond | 7.7707886 | 4.8963128 | 8.8157184 | 9.6070010 |
| Al4_cluster_box | 1.3739860 | 2.0200910 | 4.8843350 | 1.5367189 |

The smoothness values are essentially w1's 3.1505/2.1340/8.9805/4.8671 and
far below w2's 15.6769/16.6212/29.1993/18.3296. Thus filtering only the window
removed the regulator-induced roughness without replacing w1's successful Q4
switch.

## 5. Final Gate 2 machine metrics

**PASS**. Signed $dE$ is meV/atom and process wall time includes the isolated
system process. Every train row and every blind system is converged and
monotone.

| train system | $D_0$ (%) | signed $dE$ | iterations | DFTpy time (s) | process wall (s) |
|---|---:|---:|---:|---:|---:|
| Al_fcc | 2.9998923 | +197.187510 | 48 | 2.8647 | 3.254365 |
| Al_bcc | 3.0655011 | +248.228066 | 35 | 2.0820 | 2.460647 |
| Si_diamond | 5.3557964 | +2273.355366 | 32 | 1.8428 | 2.227339 |
| Al4_cluster_box | 3.9480844 | +110.229851 | 60 | 35.0059 | 35.489465 |

- Train mean $D_0=\mathbf{3.8423186\%}$ and mean
  $|dE|=\mathbf{707.2501983}$ meV/atom. Both strictly beat both baselines.
- Blind aggregates only: mean $D_0=\mathbf{2.0461274\%}$ and mean
  $|dE|=\mathbf{642.9034626}$ meV/atom. All four converged and monotone; both
  strictly beat both baselines.
- Train total/max process wall: 43.431816 / 35.489465 s.
- Blind total/max process wall: 47.153792 / 39.835354 s.
- Full evaluation: 96.669346 s. Gate 0/1 process times are listed above.
- Al bcc-minus-fcc is +32.733348 meV/atom versus reference -18.307207, an
  absolute phase error of 51.040555 meV/atom. The phase sign remains wrong;
  Gate 2 does not test this ordering.

For comparison, w1 has train/blind $D_0=4.225103/2.442756%$,
$|dE|=929.317/1284.539$, seven solves and 51.0456 s blind maximum. w2 has
$3.900974/2.417515%$, $813.724/611.600$, four solves and 37.0810 s. The final
candidate improves w2's train/blind static errors, Euler residuals, train
$D_0/dE$, blind $D_0$, and all smoothness values. It does **not** strictly
dominate w2: blind $|dE|$ is 31.3032 meV/atom larger, blind maximum wall is
2.7544 s larger, it uses two more solves, and its Al phase diagnostic is worse.
Those residual tradeoffs are stated rather than hidden by the aggregate PASS.

## 6. Evaluated withdrawals and selection rationale

Two additional functional formulations were evaluated through the same CLI.
Their machine JSON copies and source snapshots are retained under
`.ultramath/smy3ip531/m1/`; explicitly withdrawn source copies are in this
Stage-2 directory. Neither remains in `candidates/`.

1. **`withdrawn_synth_nl_a_direct6.py`** — the direct w1 + original local-w2
   window, with the same exact six-solve merge. Strict Gate 0/1/2 PASS.
   Static train/blind 2.3361/2.5196%; Gate-2 train/blind $D_0$ 3.57084/2.20275%
   and $|dE|$ 431.023/534.363. It has the best raw energy errors of these
   variants, but `vP_grad_L2` is 16.0876/16.8113/28.4384/19.3932 and blind
   maximum wall is 53.25 s. Withdrawn for the required smoothness/cost
   synthesis, not for a gate failure. Machine snapshot:
   `.ultramath/smy3ip531/m1/direct6_synth_nl_a_report.json`.
2. **`withdrawn_synth_nl_a_filtered4.py`** — both switch and window formed
   from the filtered amplitude, eliminating the output-filter/adjoint pair.
   Strict Gate 0/1/2 PASS with four solves and blind maximum 39.03 s;
   `vP_grad_L2` 3.6909/2.9799/11.5008/6.7972. However train/blind $D_0$ is
   4.20208/2.51337% and $|dE|$ is 838.462/738.730, with static errors
   3.84004/3.05764%. It meets the solve target but loses too much Gate-2
   accuracy. Withdrawn in favor of the six-solve balanced final. Machine
   snapshot: `.ultramath/smy3ip531/m1/filtered4_synth_nl_a_report.json`.

Changing the final standardized solve tolerance from $10^{-13}$ to $10^{-11}$
left all reported physical metrics unchanged and reduced blind maximum wall
from 46.19 s to 39.84 s. Independent adjoint checks were repeated after that
numerical change. No response, pole, switch, window, or regulator constant was
tuned. The final selection is therefore a documented accuracy/smoothness/cost
tradeoff, not a claim that the at-most-five-solve aspiration was reached.
