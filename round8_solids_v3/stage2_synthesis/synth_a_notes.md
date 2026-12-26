# Stage-2 synthesis A — minimax-Lindhard bridge

## 0. Result and compliance

**Machine result: overall PASS; Gate 0 PASS, Gate 1 PASS, Gate 2 PASS.**
All four train and all four blind DFTpy SCFs converged with monotone finite
energies, and all train/blind aggregate density and energy bars are strictly
passed. Gate 3 was not requested or run: `SKIPPED_DISABLED`, budget `0/3`.

Final artifacts:

- candidate: `round8_solids_v3/candidates/synth_a.py`
- required machine report: `runs/round8/synth_a_report.json`
- these notes: `round8_solids_v3/stage2_synthesis/synth_a_notes.md`

The only final evaluation command was

```bash
python3 verifier/evaluate_candidate.py round8_solids_v3/candidates/synth_a.py --round round8 --suite solids_v3
```

No `--allow-gate3` flag was used. Reference integrity is `OK (40/40)` and
`operator_import_check.status == "OK"`. The candidate imports all differential,
integration, divergence, and adjoint operations from `verifier.operators`, and
TF/vW helpers from `verifier.schema`. It has no custom FD, spline, quadrature,
or Helmholtz stencil and performs no Helmholtz solves.

Contract identities:

- structural SHA-256: **`5209eccdaaacf57b4b19ce1e99de91ded2c8bcfc95d2e1564846b2600727a80b`**
- exact symbolic-expression SHA-256: `0ccfda68292eab3a57695e5986023370630dfd0adfcd609196c3882431c5e7ff`
- `empirical_parameters=[]` (zero empirical parameters)
- `locality="semilocal"`
- `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`
- `is_baseline_control=False`
- the structural SHA differs from all three prohibited baseline SHAs.

No blind reference file was opened. Blind values below are aggregate scalars
from the machine JSON only. No constant was selected using a Gate-1/2 outcome
or threshold. In particular, the near-miss was not repaired by an exponent or
threshold sweep: the new coefficient has the closed-form exact-Lindhard
minimax derivation below.

## 1. Analytic construction

Let $C_F=(3\pi^2)^{2/3}$, $C_{\rm TF}=3C_F/10$, and

$$
S=s^2=\frac{|\nabla\log\rho|^2}{4k_F^2}
 =\frac{|\nabla\sqrt\rho|^2}{C_F\rho^{5/3}},\qquad
\tau_{\rm TF}=C_{\rm TF}\rho^{5/3},\qquad \gamma=3\pi^2.
$$

The functional is

$$
T_s[\rho]=T_{\rm vW}[\rho]+\int \tau_{\rm TF}F(S)\,d^3r,
$$

with the actual discrete energy $T_{\rm vW}=\frac12\int|\nabla\sqrt\rho|^2$
and

$$
w(S)=\frac1{1+\gamma S^2},\qquad
F(S)=\left[w\,H_*(S)+(1-w)H_r(S)\right](1+\gamma S^2)^{-1/8},
$$

$$
H_*(S)=\operatorname{sech}(a_*\sqrt S),\qquad
H_r(S)=\operatorname{sech}(a_r\sqrt S).
$$

Numerically, $a_*=0.6338668120995088$ and
$a_r=1.207147963684261$. The latter is the Stage-1 relative-$L^2$ value from
$B_r=1.6885144143956479$ and $a_r=\sqrt{(3-B_r)/0.9}$. The same $3\pi^2$
scale already present in the stable inverse-vW regulator is used for $w$;
there is no new scale, threshold, material parameter, or sharp switch.

### 1.1 Exact minimax-Lindhard coefficient

For $H=1+c_1S+O(S^2)$, the quadratic response is

$$
\frac{K_s(\eta)}{K_{\rm TF}}=1+B\eta^2,\qquad B=3+1.8c_1.
$$

Since $w-1=O(S^2)$ and $(1+\gamma S^2)^{-1/8}-1=O(S^2)$, the entire bridge is
$H_*(S)+O(S^2)$ about a UEG. For
$H_*=\operatorname{sech}(a_*\sqrt S)$, $c_1=-a_*^2/2$, hence
$B=3-0.9a_*^2$.

The exact Lindhard inverse response is $K(\eta)=1/F_{\rm Lind}(\eta)$, with

$$
F_{\rm Lind}(\eta)=\frac12+\frac{1-\eta^2}{4\eta}
\log\left|\frac{1+\eta}{1-\eta}\right|.
$$

Minimize the maximum **absolute** response error
$e(\eta;B)=1+B\eta^2-K(\eta)$. At $\eta=1$, $K(1)=2$. At $\eta=3$,

$$
K(3)=\left(\frac12-\frac23\log2\right)^{-1}.
$$

The minimax optimum balances $e(1)=M$ and $e(3)=-M$. Thus

$$
B_*-1=-(1+9B_*-K(3))
\quad\Longrightarrow\quad
\boxed{B_*=\frac{K(3)}{10}
=\frac1{10(\frac12-\frac23\log2)}
=2.6383915780669254}.
$$

For $B>B_*$, $e(1)$ exceeds the balanced value; for $B<B_*$, $|e(3)|$ exceeds
it. At $B_*$ the remaining eight errors are smaller in magnitude, certifying
the minimax optimum. The active errors are
$e(1)=+1.6383915780669254$ and $e(3)=-1.6383915780669227$. Finally,

$$
\boxed{a_*=\sqrt{\frac{3-B_*}{0.9}}=0.6338668120995088}.
$$

This uses only exact Lindhard response. The resulting analytic ten-point
global relative $L^2$ error is $0.0894294474$; the machine value is
$0.0894295783$.

### 1.2 High-gradient limit, positivity, and adjoint

As $S\to\infty$, $w\to0$ and the construction continuously recovers the
stable Stage-1 envelope

$$
F\longrightarrow \operatorname{sech}(a_r\sqrt S)
(1+3\pi^2S^2)^{-1/8}.
$$

Both sech factors and $w$ are positive, so $F>0$ and the integrated Pauli
energy is nonnegative. No pointwise potential-nonnegativity claim is made.
An independent scan over 200001 values in $S\in[0,10^{14}]$ of the effective
sqrt-density gradient coefficient gave

$$
C_\psi=\frac12+\frac3{10}F_S \ge 0.1556145826736751>0,
$$

with the sampled minimum at $S=0.1687586864430$; both endpoint limits are
nonnegative. There is no anti-diffusive cliff and no $t^{93}$-type factor.

The code differentiates the same discrete energy it integrates. In continuum
notation its Pauli potential is

$$
v_P=v_{\rm TF}(F-SF_S)-\frac1{2\sqrt\rho}
\nabla\cdot\left(0.6F_S\nabla\sqrt\rho\right),
$$

implemented with `radial_grad_adjoint` and `grid3d_div`; the periodic sqrt-vW
potential is the exact matching discrete adjoint. The returned slots are
$(T_s,v_s,v_P,v_s-v_{\rm TF})$, with $v_s=v_{\rm vW}+v_P$.

## 2. Independent derivative and response checks

These checks are separate from the official Gate-0 test. Each uses centered
differences at $h=2\times10^{-4}$ and $10^{-4}$ and the fourth-order
extrapolation $(4D_{h/2}-D_h)/3$. Variations have nonzero mean, and inner
products use the standardized integration weights.

| check | $\int v_s\eta$ | independent FD4 | relative error |
|---|---:|---:|---:|
| radial | -83.57757355234212 | -83.57757355289170 | $6.57581\times10^{-12}$ |
| periodic 3D | 31.598082961420417 | 31.59808296203437 | $1.94300\times10^{-11}$ |

The radial test uses 70 logarithmic points on $[0.02,8]$,
$\rho=e^{-r/4}(1+0.12\cos r)$ and
$\eta=0.08\sin(0.7r)+0.03\cos(0.2r)$. The periodic test uses a $12^3$ grid of
side 8, $\rho=0.8+0.12\cos x+0.07\sin(2y+0.3)+0.04\cos(z+x)$ and
$\eta=0.04\sin(2x)+0.025\cos y+0.015$.

The official Gate-0 FD4 relative error is smaller still:
$2.8248072851\times10^{-13}$.

## 3. Gate 0 machine results

All seven checks pass.

| check | machine result |
|---|---|
| coordinate scaling | PASS, max relative error $5.05326\times10^{-16}$ |
| 21-Bohr size consistency | PASS, absolute error 0 |
| FD4 functional derivative | PASS, relative error $2.82481\times10^{-13}$ |
| Schema-2.0 decomposition | PASS |
| exact UEG/TF limit | PASS |
| positive Lindhard response | PASS, $\min(K_s/K_{\rm TF})=1.0263839165$ |
| adversarial logging | PASS; no nonnegativity claim |

Lindhard diagnostics: relative $L^2=0.0894295783$, low-$q=0.3224260423$,
crossover=0.3327616609, high-$q=0.0520548779$. The sampled adversarial infima
are $\inf v_P=-9.6209552060$ and
$\inf v_{\rm TF\ excess}=-983.7071796061$; both claims remain `False`.

## 4. Gate 1 machine results

**PASS.** The train mean static error is $0.0554856648174$ and the blind
aggregate mean is $0.0554749530891$, strictly below both relevant baselines.
All potentials are finite and $T_s\ge T_{\rm vW}$ everywhere evaluated;
$\min T_P=0.205523$ Ha. Train mean Euler residual is 4.1734612618; blind
aggregate Euler residual is 7.8167238449.

Train per-system values (static error in %):

| system | static $T$ error % | Euler $L^2$ | `vP_grad_L2` | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 0.695796 | 2.5371869 | 18.4272763 | 2.3765122 |
| Al_bcc | 0.902505 | 1.7517519 | 13.3413112 | 1.1825865 |
| Si_diamond | 7.980301 | 7.7759840 | 25.5005344 | 9.6328674 |
| Al4_cluster_box | 12.615663 | 4.6289223 | 23.2614980 | 1.8331799 |

## 5. Gate 2 machine results

**PASS.** Every train and blind system is converged and monotone. All
`beats_*` comparisons against both `tf_vw9` and `lkt` are `true`.

Train per-system values:

| system | $D_0$ % | signed $dE$ (meV/atom) | iterations | converged / monotone |
|---|---:|---:|---:|---|
| Al_fcc | 2.3516521 | +3.316096 | 33 | yes / yes |
| Al_bcc | 2.2283173 | +34.473761 | 44 | yes / yes |
| Si_diamond | 6.3061807 | +1937.430822 | 33 | yes / yes |
| Al4_cluster_box | 6.3294546 | +1781.028776 | 69 | yes / yes |
| **mean** | **4.3039012** | **mean $|dE|$ 939.062364** | | all / all |

Blind **aggregate only**: four systems evaluated, all converged and monotone,
mean $D_0=3.2637272251\%$, mean $|dE|=1349.1665351$ meV/atom.

Against the stricter LKT bars:

- train $D_0$: $4.3039011979<4.3319215780$% (margin 0.0280203802 pp);
- train mean $|dE|$: $939.0623638<1259.0739473$ meV/atom;
- blind $D_0$: $3.2637272251<3.3057953112$% (margin 0.0420680861 pp);
- blind mean $|dE|$: $1349.1665351<1764.3492193$ meV/atom.

The Al phase ordering is **not repaired**: bcc-minus-fcc is
+12.8504571 meV/atom versus the reference -18.3072075 meV/atom, an absolute
error of 31.1576646 meV/atom. This is disclosed explicitly and is not hidden
by the aggregate Gate-2 pass.

## 6. Withdrawn prototypes and negative results

All files below are **withdrawn**, are outside `candidates/`, and are not final
candidates. Their reports preserve the evaluated path.

1. `stage2_synthesis/proto_a_l2gap8.py` — direct global-$L^2$ sech substitution
   with the original inverse-vW envelope. Gate 0 passed with Lindhard 0.0849614
   and all eight SCFs converged, but Gate 1 failed (train/blind static
   0.0819848/0.0744867) and Gate 2 failed (train $D_0=4.95025$%, blind
   $D_0=3.49663$%). Report: `runs/round8/proto_a_l2gap8_report.json`.
2. `stage2_synthesis/proto_a_response_bridge.py` — global-$L^2$ low-response
   bridge. Gate 0/1 passed and all eight SCFs converged. Blind aggregates
   passed, but train $D_0=4.336000$% missed the LKT bar by 0.0040784 pp;
   superseded by the exact minimax construction. Report:
   `runs/round8/proto_a_response_bridge_report.json`.
3. `stage2_synthesis/proto_a_twopole_decomp.py` — response-subtracted positive
   ordered two-pole correction with a quartic output gate and full weighted
   adjoints. Gate 0/1 passed with Lindhard 0.0584231 and static train/blind
   0.0285577/0.0278062, but periodic train SCFs collapsed at 199 iterations
   and Al4 timed out. Withdrawn for SCF instability despite correct response
   and adjoints. Report: `runs/round8/proto_a_twopole_decomp_report.json`.
4. `stage2_synthesis/proto_a_minimax_bridge.py` — pre-promotion version of the
   final minimax functional, superseded by the cleaned final module. Its
   report also passed all Gates 0–2: `runs/round8/proto_a_minimax_bridge_report.json`.

No other synth-named candidate was created. Gate 3 remains untested by this
worker and is left entirely to the coordinator.
