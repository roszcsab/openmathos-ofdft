# Round 4 worker 1: surgical repair of `m4_frac_smooth`

## Outcome

Three revisions were implemented with `verifier.operators`, evaluated once each through `evaluate_candidate.py --round round4`, and honestly failed Gate 1. All three pass Gate 0 and the independent radial adjoint check with absolute and relative errors below `1e-10`. `m1_logradial` and `m1_softswitch` retain a **passing diagnostic Gate 2** and beat `tf_vw9` on both frozen train systems and the blind aggregate. `m1_gea2_quartic` fails diagnostic Gate 2. No candidate has the prohibited baseline structural SHA, all have `empirical_parameters=[]`, and Gate 3 was never requested.

The key remaining defect is the nonlocal adjoint's effective vW coefficient, not a missing exact law. On the original Ne SCF solution it falls to `0.0538174`, below the GEA2 value `1/9`, while the frozen-KS energy is deceptively accurate. No revision generates the reference Be/Ne L-shell maximum.

## Compliance and artifacts

- `verifier/` and `reference_data/` were not modified; no custom FD, spline, trapezoid, or Helmholtz stencil was introduced.
- Every candidate imports its gradients, adjoints, and radial/3D integration from `verifier.operators`; every machine report says `operator_import_check: OK`.
- Candidates: `round4_targeted_3d/candidates/m1_logradial.py`, `m1_softswitch.py`, `m1_gea2_quartic.py`.
- Machine reports: `runs/round4/m1_logradial_report.json`, `m1_softswitch_report.json`, `m1_gea2_quartic_report.json`.
- Reproduction and raw diagnostics: `round4_targeted_3d/worker1_repair/diagnose_m4.py`, `verify_worker1.py`, `m4_train_diagnosis.json`, and `worker1_verification.json`.
- Only aggregate blind summaries are quoted. Shell/profile inspection used train Be/Ne only. No runtime KS solver or Gate 3 call was used.

## Mathematical diagnosis of Round-3 `m4_frac_smooth`

Let $S$ be the normalized compact radial average and $B=S\tau_{TF}+\epsilon$. Since $S^*_W p=K(Wp/\mathrm{den})$, the derivative of $T=\int[\tau_{vW}+g(\eta)\tau_{TF}]$ has the coefficients

$$c_{vW}=1+S_W^*(\tau_{TF}g'(\eta)/B),\qquad c_{TF}=g-S_W^*(\tau_{TF}g'(\eta)\eta/B).$$

For the original gate, with $D=1+\sqrt{1+\delta}$ and $s=\sqrt{x^2+\delta}$,

$$\frac{dg}{dx}=\frac{1+x/s}{D},\qquad \frac{d^2g}{dx^2}=\frac{\delta}{Ds^3}.$$

Thus the switch curvature at $x=0$ scales as $1/(D\sqrt\delta)$: it is $O(10^4)$ at $\delta=10^{-8}$ and $O(10^2)$ at $\delta=10^{-4}$. This motivated the soft-switch revision, without fitting a constant to densities.

The train diagnosis separates three effects:

1. **He nonconvergence is a nuclear-boundary/adjoint-stiffness failure, not energy oscillation.** The original He run is monotone, has scaled gradient `0.0010007570`, but reaches iteration 1500 with active Euler residual `5070.0282` at `r=0.01`. The first active residuals alternate (`+5070`, `-1234.8`, `+831.4`, ...) with $v_P$ extrema `-1063.1074` and `5256.8358`. The switch is near $x=0$ there ($\eta=1.1041524$, $\eta_c=1.1111111$). Softening $\delta$ reduces the largest active residual to `3138.9257` but does not remove the maxiter stall.
2. **Ne is an energy-versus-potential cancellation.** Its frozen-KS relative kinetic error is only `0.00264705`, but the Euler-potential relative L2 error is `3.2966156`, SCF density L2 is `4.8242329`, and SCF maximum density is `1288.9376` versus train reference `606.4351`. The effective $c_{vW}$ minimum is `0.0538174` at `r=0.1825755`, suppressing stabilizing vW curvature below `1/9`. Be has the opposite regime: $c_{vW}^{min}=0.2780860$ and SCF kinetic error `0.966977`, above baseline `0.577737`. One nonlocal gate therefore produces opposite Be/Ne kinetic-error signs.
3. **The absolute tail floor is real but is not the He cause.** Ne has 19 SCF points below `1e-30`; He has none. Removing the floor in the logarithmic-radial revision produced static tail potentials of order `1e12` and a spurious He SCF maximum density `52.4054`. This is why the stable sqrt-amplitude channel was restored in the other revisions.

## Exact Gate 0 metrics

All entries are copied from the machine reports. Gate 0's derivative criterion is **relative** `<1e-10`; absolute errors are also listed to avoid overstating that check.

| candidate | scaling max rel. | size abs. | derivative abs. / rel. | UEG energy / potential max rel. | UEG max abs vP | adversarial inf vP |
|---|---:|---:|---:|---:|---:|---:|
| `m1_logradial` | 3.3718981604840916e-16 | 0 | 2.856381797755603e-10 / 6.85069927940426e-13 | 3.561270687940098e-16 / 1.7094099302112464e-16 | 1.1102230246251565e-16 | -1246109.8044209778 |
| `m1_softswitch` | 3.3718979712074334e-16 | 0 | 2.53749021794647e-10 / 6.085874940514653e-13 | 3.561270687940098e-16 / 1.7094099302112464e-16 | 1.1102230246251565e-16 | -1246136.5687553096 |
| `m1_gea2_quartic` | 5.059918655112682e-16 | 0 | 1.6075318853836507e-10 / 3.8556602620289325e-13 | 3.561270687940098e-16 / 0 | 0 | -196410.4664359078 |

All Gate 0 statuses are `PASS`; none claims global vP positivity.

Structural SHA-256:

- `m1_logradial`: `741c3fce2d05e95bc0cc52e58db6f31562ada7a000de7c771c39ae3fd017f794` (same continuum functional as m4).
- `m1_softswitch`: `741c3fce2d05e95bc0cc52e58db6f31562ada7a000de7c771c39ae3fd017f794` (conditioning revision of the same symbolic family).
- `m1_gea2_quartic`: `35cd23f98729a92faa689a8cae6cd91cc7264ac3026a9dd3e218d37b0b628369`.
- Prohibited baseline SHA `1f4dd8f2...` does not occur.

## Gate 1: all train metrics and blind aggregates

`T err` is SCF kinetic absolute error; `rho L2` is the SCF density error. Baseline pairs are respectively He `(0.0866899606, 0.4362515492)`, Be `(0.5777371803, 0.9166333147)`, Ne `(13.3376587162, 2.6588151251)`.

| candidate | atom | converged / iterations | static rel. T | T err | rho L2 | atom status |
|---|---|---:|---:|---:|---:|---|
| logradial | He | no / 1500 | 0.00515976811202652 | 0.09562693148316015 | 0.4774796085225536 | FAIL (all three comparisons) |
| logradial | Be | yes / 1414 | 0.0007644383031994671 | 1.0013047952557823 | 0.7866321961527074 | FAIL (T) |
| logradial | Ne | yes / 1413 | 0.002647039266287314 | 4.6961010031565 | 4.826683161973748 | FAIL (rho) |
| softswitch | He | no / 1500 | 0.0074044794326309 | 0.0015273072787143072 | 0.022362062725570713 | FAIL (convergence) |
| softswitch | Be | no / 1500 | 0.00045609838271460035 | 0.9241248738516514 | 0.7667072256005885 | FAIL (convergence, T) |
| softswitch | Ne | no / 1500 | 0.0025839789724428643 | 4.525736626022763 | 4.657519684953875 | FAIL (convergence, rho) |
| quartic | He | no / 1500 | 0.009671054954725153 | 0.015147709730733538 | 0.08226935597598034 | FAIL (convergence) |
| quartic | Be | no / 1500 | 0.02566785530942941 | 1.11775809985164 | 0.6361946571672777 | FAIL (convergence, T) |
| quartic | Ne | yes / 1488 | 0.06126416006770188 | 2.889515385626069 | 3.687923730006157 | FAIL (rho) |

| candidate | Gate 1 blind aggregate | mean static T rel. | mean SCF density rel. L2 |
|---|---|---:|---:|
| logradial | FAIL | 0.0021374799162123303 | 0.2471990069979854 |
| softswitch | FAIL | 0.0021851221990264883 | 0.24854961720475327 |
| quartic | FAIL | 0.049188666405168606 | 0.26588426668989096 |

The baseline blind pair is `(0.005316, 0.230410)` to the precision recorded in REPORT_R3; none beats its density aggregate.

## Diagnostic Gate 2

Baseline relative errors are Al `0.10503871232400025`, H2 `0.021598168299027273`, blind aggregate `0.0805986`.

| candidate | diagnostic status | Al T / rel. err. | H2 T / rel. err. | blind summary rel. err. |
|---|---|---:|---:|---:|
| logradial | PASS | 3.214616143289109 / 0.09632725329538991 | 1.111699408314577 / 0.0098521204193402 | PASS / 0.06833168231387142 |
| softswitch | PASS | 3.2146314854791145 / 0.09632294039507312 | 1.1139388138574347 / 0.011886364945351197 | PASS / 0.0683164448309552 |
| quartic | FAIL | 3.183358648334939 / 0.10511416441051888 | 1.1073327558368888 / 0.005885514670747426 | FAIL / 0.08585024608037505 |

The first two preserve the useful frozen-3D improvement despite Gate 1 failure. Quartic H2 improves, but Al is slightly worse than baseline and the blind aggregate fails.

## What the three revisions establish

### 1. `m1_logradial`

This uses $u=\log(\rho+\epsilon)$, $q=G_r u$, $\tau_{vW}=\rho q^2/8$ and the exact standardized adjoint

$$v_{vW}=c_{vW}q^2/8+G_r^*(c_{vW}\rho q/4)/\rho.$$

It preserves static energy and diagnostic Gate 2 but is numerically worse in atomic tails and He SCF. A pure logarithmic radial repair is therefore rejected.

### 2. `m1_softswitch`

This restores the sqrt-amplitude channel and changes only switch conditioning to $\delta=10^{-4}$. It gives the best He kinetic error (`0.0015273`) and improves Ne density from `4.82423` to `4.65752`, but all three train atoms hit maxiter. Switch curvature alone does not repair the SCF stall.

### 3. `m1_gea2_quartic`

This is a genuine functional revision:

$$T_s=\int[(1-\tfrac89g)\tau_{vW}+g\tau_{TF}],\qquad g=1/[1+(\eta/\eta_c)^4].$$

It joins the exact vW one-orbital endpoint to TF+vW/9 at $g=1$. Quartic is the largest even power with $\max|g_\eta|<1$: the maximum is `0.9586850904569523` at $y=(3/5)^{1/4}$; sextic gives `1.3882062159068465`. With $f=\tau_{TF}-(8/9)\tau_{vW}$, the exact coefficients are

$$c_{vW}=1-\tfrac89g+S^*(fg'/B),\qquad c_{TF}=g-S^*(fg'\eta/B).$$

Ne now converges and its density improves to `3.68792`, but still fails baseline; Be kinetic error and diagnostic Gate 2 worsen. The GEA2 endpoint alone does not bound the interior nonlocal coefficient or create shells.

## Independent adjoint and train-shell verification

`verify_worker1.py` uses a smooth synthetic nonzero-mean radial variation (no benchmark fitting), FD4 step `5.5e-5`, and `radial_integrate`:

| candidate | absolute error | relative error |
|---|---:|---:|
| logradial | 6.406253305613063e-11 | 4.35750599368469e-13 |
| softswitch | 6.994582690822426e-11 | 4.7576722165066e-13 |
| quartic | 6.161826604511589e-11 | 3.9832321347953215e-13 |

The reference shell maxima of $n(r)=4\pi r^2\rho(r)$ are Be `(0.2695091, 3.9226284)` and `(2.0431027, 0.8005146)`; Ne `(0.1034445, 10.8277488)` and `(0.6523037, 7.8760862)`. Principal SCF maxima are:

| candidate | Be principal $(r,n)$ | Ne principal $(r,n)$ | L shell? |
|---|---|---|---|
| original m4 | (0.2848633, 3.1839237) | (0.1778600, 8.3319464) | no |
| logradial | (0.2848633, 3.1837280) | (0.1778600, 8.3318553) | no |
| softswitch | (0.2775059, 3.1858199) | (0.1732662, 8.3826842) | no |
| quartic | (0.2924158, 3.4512285) | (0.1601846, 9.5290322) | no |

Additional tiny core splittings and remote maxima are recorded in `worker1_verification.json`; none is the missing Be L peak at `2.0431` or Ne L peak at `0.6523`. The small remote maxima have $n\approx0.003$ and are not physical L shells.

## Reproduction

From the repository root, the exact evaluation commands used were:

```bash
python3 verifier/evaluate_candidate.py round4_targeted_3d/candidates/m1_logradial.py --round round4
python3 verifier/evaluate_candidate.py round4_targeted_3d/candidates/m1_softswitch.py --round round4
python3 verifier/evaluate_candidate.py round4_targeted_3d/candidates/m1_gea2_quartic.py --round round4
```

Diagnostics are reproduced by:

```bash
python3 round4_targeted_3d/worker1_repair/diagnose_m4.py
python3 round4_targeted_3d/worker1_repair/verify_worker1.py
```

A viable next architecture must control the **nonlocal adjoint coefficient itself** (rather than only $g$ or its switch curvature) and reduce nuclear-boundary stiffness without logarithmic tail amplification. More constant tuning of this same gate is not justified by these results.
