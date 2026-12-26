# Worker 1 — coercive repair of `w4_screened_ratio_mix`

## 0. Outcome

**`w1_coercive_q4_filteredconvex.py` has machine-verified Gate 0 + Gate 1 + Gate 2 PASS.**
All four train and all four blind DFTpy SCFs converged monotonically. The
candidate strictly beats both `tf_vw9` and `lkt` on train and blind mean $D_0$
and mean $|dE|$. Gate 3 was not run or requested.

The campaign response/stretch targets are **not all met**: pointwise Lindhard
RMS is $0.262276$ (better than both LKT and `synth_a`, but above $0.25$),
maximum relative error for $\eta\le1$ is $0.567639$ (worse than LKT and above
$0.35$), and minimum high-$q$/Nyquist response is $0.031869$ (a hard-Gate-0
pass, but below the requested $0.05$ margin). The final functional uses seven
rather than nine Helmholtz solves per evaluation; the requested 3–5-solve
target was not reached. The slowest blind SCF took 51.05 s, below but not far
below the 60 s cap. These limitations are explicit; the overall machine PASS
is not presented as completion of every stretch target.

Final module and authoritative report:

- `round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py`
- `runs/round9/w1_coercive_q4_filteredconvex_report.json`

## 1. Compliance and artifacts

Every evaluated module declares `locality="nonlocal"`,
`empirical_parameters=[]`, `claims_vP_nonnegative=False`, and
`claims_vTF_excess_nonnegative=False`. Every report has
`operator_import_check.status="OK"` and reference integrity `OK (40/40 files)`.
All differential, integration, and Helmholtz operations are imported from
`verifier.operators`; vW/TF helpers come from `verifier.schema`. No custom
stencil, spline, quadrature, orbital solver, or custom DFTpy driver was used.
No verifier, reference, baseline, rule, or prior-round file was changed.
No blind file was opened; all blind numbers below are aggregate scalars from
machine JSON. No `--allow-gate3` flag was used.

The only evaluation command was

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round round9 --suite solids_v3
```

Machine metrics for all seven evaluated variants are extracted in
`machine_summary_w1.json` by `build_machine_summary_w1.py`. Independent
adjoint checks and the train-only signed-channel diagnostic are in
`adjoint_checks_w1.json` and `signed_channel_diagnostic_w1.json`.

## 2. Failure mechanism and coercive construction

### 2.1 The signed two-pole channel

With $u_j=S_j\rho$, the original bulk energy density is

$$
e_A=C_{\rm TF}\left(2u_1^{5/3}-u_2^{5/3}\right).
$$

The pole ordering $u_1\ge u_2$ does not ensure positivity. The actual pointwise
criterion is

$$
e_A<0 \quad\Longleftrightarrow\quad u_2>2^{3/5}u_1,
\qquad 2^{3/5}=1.5157165665.
$$

The longer-range second pole can dominate in low-density interstitial and tail
regions. Multiplication by $1-\lambda(\mathbf r)\ge0$ preserves this negative
sign, so the mixture retains a negative variational direction. This explains
why excellent frozen energies do not prevent an SCF-driven collapse.

The train-only diagnostic verifies this on periodic Al-fcc-grid perturbations,
not just in vacuum. A positive normalized periodic Gaussian with
$\sigma=1.0$ Bohr reaches $\max(u_2/u_1)=2.71774$, has 6,470 negative-$e_A$
points, and has signed-channel integral $-0.00188815$ Ha. A broader
$\sigma=1.5$ Bohr perturbation also crosses the threshold (437 negative
points). The unperturbed Al references have no negative points, showing that
this is a perturbation-driven SCF mechanism. The frozen Al4 reference already
has 15,075 negative points and $\max(u_2/u_1)=1.67094$. See
`diagnose_signed_channel_w1.py` and its JSON output.

### 2.2 Repair A: exact $C^2$ singlet floor

Define

$$
z=\frac{2u_1^{5/3}-u_2^{5/3}}{\rho^{5/3}},\qquad
e_A^+=C_{\rm TF}\rho^{5/3}\Phi(z),
$$

where

$$
\Phi(z)=
\begin{cases}
1/2,&z\le0,\\
1/2+z^3-z^4/2,&0<z<1,\\
z,&z\ge1.
\end{cases}
$$

This is the same zero-fit closed-shell singlet $T_{\rm TF}/2$ envelope used in
the Round-8 stabilized two-pole module. It is $C^2$, monotone, and satisfies

$$
\Phi(z)\ge\max(z,1/2).
$$

At the UEG point $z=1$, value, first derivative, and second derivative are
unchanged. Consequently UEG, GEA2, GEA4, and the complete quadratic Lindhard
response are unchanged. The high-gradient density is
$e_B=\tau_{\rm TF}F(z_B)\ge0$ with
$F(z_B)=\operatorname{sech}(4\sqrt{z_B}/3)$ and
$z_B=\tau_{\rm vW}/\tau_{\rm TF}$. Therefore, for any weight
$0\le\bar\lambda\le1$,

$$
(1-\bar\lambda)e_A^+ + \bar\lambda e_B \ge 0
$$

pointwise, which guarantees $T_P\ge0$ and removes the signed collapse channel.
It does not by itself guarantee good metallic minima; the first two machine
runs below demonstrate that distinction.

### 2.3 Repair B: curvature switch, convex cap, and positive filtering

The final pole lengths use the vacuum-safe pure local-Fermi form

$$
\ell_j^{-2}=a_jk_F^2,
$$

removing the additional density-gradient screening that increased SCF cost and
did not repair the metallic minima. The switch uses $U=u_1$,
$Z=\tau_{\rm vW}/(C_{\rm TF}U^{5/3})$, $Q=1-\rho/U$, and

$$
X=\frac{27\pi^2}{25}Z^2e^{-Q}
  +\frac{3\pi^2Q^4}{1+e^Q}.
$$

The $Q^4$ term remains active on spectral Nyquist modes, where the gradient
channel vanishes. Both $Z$ and $Q$ are second order about a UEG, so
$X=O(\varepsilon^4)$.

The raw logistic weight $\lambda_0=X/(1+X)$ is convex-order capped by

$$
\lambda_*=\frac{X}{1+2X}=\frac{\lambda_0}{1+\lambda_0},
\qquad 0\le\lambda_*\le\frac12.
$$

The $1/2$ endpoint is the analytic singlet envelope factor, not a threshold
fitted to a system. Finally the weight is filtered through the same positive,
constant-preserving resolvent:

$$
\bar\lambda=S_1\lambda_*.
$$

Thus $0\le\bar\lambda\le1/2$, the pointwise coercivity proof remains valid,
and $\bar\lambda=O(\varepsilon^4)$ leaves quadratic response untouched. The
filter removes grid-scale weight oscillations: train $vP_{\rm grad}$ falls to
3.15/2.13/8.98/4.87, and this is what turns the train-only pass of the
unfiltered capped variant into a full train+blind Gate-2 pass.

### 2.4 Exact adjoints

For the floored channel, the pole sources contain the output weight
$1-\bar\lambda$ and $\Phi'(z)$:

$$
w_1=S_1\!\left[(1-\bar\lambda)\,2V_{\rm TF}\Phi' u_1^{2/3}\right],\qquad
w_2=S_2\!\left[-(1-\bar\lambda)\,V_{\rm TF}\Phi' u_2^{2/3}\right],
$$

where $V_{\rm TF}=(5/3)C_{\rm TF}$. The explicit density term is

$$
(1-\bar\lambda)v_{\rm TF}(\Phi-z\Phi').
$$

For $d=e_B-e_A^+$, raw-switch derivatives use $d_{\rm eff}=S_1d$. Both $U$
and the filtered weight contribute screening fluxes. In particular,

$$
R_\lambda=\ell_1^2\left[
\operatorname{grad\_dot}(S_U,U)+
\operatorname{grad\_dot}(d_{\rm eff},\bar\lambda)
\right].
$$

Using $(d,\bar\lambda)$ in the second term is wrong; an independent
finite-contrast check caught that error before the passing CLI evaluation.
All weights are inside their corresponding solves and fluxes, not multiplied
onto completed potentials.

The exact pole constants are

$$
\delta=\sqrt{116/135},\qquad
\alpha_1=4/3+\delta,\qquad \alpha_2=\alpha_1+\delta,\qquad
a_j=4/\alpha_j.
$$

The switch coefficient $27\pi^2/25=3\pi^2(3/5)^2$ is the reduced-gradient
conversion and $3\pi^2$ is the dimensionally fixed curvature normalization.
The sech coefficient $4/3$ imposes exact GEA2 and gives $-8/9\le F_z\le0$, so
its explicit vW coefficient is at least $1/9$. There are no fitted constants.

## 3. Passing candidate: contract and Gate 0

- Structural SHA-256:
  `c94282f2a68a5547487a2edae1dbca9436a6b7d1c388295e82abf6b338f75bd6`
- Metadata: `empirical_parameters=[]`, `locality="nonlocal"`; both potential
  nonnegativity claims are `False`; operator import status `OK`.
- Coordinate scaling maximum relative error: $5.0592\times10^{-16}$.
- Size-consistency absolute/relative error: $3.1086\times10^{-14}$ /
  $7.1670\times10^{-15}$.
- Official FD4 relative error: $6.4368\times10^{-13}$.
- Independent finite-contrast periodic FD4: $3.3671\times10^{-13}$.
- Independent positive-tail radial FD4: $2.1605\times10^{-12}$.

| response metric | value |
|---|---:|
| legacy Lindhard relative $L^2$ | 0.0584413293 |
| pointwise relative RMS | 0.2622762699 |
| maximum relative error, $\eta\le1$ | 0.5676385594 |
| low-$q$ relative $L^2$ | 0.0930042894 |
| crossover relative $L^2$ | 0.2225614348 |
| high-$q$ relative $L^2$ | 0.0323939485 |
| minimum scan $K_s/K_{\rm TF}$ | 1.0039864590 |
| minimum high-$q$/Nyquist $K_s/K_{\rm TF}$ | 0.0318689620 |

Gate 0 passes all hard checks. The last three accuracy/stability rows also
show precisely where the requested stretch targets remain unmet.

## 4. Passing candidate: Gate 1

Train static-$T$ errors are percentages; Euler and $vP_{\rm grad}$ are the
machine $L^2$ metrics.

| system | static $T$ error (%) | Euler $L^2$ | $vP_{\rm grad}$ | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 1.66217 | 1.07029 | 3.15050 | 2.40203 |
| Al_bcc | 2.03398 | 0.79355 | 2.13404 | 1.19745 |
| Si_diamond | 7.89139 | 4.99027 | 8.98045 | 9.62189 |
| Al4_cluster_box | 6.95852 | 2.37328 | 4.86706 | 1.68399 |
| **train mean** | **4.63651** | **2.30685** | — | — |

Blind aggregate static-$T$ error is **4.40081%** and Euler $L^2$ is
**6.51396**. Potentials are finite everywhere, the vW lower bound holds on all
systems, and $\min T_P=0.206846$ Ha. Gate 1 passes. The final train Euler and
all four $vP_{\rm grad}$ values are below the quoted LKT diagnostics.

## 5. Passing candidate: Gate 2

Signed $dE$ is in meV/atom; $D_0$ is in percent. Times below are DFTpy-internal
seconds from the machine report; aggregate maximum process times follow.

| system | status | iterations | monotone | $D_0$ (%) | signed $dE$ | DFTpy time (s) |
|---|---|---:|---|---:|---:|---:|
| Al_fcc | PASS | 34 | yes | 2.95807 | +197.355 | 2.383 |
| Al_bcc | PASS | 33 | yes | 3.08042 | +248.246 | 2.450 |
| Si_diamond | PASS | 32 | yes | 5.41664 | +2292.677 | 2.276 |
| Al4_cluster_box | PASS | 64 | yes | 5.44527 | +978.992 | 44.065 |

- Train: all converged and monotone; mean $D_0=\mathbf{4.225103\%}$ and mean
  $|dE|=\mathbf{929.317}$ meV/atom. Both strictly beat LKT's 4.331922% and
  1259.074 meV/atom bars.
- Blind aggregate: all converged and monotone; mean
  $D_0=\mathbf{2.442756\%}$ and mean $|dE|=\mathbf{1284.539}$ meV/atom.
  Both strictly beat LKT's 3.305795% and 1764.349 meV/atom bars.
- Both baseline-comparison blocks report `beats_all=true` for `tf_vw9` and
  `lkt`.
- Maximum process wall time is 44.56 s on train and 51.05 s on blind.
- Al bcc-minus-fcc is +32.5837 meV/atom versus reference -18.3072, an absolute
  phase error of 50.8909 meV/atom. Gate 2 does not require this ordering, so it
  is disclosed rather than omitted.

## 6. Final modules and honest nearest misses

Four clean modules remain in `candidates/`; all have distinct structural SHAs
and zero empirical parameters.

| module | structural SHA-256 | Gates 0/1/2 | machine outcome |
|---|---|---|---|
| `w1_coercive_q4_filteredconvex.py` | `c94282f2a68a5547487a2edae1dbca9436a6b7d1c388295e82abf6b338f75bd6` | PASS/PASS/PASS | Full strict gate pass; response/stretch misses above |
| `w1_coercive_q4_convexmix.py` | `217d4971d9e2c251c590c08f53431fd2f2083de9156f06f5cc796335559ee151` | PASS/PASS/FAIL | All 8 monotone; train $D_0=4.28942\%$, $|dE|=602.949$ passes, but blind $D_0=7.79189\%$ fails |
| `w1_coercive_purekf_ratio.py` | `33a5ce06160cdb2fe6945bf534e9d451799c856494280f0e834c9611300f45c0` | PASS/PASS/FAIL | Best frozen static 0.7745%/2.3208% train/blind; Al4 $D_0=4.6829\%$, +23.58 meV/atom, but Al $D_0\approx43\%$ and blind not all converged |
| `w1_coercive_ratio_floor.py` | `bd2ca3c212b3b5682e8ea39ae5e68e3fec38ae482ffc5c59a6f16774857a9b50` | PASS/PASS/FAIL | Removes -17 eV/atom collapse, but Al $D_0\approx47\%$ and Al4 timeout |

The corresponding authoritative machine reports are
`runs/round9/<stem>_report.json`.

## 7. Withdrawn prototypes and failure diagnosis

The following files are in `worker1_coercive/withdrawn/`, not final candidates:

1. **`w1_coercive_q4_purekf.py`** — five-solve uncapped $Q^4$ repair. It removes
   the catastrophic metallic energy collapse, but Al-bcc reaches flag 2 at 199
   iterations; train/blind $D_0=7.1215\%/8.6801\%$. Its frozen $vP_{\rm grad}$
   values (24.25/20.34/49.79/23.23) motivated the smoothing repair.
2. **`w1_coercive_q4_rational.py`** — exact-GEA2 rational tail replacing sech.
   It is smooth but worse: train $D_0=4.48444\%$ and blind $D_0=7.93973\%$.
   Withdrawn; no parameter tuning was attempted.
3. **`w1_coercive_q4_singletmix.py`** — explicitly invalid and not defensible.
   Its code implemented $X/(2+X)$ while using the adjoint of $X/(1+2X)$.
   Small-amplitude Gate-0 FD checks cannot see that second-order mismatch.
   It terminated with DFTpy flag 1 and is rejected despite passing Gates 0/1.
   The corrected map was independently checked at finite contrast before any
   subsequent CLI run.

A filtered-weight prototype using the unadjointed screening pair
$\operatorname{grad\_dot}(d,\bar\lambda)$ gave independent FD4 error
$1.3\times10^{-5}$ and was never submitted to the CLI. Replacing it with
$\operatorname{grad\_dot}(S_1d,\bar\lambda)$ restored
$3.37\times10^{-13}$ and produced the final passing module.

## 8. Solve count, timing, and reproduction

The original full-ratio w4 functional uses nine solves. The final functional
uses seven: three forward solves ($u_1,u_2,\bar\lambda$) and four adjoint
solves ($w_1,w_2,d_{\rm eff},S_U$). Thus the 3–5-solve aspiration was not
reached. The full evaluation took 120.92 s; train and blind Gate-2 totals were
52.81 s and 59.54 s, respectively. Al4 remains the cost bottleneck.

Reproduction and checks:

```bash
python3 verifier/evaluate_candidate.py \
  round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py \
  --round round9 --suite solids_v3
python3 round9_nonlocal_breakthrough/worker1_coercive/check_adjoints_w1.py
python3 round9_nonlocal_breakthrough/worker1_coercive/diagnose_signed_channel_w1.py
python3 round9_nonlocal_breakthrough/worker1_coercive/build_machine_summary_w1.py
```

Gate 3 is coordinator-only and was never invoked.
