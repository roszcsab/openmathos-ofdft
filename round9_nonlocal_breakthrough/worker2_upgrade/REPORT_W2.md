# Worker 2 — windowed coercive upgrade of the two-pole KEDF

## 0. Outcome and final artifact

**Verifier v3.1 machine result: `overall=PASS`; Gate 0, Gate 1 and Gate 2 all
PASS.** All four train and all four blind DFTpy SCFs converged with monotone
finite energies. The final candidate is genuinely real-space nonlocal and has
zero empirical parameters.

- Candidate: `round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py`
- Machine report: `runs/round9/w2_windowed_vw_reg_report.json`
- Condensed machine metrics: `round9_nonlocal_breakthrough/worker2_upgrade/machine_summary_w2.json`
- Structural SHA-256: **`7a9cc20f65220d5fe196ea79d50532e556c3d87d6390f8466e08dacb3397f822`**
- Exact symbolic-expression SHA-256: `6c86c20a7238c08cc22b30974c90679b74370a6b123780f78c01b2a0c42c8988`
- `METADATA`: `locality="nonlocal"`, `empirical_parameters=[]`,
  `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`.
- `operator_import_check.status="OK"`; reference integrity `OK (40/40)`.
- The structural SHA differs from tf_vw9, LKT and WT. Gate 3 was not run:
  `SKIPPED_DISABLED`, with no `--allow-gate3` and budget use `0/3`.

The only evaluation command for the final module was

```bash
python3 verifier/evaluate_candidate.py round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py --round round9 --suite solids_v3
```

**Remaining target shortfalls, stated explicitly.** The pointwise Lindhard RMS
is 0.262276: it strictly beats LKT (0.312245) and synth_a (0.443224), but misses
the aspirational 0.25 level. The maximum relative error for eta<=1 is 0.567639,
not below 0.35 and not better than LKT's 0.435833. The even-grid Nyquist
minimum is positive (0.031869), but below the aspirational 0.05. Thus this is a
strict verifier Gate 0–2 pass, not a claim that every stretch metric was met.
The Al bcc-fcc phase sign also remains wrong, as quantified below.

## 1. Analytical construction

Let

$$
C_F=(3\pi^2)^{2/3},\qquad C_{\rm TF}=\frac{3}{10}C_F,\qquad
k_F^2=C_F\rho^{2/3},\qquad \tau_{\rm vW}=\frac12|\nabla\sqrt\rho|^2.
$$

The base is the unchanged Round-8 two-pole energy. With
$R_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}$, $u_j=R_j\rho$, and
$\ell_j^{-2}=a_jk_F^2$, its exact constants are

$$
\delta=\sqrt{\frac{116}{135}},\qquad
\alpha_1=\frac43+\delta,\qquad \alpha_2=\frac43+2\delta,\qquad
a_j=\frac4{\alpha_j}.
$$

The nonnegative Pauli density is $C_{\rm TF}\rho^{5/3}\Phi(z)$, where

$$
z=2(u_1/\rho)^{5/3}-(u_2/\rho)^{5/3},\qquad
\Phi(z)=\begin{cases}
1/2,&z\le0,\\
1/2+z^3-z^4/2,&0<z<1,\\
z,&z\ge1.
\end{cases}
$$

Here $\Phi$ is $C^2$, monotone and bounded below by $1/2$. Consequently the
base Pauli energy is at least $T_{\rm TF}/2$, while UEG and its complete
quadratic response are unchanged:

$$
\frac{K_s}{K_{\rm TF}}=3\eta^2+
\frac{2}{(1+\alpha_1\eta^2)^2}-\frac1{(1+\alpha_2\eta^2)^2}.
$$

This imposes exact UEG, GEA2 and GEA4 without a benchmark fit.

### 1.1 Partition-window regulator

Define the reduced gradient

$$
S=\frac{|\nabla\sqrt\rho|^2}{C_F\rho^{5/3}},\qquad
W(S)=\frac{S^2}{(1+S^2)^2}.
$$

Equivalently, $W=H(1-H)$ with $H=S^2/(1+S^2)$: it is the natural partition
window between the low- and high-gradient channels, not a fitted material
switch. The final functional is

$$
\boxed{T_s=T_{\rm vW}+T_{\rm 2pole}-\frac89\int\tau_{\rm vW}W(S)\,d^3r.}
$$

The only regulator coefficient is the exact GEA2/single-orbital vW reduction
$8/9$. Its window is fixed algebraically; no amplitude or threshold was tuned
to Gate 1/2 outcomes.

For a UEG perturbation of order $\epsilon$, $\tau_{\rm vW}=O(\epsilon^2)$,
$S=O(\epsilon^2)$ and $W=O(S^2)=O(\epsilon^4)$. The regulator is therefore
$O(\epsilon^6)$ and leaves the complete quadratic Lindhard curve and every
Nyquist symbol unchanged.

Since $0\le W\le1/4$,

$$
T_s\ge \frac12T_{\rm TF}+\frac79T_{\rm vW},
$$

which is a rigorous bounded-below/coercivity statement. A universal
$T_s\ge T_{\rm vW}$ theorem is **not** inferred from this inequality; the
verifier checks that separate lower bound on every evaluated reference system,
and it holds with $\min T_P=0.20677549$ Ha.

### 1.2 Exact ellipticity bound

For $g=\nabla\sqrt\rho$, the gradient flux of
$\tau_{\rm vW}[1-(8/9)W]$ is $[1-(8/9)J(S)]g$, where

$$
J=W+S W_S=\frac{S^2(3-S^2)}{(1+S^2)^3}.
$$

With $x=S^2$, $J_x=0$ at $x=4\pm\sqrt{13}$. Hence

$$
J_{\max}=0.3790378082455178,\qquad J_{\min}=-0.0549637341714438,
$$

and the flux coefficient lies in

$$
\boxed{0.663077503781762\le 1-\frac89J\le1.048856652596839.}
$$

It is strictly positive everywhere, including both smooth tail limits. This
excludes the anti-diffusive channel diagnosed in the rejected output mix.

### 1.3 Discrete adjoint

The two forward Helmholtz fields and their two weighted adjoint solves are the
same exact discrete implementation as the near miss. Screening sensitivities
use `grid3d_helmholtz_grad_dot` / `radial_helmholtz_grad_dot`. The new regulator
uses the actual discrete sqrt-density energy and its adjoint. With $c=8/9$,
its direct term is

$$
\frac{5c}{6}\frac{|g|^2}{\rho}S W_S,
$$

and its sqrt-density flux is $-cJg$. The flux is passed through
`radial_grad_adjoint` or `-grid3d_div` before division by $2\sqrt\rho$; no
post-multiplied mask or custom stencil is used. Vacuum cells have zero source,
zero regulator energy and smooth tail formulas for $W$, $SW_S$ and $J$.

Official Gate-0 FD4 error is $1.64663\times10^{-12}$. Independent checks in
`check_windowed_adjoints.py` / `adjoint_checks_w2.json` give

| check | integral of $v_s\eta$ | centered FD4 | relative error |
|---|---:|---:|---:|
| periodic, nonzero-mean direction | 84.2930584753753 | 84.2930584759927 | $7.32383\times10^{-12}$ |
| radial, nonzero-mean direction | 884.886216066681 | 884.886216072308 | $6.35816\times10^{-12}$ |

## 2. Gate 0 machine results

**PASS.** Coordinate scaling error is $5.05921\times10^{-16}$, 21-Bohr size
consistency absolute error is $3.45501\times10^{-13}$, and all seven exact-law
checks pass. Schema 2.0 decomposition and exact UEG/TF are satisfied.

| response diagnostic | machine value |
|---|---:|
| legacy Lindhard relative L2 | 0.0584413293 |
| pointwise-relative RMS | 0.2622762699 |
| max relative error, eta<=1 | 0.5676385594 |
| low-q relative L2 | 0.0930042894 |
| crossover relative L2 | 0.2225614348 |
| high-q relative L2 | 0.0323939485 |
| minimum scan $K_s/K_{\rm TF}$ | 1.0039864590 |
| minimum high-q/Nyquist $K_s/K_{\rm TF}$ | 0.0318689620 |

The four v3.1 high-q probes at $h=0.35$ Bohr are:

| probe | $K_s/K_{\rm TF}$ |
|---|---:|
| odd 11^3 axial | 5.3831040691 |
| odd 11^3 corner | 15.6864856008 |
| even 12^3 axial Nyquist | 0.1611090866 |
| even 12^3 corner Nyquist | 0.0318689620 |

No pointwise-potential positivity claim is made. The adversarial scan logs
large negative infima in extreme tails ($\inf v_P=-1.14766\times10^{16}$ and
the same scale for TF-excess), as in the inherited two-pole base; both claims
remain `False` and this is not hidden by Gate 0.

## 3. Gate 1 machine results

**PASS.** Train mean static error is **3.4701568%** and blind aggregate mean is
**2.6977270%**, strictly below the required tf_vw9 limits. Train/blind mean
Euler residuals are 3.3881147 / 7.0342171. All potentials are finite and every
system satisfies $T_s\ge T_{\rm vW}$; $\min T_P=0.2067754923$ Ha.

| train system | static T error (%) | Euler L2 | `vP_grad_L2` | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 1.6148467 | 2.2404055 | 15.6769251 | 2.4007762 |
| Al_bcc | 1.92958695 | 1.9373435 | 16.6211670 | 1.1960750 |
| Si_diamond | 8.4384920 | 5.8797102 | 29.1992571 | 9.6894355 |
| Al4_cluster_box | 1.8977014 | 3.4949997 | 18.3296336 | 1.5505301 |

The potential gradients are finite and all subsequent SCFs converge; no claim
of pointwise nonnegative $v_P$ is made.

## 4. Gate 2 machine results

**PASS.** Every train and blind system is converged and monotone. The
`baseline_comparison.beats_all` flag is `true` against **both** tf_vw9 and LKT.

| train system | D0 (%) | signed dE (meV/atom) | iterations | process wall time (s) |
|---|---:|---:|---:|---:|
| Al_fcc | 3.0423731 | +153.000268 | 29 | 1.414959 |
| Al_bcc | 3.1242072 | +195.231458 | 33 | 1.584460 |
| Si_diamond | 5.1136707 | +2774.701049 | 38 | 1.945389 |
| Al4_cluster_box | 4.3236442 | +131.962318 | 69 | 24.154080 |
| **mean / total** | **3.9009738** | **mean abs 813.723773** | all monotone | **29.098888** |

Blind **aggregate scalars only**: four systems, all converged and monotone;
mean D0 **2.4175149040%**, mean $|dE|$ **611.6002513 meV/atom**, total wall
time 42.787116 s and maximum system wall time 37.080955 s.

Against the stricter LKT bars:

- train D0: $3.9009738<4.3319216$% (margin 0.4309478 pp);
- train mean $|dE|$: $813.7238<1259.0739$ meV/atom;
- blind D0: $2.4175149<3.3057953$% (margin 0.8882804 pp);
- blind mean $|dE|$: $611.6003<1764.3492$ meV/atom.

The final full evaluation took 75.775418 s. Gate 0 took 3.205821 s and Gate 1
0.660015 s. All SCFs are well below the 60 s cap.

The Al phase diagnostic remains physically wrong: bcc-minus-fcc is
**+23.9239825 meV/atom**, versus the reference -18.3072075, an absolute error
of 42.2311900 meV/atom. It is disclosed despite the aggregate Gate-2 pass.

## 5. Withdrawn candidates and negative results

The two evaluated failures are now under `worker2_upgrade/withdrawn/`; their
machine reports remain at the original evaluated paths. They are not final
candidates.

1. **`w2_capped_convex`** — structural SHA
   `f0a315d0cb32e45c3550af74fd088dc82f6193d0d34409675400d8bb82760da8`;
   report `runs/round9/w2_capped_convex_report.json`. Gate 0/1 PASS with very
   accurate frozen statics (0.521752% train / 2.065273% blind), but Gate 2
   FAIL: all periodic solids converged to overbound wrong minima. Train mean
   D0 was 38.268979%, mean $|dE|$ 4168.958 meV/atom; blind aggregates were
   15.090885% and 3005.747 meV/atom. Capping $\Phi$ removed kinetic stiffness
   at large $z$. Removing that cap instead made the output-bridge derivative
   anti-diffusive: the train-frozen effective coefficient reached -2.743 on Si
   and -510 on Al4 (`diagnose_*_convex.py`). Both forms are rejected.
2. **`w2_smooth_vw_reg`** — structural SHA
   `11564de9362beff335ba14c6895d69047589842b87ec1f40a9e51dfe48b77dd9`;
   report `runs/round9/w2_smooth_vw_reg_report.json`. Gate 0/1 PASS, Gate 2
   FAIL. The always-on $H=S^2/(1+S^2)$ regulator improved Al fcc/bcc D0 to
   2.6958%/2.5532%, but overcorrected Si to D0 18.1573%, dE -5569.29 meV/atom,
   and Al4 timed out at 60 s; no valid aggregate means resulted. The final
   window $H(1-H)$ is a structural tail/coercivity repair, not a fitted
   reduction of the 8/9 coefficient.
3. **Relaxed-pole Direction-A constructions, not promoted to candidates.** The
   scripts `derive_*pole.py` and `optimize_*.py` use only exact Lindhard data,
   UEG/GEA2 and Nyquist inequalities. Two poles could not jointly provide a
   good crossover and the required Nyquist floor. A free three-pole fit reached
   RMS about 0.238 but still had max-eta<=1 error about 0.507 and residues near
   +/-30; an RMS-only search reached 0.2369 only with residues near +/-100.
   Exact-$K(1)$ constructions drove the Nyquist response negative. These
   numerically cancelling forms were rejected without Gate-2 evaluation; they
   are not hidden empirical alternatives to the clean passing functional.

## 6. Reproducibility and scope

All differentials, integration, divergence and Helmholtz operations are imported
from `verifier.operators`; TF/vW helpers come from `verifier.schema`. No custom
FD/spline/quadrature stencil, custom DFTpy driver, KS/orbital solver, blind
reference-file access, verifier/reference/prior-round edit, or Gate-3 run was
used. Blind values in this note and in `machine_summary_w2.json` are exclusively
aggregate scalars from the machine JSON. The coordinator retains Stage-2
synthesis and Gate-3 decisions.
