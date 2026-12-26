# Worker 5 — rho0-free real-space density-weighted WGC/HC kernels

## 0. Outcome and compliance

Four final, structurally distinct candidates were evaluated through the required
CLI with `--round round8 --suite solids_v3`, without `--allow-gate3`.
**All four pass Gate 0 and Gate 1; none passes Gate 2. Gate 3 was not run.**
There is no strict-success claim and no coordinator Gate-3 recommendation yet.

The best static candidate is `w5_hc_purekf2sq`: Lindhard relative $L^2$
`0.0584232`, train static mean `4.32831%`, blind aggregate static mean
`3.34864%`, and positive $T_P$ on every evaluated system. Its train Euler mean
`3.11616` is slightly below LKT's `3.16366`, but its blind aggregate Euler mean
is `810.881` and Gate 2 times out except on Al_bcc. Thus the static result is a
nearest miss, not evidence of SCF or EOS readiness.

Every final and withdrawn module has `empirical_parameters=[]`,
`claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, and
machine `operator_import_check.status == "OK"`. Reference integrity was `OK
(40/40 files)` on every run. No verifier/reference file was edited, no custom
DFTpy/KS script or orbital solver was used, and no blind pointwise or per-system
data was accessed. Blind numbers below are aggregate scalars copied from the
machine JSON only. `machine_summary.json` is the permitted metric extraction;
`adjoint_checks.json` and `mode_stability.json` contain independent synthetic or
train-only diagnostics.

## 1. Analytical construction

### 1.1 Density-weighted cross pair and exact UEG Hessian

Let $f_\alpha=\rho^\alpha$, $f_\beta=\rho^\beta$, with
$\alpha+\beta=5/3$, and let $\mathcal K$ be self-adjoint. The cross-pair energy

$$E_P=C_{\rm TF}\int f_\alpha\,\mathcal K f_\beta\,d^3r$$

is identical to its explicitly symmetrized form and has exact $\lambda^2$
coordinate scaling. If $\widehat{\mathcal K}(0)=1$, its UEG energy and
potential are exactly TF. Around a UEG, for a nonzero wavevector,

$$\frac{K_P}{K_{\rm TF}}=A+B\widehat{\mathcal K},\qquad
B=\frac95\alpha\beta=\frac54-\frac95\gamma^2,\quad A=1-B,$$

where $\alpha=5/6+\gamma$ and $\beta=5/6-\gamma$. The symmetric HC choice
$\alpha=\beta=5/6$ gives $B=5/4$, $A=-1/4$. This formula was derived directly
from the cross-pair potential, including the $(\alpha-1)$ and $(\beta-1)$
source terms; omitting those terms gives an incorrect low-$q$ response.

The asymmetric three-resolvent prototype used $\alpha=1$, $\beta=2/3$, hence
$B=6/5$. Its pole rate and coefficients were fixed only by exact GEA2, GEA4,
and the $\eta=1$ crossing. It is withdrawn despite excellent static energies
because of the discrete Nyquist instability diagnosed in §4. No density-power
or pole constant was fitted to train or blind benchmarks.

### 1.2 Positive ordered-pole HC/WGC family

The final candidates use $f=\rho^{5/6}$ and two ordered Helmholtz resolvents

$$R_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1},\qquad
\ell_j^{-2}=\frac4{a_j}k_F^2\quad\text{or}\quad
\ell_j^{-2}=\frac4{a_j}\left(k_F^2+\frac19|\nabla\ln\rho|^2\right),$$

with $k_F^2=(3\pi^2)^{2/3}\rho^{2/3}$ and $a_2>a_1$. In exact vacuum,
$\ell_j^2=0$, so separated compact supports decouple identically. For a
high-response floor $\delta\in[0,1)$, put $\mu=1-\delta$ and

$$E_P=C_{\rm TF}\int f\left[
\left(\frac15+\frac45\delta\right)f+
\frac{8\mu}{5}R_1^2f-\frac{4\mu}{5}R_2^2f\right]d^3r.$$

The UEG Pauli response is exactly

$$\frac{K_P}{K_{\rm TF}}=\delta+\mu\left(2R_1^2-R_2^2\right).$$

Since $a_2>a_1$, $R_1\ge R_2\ge0$ for both the continuum and discrete
finite-volume symbols. Therefore $K_P\ge\delta K_{\rm TF}$ and
$E_P\ge0$; in particular $T_s\ge T_{\rm vW}$. Exact GEA2 and GEA4 impose

$$\mu(2a_1-a_2)=\frac43,\qquad
\mu(2a_1^2-a_2^2)=\frac8{135}.$$

Writing $M=4/(3\mu)$ and $Q=8/(135\mu)$, the physical positive branch is

$$a_1=M+\frac12\sqrt{2(M^2-Q)},\qquad
a_2=M+\sqrt{2(M^2-Q)}.$$

Three members of this family are retained:

- **`w5_hc_positive2sq`** — $\delta=0$ and the $|\nabla\ln\rho|^2/9$
  screening term. Here $\Delta=\sqrt{116/135}$, $a_1=4/3+\Delta$,
  $a_2=4/3+2\Delta$, $(C_0,C_1,C_2)=(1/5,8/5,-4/5)$, and
  $K_P/K_{\rm TF}=2R_1^2-R_2^2$.
- **`w5_hc_purekf2sq`** — the same exact kernel with pure local-$k_F$
  screening. It has the same UEG response but avoids forcing $R_j\to1$ in
  steep valence regions.
- **`w5_hc_floor2sq`** — $\delta=1/9$, the exact GEA2 coefficient, with pure
  local-$k_F$ screening. Then
  $(C_0,C_1,C_2)=(13/45,64/45,-32/45)$,
  $a_1=3/2+\tfrac12\sqrt{131/30}$,
  $a_2=3/2+\sqrt{131/30}$, and
  $K_P/K_{\rm TF}=1/9+(8/9)(2R_1^2-R_2^2)\ge1/9$.

The unsquared **`w5_hc_purekf2`** uses the same $\delta=0$ idea with single
resolvents:

$$E_P=C_{\rm TF}\int f\left[\frac15f+\frac85R_1f-\frac45R_2f\right],
\qquad \frac{K_P}{K_{\rm TF}}=2R_1-R_2>0.$$

Exact GEA2/GEA4 give
$a_1=8/3+2\sqrt{13/15}$ and $a_2=8/3+4\sqrt{13/15}$.
It needs two rather than four Helmholtz applications per evaluation.

### 1.3 Exact discrete adjoints

For $E=C_{\rm TF}\,w\int fR^2f$, with $u_1=Rf$ and $u_2=Ru_1$,
the source potential is $2C_{\rm TF}wP\,u_2f/\rho$ when $\ell$ is frozen.
The exact $\ell^2$ sensitivity is

$$\frac{\partial E}{\partial(\ell^{-2})}=
2C_{\rm TF}w\,\ell^4\,\operatorname{grad\_dot}(u_1,u_2).$$

The single-resolvent version replaces this by
$C_{\rm TF}w\ell^4\operatorname{grad\_dot}(u_1,u_1)$.
All source powers, local $k_F$ dependence, and (where present) the log-gradient
flux are differentiated through `radial_grad_adjoint` / `grid3d_div` and the
standardized Helmholtz grad-dot helpers. There are no candidate-defined FD,
spline, quadrature, or Helmholtz stencils.

Independent FD4 checks after the production runs gave relative errors:

| Candidate | Smooth radial | Train Al_fcc grid | Train Si_diamond grid |
|---|---:|---:|---:|
| `w5_hc_positive2sq` | $4.731\times10^{-12}$ | $1.349\times10^{-12}$ | $2.185\times10^{-12}$ |
| `w5_hc_purekf2sq` | $1.028\times10^{-12}$ | $9.662\times10^{-13}$ | $7.173\times10^{-13}$ |
| `w5_hc_purekf2` | $1.716\times10^{-12}$ | $6.392\times10^{-13}$ | $9.797\times10^{-13}$ |
| `w5_hc_floor2sq` | $1.785\times10^{-12}$ | $1.086\times10^{-12}$ | $2.813\times10^{-13}$ |

Thus the Gate-2 failures are not explained by a frozen-kernel derivative or a
missing resolvent adjoint.

## 2. Gate 0 and Gate 1 machine results

All rows below come from the cited machine reports. Every structural SHA is
distinct from the three forbidden baseline SHAs.

| Final candidate | Structural SHA-256 | Gate 0 | Lindhard $L^2$ | FD4 rel. | Size abs. | Gate 1 |
|---|---|---|---:|---:|---:|---|
| `w5_hc_positive2sq` | `34653453575b96020712ad233e5e8c67558a90b9fadde7b05195ccaa00c8afea` | PASS | 0.0584232 | $2.576\times10^{-12}$ | $8.882\times10^{-16}$ | PASS |
| `w5_hc_purekf2sq` | `542ec0ef8d2a3526613d2199a369e36ddd3b923390ebe2b78e62ba16ca47e956` | PASS | 0.0584232 | $1.311\times10^{-12}$ | $2.487\times10^{-14}$ | PASS |
| `w5_hc_purekf2` | `ebb1a2f86199045d600bc008dfa28661045733a9bfad3b038a0ca20c06ee66ad` | PASS | 0.0637295 | $1.508\times10^{-12}$ | $4.263\times10^{-14}$ | PASS |
| `w5_hc_floor2sq` | `3388cb0e64e873700ac92e6f9c8127cbbd9b44f9a9899a554fabe1964009b37c` | PASS | 0.0652646 | $6.880\times10^{-13}$ | $1.954\times10^{-14}$ | PASS |

Coordinate-scaling errors are at most $6.746\times10^{-16}$. Gate-0 sampled
minimum $K_s/K_{\rm TF}$ is approximately `1.00399` for every row. Reports:

- `runs/round8/w5_hc_positive2sq_report.json`
- `runs/round8/w5_hc_purekf2sq_report.json`
- `runs/round8/w5_hc_purekf2_report.json`
- `runs/round8/w5_hc_floor2sq_report.json`

### 2.1 Static means, physical lower bound, and Euler residuals

| Candidate | Train static mean | Blind aggregate static mean | Train Euler mean | Blind aggregate Euler mean | min $T_P$ |
|---|---:|---:|---:|---:|---:|
| `w5_hc_positive2sq` | 6.00287% | 5.42593% | 4.02370 | 700.727 | 0.207100 |
| `w5_hc_purekf2sq` | **4.32831%** | **3.34864%** | **3.11616** | 810.881 | 0.207099 |
| `w5_hc_purekf2` | 5.24288% | 4.13982% | 3.27148 | 810.956 | 0.207120 |
| `w5_hc_floor2sq` | 4.88032% | 3.79568% | 3.23486 | 810.946 | 0.207139 |

All four strictly beat tf_vw9 on train and blind static means and also beat
LKT's train static mean (`6.43220%`) and blind static mean (`6.61517%`).
All potentials are finite and all systems satisfy the vW lower bound. The large
blind aggregate Euler means are a serious unresolved transfer warning; no blind
pointwise diagnosis was performed.

### 2.2 Train per-system static errors and smoothness

Each cell is **static $T_s$ error % / Euler $L^2$ / `vP_grad_L2`**.

| Candidate | Al_fcc | Al_bcc | Si_diamond | Al4_cluster_box |
|---|---|---|---|---|
| `w5_hc_positive2sq` | 1.70453 / 1.44584 / 7.36644 | 1.96768 / 0.804414 / 2.16033 | 10.1322 / 5.74456 / 6.98030 | 10.2070 / 8.09998 / 42.5151 |
| `w5_hc_purekf2sq` | 1.68806 / 1.42630 / 7.32907 | 1.95267 / 0.792221 / 2.14359 | 9.33900 / 5.07850 / 6.53024 | 4.33351 / 5.16760 / 38.9564 |
| `w5_hc_purekf2` | 1.91729 / 1.50910 / 7.34194 | 2.17935 / 0.862864 / 2.15964 | 10.6606 / 5.51465 / 6.82601 | 6.21427 / 5.19932 / 38.9620 |
| `w5_hc_floor2sq` | 1.89232 / 1.50290 / 7.34405 | 2.15908 / 0.857669 / 2.15799 | 10.1514 / 5.38714 / 6.70928 | 5.31850 / 5.19173 / 38.9602 |

For comparison, LKT's train Al_fcc/Al_bcc/Si/Al4 static errors are
`0.3638% / 0.1895% / 10.0926% / 15.0830%`. The pure-$k_F$ squared candidate
improves the difficult Al4 static error substantially and has smoother Si and
Al_bcc $v_P$ than LKT, but its Al4 potential is rougher (`38.96` versus LKT
`6.75`) and its metallic static energies remain less accurate than LKT.

## 3. Gate 2 machine results and SCF diagnosis

`PASS` in the per-system status column means DFTpy convergence only; it does not
mean baseline-beating accuracy. A timeout has no machine D0/dE/iteration result.

| Candidate | System | Status | D0 % | signed dE (meV/atom) | Iterations | Monotone |
|---|---|---|---:|---:|---:|---|
| `w5_hc_positive2sq` | Al_fcc | converged, inaccurate | 43.6434 | -4237.36 | 176 | yes |
|  | Al_bcc | converged | 2.79346 | +244.975 | 42 | yes |
|  | Si_diamond | timeout | — | — | — | — |
|  | Al4_cluster_box | timeout | — | — | — | — |
| `w5_hc_purekf2sq` | Al_fcc | timeout | — | — | — | — |
|  | Al_bcc | converged | 2.78905 | +243.779 | 43 | yes |
|  | Si_diamond | timeout | — | — | — | — |
|  | Al4_cluster_box | timeout | — | — | — | — |
| `w5_hc_purekf2` | Al_fcc | timeout | — | — | — | — |
|  | Al_bcc | converged | 2.98235 | +266.041 | 40 | yes |
|  | Si_diamond | timeout | — | — | — | — |
|  | Al4_cluster_box | timeout | — | — | — | — |
| `w5_hc_floor2sq` | Al_fcc | timeout | — | — | — | — |
|  | Al_bcc | converged | 2.93969 | +265.989 | 41 | yes |
|  | Si_diamond | timeout | — | — | — | — |
|  | Al4_cluster_box | timeout | — | — | — | — |

For every final candidate, the machine Gate-2 blind aggregate is `FAIL`, with
`all_converged=false`, `all_monotone=false`, and null mean D0/dE because not all
systems completed. Train mean D0/dE is likewise null. Consequently none can be
compared honestly as passing the LKT/tf_vw9 aggregate thresholds, and every
Gate-3 status is `NOT_RUN (halted_by_failed_gate)`.

### 3.1 Nyquist mechanism and positive-floor test

A train-only uniform Al_fcc mode scan located the signed-kernel failure. The
inherited symmetric three-pole kernel has positive ordinary modes but
**Nyquist $K_s/K_{\rm TF}=-3.27698$**. Spectral vW is zero at that checkerboard
mode while the variable-$\ell$ finite-volume Helmholtz operator still responds.
This explains the checkerboard collapse despite a positive Gate-0 Lindhard scan.

The positive squared kernel raises the same Nyquist value to `+0.00409121`;
the $1/9$-floor kernel raises it to `+0.225118`. These are independent
train-grid diagnostics in `mode_stability.json`, not alternate Gate-0 scores.
The floor removes the near-zero mode but does not resolve the remaining SCF
nonconvergence/timeouts. Therefore Nyquist stabilization is necessary for this
architecture but is not sufficient for global DFTpy optimization.

## 4. Withdrawn prototypes and negative results

These modules are retained only under `worker5_wsc/prototypes/`; they are not
final candidates. Their original machine report paths remain valid.

| Withdrawn module | Machine result and reason |
|---|---|
| `w5_wgc_cross` | `runs/round8/w5_wgc_cross_report.json`: Gate 0/1 PASS; Lindhard `0.0805511`; best static train/blind `2.60185% / 2.86600%`. Gate 2 Al_fcc did not converge (`D0=85.9962%`, dE `-260881` meV/atom); later systems timed out. Withdrawn for catastrophic signed-response SCF instability. |
| `w5_hc_symmetric` | `runs/round8/w5_hc_symmetric_report.json`: Gate 0/1 PASS; static `2.63596% / 2.89559%`. Gate 2 Al_fcc/Al_bcc/Si nonconverged with `87.33% / 51.39% / 57.30%` density errors; explicit negative Nyquist stiffness. Withdrawn. |
| `w5_hc_positive2` | `runs/round8/w5_hc_positive2_report.json`: Lindhard `0.0637295`; Gate 1 FAIL (`6.70156%` train, `5.93992%` blind). Al_bcc converged (`2.99629%`, `+268.137` meV/atom), but Al_fcc did not and Si/Al4 timed out. Superseded by the static-better pure-$k_F$ and squared variants. |
| `w5_hc_floor2sq_s4` | `runs/round8/w5_hc_floor2sq_s4_report.json`: the response-invisible source envelope $(1+3\pi^2S^2)^{-1/4}$ preserved Lindhard `0.0652641` but oversuppressed static energies (Gate-1 train/blind `8.85508% / 7.35166%`), raised Al4 `vP_grad_L2` to `230.123`, and all Gate-2 systems timed out. Explicitly withdrawn. |

Two analytical dead ends were rejected without benchmark tuning. First, a
repeated two-resolvent signed kernel with exact GEA2/GEA4/crossing requires
$B=2.42719>5/4$, incompatible with real $\alpha,\beta$ summing to $5/3$.
Second, reducing $B$ in the signed three-resolvent family only marginally
improves exact Lindhard $L^2$ while making its signed coefficients grow rapidly;
that ill-conditioned branch was not run.

## 5. Assessment and Stage-2 handoff

1. **Useful mechanism:** the density-weighted, ordered-pole energy gives a
   genuinely rho0-free, size-consistent, positive-Pauli real-space analogue of
   HC/WGC with exact UEG/GEA2/GEA4 and Lindhard $L^2<0.066$.
2. **Best nearest miss:** `w5_hc_purekf2sq` combines strong static metals and
   Al4, exact adjoints, positive $T_P$, and smooth Si/Al_bcc potentials. Its
   blind aggregate Euler residual and Gate-2 timeouts prevent acceptance.
3. **Necessary stability condition:** any synthesis using signed density-
   weighted Helmholtz kernels must check the finite-volume Nyquist response,
   not only Gate 0's ten low/fundamental wavevectors. Ordered positive poles
   are the clean fix found here.
4. **Remaining blocker:** global SCF behavior and vacuum-tail robustness, not
   the quadratic UEG Hessian. A Stage-2 hybrid should preserve the positive
   ordered-pole bulk channel while adding a smooth, response-invisible,
   ellipticity-preserving vacuum/semiconductor regulator. The tested raw $S^2$
   source suppression is not that regulator and should not be reused unchanged.
5. **Gate 3:** no candidate qualifies and no EOS run was attempted. A plausible
   EOS route exists only after all train/blind SCFs converge and the blind
   aggregate Euler residual is reduced to the baseline range.
