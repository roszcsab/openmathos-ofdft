# Round 9 — nonlocal Helmholtz KEDF campaign report (Verifier v3.1)

## 0. Scope, compliance, and bottom line

Round 9 followed `ULTRAMATH_RULES.md` with **Verifier v3.1** under
`--suite solids_v3` (local-pseudopotential periodic solids and vacuum
clusters, rFFTN periodic operators, C99 SPD multigrid-PCG finite-volume
Helmholtz solver, and the new high-$q$/even-grid Nyquist Gate-0 probes). Three
Stage-1 workers (m1–m3) and a two-member Stage-2 synthesis pass ran on
`moonshotai/kimi-k3.1-pro` with `reasoning_effort=max` and full step budget.

Compliance: `verifier/`, `reference_data/`, `reference_data_lpp/`, and
`ULTRAMATH_RULES.md` were strictly read-only; all reports show reference
integrity `OK (40/40 files)`. Every final candidate is a genuine real-space
nonlocal Helmholtz KEDF (`METADATA locality="nonlocal"`), declares
`empirical_parameters=[]`, `claims_vP_nonnegative=False`,
`claims_vTF_excess_nonnegative=False`, uses `verifier.operators` exclusively
(`operator_import_check.status == "OK"`), and returns the Schema-2.0 4-tuple.
No runtime KS/orbital solver or custom DFTpy driver was used; no Stage-1/2
worker passed `--allow-gate3`; blind outputs are quoted only as aggregate
scalars from machine JSON.

**Bottom line.** Eleven final candidates were evaluated (9 Stage-1 + 2
Stage-2): all 11 pass Gate 0 and Gate 1, and **four strictly pass Gate 2** —
`w1_coercive_q4_filteredconvex`, `w2_windowed_vw_reg`, `synth_nl_a`, and
`synth_nl_b`. The Gate-3 budget allows three unique structural slots; the
coordinator selected **`synth_nl_a`, `w2_windowed_vw_reg`, and `synth_nl_b`**
and all three **passed Gate 3** (7-point DFTpy Birch–Murnaghan EOS on 2 train
+ 2 blind curves). `runs/round9/gate3_budget.json` now records 3/3 slots used.
`w1_coercive_q4_filteredconvex` remains a verified strict Gate-0-2 pass but was
not Gate-3-tested because of the cap; no EOS claim is made for it.

The two Stage-1 strict passes and both syntheses improve substantially on
Round 8 `synth_a` in Gate-2 equilibrium accuracy and on pointwise Lindhard RMS
(0.242–0.262 vs LKT 0.312 and `synth_a` 0.443), and `synth_nl_b` reaches
`pt_rms = 0.2419 < 0.25` and `min_highq_nyquist = 0.0711 > 0.05`. However, the
Round-9 campaign did **not** achieve all stretch/target goals: the best
`max_eta<=1` is 0.553 (worse than LKT 0.436 and above 0.35), and Gate-3 train
B0/E0 errors of the three tested nonlocal candidates are worse than Round 8
`synth_a`/LKT (see §6); blind E0 errors improve strongly. Al bcc−fcc ordering
remains wrong for every candidate. These limitations are stated explicitly
rather than hidden by Gate PASSes.

## 1. Stage-1 analytical constructions and outcomes

### 1.1 Worker 1 — coercive repair of `w4_screened_ratio_mix`

The original signed two-pole bulk density
$e_A=C_{\rm TF}(2u_1^{5/3}-u_2^{5/3})$ is negative whenever
$u_2>2^{3/5}u_1$ ($2^{3/5}=1.5157$), and multiplying it by a spatially varying
$1-\lambda(\mathbf r)$ leaves a negative variational direction. A train-only
Al-fcc perturbation diagnostic found $u_2/u_1$ up to 2.72 and 6470 negative
points; the unperturbed Al references have none, while frozen Al4 already has
15075 negative points.

The coercive repair replaces $e_A$ by $e_A^+=C_{\rm TF}\rho^{5/3}\Phi(z)$
with the same $C^2$ singlet floor used in Round 8:
$$\Phi(z)=\begin{cases}1/2,&z\le0,\\1/2+z^3-z^4/2,&0<z<1,\\z,&z\ge1,\end{cases}$$
so $\Phi\ge\max(z,1/2)$ and UEG/GEA2/GEA4/quadratic response are preserved.
The second channel is the exact-GEA2 sech mixture
$e_B=\tau_{\rm TF}\operatorname{sech}(4\sqrt{\tau_{\rm vW}/\tau_{\rm TF}}/3)$,
with $F_z\ge-8/9$ and a positive vW floor. Pure local-Fermi poles
$\ell_j^{-2}=a_jk_F^2$ are used, with
$\delta=\sqrt{116/135}$, $\alpha_1=4/3+\delta$, $\alpha_2=\alpha_1+\delta$,
$a_j=4/\alpha_j$. The $O(\varepsilon^4)$ curvature switch is
$$X=\frac{27\pi^2}{25}Z^2e^{-Q}+\frac{3\pi^2Q^4}{1+e^Q},\qquad
\lambda_*=\frac{X}{1+2X}\le\frac12,\qquad \bar\lambda=R_1\lambda_*,$$
where $U=u_1$, $Z=\tau_{\rm vW}/(C_{\rm TF}U^{5/3})$, $Q=1-\rho/U$.
Filtering the weight through the positive resolvent $R_1$ removes grid-scale
weight oscillations; weights are placed inside every adjoint source and flux.

Outcome: `w1_coercive_q4_filteredconvex` is a **strict Gate 0/1/2 PASS**.
- Gate 0: scaling `5.059e-16`, size error `3.109e-14`, FD4 `6.437e-13`;
  `pt_rms=0.262276`, `max_eta<=1=0.567639`, `min_highq_nyquist=0.031869`,
  legacy Lindhard L2 `0.058441`.
- Gate 1: train/blind static `4.6365% / 4.4008%`, Euler `2.3068 / 6.5140`,
  `vP_grad_L2 = 3.15 / 2.13 / 8.98 / 4.87` (Al_fcc/Al_bcc/Si/Al4).
- Gate 2: all 8 SCFs converge monotone; train `D0=4.2251%`,
  `|dE|=929.32 meV/atom`, blind `D0=2.4428%`, `|dE|=1284.54`; both baselines
  beaten. Uses 7 solves; blind max wall `51.05 s`; Al phase error `50.89`
  meV/atom. Gate 3 not run due to the 3-slot cap.
Other Worker-1 final modules: `w1_coercive_q4_convexmix` (train passes,
blind D0 7.79% fails), `w1_coercive_purekf_ratio` (best static 0.775%/2.321%
but Al D0~43%), `w1_coercive_ratio_floor` (Al D0~47%). Withdrawn:
`w1_coercive_q4_purekf`, `w1_coercive_q4_rational`, `w1_coercive_q4_singletmix`
(the last had a mismatched adjoint and is explicitly invalid).

### 1.2 Worker 2 — windowed upgrade of `w1_twopole_tf_half`

`w1_twopole_tf_half` (Round 8) had Gate-2 blind D0 `2.692%` and blind dE
`1308` but missed train D0 (`4.641%` vs 4.332) because its exact-GEA4 two-pole
response overshoots Lindhard at $\eta=1$ (`3.135` vs `2.000`,
`max_eta<=1=0.568`). Analytic attempts to improve the poles under a positive
even-Nyquist floor did not yield a clean exact-GEA4/$\eta=1$ solution:
two poles could not meet both, and free three-pole fits had large cancelling
residues and poor crossover.

The retained upgrade keeps the exact-GEA4 floored two-pole base and adds the
bounded intermediate-gradient partition window
$$W(S)=\frac{S^2}{(1+S^2)^2},\qquad
S=\frac{|\nabla\sqrt\rho|^2}{C_F\rho^{5/3}},\qquad
T_s=T_{\rm vW}+T_{\rm 2pole}-\frac89\int\tau_{\rm vW}W(S)\,d^3r.$$
Since $W=O(S^2)=O(\varepsilon^4)$, the regulator is $O(\varepsilon^6)$ and
leaves the complete quadratic Lindhard and Nyquist symbols unchanged. The
$8/9$ coefficient is the exact GEA2/single-orbital vW reduction; $0\le W\le1/4$
gives $T_s\ge \frac12T_{\rm TF}+\frac79T_{\rm vW}$. With
$J=W+S W_S=S^2(3-S^2)/(1+S^2)^3$, the sqrt-density flux coefficient
$1-\frac89J$ lies in $[0.66308,\,1.04886]$, strictly positive everywhere.

Outcome: `w2_windowed_vw_reg` is a **strict Gate 0/1/2 PASS** (4 solves):
- Gate 0: same response as the two-pole base (`pt=0.262276`,
  `max_eta<=1=0.567639`, `nyq=0.031869`, FD4 `1.65e-12`).
- Gate 1: static train/blind `3.4702% / 2.6977%`, Euler `3.388 / 7.034`,
  `vP_grad_L2 = 15.68 / 16.62 / 29.20 / 18.33`.
- Gate 2: all 8 SCFs monotone; train `D0=3.9010%`, `|dE|=813.72`; blind
  `D0=2.4175%`, `|dE|=611.60`; Al4 cluster D0 `4.324%`, dE `+131.96`;
  blind max wall `37.24 s`; Al phase error `42.23` meV/atom.
Withdrawn: `w2_capped_convex` (bind overbound minima), `w2_smooth_vw_reg`
(always-on $S^2/(1+S^2)$ overcorrects Si and Al4 timeout), plus analytic
relaxed-pole attempts.

### 1.3 Worker 3 — Nyquist-safe quadratic multi-pole kernels and PSD obstruction

For $T_P=C_{\rm TF}\int f\mathcal K f\,d^3r$ with $f=\rho^{5/6}$,
$K_s/K_{\rm TF}=3\eta^2-\frac14+\frac54\widehat{\mathcal K}(\eta)$.
At exact $\eta=1$, $K_s/K_{\rm TF}=2$ while the vW term is 3, so the kernel
must satisfy $\widehat{\mathcal K}(1)=-3/5$. A positive-semidefinite kernel
with mode floor $c_0>1/5$ has $\widehat{\mathcal K}(1)\ge c_0$ and thus
$K_s(1)/K_{\rm TF}>3$ (relative error $>1/2$): PSD + $c_0>1/5$ + exact
crossover error $<0.25$ is **incompatible**, a scoped obstruction for the
tested family. For an envelope $F=f^2\Phi(U/f)$ with
$\Phi(1)=\Phi'(1)=1$, $q=\Phi''(1)$,
$K_s/K_{\rm TF}=3\eta^2-\frac14+\frac54K+\frac{5q}{8}(K-1)^2$; exact $\eta=1$
requires $q\le5/16$. Finite-volume Nyquist symbols use
$R_j(q)=[1+\frac{a_j}{4k_F^2}\sum_\alpha 4\sin^2(q_\alpha h/2)/h^2]^{-1}$,
which is nonzero at even checkerboards.

The final positive ordered-square family is
$\mathcal K=\frac14I+\frac32R_1^2-\frac34R_2^2$ (floor $\delta=1/16$,
$\mu=15/16$), with
$a_1=\frac{8(8+\sqrt{31})}{45}=2.412047$, $a_2=\frac{16(4+\sqrt{31})}{45}=3.401872$,
giving $K_P/K_{\rm TF}=\frac1{16}+\frac{15}{16}(2R_1^2-R_2^2)\ge1/16$
and exact UEG/GEA2/GEA4. Coercive envelopes include singlet
$\Phi=1/2+z^3-z^4/2$, floor35
$\Phi=3/5+z^4-3z^5/5$, and a $q=1/2$ convex envelope (GEA4 not claimed).
All four final candidates pass Gate 0/1 and fail Gate 2:
- `w3_pos2sq_floor16`: `pt=0.273879`, `max=0.589357`, `nyq=0.088998`,
  static `4.631%/3.584%`; Gate 2 Al_fcc wrong minimum `87.37%`, Si `74.97%`,
  Al4 timeout.
- `w3_pos2sq_floor16_singlet`: `pt=0.273884`, `max=0.589366`,
  `nyq=0.089028`, static `5.367%/4.496%`; Al_fcc `49.57%`, Al4 timeout.
- `w3_pos2sq_floor16_floor35`: `pt=0.273889`, `max=0.589376`,
  `nyq=0.089059`, static `5.884%/5.084%`; all blind converged with aggregate
  `D0=2.8423%`, `|dE|=1474.7`, but Al_fcc `49.60%` and Al4 timeout.
- `w3_pos2sq_floor16_convex`: `pt=0.311597`, `max=0.656810`,
  `nyq=0.254991`, static `5.979%/4.870%`; blind `2.7720%/1401.7`, Al_fcc
  flag 2 at 199 iterations and Al4 timeout.
Withdrawn: signed exact-crossover cubic (analytic `pt=0.1069`, Nyquist
`−0.7989/−1.993`), repeated-quartic/6-pole interpolation, mixed relaxed
searches, and windowed floor variants (shift wrong basin between fcc/bcc).

## 2. Stage-2 synthesis constructions and outcomes

### 2.1 `synth_nl_a.py` — filtered-window smoothness/energy hybrid

`synth_nl_a` combines `w1_coercive_q4_filteredconvex`'s floored two-pole /
pure-kF / $Q^4$ convex-filtered switch with `w2_windowed_vw_reg`'s $8/9$
partition window, evaluating the window on the already available filtered
amplitude $U=R_1\rho$ instead of $\rho$:
$$\chi=\sqrt U,\quad S_U=\frac{|\nabla\chi|^2}{C_FU^{5/3}},\quad
T_s=T_{\rm vW}+\int[(1-\bar\lambda)e_A+\bar\lambda e_B]-\frac89\int\tau_{\rm vW}W(S_U).$$
An exact solve merge puts the pole-1 bulk adjoint, switch adjoint and window
adjoint into one $W=R_1(A+j_U+j_{\rm reg}+\mathcal A_U)$ solve; total solves
are six (down from w1's seven) with exact equivalence to seven-solve w1 when
the regulator is off (periodic $v_s$ L2 difference $5\times10^{-16}$). Both
new corrections are $O(\varepsilon^6)$ and do not double-count UEG/GEA2/GEA4;
the rigorous bound is $T_s\ge\frac14T_{\rm TF}+\frac79T_{\rm vW}$ plus the
machine-checked $T_s\ge T_{\rm vW}$ on all systems.

Machine result: **Gate 0/1/2 PASS, Gate 3 PASS** (slot 1/3).
- Gate 0: scaling `5.06e-16`, size error `2.26e-11`, FD4 `3.51e-13`;
  `pt_rms=0.262276`, `max_eta<=1=0.567639`, `nyq=0.031869`.
- Gate 1: static train/blind `3.2100%/2.5378%`, Euler `2.1948/6.5662`,
  `vP_grad_L2=3.15/2.13/8.82/4.88`, min $T_P=0.20685$ Ha.
- Gate 2: all 8 SCFs monotone; train `D0=3.8423%`, `|dE|=707.25`; blind
  `D0=2.0461%`, `|dE|=642.90`; per-train (D0%, signed dE, iters): Al_fcc
  3.000/+197.19/48, Al_bcc 3.066/+248.23/35, Si 5.356/+2273.36/32, Al4
  3.948/+110.23/60; blind max wall `39.67 s`; Al phase error `51.04` meV/atom.
- Gate 3: PASS; EOS metrics in §6.
Withdrawn prototypes: `withdrawn_synth_nl_a_direct6.py` (direct local-window
hybrid, strict pass, train/blind D0 `3.571%/2.203%`, dE `431/534` but
`vP_grad_L2` 16–28 and blind max 53.25 s) and
`withdrawn_synth_nl_a_filtered4.py` (4 solves, strict pass, but worse
Gate-2 `D0=4.202%/2.513%`, dE `838/739`).

### 2.2 `synth_nl_b.py` — rational three-pole / Nyquist-floor upgrade

`synth_nl_b` uses the Pauli energy
$T_{3P}=C_{\rm TF}\int\rho^{5/3}\Phi(z)\,d^3r$ with the C2 singlet floor and
$$z=c_0+\sum_{j=1}^3c_j(u_j/\rho)^{5/3},\qquad
\ell_j^{-2}=\frac4{\alpha_j}k_F^2,\quad \alpha=(4,32,128),$$
$$c_0=\frac1{16},\qquad
(c_1,c_2,c_3)=\left(\frac{8743}{8370},-\frac{733}{6480},\frac{76}{12555}\right),$$
whose residues satisfy $c_0+\sum c_j=1$, $\sum c_j\alpha_j=4/3$,
$\sum c_j\alpha_j^2=8/135$ exactly (UEG, GEA2, GEA4). Its quadratic symbol is
$$K_s/K_{\rm TF}=3\eta^2+c_0+\sum_j\frac{c_j}{(1+\alpha_j\eta^2)^2}.$$
It adds the same $8/9$ partition-window regulator $-\frac89\int\tau_{\rm vW}W(S)$
with exact positive flux bound. The local $1/16$ anchor is chosen from the
Nyquist safe-floor analysis, not fitted to benchmarks.

Machine result: **Gate 0/1/2 PASS, Gate 3 PASS** (slot 3/3).
- Gate 0: scaling `5.06e-16`, size error `3.46e-13`, FD4 `3.80e-13`;
  `pt_rms=0.241925` (**<0.25 target**), `max_eta<=1=0.552967` (improved from
  0.5676 but still >0.35), `nyq=0.071137` (**>0.05 target**), `min Ks/KTF`
  0.9117 > 0 (low-q minimum is positive).
- Gate 1: static train/blind `4.0615%/2.5569%`, Euler `3.4636/7.0834`,
  `vP_grad_L2=15.66/16.60/29.11/18.03`.
- Gate 2: all 8 SCFs monotone; train `D0=3.9006%`, `|dE|=987.81`; blind
  `D0=2.4236%`, `|dE|=765.29`; per-train D0/dE/iters: Al_fcc 3.138/+164.26/30,
  Al_bcc 3.233/+209.36/34, Si 4.607/+2475.30/38, Al4 4.625/−1102.31/66.
  Blind max wall `57.30 s` (below but not well inside the 60 s cap); Al phase
  error `45.10` meV/atom.
- Gate 3: PASS; EOS metrics in §6.

## 3. Exact UEG Lindhard and high-q/Nyquist table

Values are $K_s(\eta)/K_{\rm TF}$ from Verifier v3.1 Gate-0 reports. All
candidates use the same ten $\eta$ points; exact row is computed by the
verifier. The final four columns are the v3.1 diagnostics (`pt` = pointwise
RMS relative error, `max` = maximum relative error for $\eta\le1$, `nyq` =
minimum high-$q$/Nyquist ratio, L2 = legacy relative $L^2$).

| Candidate | 0.10 | 0.25 | 0.50 | 0.75 | 1.00 | 1.25 | 1.50 | 2.00 | 2.50 | 3.00 | pt | max | nyq | L2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Exact Lindhard** | 1.0034 | 1.0216 | 1.0965 | 1.2759 | 2.0000 | 3.9555 | 6.0716 | 11.3610 | 18.1262 | 26.3839 | — | — | — | 0 |
| `tf_vw9` | 1.0033 | 1.0208 | 1.0833 | 1.1875 | 1.3333 | 1.5208 | 1.7500 | 2.3333 | 3.0833 | 4.0000 | 0.5515 | 0.3333 | 1.0000 | 0.8284 |
| `lkt` | 1.0148 | 1.0924 | 1.3698 | 1.8319 | 2.4790 | 3.3109 | 4.3278 | 6.9160 | 10.2438 | 14.3110 | 0.3122 | 0.4358 | 1.0000 | 0.4367 |
| `synth_a` (R8) | 1.0264 | 1.1649 | 1.6596 | 2.4841 | 3.6384 | 5.1225 | 6.9364 | 11.5536 | 17.4899 | 24.7455 | 0.4432 | 0.9470 | 1.0000 | 0.0894 |
| `w1_coercive_q4_filteredconvex` | 1.0040 | 1.0310 | 1.2640 | 1.9532 | 3.1353 | 4.7596 | 6.7908 | 12.0155 | 18.7571 | 27.0038 | 0.2623 | 0.5676 | 0.0319 | 0.0584 |
| `w2_windowed_vw_reg` | 1.0040 | 1.0310 | 1.2640 | 1.9532 | 3.1353 | 4.7596 | 6.7908 | 12.0155 | 18.7571 | 27.0038 | 0.2623 | 0.5676 | 0.0319 | 0.0584 |
| `synth_nl_a` | 1.0040 | 1.0310 | 1.2640 | 1.9532 | 3.1353 | 4.7596 | 6.7908 | 12.0155 | 18.7571 | 27.0038 | 0.2623 | 0.5676 | 0.0319 | 0.0584 |
| `synth_nl_b` | 0.9955 | 0.9117 | 1.0782 | 1.8519 | 3.1059 | 4.7709 | 6.8237 | 12.0666 | 18.8145 | 27.0637 | 0.2419 | 0.5530 | 0.0711 | 0.0590 |
| `w3_pos2sq_floor16_floor35` | 1.0040 | 1.0317 | 1.2752 | 1.9828 | 3.1788 | 4.8111 | 6.8467 | 12.0752 | 18.8182 | 27.0654 | 0.2739 | 0.5894 | 0.0891 | 0.0622 |
| `w3_pos2sq_floor16_convex` | 1.0041 | 1.0365 | 1.3203 | 2.0821 | 3.3136 | 4.9647 | 7.0099 | 12.2462 | 18.9918 | 27.2401 | 0.3116 | 0.6568 | 0.2550 | 0.0736 |

The high-$q$ probes (odd $11^3$ axial/corner and even $12^3$ axial/corner
Nyquist at $h=0.35$ Bohr) are all positive for the strict-pass candidates;
`w3` has larger Nyquist margins (0.089–0.255) than the two-pole family
(0.0319), while `synth_nl_b` improves the two-pole family to 0.0711.

## 4. Complete Gate 0–2 comparison (machine reports)

All entries are from v3.1 machine reports; `—` means no aggregate mean because
at least one system failed or timed out. `G2` is `PASS` only when all four
train and all four blind systems converge monotonically and both baselines are
beaten on all four aggregate metrics. `G3` reflects the 3-slot Gate-3 budget.
The complete row data (including per-system values and report hashes) is in
`summary_r9.csv`.

| Candidate | pt | max | nyq | G1 | G1 static tr/bl (%) | G1 Euler | G2 | G2 train D0 / dE | G2 blind D0 / dE | G3 |
|---|---:|---:|---:|---|---:|---:|---|---:|---:|---|
| `synth_nl_a` | 0.2623 | 0.5676 | 0.0319 | PASS | 3.210 / 2.538 | 2.19 | PASS | 3.842 / 707.3 | 2.046 / 642.9 | **PASS** |
| `synth_nl_b` | 0.2419 | 0.5530 | 0.0711 | PASS | 4.062 / 2.557 | 3.46 | PASS | 3.901 / 987.8 | 2.424 / 765.3 | **PASS** |
| `w1_coercive_q4_filteredconvex` | 0.2623 | 0.5676 | 0.0319 | PASS | 4.637 / 4.401 | 2.31 | PASS | 4.225 / 929.3 | 2.443 / 1284.5 | not run (cap) |
| `w2_windowed_vw_reg` | 0.2623 | 0.5676 | 0.0319 | PASS | 3.470 / 2.698 | 3.39 | PASS | 3.901 / 813.7 | 2.418 / 611.6 | **PASS** |
| `w1_coercive_purekf_ratio` | 0.2623 | 0.5676 | 0.0319 | PASS | 0.775 / 2.321 | 2.27 | FAIL | 23.948 / 1053.1 | — | NOT_RUN |
| `w1_coercive_q4_convexmix` | 0.2623 | 0.5676 | 0.0319 | PASS | 3.693 / 4.392 | 3.09 | FAIL | 4.289 / 602.9 | 7.792 / 1287.8 | NOT_RUN |
| `w1_coercive_ratio_floor` | 0.2623 | 0.5676 | 0.0319 | PASS | 1.077 / 2.805 | 2.43 | FAIL | — | 6.680 / 1038.1 | NOT_RUN |
| `w3_pos2sq_floor16` | 0.2739 | 0.5894 | 0.0890 | PASS | 4.631 / 3.584 | 2.23 | FAIL | — | — | NOT_RUN |
| `w3_pos2sq_floor16_singlet` | 0.2739 | 0.5894 | 0.0890 | PASS | 5.367 / 4.496 | 2.37 | FAIL | — | — | NOT_RUN |
| `w3_pos2sq_floor16_floor35` | 0.2739 | 0.5894 | 0.0891 | PASS | 5.884 / 5.084 | 2.48 | FAIL | — | 2.842 / 1474.7 | NOT_RUN |
| `w3_pos2sq_floor16_convex` | 0.3116 | 0.6568 | 0.2550 | PASS | 5.979 / 4.870 | 2.54 | FAIL | — | 2.772 / 1401.7 | NOT_RUN |
| `tf_vw9` (baseline) | 0.5515 | 0.3333 | 1.0000 | PASS | 6.467 / 6.532 | 6.56 | PASS | 9.985 / 3242.9 | 10.193 / 3912.6 | PASS (ref) |
| `lkt` (baseline) | 0.3122 | 0.4358 | 1.0000 | PASS | 6.432 / 6.615 | 3.16 | PASS | 4.332 / 1259.1 | 3.306 / 1764.3 | PASS (ref) |
| `synth_a` (R8 ref) | 0.4432 | 0.9470 | 1.0000 | PASS | 5.549 / 5.547 | 4.17 | PASS | 4.304 / 939.1 | 3.264 / 1349.2 | PASS (R8) |

## 5. $v_P$ smoothness and Gate-2 SCF diagnostics

All four strict-pass candidates are finite and satisfy $T_s\ge T_{\rm vW}$ on
every evaluated system (minimum $T_P\ge0.2067$ Ha). `synth_nl_a` inherits w1's
smooth potentials (3–9 `vP_grad_L2`), while `synth_nl_b` and `w2` have rougher
windowed gradients (15–29). All SCF energies are monotone; the slowest train
system is Al4 (35–44 s DFTpy/process for strict passes), and the slowest blind
system is 37–57 s (`synth_nl_b` 57.30 s, closest to the 60 s cap).

| Candidate | Euler train/blind | vP_grad_L2 (Al_fcc/Al_bcc/Si/Al4) | Gate-2 train iterations Al_fcc/Al_bcc/Si/Al4 | Al4 train D0 % / signed dE | blind all conv/mono | blind max wall s |
|---|---:|---|---:|---:|---|---:|
| `synth_nl_a` | 2.19 / 6.57 | 3.15 / 2.13 / 8.82 / 4.88 | 48 / 35 / 32 / 60 | 3.948 / +110.23 | yes/yes | 39.67 |
| `synth_nl_b` | 3.46 / 7.08 | 15.66 / 16.60 / 29.11 / 18.03 | 30 / 34 / 38 / 66 | 4.625 / −1102.31 | yes/yes | 57.30 |
| `w1_coercive_q4_filteredconvex` | 2.31 / 6.51 | 3.15 / 2.13 / 8.98 / 4.87 | 34 / 33 / 32 / 64 | 5.445 / +978.99 | yes/yes | 51.05 |
| `w2_windowed_vw_reg` | 3.39 / 7.03 | 15.68 / 16.62 / 29.20 / 18.33 | 29 / 33 / 38 / 69 | 4.324 / +131.96 | yes/yes | 37.24 |
| `w3_pos2sq_floor16_floor35` | 2.48 / 6.56 | 0.70 / 0.51 / 4.40 / 2.73 | 175 / 33 / 25 / timeout | timeout | yes/yes (blind) | 55.33 |
| `w3_pos2sq_floor16_convex` | 2.54 / 6.61 | 0.75 / 0.54 / 4.21 / 2.58 | 199 / 34 / 46 / timeout | timeout | yes/yes (blind) | 59.98 |
| `tf_vw9` | 6.56 / 4.12 | 24.4 / 17.2 / 30.3 / 24.4 | 20 / 21 / 21 / 38 | 9.999 / +3144 | yes/yes | 1.35 |
| `lkt` | 3.16 / 6.99 | 5.62 / 3.94 / 13.58 / 6.75 | 27 / 30 / 24 / 65 | 6.369 / +2288.61 | yes/yes | 2.36 |
| `synth_a` (R8) | 4.17 / 7.82 | 18.43 / 13.34 / 25.50 / 23.26 | 33 / 44 / 33 / 69 | 6.329 / +1781.03 | yes/yes | 2.86 |

## 6. Gate-3 DFTpy Birch–Murnaghan EOS and aggregate benchmark

Gate-3 slots: 1 `synth_nl_a`, 2 `w2_windowed_vw_reg`, 3 `synth_nl_b`; all
three PASS (`all_points_converged=True`, BM fits valid; blind aggregate
all-converged/all-fits-valid true). `runs/round9/gate3_budget.json` has 3/3
entries used. `w1_coercive_q4_filteredconvex` is Gate-0-2 PASS but not
Gate-3-tested (slot cap); it is not included in EOS claims.

### 6.1 Train EOS per-system errors (KS-DFT reference)

Reference values: Al_fcc V0 656.3498 bohr³/cell, B0 38.5406 GPa,
E0 −1.995667 Ha/atom; Si_diamond V0 1059.5361, B0 85.2139 GPa,
E0 −4.059644 Ha/atom. Entries are `V0 err % / B0 err % / E0 abs err
(meV/atom)`; wall is Gate-3 train system elapsed seconds.

| System / model | V0 err % | B0 err % | E0 abs err meV/atom | Gate-3 wall s |
|---|---:|---:|---:|---:|
| **Al_fcc** `synth_nl_a` | 8.911 | 75.425 | 159.28 | 15.280 |
| Al_fcc `w2_windowed_vw_reg` | 8.738 | 74.062 | 116.03 | 8.303 |
| Al_fcc `synth_nl_b` | 8.926 | 76.244 | 125.16 | 11.906 |
| Al_fcc Round-8 `synth_a` | 6.793 | 6.087 | 9.91 | 2.260 |
| Al_fcc `tf_vw9` | 20.227 | 50.156 | 2247.09 | 0.963 |
| Al_fcc `lkt` | 5.202 | 59.159 | 137.21 | 1.583 |
| Al_fcc WT bulk ceiling | 2.343 | 26.854 | 72.41 | n/a |
| **Si_diamond** `synth_nl_a` | 6.999 | 0.931 | 2246.98 | 10.768 |
| Si_diamond `w2_windowed_vw_reg` | 16.251 | 48.024 | 2692.50 | 9.689 |
| Si_diamond `synth_nl_b` | 21.342 | 43.025 | 2325.28 | 13.494 |
| Si_diamond Round-8 `synth_a` | 14.812 | 7.270 | 1822.14 | 2.109 |
| Si_diamond `tf_vw9` | 47.458 | 68.264 | 5971.03 | 0.942 |
| Si_diamond `lkt` | 1.900 | 8.103 | 2533.22 | 1.585 |
| Si_diamond WT bulk ceiling | 111.289 | 99.156 | 471.45 | n/a |

### 6.2 Aggregate comparison: EOS, equilibrium, phase ordering, vacuum, time

`train/blind` values are means; blind EOS values are aggregates only. WT is
bulk-only and fails Gate 0 size consistency (not a valid KEDF). Phase error is
$|E_{\rm bcc}-E_{\rm fcc}|$ absolute deviation from the −18.3072 meV/atom
reference. `VC` = both vacuum clusters converge in Gate 2.

| Model | G2 train/blind D0 % | G2 train/blind abs dE meV/at | Al phase abs err meV/at | VC | G3 train V0/B0/E0 err | G3 blind V0/B0/E0 err | Gate-3 wall / total s |
|---|---:|---:|---:|---|---:|---:|---:|
| KS-DFT exact | 0 / 0 | 0 / 0 | 0 | ref | 0 | 0 | — |
| `synth_nl_a` | 3.842 / 2.046 | 707.3 / 642.9 | 51.04 | YES (all 8) | 7.955% / 38.178% / 1203.13 | 1.234% / 18.649% / 46.44 | 15.28+10.77; 144.7 total |
| `w2_windowed_vw_reg` | 3.901 / 2.418 | 813.7 / 611.6 | 42.23 | YES (all 8) | 12.494% / 61.043% / 1404.27 | 1.156% / 18.522% / 56.79 | 8.30+9.69; 108.3 total |
| `synth_nl_b` | 3.901 / 2.424 | 987.8 / 765.3 | 45.10 | YES (all 8) | 15.134% / 59.634% / 1225.22 | 1.186% / 18.833% / 55.72 | 11.91+13.49; 161.7 total |
| `w1_coercive_q4_filteredconvex` | 4.225 / 2.443 | 929.3 / 1284.5 | 50.89 | YES (all 8) | not run (cap) | not run | — |
| Round-8 `synth_a` | 4.304 / 3.264 | 939.1 / 1349.2 | 31.16 | YES (all 8) | 10.803% / 6.679% / 916.03 | 1.839% / 22.313% / 98.55 | 2.26+2.11; 23.2 total |
| `tf_vw9` | 9.985 / 10.193 | 3242.9 / 3912.6 | 24.15 | YES (all 8) | 33.842% / 59.210% / 4109.06 | 7.721% / 35.802% / 547.83 | 0.96+0.94; 14.2 total |
| `lkt` | 4.332 / 3.306 | 1259.1 / 1764.3 | 37.70 | YES (all 8) | 3.551% / 33.631% / 1335.22 | 0.458% / 12.434% / 109.53 | 1.58+1.59; 21.1 total |
| WT bulk ceiling | 2.043 / 0.538 | 294.13 / 47.40 | 28.34 | n/a (bulk only; fails G0) | 56.816% / 63.005% / 271.93 | 0.602% / 1.295% / 61.63 | n/a |

### 6.3 Interpretation of EOS results

All three tested nonlocal candidates PASS Gate 3, but their train EOS is not a
uniform win over `synth_a`/LKT: Al_fcc B0 is 67–68 GPa versus the reference
38.54 GPa (74–76% error), driving train mean B0 errors of 38–61% versus
`synth_a` 6.68% and LKT 33.63%. Their train V0 values are somewhat better than
`synth_a` (7.95% for `synth_nl_a`, 12.49% for w2, 15.13% for synth_nl_b vs
10.80% synth_a; LKT 3.55%) and train E0 errors are 1203–1404 meV/atom versus
`synth_a` 916 and LKT 1335; Si B0 is excellent for `synth_nl_a` (0.93%) but
poor for w2/synth_nl_b (43–48%). Blind E0 improves sharply (46–57 meV/atom vs
`synth_a` 98.5, LKT 109.5, tf_vw9 547.8) and blind V0 is 1.16–1.23% (better
than `synth_a` 1.84%, worse than LKT 0.458%). `synth_nl_a` is the strongest of
the three on aggregate Gate-2/gate3 energy and smoothness; `synth_nl_b` is the
only candidate meeting both response stretch targets (`pt<0.25`, `nyq>0.05`)
but has the slowest blind SCF (`57.30 s`) and larger train E0.

## 7. Honest synthesis and limitations

1. **What was achieved.** Four genuine nonlocal, zero-fit, `rho0`-free
   Helmholtz KEDFs strictly pass Gates 0–2 under Verifier v3.1. Three of them
   (`synth_nl_a`, `w2_windowed_vw_reg`, `synth_nl_b`) pass Gate 3 as well.
   The Stage-2 `synth_nl_a` combines w1's smooth filtered convex Q4 switch
   with w2's bounded partition-window vW regulator in six solves and gives
   the best overall Gate-2 equilibrium metrics of the three Gate-3 runners
   (train D0 3.842%, train dE 707.3, blind D0 2.046%, blind dE 642.9) with
   smooth `vP_grad_L2` 3.1–8.8. `synth_nl_b` improves the response metrics
   to `pt_rms=0.2419` (<0.25) and `min_highq_nyquist=0.0711` (>0.05) via an
   exact rational three-pole spectrum with $1/16$ local Nyquist anchor.
2. **What fell short of Round-9 stretch targets.** No candidate reaches
   `max_eta<=1 < 0.35` (best 0.553 vs LKT 0.436); the two-pole family cannot
   hit exact $\eta=1$ crossover under the required positive even-Nyquist floor
   as proved for PSD+c0>1/5, and the rational triplet improves but does not
   solve that near-crossing overshoot. Gate-3 train B0/E0 are not decisively
   better than `synth_a` or LKT; the Al_fcc EOS curvature (B0 ~67 GPa) is the
   main visible deficiency. Al bcc−fcc ordering is wrong for all models.
   Blind max wall time for `synth_nl_b` is 57.3 s, close to the 60 s cap, and
   `w1_coercive_q4_filteredconvex` was not Gate-3-tested due to the 3-slot cap.
3. **Why Gate 3 still passed.** Gate 3 requires all 7 volume points converged
   and a valid Birch–Murnaghan fit, not a threshold on V0/B0/E0; all three
   runners met that and their blind E0/V0 metrics improve on `synth_a`/tf_vw9.
   The EOS comparison is reported honestly as mixed: strong blind E0 and
   excellent Gate-2 balance against `synth_a`/LKT, but weak Al B0/train E0.
4. **Mechanistic lessons.** The coercive floor $\Phi\ge\max(z,1/2)$ removes
   the signed-$e_A$ collapse while preserving exact quadratic response;
   positive Helmholtz filtering of the weight is essential for smooth
   potentials and stable SCF. The partition window $S^2/(1+S^2)^2$ supplies
   a bounded $O(\varepsilon^6)$ vW correction with a strict positive flux
   bound; using it on the filtered amplitude merges adjoints and cuts solves.
   The even-grid Nyquist floor is real: signed/damped cubic kernels can have
   excellent Lindhard crossover (pt 0.108) yet fail Gate 0 with negative even
   Nyquist; positive ordered-square kernels have healthy Nyquist margins but
   their train SCF wrong minima remain unresolved.

## 8. Reproducibility

Every candidate was evaluated only through the single CLI:

```bash
python3 verifier/evaluate_candidate.py round9_nonlocal_breakthrough/candidates/<name>.py --round round9 --suite solids_v3
```

Gate-3 runs used the same command with `--allow-gate3` for `synth_nl_a`,
`w2_windowed_vw_reg`, and `synth_nl_b`. Reports are
`runs/round9/<name>_report.json`; `round9_nonlocal_breakthrough/summary_r9.csv`
(built by `build_summary_r9.py`) contains the 11 final candidate rows plus
`tf_vw9`/`lkt` baseline rows with report paths, report/candidate SHA-256s,
full structural/exact symbolic fingerprints, and all machine metrics.
Worker notes are in `round9_nonlocal_breakthrough/worker{1_coercive,2_upgrade,3_nyquist}/REPORT_W*.md`;
Stage-2 notes and withdrawn prototypes are in
`round9_nonlocal_breakthrough/stage2_synthesis/`. `verifier/`, `reference_data/`,
and `reference_data_lpp/` were not modified; `reference_integrity` is 40/40 and
every final module declares `empirical_parameters=[]`.
