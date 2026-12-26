# Stage-2 synthesis `synth_nl_b`: response/Nyquist upgrade

## 0. Result and compliance

**Verifier v3.1 / Schema 2.0 / `solids_v3`: overall PASS; Gate 0 PASS,
Gate 1 PASS, Gate 2 PASS.** All four train and all four blind SCF systems
converged with monotone finite energies. Gate 3 was not requested or run;
its status is `SKIPPED_DISABLED`, and budget use remains 0/3.

- Candidate: `round9_nonlocal_breakthrough/candidates/synth_nl_b.py`
- Machine report: `runs/round9/synth_nl_b_report.json`
- Structural SHA-256: **`2af7afb4fbd268b4b12d5a408b689d306355002c03dcff649225e87b324bf4ec`**
- Exact symbolic-signature SHA-256: `defd885b98a5afc1e7bdfb2e5589f15919002d2dd7a73d6992d34e33a4e460ea`
- `METADATA`: `locality="nonlocal"`, `empirical_parameters=[]`,
  `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`.
- `operator_import_check.status="OK"`; no custom stencil indicators.
- Reference integrity: `OK`, 40/40 files.
- Six standardized Helmholtz solves per evaluation: three forward and three
  adjoint solves. No custom DFTpy driver, orbital/KS solver, Gate-3 call, or
  blind-file access was used. Blind values below are aggregate scalars from
  machine JSON only.

The only CLI evaluation was

```bash
python3 verifier/evaluate_candidate.py round9_nonlocal_breakthrough/candidates/synth_nl_b.py --round round9 --suite solids_v3
```

All response constants were fixed from exact UEG/GEA/Lindhard/Nyquist
analysis before this evaluation. No Gate-1 or Gate-2 density, energy, SCF, or
wall-time outcome was used to choose them.

## 1. Analytic construction

Let $C_F=(3\pi^2)^{2/3}$, $k_F^2=C_F\rho^{2/3}$, and
$R_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}$, $u_j=R_j\rho$. The Pauli part is

$$
T_{3P}=C_{TF}\int \rho^{5/3}\Phi(z)\,d^3r,\qquad
z=c_0+\sum_{j=1}^3c_j(u_j/\rho)^{5/3},\qquad
\ell_j^{-2}=\frac4{\alpha_j}k_F^2.
$$

The fixed constants are

$$
\alpha=(4,32,128),\qquad (4/\alpha_j)=(1,1/8,1/32),
$$

$$
c_0=\frac1{16},\qquad
(c_1,c_2,c_3)=
\left(\frac{8743}{8370},-\frac{733}{6480},\frac{76}{12555}\right).
$$

Numerically the residues are
$(1.044563918757467,-0.1131172839506173,0.00605336519315014)$.
Thus the new negative channel is much smaller than the $-1$ residue of the
Stage-1 two-pole base. The local $1/16$ term is a positive response contribution chosen from the
Nyquist analysis, not a material- or benchmark-dependent switch. Because one
pole residue is negative, $c_0$ alone is not asserted to be a global lower
bound; the required bound is verified from the complete FV symbol and all
four machine probes below.

For $\Phi(1)=\Phi'(1)=1$ and $\Phi''(1)=0$, the quadratic symbol is

$$
\boxed{\frac{K_s}{K_{TF}}=3\eta^2+c_0+
\sum_{j=1}^3\frac{c_j}{(1+\alpha_j\eta^2)^2}.}
$$

The exact Lindhard expansion gives

$$
\frac1{F_{Lind}(\eta)}=1+\frac13\eta^2+\frac8{45}\eta^4+O(\eta^6),
$$

while the exact-vW term is $3\eta^2$ and
$(1+\alpha\eta^2)^{-2}=1-2\alpha\eta^2+3\alpha^2\eta^4+O(\eta^6)$.
Therefore exact UEG/GEA2/GEA4 requires

$$
c_0+\sum_jc_j=1,\qquad \sum_jc_j\alpha_j=\frac43,\qquad
\sum_jc_j\alpha_j^2=\frac8{135}.
$$

The rational residues above are the exact solution of this linear system.
Double-precision residuals in the independent check were
$0$, $2.22\times10^{-16}$, and $1.87\times10^{-17}$, respectively.
There is no added UEG, GEA2, GEA4, or quadratic-response channel: the local
and three pole terms together satisfy these identities once.

### C2 coercive envelope and unchanged response

The envelope is the Stage-1 singlet construction

$$
\Phi(z)=
\begin{cases}
1/2,&z\le0,\\
1/2+z^3-z^4/2,&0<z<1,\\
z,&z\ge1.
\end{cases}
$$

It is monotone and $C^2$, satisfies $\Phi\ge\max(z,1/2)$, and has value,
slope, and curvature $(1,1,0)$ at $z=1$. Hence $T_{3P}\ge T_{TF}/2$, while
UEG, GEA2, GEA4, and the full quadratic symbol are unchanged.

The remaining term is the unchanged Stage-1 partition-window regulator

$$
T_s=T_{vW}+T_{3P}-\frac89\int\tau_{vW}W(S)\,d^3r,
\quad W(S)=\frac{S^2}{(1+S^2)^2},\quad
S=\frac{|\nabla\sqrt\rho|^2}{C_F\rho^{5/3}}.
$$

About a UEG, $\tau_{vW}=O(\epsilon^2)$, $S=O(\epsilon^2)$, and the regulator
is $O(\epsilon^6)$. It cannot double-count the quadratic response or GEA4.
Since $0\le W\le1/4$,

$$
T_s\ge \frac12T_{TF}+\frac79T_{vW}.
$$

With $J=W+SW_S=S^2(3-S^2)/(1+S^2)^3$, the sqrt-density gradient flux is
$[1-(8/9)J]\nabla\sqrt\rho$ and

$$
0.663077503781762\le 1-\frac89J\le1.048856652596839.
$$

This is a positive elliptic flux bound, not a pointwise claim that $v_P\ge0$.
The separate machine vW lower-bound check passes with
$\min T_P=0.20679326498258682$ Ha.

## 2. Exact discrete adjoints

For each pole put $d_j=(4/\alpha_j)k_F^2=1/\ell_j^2$ and

$$
w_j=R_j\!\left[c_j\frac53\Phi'(z)u_j^{2/3}\right],\qquad
H_j=\ell_j^2\,\operatorname{grad\_dot}(w_j,u_j).
$$

The explicit density contribution, including the new local term, is

$$
\frac53\rho^{2/3}\left[\Phi-(z-c_0)\Phi'\right].
$$

The $c_0$ inside the parentheses is essential: at fixed $u_j$,
$\partial z/\partial\rho=-(5/3)(z-c_0)/\rho$. The total pole derivative is
formed with the weighted adjoint sources **inside** each solve,

$$
v_{3P}=C_{TF}\left[
\frac53\rho^{2/3}(\Phi-(z-c_0)\Phi')
+\sum_jw_j+\frac{2}{3\rho}\sum_jd_jH_j\right].
$$

The regulator uses the exact sqrt-density gradient adjoint, with direct term
$(8/9)(5/6)g^2SW_S/\rho$ and flux $-(8/9)J\nabla\sqrt\rho$.
`radial_grad_adjoint`, `-grid3d_div`, and the Helmholtz `grad_dot` companions
are used throughout; there is no post-multiplied unweighted potential.

Independent nonzero-mean FD4 checks before the CLI evaluation gave:

| check | $\int v_s\eta$ | centered FD4 | relative error |
|---|---:|---:|---:|
| smooth periodic 3D | 84.32003633338005 | 84.32003633316752 | $2.52044\times10^{-12}$ |
| smooth positive radial | 885.2293405374318 | 885.2293405122205 | $2.84800\times10^{-11}$ |

The official Gate-0 FD4 relative error is $3.804442862442091\times10^{-13}$.

## 3. Gate 0 machine metrics

**PASS** (6.554609 s). Coordinate scaling maximum relative error:
$5.064134975611165\times10^{-16}$. Size-consistency absolute/relative error:
$3.4638958368304884\times10^{-13}$ /
$8.22110574028106\times10^{-14}$. Potential decomposition, exact UEG/TF,
Lindhard/high-q stability, and adversarial-positivity contract checks all
pass.

| response diagnostic | machine value |
|---|---:|
| legacy Lindhard relative $L^2$ | 0.05901071603858766 |
| pointwise relative RMS | **0.2419248790297264** |
| maximum relative error, $\eta\le1$ | **0.5529674579635188** |
| low-$q$ relative $L^2$ | 0.0618813333063193 |
| crossover relative $L^2$ | 0.2166623863692435 |
| high-$q$ relative $L^2$ | 0.035251068007541186 |
| minimum scan $K_s/K_{TF}$ | 0.9117384363902905 |
| minimum high-q/Nyquist $K_s/K_{TF}$ | **0.07113675819152136** |

The pointwise RMS and Nyquist stretch targets are met. The crossover target
is not: $0.552967>0.35$. No impossibility claim is made; this is the exact
shortfall of the submitted strict-pass construction.

| high-q probe | $K_s/K_{TF}$ |
|---|---:|
| odd $11^3$ axial | 5.335783097289083 |
| odd $11^3$ corner | 15.72496361576864 |
| even $12^3$ axial Nyquist | 0.11624566966405055 |
| even $12^3$ corner Nyquist | 0.07113675819152136 |

For reference, both Stage-1 strict passes had
$(\mathrm{pt},\max_{\eta\le1},\mathrm{nyq})=(0.2622763,0.5676386,0.0318690)$.
This synthesis improves all three values.

## 4. Gate 1 machine metrics

**PASS** (0.763509 s). Static errors below are percentages; Euler and
`vP_grad` are the machine $L^2$ diagnostics.

| train system | static $T$ error (%) | Euler $L^2$ | `vP_grad_L2` | $T_P$ (Ha) |
|---|---:|---:|---:|---:|
| Al_fcc | 1.7314095304 | 2.2696018650 | 15.6571576909 | 2.4038535640 |
| Al_bcc | 2.0765171636 | 1.9565313525 | 16.6008521570 | 1.1980045626 |
| Si_diamond | 7.6904137934 | 5.9593369134 | 29.1091716728 | 9.5970779449 |
| Al4_cluster_box | 4.7477426860 | 3.6690071692 | 18.0277615998 | 1.3752791667 |
| **mean** | **4.0615207934** | **3.4636193250** | — | — |

Blind aggregate only: static $T$ error **2.5569494634%**, Euler $L^2$
**7.0833743764**. All potentials are finite and every train/blind system
satisfies $T_s\ge T_{vW}$. The train static error is between the two Stage-1
strict passes; the blind static error is better than both. Potential
gradients remain close to the windowed Stage-1 functional, not to the much
smoother filtered-Q4 functional.

## 5. Gate 2 machine metrics

**PASS.** All systems converged and were monotone. Signed $dE$ is meV/atom;
wall times are subprocess times from machine JSON.

| train system | iterations | monotone | $D_0$ (%) | signed $dE$ | wall (s) |
|---|---:|---|---:|---:|---:|
| Al_fcc | 30 | yes | 3.1377287607 | +164.2627171 | 1.940780 |
| Al_bcc | 34 | yes | 3.2326273777 | +209.3616909 | 2.075693 |
| Si_diamond | 38 | yes | 4.6067714316 | +2475.2975854 | 2.466526 |
| Al4_cluster_box | 66 | yes | 4.6251293279 | -1102.3072880 | 36.933087 |
| **mean / total** | — | all | **3.9005642245** | **mean abs 987.8073204** | **43.416086 total** |

Blind aggregate only: 4/4 converged, 4/4 monotone, mean $D_0$
**2.4236128004%**, mean $|dE|$ **765.2868384 meV/atom**, total wall
**67.634309 s**, maximum system wall **59.444087 s**.

Both `tf_vw9` and LKT `baseline_comparison.beats_all` flags are true. Against
the stricter LKT bars:

- train $D_0$: $3.900564<4.331922$%;
- train mean $|dE|$: $987.807<1259.074$ meV/atom;
- blind $D_0$: $2.423613<3.305795$%;
- blind mean $|dE|$: $765.287<1764.349$ meV/atom.

The Al bcc-minus-fcc phase diagnostic is $+26.7917664$ meV/atom versus the
reference $-18.3072075$, an absolute error of $45.0989739$ meV/atom. It is
not a Gate-2 pass criterion, but the ordering remains wrong and is disclosed.

### Stage-1 comparison and limitations

This is a strict pass and a response upgrade, **not uniform domination** of
both Stage-1 strict passes.

- Train $D_0$ improves slightly over `w2_windowed_vw_reg` (3.900564 versus
  3.900974%) and over `w1_coercive_q4_filteredconvex` (4.225103%).
- Blind $D_0$ is better than w1 (2.442756%) but slightly worse than w2
  (2.417515%).
- Train/blind energy errors are worse than w2 (813.724/611.600) and the
  train value is worse than w1 (929.317); the blind value improves over w1
  (1284.539).
- The Al4 signed energy error is large and negative, although aggregate
  energy and density bars pass.
- The blind maximum wall time is only 0.556 s below the hard cap. Therefore
  the aspiration that all SCFs finish **well inside** 60 s is not met, even
  though every run passed. The six-solve implementation is also slower than
  w2's four solves.

## 6. Withdrawn analytic branches and scope

No alternative module was CLI evaluated and no prototype remains in
`candidates/` or `stage2_synthesis/`.

1. A direct convex mixture of the Stage-1 two-pole and ordered-square
   energies was rejected analytically: both overestimate the same crossover
   response, so mixing improves Nyquist but worsens pointwise RMS and
   $\max_{\eta\le1}$.
2. The PSD exact-crossover construction was not repeated. Exact crossover
   with the PSD $c_0>1/5$ obstruction is incompatible with the requested
   crossover error, as proved in Stage 1.
3. Exact-GEA4 two-pole-plus-local-$c_0$ branches were checked from their pole
   relation $S\alpha_1\alpha_2-(4/3)(\alpha_1+\alpha_2)+8/135=0$. For
   $c_0=1/16$, the moderate ordered branches had pointwise RMS at least
   about 0.2736, worse than the submitted triplet and the Stage-1 base; they
   were not promoted.
4. Exact-crossover low-order multi-pole searches that produced excellent
   low-q response had negative even-Nyquist symbols and were rejected before
   implementation. This records the tested branches, not a general theorem.
5. Alternative dyadic triplets were compared only through their exact
   Lindhard/FV symbols and residue sizes. $(4,32,128)$ was selected before
   any Gate-1/2 evaluation because it meets the two attainable response
   targets with a small negative residue. No benchmark-based parameter sweep
   was performed.

Total machine evaluation time was 118.395043 s. Gate 3 remains disabled.
