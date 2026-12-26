# m3 Path 1B technical note — two-resolvent Lindhard-ratio KEDF

## Status and artifacts

**Best candidate:** `m3_lindhard_ratio10x93`; **overall FAIL**, not submitted for Gate 3. It passes Gate 0, converges all five radial SCF atoms, satisfies $T_s\ge T_{\rm vW}$ on every reported density, passes the blind static-energy aggregate, and beats `tf_vw9` on Al. It does **not** meet the train static-energy, train/blind SCF-density, H2, or blind-solid thresholds. No `--allow-gate3` run was made.

Files produced (two candidates, below the cap of three):

- `.ultramath/smy1gca7u/m3/m3_lindhard_ratio.py` ($M=1,N=18$), report `runs/round6/m3_lindhard_ratio_report.json`.
- `.ultramath/smy1gca7u/m3/m3_lindhard_ratio10x93.py` ($M=10,N=93$), report `runs/round6/m3_lindhard_ratio10x93_report.json`.
- `.ultramath/smy1gca7u/m3/m3_shell_analysis.json` (train Be/Ne only).

The final candidate has `empirical_parameters=[]`, `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, and `operator_import_check.status="OK"` with no custom-stencil indicators. Its structural SHA-256 is
`1e3ccd5e7a3ce5f768db916d79076c1171acd468e6afe30861cea879f292230a`.
All numerical results below are verbatim from the machine report unless explicitly labelled as an independent adjoint or shell calculation.

## Functional and exact constraints

Let $C_F=(3\pi^2)^{2/3}$, $k_F^2=C_F\rho^{2/3}$, $q=\nabla\log\rho$, and $P=5/3$. For $j=1,2$,

$$
D_j=\ell_j^{-2}=\frac{4}{\alpha_j}k_F^2+\frac{|q|^2}{9},
\qquad u_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}\rho .
$$

The Pauli energy is

$$
T_P=C_{\rm TF}\int u_2^{5/3}g(t)\,d^3r,
\qquad t=\frac{u_1}{u_2},\qquad
 g(t)=t^M\exp[\kappa(1-t^N)],
$$

with $M=10$, $N=93$, and

```text
alpha1 = 0.725817792516142487366851794636183572320137239490075529646735
alpha2 = 0.807894983388718465830224320569647177027457710980659540869277
kappa  = 0.222253735602783994365331992783755850412199871914873349855272
```

The resolvent maximum principle gives $u_j\ge0$ for $\rho\ge0$, hence $g(t)>0$ and $T_P\ge0$ without a potential-positivity claim. In vacuum, $\rho=0$, $\ell_j^2=0$, and $u_j=0$, so finite-volume conductances vanish and separated supports decouple exactly. Under $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$, $\ell_{j,\lambda}^2(\mathbf r)=\lambda^{-2}\ell_j^2(\lambda\mathbf r)$, $u_{j,\lambda}(\mathbf r)=\lambda^3u_j(\lambda\mathbf r)$, $t_\lambda(\mathbf r)=t(\lambda\mathbf r)$, and therefore $T_s[\rho_\lambda]=\lambda^2T_s[\rho]$.

The three constants are numerical roots (computed with 70-digit arithmetic, residuals below $4\times10^{-63}$) of **exact response equations only**, not benchmark optimization. Define

$$
A=M-\kappa N=-10.6695974110589114759758753289,
$$

$$
H=M(M-1)-2M\kappa N+(\kappa N)^2-\kappa N(N-1)
 =-1797.76265290334482940567628348,
$$

and $R_j=(1+\alpha_j\eta^2)^{-1}$. The continuum static response is

$$
\frac{K_P}{K_{\rm TF}}=R_2^2+\frac65A R_2(R_1-R_2)
 +\frac9{10}H(R_1-R_2)^2,
\qquad \frac{K_s}{K_{\rm TF}}=3\eta^2+\frac{K_P}{K_{\rm TF}} .
$$

Consequently, with $\Delta\alpha=\alpha_2-\alpha_1$, the imposed equations are

$$
-2\alpha_2+\frac65A\Delta\alpha=-\frac83,
$$

$$
3\alpha_2^2+\frac65A(\alpha_1^2-\alpha_1\alpha_2-\alpha_2^2)
 +\frac9{10}H(\Delta\alpha)^2=\frac8{45},
$$

and $(K_P/K_{\rm TF})(\eta=1)=-1$. Thus $K_s(0)=K_{\rm TF}$, GEA2 and GEA4 are exact in the continuum, and $K_s(2k_F)=2K_{\rm TF}$ is the exact Lindhard crossover value. The integer pair $(10,93)$ is the best smooth integer pair adjacent to the continuous exact-Lindhard $L^2$ minimum $(M,N)=(9.6547485,94.924799)$ on $\eta\in[0,3]$; no Gate 1–3 data entered that choice.

For the variable-$\ell$ periodic finite-volume solve, the discrete Laplacian symbol on every 12-point Lindhard box is $q^2c$ with $c=\operatorname{sinc}^2(\pi/12)=0.977361455992676$. Replacing $\alpha_j$ by $c\alpha_j$ in the formula reproduces every machine $K_s/K_{\rm TF}$ below to better than $1.4\times10^{-7}$ (the residual is the finite $\varepsilon=10^{-4}$ potential perturbation):

| eta | machine candidate $K_s/K_{\rm TF}$ | exact Lindhard $K_s/K_{\rm TF}$ | relative error |
|---:|---:|---:|---:|
| 0.10 | 1.0033430843043964 | 1.0033512219086351 | 8.110424406658367e-06 |
| 0.25 | 1.0059645796889785 | 1.021555826739129 | 0.015262256493527861 |
| 0.50 | 0.9679172962978378 | 1.0965157454762713 | 0.11727916330337489 |
| 0.75 | 1.1619386871082242 | 1.275870566881881 | 0.08929736505490256 |
| 1.00 | 2.01203926051259 | 2.0 | 0.006019630256294972 |
| 1.25 | 3.5893671576716213 | 3.955504763460159 | 0.09256406645513715 |
| 1.50 | 5.749833365152656 | 6.071629383062064 | 0.05299994410184472 |
| 2.00 | 11.341756082314843 | 11.361003741569327 | 0.001694186507839667 |
| 2.50 | 18.353777152423874 | 18.126245322846202 | 0.012552617793983452 |
| 3.00 | 26.76081847956029 | 26.383915780669252 | 0.014285320724347557 |

## Exact discrete Pauli adjoint

Define $h_k=t^k e^{\kappa(1-t^N)}$ and $e=C_{\rm TF}u_2^Pg$. Then

$$
\frac{\partial e}{\partial u_1}=C_{\rm TF}u_2^{2/3}
 (Mh_{M-1}-\kappa Nh_{M-1+N}),
$$

$$
\frac{\partial e}{\partial u_2}=C_{\rm TF}u_2^{2/3}
 [(P-M)h_M+\kappa Nh_{M+N}].
$$

For each $j$, solve $z_j=L_j^{-1}(\partial e/\partial u_j)$ using the same self-adjoint discrete operator, form $\Pi_j=\nabla z_j\!\cdot\!\nabla u_j$ with `*_helmholtz_grad_dot`, and set $R_j=\ell_j^4\Pi_j$. With $G=\nabla$ and $G^*$ its exact quadrature adjoint,

$$
v_P=z_1+z_2+\frac{2C_F}{3\rho^{1/3}}
 \left(\frac4{\alpha_1}R_1+\frac4{\alpha_2}R_2\right)
 +\frac1\rho G^*\!\left[\frac29(R_1+R_2)G\log\rho\right].
$$

On periodic grids $G^*=-\nabla\!\cdot\!{}$; radially it is `radial_grad_adjoint`. The code evaluates $h_k$ in logarithmic form to avoid $0\times\infty$ in tails. Gate 0's **total** periodic directional-FD relative error is `5.8623952266869996e-15`. An independent radial **Pauli** FD check on the 300-point Gate 0 radial density gives FD4 `61666.377848208256`, integral `61666.377847793`, relative error `6.733871316048797e-12`. The radial SCF channel uses the schema's tail-stable logarithmic vW potential; the periodic total vW adjoint is exact.

## Gate 0 (verbatim)

- Overall `PASS`; scaling max relative error `5.060716206325082e-16`; size-consistency absolute error `0.0`; total FD relative error `5.8623952266869996e-15`.
- `lindhard_rel_L2_error = 0.019492763293804095`
- `lindhard_low_q_rel_error = 0.07182681069799492`
- `lindhard_crossover_rel_error = 0.06711197450996467`
- `lindhard_high_q_rel_error = 0.012973773984441961`
- `min_Ks_over_TF = 0.9679172962978378`
- Adversarial sampled infima (claims disabled): `global_inf_vP_sampled=-677680416.1373881`, `global_inf_vTF_excess_sampled=-677680441.7311381`.

## Gate 1 (verbatim; aggregate blind data only)

Overall `FAIL`: `static_T_relative_error_exceeds_3pct_ceiling;does_not_beat_tf_vw9_scf_density`. All five SCF calculations converged. Train `mean_normalized_scf_density_error=1.0784108292951597`; `satisfies_vw_lower_bound=True`; `min_T_P_over_systems=0.5088542129347178`; `min_T_P_over_scf=0.27124294125815473`.

| atom | static relative $T$ error | static $T_P$ | static `vP_total_variation` | SCF iterations | SCF density L2 | SCF `vP_total_variation` |
|---|---:|---:|---:|---:|---:|---:|
| He | 0.18379181394081662 | 0.5088542129347178 | 3.7804957242877514e+23 | 640 | 0.2515877523595973 | 1.6036143567095897 |
| Be | 0.13758273253671485 | 2.9138630028957007 | 2596.727996695681 | 336 | 0.9111059852729297 | 4448.9981364328305 |
| Ne | 0.04569246874480728 | 44.008602224512046 | 5.525584971949663e+23 | 1012 | 4.425754963816593 | 9.5585689729098e+15 |

Blind aggregate: `aggregate_status="FAIL"`, `systems_evaluated=2`, `scf_converged_all=True`, `mean_static_T_rel_error=0.029804510773228335`, `passes_static_T_ceiling=True`, `mean_scf_density_rel_L2=0.35611050713227765`, `baseline_mean_scf_density_rel_L2=0.2304095577398117`, `beats_baseline_density=False`, `satisfies_vw_lower_bound=True`.

## Gate 2 (verbatim; aggregate blind data only)

Overall `FAIL (diagnostic_after_gate1_fail)`, reason `static_reference_evaluation_failed`. `min_T_P_over_systems=0.24218217721192192`; all four systems satisfy the vW lower bound.

- `Al_fcc_4atom`: `T_candidate=3.409822973691693`, `T_relative_error=0.04145193234185505` (**PASS**, baseline 0.10503871232400025), `T_P=3.0465829255329213`, `min_vP=-0.9317342998280651`, `vP_grad_L2=274.5751862398948`.
- `H2_box`: `T_candidate=1.3452053911388053`, `T_relative_error=0.2219656738871342` (**FAIL**, baseline 0.021598168299027273), `T_P=0.24218217721192192`, `min_vP=-768.9588824318745`, `vP_grad_L2=3674.4138846618835`.
- Blind aggregate only: `aggregate_status="FAIL"`, `systems_evaluated=2`, `summary_relative_error=0.14634162115508048`, `satisfies_vw_lower_bound=True`.

Gate 3 was `NOT_RUN (halted_by_failed_gate)`.

## Be/Ne radial shell check

Computed independently with the same `solve_atom` and 300-point logarithmic grid; only train Be/Ne were accessed. Let $y(r)=4\pi r^2\rho_{\rm SCF}(r)$. Peaks are local maxima with prominence $10^{-4}\max y$. Shoulders are local maxima of $y'$ with $y'<0$ and prominence $10^{-3}\max|y'|$; the full reproducible output is in `m3_shell_analysis.json`.

- **Be:** converged, 336 iterations, one peak at $r=0.3421266937288205$ Bohr ($y=3.4481189776833174$), **zero shoulders**. There is no resolved second K/L maximum.
- **Ne:** converged, 1012 iterations, one peak at $r=0.15604739560402214$ Bohr ($y=10.921708348670489$), with three descending-limb shoulder detections at $r=0.9744529498631835,1.1106637918950182,1.2013668871782994$ Bohr. Their nearly identical slopes (about $-3.30$) indicate residual numerical structure, not a clean K/L/M shell sequence.

The crossover-accurate response therefore does **not** by itself produce the required shell structure. The very large frozen-tail `vP_total_variation` values also show that the smoothness objective remains unmet despite SCF convergence.
