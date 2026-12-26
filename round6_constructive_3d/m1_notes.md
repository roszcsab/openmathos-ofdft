# Path 1A: two-pole Helmholtz KEDFs, revised after numerical review

## Outcome and artifacts

Three candidates were produced (the cap), all with `empirical_parameters=[]`, no global potential-positivity claim, standardized operators, and no Gate-3 request:

1. `round6_constructive_3d/candidates/m1_twopole.py` — original bare source; report `runs/round6/m1_twopole_report.json`.
2. `round6_constructive_3d/candidates/m1_twopole_v2.py` — log-stable algebraic suppressed source and local large-$s$ screening; report `runs/round6/m1_twopole_v2_report.json`.
3. `round6_constructive_3d/candidates/m1_twopole_v3.py` — algebraic/sech source with $\phi^{-4}$ screening; report `runs/round6/m1_twopole_v3_report.json`.

The revised numerical work fixed the original tail contamination. In particular, v2 converges all three train atoms in 657/377/198 iterations with bounded radial $v_P$, and its sampled Gate-0 adversarial infimum improved from `-17540367853.08112` to `-53.0053627158173`. Its converged train-only shell data are `round6_constructive_3d/m1_shell_analysis_v2.json`, reproduced by `.ultramath/smy1gca7u/m1/shell_analysis_v2.py`.

**Neither generalized candidate meets the full Round-6 objective.** v2 is accurate for Ne but overestimates He/Be and H2. v3 passes He and nearly meets Be's 3% ceiling, but underestimates Ne and still fails H2. Both pass Gate 0 and Al, fail Gate 1 and diagnostic Gate 2 overall, and are not eligible for coordinator Gate 3. No exponent or constant was fitted to benchmark densities.

## Common exact two-pole response

Let $C_{\rm TF}=\frac{3}{10}(3\pi^2)^{2/3}$, $k_F^2=(3\pi^2)^{2/3}\rho^{2/3}$, and

$$K_j=1-\nabla\!\cdot\!\ell_j^2\nabla,\qquad u_j=K_j^{-1}f,\qquad
\Phi_j=C_{\rm TF}\int u_j^{5/3}\,d^3r,\qquad T_s=T_{\rm vW}+2\Phi_1-\Phi_2.$$

With $\delta=\sqrt{116/135}$, the poles are

$$\alpha_1=\frac43+\delta=2.260295716205076,\qquad
\alpha_2=\frac43+2\delta=3.1872580990768187,\qquad a_j=\frac4{\alpha_j}.$$

For a source $f=\rho+O(\varepsilon^4)$ and screening corrections that vanish to the same order about a UEG, the normalized response is unchanged from the bare construction:

$$\frac{\widehat K_s}{\pi^2/k_F}=3\eta^2+\frac{2}{(1+\alpha_1\eta^2)^2}-\frac{1}{(1+\alpha_2\eta^2)^2}
=1+\frac{\eta^2}{3}+\frac{8}{45}\eta^4+O(\eta^6).$$

SymPy verified the general identities

$$(1+c)\alpha_1-c\alpha_2=\frac43,\qquad
(1+c)\alpha_1^2-c\alpha_2^2=\frac{16}{9}-c(c+1)\delta^2,$$

so $c(c+1)\delta^2=232/135$ imposes exact UEG/GEA2/GEA4. The simple exact integer choice $c=1$ avoids the unbounded subtraction of the formal $c\to\infty$ Lindhard-$L^2$ optimum. The leading high-$q$ term is the exact vW term $3\eta^2$.

The v2 normalized response values, verbatim from its report, are:

| $\eta$ | candidate | exact Lindhard |
|---:|---:|---:|
| 0.10 | 1.0039864577697994 | 1.0033512219086351 |
| 0.25 | 1.0310314178994253 | 1.021555826739129 |
| 0.50 | 1.2639696202793924 | 1.0965157454762713 |
| 0.75 | 1.953145600319708 | 1.275870566881881 |
| 1.00 | 3.1351503938213305 | 2.0 |
| 1.25 | 4.759368754952864 | 3.955504763460159 |
| 1.50 | 6.790513657646746 | 6.071629383062064 |
| 2.00 | 12.015145821735997 | 11.361003741569327 |
| 2.50 | 18.75672250147562 | 18.126245322846202 |
| 3.00 | 27.003373522661317 | 26.383915780669252 |

## Generalized sources, scaling, and positivity

Define

$$q=\nabla\ln\rho,\qquad S=s^2=\frac{|q|^2}{4k_F^2},\qquad
\gamma=3\pi^2,\qquad \phi_A(S)=(1+\gamma S^2)^{-1/4}.$$

The exact UEG phase-space constant $\gamma$ is the only source scale. There is no density floor, particle-number gate, or empirical switch.

### v2: algebraic source

$$f=\rho\phi_A(S),\qquad
\ell_j^{-2}=a_j\left[k_F^2+\frac19|q|^2(1+S)\right].$$

Here $\phi_A=1+O(S^2)=1+O(s^4)$ and the added screening factor $|q|^2S$ is also fourth order in a UEG perturbation. At large $s$, $f\sim\gamma^{-1/4}\rho/s$. In an exponential tail this is a higher power of $\rho$, suppressing the positive Pauli energy relative to vW. The $S$-dependent screening makes $\ell_j$ local rather than allowing a slow screened field to outlive the density tail.

### v3: algebraic/sech source

$$\phi_B(S)=\phi_A(S)\operatorname{sech}(\gamma S^2),\qquad
f=\rho\phi_B(S),\qquad \ell_j^{-2}=a_jk_F^2\phi_B(S)^{-4}.$$

The additional sech factor suppresses high-gradient one-orbital regions more strongly while remaining $1+O(S^2)$ about the UEG. The $\phi^{-4}$ law has no independent screening constant and enforces a local large-$s$ limit.

For both candidates $f\ge0$ and the common screening factor preserves $\ell_2>\ell_1$. Thus $\Phi_1\ge\Phi_2$ and

$$T_P=2\Phi_1-\Phi_2=\Phi_1+(\Phi_1-\Phi_2)\ge0.$$

Under $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$, $q_\lambda=\lambda q$, $k_{F,\lambda}=\lambda k_F$, and $S$ is invariant. Therefore $\ell_{j,\lambda}=\lambda^{-1}\ell_j$, $u_{j,\lambda}(\mathbf r)=\lambda^3u_j(\lambda\mathbf r)$, and every energy scales as $\lambda^2$. In vacuum, $\ell_j^2=0$ and the finite-volume conductance vanishes, giving exact separated-bump additivity.

## Discrete adjoints and tail-stable vW treatment

For either source, define

$$w_j=K_j^{-1}\left(\frac53C_{\rm TF}u_j^{2/3}\right),\qquad
R_j=\ell_j^4\langle\nabla w_j,\nabla u_j\rangle,$$

using the standardized Helmholtz adjoint solves and `*_helmholtz_grad_dot`. Then

$$\delta\Phi_j=\int w_j\,\delta f_j+\int R_j\,\delta D_j,\qquad D_j=\ell_j^{-2}.$$

For v2, the log-coordinate variations are

$$\delta f=\left(\phi_A-\frac23S\phi_A'\right)\delta\rho
+\frac{\rho\phi_A'q}{2k_F^2}\cdot\nabla\delta\ln\rho,$$

$$\delta D_j=\frac23a_j(k_F^2-\beta q^2S)\,\delta\ln\rho
+2a_j\beta q(1+2S)\cdot\nabla\delta\ln\rho,\qquad\beta=\frac19.$$

Hence its exact pole adjoint is

$$v_j=w_j\left(\phi_A-\frac23S\phi_A'\right)
+\frac{2a_jR_j}{3\rho}(k_F^2-\beta q^2S)
+\frac1\rho G^*\!\left[q\left(\frac{w_j\rho\phi_A'}{2k_F^2}
+2a_j\beta R_j(1+2S)\right)\right].$$

For v3, replace the screening derivatives by

$$\delta D_j=D_j\left[\frac23+\frac83S\frac{\phi_B'}{\phi_B}\right]\delta\ln\rho
-\frac{2a_j\phi_B'q}{\phi_B^5}\cdot\nabla\delta\ln\rho.$$

The source and screening adjoints use `-grid3d_div` on periodic grids and `radial_grad_adjoint` on radial grids. Compact-support zero grids use the algebraically equivalent direct-$\rho$ chain. Positive radial and 3D grids never differentiate $\rho$ directly across the exponential tail.

For radial SCF stability, the standardized sqrt-vW energy is paired with the schema's log-stabilized `vw_potential_radial`; the pole channels retain their exact log adjoints. A smooth 300-point independent radial FD4 check at $\varepsilon=2\times10^{-4}$ gave relative errors `1.086550102750541e-11` (v2) and `1.1631696895274657e-11` (v3), both below $10^{-10}$. The periodic Gate-0 derivative errors are below $5\times10^{-12}$.

## Original v1 record

For completeness, v1 has `structural_sha256=0feb5c9a1f534c5b6d43c5e5c35b7b0a54723c59e06944c1c2e0a9c0bd8149c9`, `operator_import_check.status="OK"`, and `empirical_parameters=[]`. Gate 0 passed with scaling `8.432038117719875e-16`, size error `0.0`, derivative relative error `1.0096306902093683e-12`, and Lindhard errors `0.058423185899284004`, `0.09299825149983397`, `0.22252121026880123`, `0.032373686566595186` (all/low/crossover/high). Gate 1 failed with all train atoms at iteration 1500; static relative errors were He `0.491550908799319`, Be `0.43297048737499066`, Ne `0.26812340383336997`, blind mean static `0.22547489688487182`, and blind mean density `0.4065709918887991`. Its `min_T_P_over_systems` was `1.3609295128742405`. Diagnostic Gate 2 passed Al at `0.028800995944431782` with `vP_grad_L2=2.99184397206896`, failed H2 at `0.5362945095033097` with `vP_grad_L2=2577.318382336831`, and had blind summary `0.4711650804365613`; `min_T_P_over_systems=0.5882122280530371`. The original full derivation and shell failure are archived in `.ultramath/smy1gca7u/m1/m1_notes_v1.md` and `.ultramath/smy1gca7u/m1/shell_analysis.json`.

## Gate 0: verbatim machine results

| quantity | v2 | v3 |
|---|---:|---:|
| status | PASS | PASS |
| `structural_sha256` | `505eace56100b64abf4e7fc44bc0df159c111ebde2b1075eeb6412a5cb551a2b` | `c0acd67940374698596ef033efa8b160ad2c36c65b8661046a8636e39506e935` |
| operator import | OK | OK |
| custom stencil indicators | [] | [] |
| empirical parameters | [] | [] |
| scaling max relative error | 6.745776525615645e-16 | 9.495868346435945e-16 |
| 21-Bohr size absolute error | 0.0 | 0.0 |
| functional derivative relative error | 3.253842705354379e-12 | 4.258558761241107e-12 |
| UEG max energy relative error | 8.903176719850244e-16 | 8.903176719850244e-16 |
| UEG max potential relative error | 5.128229790633739e-16 | 5.128229790633739e-16 |
| UEG max abs TF excess | 1.7763568394002505e-15 | 1.7763568394002505e-15 |
| Lindhard relative $L^2$ | 0.05842275313283107 | 0.05842275306824809 |
| low-$q$ | 0.09299823993376415 | 0.09299823965397278 |
| crossover | 0.22252103465149767 | 0.22252103437982174 |
| high-$q$ | 0.0323729260976034 | 0.03237292607091121 |
| `min_Ks_over_TF` | 1.0039864577697994 | 1.0039864577688715 |
| adversarial sampled inf $v_P$ | -53.0053627158173 | -1153.8451403863414 |

Both `claims_vP_nonnegative` and `claims_vTF_excess_nonnegative` are `False`; the adversarial check therefore passes. Neither structural hash duplicates `tf_vw9`.

## Gate 1: train values and blind aggregates

### v2

Status `FAIL`. All three train SCF solutions converged and were energy-monotone. `min_T_P_over_systems = 0.5898939245208461`; the vW lower bound holds everywhere.

| atom | converged / iterations | static $T_s$ | static rel. err. | static $T_P$ | static $v_P$ TV | static min / max $v_P$ | SCF density $L^2$ | normalized density ratio |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| He | true / 657 | 3.3585375395327923 | 0.2130623587942012 | 0.5898939245208461 | 108.13493165556315 | -50.971391055637994 / 2.7186004580125314 | 0.28285197548119 | 0.6483689880787371 |
| Be | true / 377 | 16.682322215784403 | 0.16577876601024003 | 3.3173489209161513 | 1121.5701470034269 | -544.4147807784937 / 13.548317278649165 | 0.8849969638566657 | 0.9654863615125707 |
| Ne | true / 198 | 126.69356391155591 | 0.007637042827373882 | 37.20009951498692 | 6656.31459173209 | -3208.5666068181818 / 96.39944167994508 | 4.065623935616099 | 1.5291111808589566 |

Mean normalized train density error: `1.0476555101500882` (just above the required 1). Blind aggregate only: `aggregate_status=FAIL`, `scf_converged_all=false`, `mean_static_T_rel_error=0.04619954029922245`, `mean_scf_density_rel_L2=0.3307159795645487`, baseline `0.2304095577398117`, and `satisfies_vw_lower_bound=true`.

### v3

Status `FAIL`. `min_T_P_over_systems = 0.03697262059150486`; the vW lower bound holds everywhere.

| atom | converged / iterations | static $T_s$ | static rel. err. | static $T_P$ | static $v_P$ TV | static min / max $v_P$ | SCF density $L^2$ | normalized density ratio |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| He | true / 1203 | 2.805616235603451 | 0.013353999641723974 | 0.03697262059150486 | 983.4993485805331 | -460.57994337826784 / 10.25833408370087 | 0.1549461142906871 | 0.3551760780828134 |
| Be | true / 733 | 13.79912419253292 | 0.03570223826679159 | 0.43415089766466863 | 8601.043302341597 | -4153.619650773956 / 41.32255458509677 | 1.1777690316229423 | 1.2848856928146328 |
| Ne | false / 215 | 100.48133499149975 | 0.21295169498564478 | 10.987870594930754 | 48195.182515781264 | -22626.107746065303 / 314.58129518335033 | 7.903594663554575 | 2.972600309425094 |

Mean normalized train density error: `1.53755402677418`. Blind aggregate only: `aggregate_status=FAIL`, `scf_converged_all=false`, `mean_static_T_rel_error=0.25674969636371764`, `mean_scf_density_rel_L2=0.6803348317602542`, baseline `0.2304095577398117`, and `satisfies_vw_lower_bound=true`.

## Diagnostic Gate 2: train values and blind aggregates

Both reports have raw status `FAIL`, marked `FAIL (diagnostic_after_gate1_fail)`. Both satisfy the energy lower bound on all systems.

| candidate / system | status | $T_s$ | relative error | $T_P$ | `vP_grad_L2` | min / max $v_P$ |
|---|---|---:|---:|---:|---:|---:|
| v2 Al_fcc_4atom | PASS | 3.3209807702094687 | 0.06642669587985152 | 2.957740722050697 | 22589.757554192038 | -7156.646902705851 / 92.74319518672468 |
| v2 H2_box | FAIL | 1.4108446221167819 | 0.281591428915914 | 0.30782140818989845 | 1841.8459472370826 | -260.995943749426 / 196.1521746524408 |
| v3 Al_fcc_4atom | PASS | 3.248261209878664 | 0.08686916300317415 | 2.885021161719892 | 13610.32864430433 | -4291.148300555826 / 74.44709811314404 |
| v3 H2_box | FAIL | 1.2551709151500376 | 0.1401796211033648 | 0.15214770122315424 | 8337.167207087494 | -819.7763803570343 / 726.3299192064768 |

Blind aggregates only:

- v2: `aggregate_status=FAIL`, `summary_relative_error=0.2267835330671703`, `satisfies_vw_lower_bound=true`; `min_T_P_over_systems=0.30782140818989845`.
- v3: `aggregate_status=FAIL`, `summary_relative_error=0.21923844548829272`, `satisfies_vw_lower_bound=true`; `min_T_P_over_systems=0.15214770122315424`.

For reference, Al's baseline error is `0.10503871232400025`, so both revised candidates beat it. H2's baseline error is `0.021598168299027273`; neither revised candidate beats it.

## Converged Be/Ne shell analysis for v2

The analysis uses the actual 300-point Gate-1 SCF solutions and $n(r)=4\pi r^2\rho_{\rm SCF}(r)$. Peak prominence is $10^{-4}\max n$; the shoulder proxy is a sign change of $d^2n/dr^2$ on $0.03<r<3$ Bohr. Full radii and heights are in `m1_shell_analysis_v2.json`.

- **Be, converged in 377 iterations:** one maximum at $(r,n)=(0.3700666971094045,3.293931117112239)$; two shoulder inflections at 0.06083310752455481 and 0.6755538986694909. The train KS reference has two maxima at $(0.2695091138021733,3.922628434495)$ and $(2.0431027445635337,0.8005145666421817)$, with inflections 0.07157458774030895, 0.451337434873089, and 1.3625324586380423.
- **Ne, converged in 198 iterations:** one maximum at $(0.17785999020398008,11.789462458666122)$; six shoulder inflections at 0.03700133492807497, 0.3162961581685094, 0.324682039043612, 0.33329025267943674, 1.6020773626647828, and 1.732912073166183. The train KS reference has two maxima at $(0.10344448824745302,10.827748795677072)$ and $(0.6523037219126191,7.876086225059644)$, with inflections 0.16697075299372147, 0.4192872500118854, and 0.9781224044092437.

Thus the 36/21 spurious maxima of the rejected bare implementation are gone, but neither converged v2 profile develops the physical L-shell peak.

## Scientific assessment

The numerical review exposed two distinct issues: direct differentiation of exponential tails and slow screened-field leakage. Log-density chains, suppressed sources, and local large-$s$ screening address both, and v2 demonstrates genuine train-SCF convergence with a smooth bounded potential. The remaining failure is functional rather than a hidden tail bug. Algebraic suppression retains enough Ne Pauli energy but too much He/Be/H2 energy; stronger sech suppression fixes He and nearly fixes Be but removes too much Ne energy. A local $s$-dependent source alone does not supply the needed one-orbital/many-electron distinction. Further exponent tuning after seeing these results would be empirical fitting and was not performed.
