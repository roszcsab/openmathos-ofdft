# Round 7 Worker 1: smooth quadratic damped-pole Lindhard KEDFs

**Result:** four structures were evaluated through the required CLI, all passed Gate 0, none passed Gates 1 and 2, and none was run through Gate 3. The best synthesis base is `m1_damped3_algebraic.py`: all three train SCF calculations converged monotonically, its mean normalized train density error is **0.828407 < 1**, and $T_P\ge0$ on every evaluated Gate-1/2 system. It still fails static-energy ceilings, blind convergence/density targets, and both Gate-2 train systems. No Be/Ne K/L shell peak was produced.

## 1. Exact kernel and constants

For $f=\rho^{5/6}\phi(S)$ and a self-adjoint $R=(1-\nabla\!\cdot\ell^2\nabla)^{-1}$,

$$T_s=T_{\rm vW}+C_{\rm TF}\int f\,(C_1R+C_2R^2+C_3R^3)f\,d^3r.$$

With $D(x)=(1+\alpha x)^3$ and $x=\eta^2$, the rational symbol is

$$\widehat K(x)=\frac{1-(3\alpha-32/15)x+(3\alpha^2+32/225-3\alpha(32/15))x^2}{D(x)}.$$

The exact conditions $\widehat K(0)=1$, GEA2, GEA4, and $\widehat K(1)=-3/5$ reduce to

$$-\frac35\alpha^3-\frac{24}{5}\alpha^2+\frac85\alpha+\frac{88}{225}=0,$$

whose unique positive root is $\alpha=0.4761291249010595562464335500458466$. Then

$$C_1=-9.8143701566549149945,\quad C_2=18.1481630460052019925,\quad C_3=-7.3337928893502869980,$$

so $C_1+C_2+C_3=1$ and $\ell^{-2}=4k_F^2/\alpha$ in the UEG. Also $\widehat K(\infty)=0$, hence the high-$q$ Pauli response tends to $-1/4$. There are no huge distinct-pole residues and no high exponent cliffs. `derive_kernel.py` checks these identities with SymPy.

The quadratic response identity is

$$\widehat K_P/K_{\rm TF}=-\frac14+\frac54\widehat K,\qquad
\widehat K_s/K_{\rm TF}=3\eta^2-\frac14+\frac54\widehat K.$$

Global linear stability is exact, not just sampled. With $N$ the numerator above, $4(K_s/K_{\rm TF}-1)=M/D$ and $M=(12x-5)D+5N$. The constant term of $M$ vanishes; its coefficients are $4/3$, $4\alpha+32/45$, $\alpha^2(36-5\alpha)$, and $12\alpha^3$, all positive for the derived $\alpha$. Hence $K_s/K_{\rm TF}\ge1$ for every $\eta\ge0$.

The energy kernel is **signed**, as it must be to satisfy $\widehat K(1)=-3/5$: a positive-semidefinite constant-coefficient $K$ cannot have a negative Fourier symbol. Therefore linear stability does **not** prove global $T_P\ge0$. `claims_vP_nonnegative=False`; energy positivity is reported only where machine-verified. Candidate 4 explicitly shows that the bound can fail.

All candidates have `empirical_parameters=[]`. The source scale $3\pi^2$ is the exact UEG phase-space constant, $\beta=1/9$ is the vW coefficient, $5/6$ follows from UEG scaling, and all pole coefficients come from the equations above. The unit $S$-scale in candidate 4 is a dimensionless, non-fitted switch.

## 2. Exact nonlocal adjoint

Let $u_1=Rf$, $u_2=Ru_1$, $u_3=Ru_2$, $U=C_1u_1+C_2u_2+C_3u_3$, and $D=\ell^{-2}$. Then

$$\delta T_P=2C_{\rm TF}\int U\,\delta f+\int H\,\delta D,$$

$$H=C_{\rm TF}\ell^4\left[C_1G_{11}+2C_2G_{12}+C_3(2G_{13}+G_{22})\right],$$

where $G_{ij}$ is `radial_helmholtz_grad_dot(u_i,u_j)` or `grid3d_helmholtz_grad_dot(u_i,u_j)`. These are all the variations of the repeated resolvents. For $P=5/6$ and $q=\nabla\ln\rho$,

$$\delta f=f\left(P-\frac23S\frac{\phi'}{\phi}\right)\delta\ln\rho
+f\frac{\phi'}{\phi}\frac{q\cdot\nabla\delta\ln\rho}{2k_F^2}.$$

The implemented $D$ chain rules use `radial_grad_adjoint(...)/rho` and the corresponding periodic `-grid3d_div(...)/rho`, never `radial_grad(rho)/rho` on positive tails. Compact zero grids use the equivalent direct-$\rho$ chain and $\ell^2=0$ in vacuum.

For the final algebraic candidate, synthetic-only FD4 gives periodic total relative error $1.22976\times10^{-12}$ and radial Pauli relative error $4.06343\times10^{-12}$ (`adjoint_check.json`). Gate-0 machine FD4 errors are below $3.38\times10^{-12}$ for all four.

**Radial vW note:** an experiment using the exact discrete adjoint of the sqrt-vW energy caused severe atomic-reference potential spikes. The final algebraic candidate uses the inherited smooth `vw_potential_radial` for SCF, while its new nonlocal Pauli channels retain the exact adjoints above. The other three candidates remain documented failure diagnostics, not clean SCF bases.

## 3. Gate 0 machine results

| Candidate | Structural SHA-256 (12) | Scaling | Size error | FD4 | Lindhard $L^2$ / low / cross / high | min $K_s/K_{\rm TF}$ |
|---|---|---:|---:|---:|---|---:|
| bare | `d894526fd0b4` | $5.06\times10^{-16}$ | 0 | $3.38\times10^{-12}$ | .0810994 / .0156211 / .189798 / .0712339 | 1.003955 |
| algebraic | `f95e897ac511` | $5.06\times10^{-16}$ | 0 | $2.07\times10^{-12}$ | .0811002 / .0156211 / .189799 / .0712347 | 1.003955 |
| decoupled | `92a73d6d5682` | $3.37\times10^{-16}$ | $1.15\times10^{-14}$ | $1.54\times10^{-12}$ | .0811002 / .0156211 / .189799 / .0712347 | 1.003955 |
| sech/tail | `13dfad7adaee` | $5.06\times10^{-16}$ | 0 | $1.74\times10^{-13}$ | .0811002 / .0156211 / .189799 / .0712347 | 1.003955 |

Every operator import check is `OK`, every structural hash differs from prohibited `tf_vw9` hash `1f4dd8f2bc33...`, and UEG/TF and potential-decomposition checks pass. Machine details are in `machine_summary.json` and the four reports under `runs/round7/`.

## 4. Gate 1 machine diagnostics

### Best candidate: algebraic source

$$f=\rho^{5/6}(1+3\pi^2S^2)^{-1/4},\qquad
\ell^{-2}=\frac4\alpha\left[k_F^2+\frac19q^2(1+S)\right].$$

All train SCF runs converged with monotone energy; blind convergence failed. The complete Gate-1 lower-bound check passes with $\min T_P=0.291615$ Ha.

| Atom | Converged / iterations | Static error | Static $T_P$ (Ha) | Static $v_P$ TV | Static min/max $v_P$ | Density ratio |
|---|---|---:|---:|---:|---|---:|
| He | true / 721 | 10.5328% | .291615 | 207.096 | -4.518 / 98.521 | .440504 |
| Be | true / 414 | 5.32290% | 1.70676 | 1852.978 | -18.801 / 903.013 | .659197 |
| Ne | true / 230 | 10.7261% | 24.4813 | 9965.163 | -121.450 / 4818.571 | 1.385521 |

Mean normalized train density error is **0.828407**, strictly beating tf_vw9. Blind aggregate only: static error **0.141642**, density error **0.311536** versus baseline **0.230410**, convergence false, lower bound true. Thus Gate 1 fails despite the train-density and lower-bound successes.

### Other structures

- **Bare:** He/Be/Ne static errors 33.8426/29.5674/16.0231%, all train SCF at 1500 iterations, mean train density 6.23662, blind aggregate static/density .130650/1.64599, and a lower-bound violation on a nonconverged density. Static-reference $T_P$ itself is positive on all three.
- **Decoupled algebraic** ($\ell^{-2}=4k_F^2/\alpha$): Gate 1 stops with `LinAlgError`; no atomic metrics are claimed. This is a tail-conditioning failure, not a pass.
- **Sech/unit-tail:** He/Be/Ne static errors .809052/8.41944/31.4216%, all train SCF at 1500, mean train density 2.83310. It violates the lower bound ($\min T_P=-2.28264$ Ha), including He static $T_P=-0.0223996$ Ha. Its accurate He energy is therefore **not** an acceptable single-orbital result.

## 5. Diagnostic Gate 2 and smoothness

| Candidate | Al error / $T_P$ / grad-$v_P$ $L^2$ | H2 error / $T_P$ / grad-$v_P$ $L^2$ | Blind aggregate error | Lower bound |
|---|---|---|---|---|
| bare | **4.35477%** / 3.03913 / 29717.3 | 40.2227% / .440624 / 2496.56 | .348437 | pass |
| algebraic | 11.0446% / 2.80115 / 19231.5 | 15.2404% / .165604 / 2648.71 | .224461 | pass |
| decoupled | 12.9394% / 2.73375 / 24545.9 | **3.09257%** / .0318752 / 2832.34 | .263092 | pass |
| sech/tail | 19.0850% / 2.51513 / 1180.89 | 9.48416% / **-.106576** / 10280.5 | .569418 | **fail** |

The bare kernel beats the Al tf_vw9 baseline (10.5039%) but not H2. Decoupling physical screening from gradient clamping reduces H2 from 15.2404% to **3.09257%**, directly confirming Root Cause A, but remains above the 2.15982% baseline and has an unresolved radial tail solve. No candidate has acceptable smoothness on both train grids; large grad-$v_P$ values are reported rather than hidden.

## 6. Train-only Be/Ne shell analysis

Using the converged algebraic SCF densities and $n(r)=4\pi r^2\rho(r)$ (`m1_shell_analysis.json`):

- **Be:** one maximum at $(r,n)=(0.333290,3.63352)$, with inflections at .088912 and .684509 Bohr. KS reference: two maxima at .269509 (3.92263) and 2.04310 (.800515).
- **Ne:** one maximum at $(.156047,12.54475)$. KS reference: two maxima at .103444 (10.82775) and .652304 (7.87609). The additional candidate inflections do not constitute an L-shell maximum.

Thus exact UEG response plus the $\eta=1$ crossover does not create atomic shell peaks, consistent with the Round-6 diagnosis.

## 7. Stage-2 handoff

1. Reuse the damped-three-pole kernel and exact repeated-resolvent adjoint from the **algebraic** candidate; do not start from the other three SCF implementations.
2. Preserve its train-density and $T_P$ successes while adding a genuinely shell/iso-orbital channel. Local $s$ suppression alone again trades He/H2 against Ne/Al.
3. The decoupled-screening H2 improvement is worth synthesizing only with an exactly adjointed, early-enough tail clamp. The sech source oversuppresses and can make $T_P<0$; it is not a positivity-preserving fix.
4. Do not claim global $T_P\ge0$ from the signed Lindhard kernel. Recheck the energy lower bound and potential smoothness after every synthesis.

Worker Gate-3 usage: **0 slots**; `runs/round7/gate3_budget.json` has no entries. Verifier/reference files were not modified.
