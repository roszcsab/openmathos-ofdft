# Worker 3 — real-space self-adjoint JGM candidates

## Final outcome

Three zero-fit candidates are submitted. All return Schema 2.0 `(T_s,v_s,v_P,v_TF_excess)`, use `verifier.operators` and schema vW potentials, set `empirical_parameters=[]` and `claims_vP_nonnegative=False`, have `operator_import_check=OK`, and pass Gate 0. None passes Gate 1 or generates physical Be/Ne K/L shells. `worker3_jgm_odds8` alone passes the two Gate 2 train systems. No candidate qualifies for Gate 3, and no `--allow-gate3` run was made.

Train-guided larger-odds and local-floor drafts were **withdrawn**, not submitted. Their constants were not defensibly independent of benchmark outcomes; the floor also left a nonzero exact one-orbital residual. Analytic hydrogenic-1s and Gaussian-1s constraints gave only the degenerate pure-vW root for the remaining odds parameters, so those drafts could not be certified as zero-fit.

## Constructions

Define $S=s^2=|\nabla\ln\rho|^2/(4k_F^2)$, $\gamma=3\pi^2$, and the self-adjoint reduced-Laplacian screen
$$z=L_g^{-1}\rho,\qquad \ell_g^{-2}=4k_F^2+|\nabla\ln\rho|^2,\qquad q=1-\rho/z.$$
The coefficient $4$ makes $q$ the standard reduced Laplacian in a slowly varying gas. The two-pole Lindhard kernel is driven through a source $\rho h(S,q)$ with
$$D=S^2e^{-q}+\frac{q^4}{1+e^q}.$$
The three final choices are:

- **q4:** $h=(1+\gamma D)^{-1/4}$.
- **exp:** $h=e^{-\gamma D}$.
- **odds8:** form $h_0=e^{-\gamma D}$, then $\bar w=L_w^{-1}(1-h_0)$ with $\ell_w^{-2}=(k_F^2+|\nabla\ln\rho|^2)/9$ and vacuum $w=1$. With $x=1-\bar w$, the source factor is
  $$h=H_8(x)=\frac{8^2x^2}{1+(8^2-1)x^2},\qquad M(q)=1.$$
  The coefficient $8$ is the inverse exact vW gradient coefficient $1/8$, fixed before benchmark inspection.

In every case $h=1+O(\varepsilon^4)$ about a UEG, so the exact two-pole UEG/GEA2/GEA4 response is unchanged. The base energy is $T_{\rm vW}+2\Phi_1-\Phi_2$, $\Phi_j=C_{\rm TF}\int u_j^{5/3}$, with the exact Round-6 pole constants. Vacuum has $\ell^2=0$ and, for the odds screen, $w=1$, preserving exact separated-support additivity. A potential-only smooth $10^{-18}\rho_{\max}$ tail guard removes Helmholtz roundoff without changing the energies.

## Gate 0 identities

| candidate | structural SHA-256 | scaling error | size error | FD4 | Lindhard $L^2$ |
|---|---|---:|---:|---:|---:|
| `worker3_jgm_q4` | `0cde459b98c7439784d5e906735f59044ec575cf61afafbe12854d327091d43d` | 0 | 0 | $1.8363\times10^{-12}$ | 0.05842275 |
| `worker3_jgm_exp` | `aa996e11520f5e7384fc2cc5b7712175634a2aea27f3f47981c6e56f1eb9d2b4` | $1.012\times10^{-15}$ | 0 | $2.8791\times10^{-12}$ | 0.05842140 |
| `worker3_jgm_odds8` | `069cd17623e1b7937076368c1c40ef037fd4a8e1164895423b4cbac4c4b5cbb0` | $3.373\times10^{-16}$ | 0 | $4.1757\times10^{-12}$ | 0.05842310 |

All have $\min K_s/K_{\rm TF}>1.00398$, exact UEG/TF, no prohibited structural SHA, and positive reported $T_P$. Independent synthetic checks in `adjoint_check.json` give:

| candidate | periodic 3D FD4 error | log-radial FD4 error |
|---|---:|---:|
| q4 | $8.744\times10^{-12}$ | $1.612\times10^{-11}$ |
| exp | $9.473\times10^{-12}$ | $6.757\times10^{-12}$ |
| odds8 | $3.566\times10^{-11}$ | $3.170\times10^{-11}$ |

## Machine Gate 1–2 results

Blind entries are aggregate summaries only.

| candidate | all-atom SCF | train static | blind static | train density ratio | blind density $L^2$ | Al error | H2 error | blind grid error |
|---|---|---|---|---:|---:|---:|---:|---:|
| `q4` | fail | fail | 6.5677% fail | **1.53690** | **0.81297** | 7.1920% | 26.1666% | **20.5762%** fail |
| `exp` | fail | fail | 34.1667% fail | 2.87581 | 1.82161 | 13.4347% | 2.5049% | 43.2502% fail |
| `odds8` | fail | fail | 18.6649% fail | 3.06836 | 1.82270 | **3.3079% pass** | **0.4074% pass** | 50.8598% fail |

Train frozen relative errors:

- `q4`: He $19.0829\%$, Be $14.2833\%$, Ne $2.8094\%$; radial $v_P$ TV $14.382$, $111.296$, $773.076$.
- `exp`: He $0.002526\%$, Be $6.5353\%$, Ne $27.9083\%$; radial $v_P$ TV $0.594$, $8.950$, $159.384$.
- `odds8`: He $5.291\times10^{-6}\%$, Be $6.4005\%$, Ne $22.0255\%$; radial $v_P$ TV $0.410$, $67.536$, $1686.04$.

`odds8` has Gate 2 `min_T_P=0.00231538`, Al `vP_grad_L2=3458.29`, and H2 `vP_grad_L2=422.979`. Its machine Gate 2 status is `PASS (diagnostic_after_gate1_fail)`, but the blind grid aggregate and overall status fail. The strongest valid static-one-orbital result is `exp` on He; the strongest valid train-grid result is `odds8`; neither rescues multi-shell atoms or SCF densities.

Machine reports: `runs/round7/worker3_jgm_{q4,exp,odds8}_report.json`.

## Train-only shell analysis

`worker3_jgm/shell_analysis.json` uses the same radial SCF solver and only train Be/Ne data. Reference peaks of $4\pi r^2\rho$ are Be $(0.2695,3.9226)$ and $(2.0431,0.8005)$, and Ne $(0.1034,10.8277)$ and $(0.6523,7.8761)$.

- `q4` does not converge within 1500 iterations and produces many radial ripples rather than a physical K/L pair.
- `odds8` is over-contracted: Be has a core near $0.3002$ (height $6.077$) and a tiny outer maximum near $2.0275$ (height $0.0401$); Ne has a dominant core near $0.1140$ (height $26.348$) and only small outer maxima. These are not the reference K/L peaks.

## Stage 2 implications

1. The self-adjoint $q$ channel and exact log-density adjoints are numerically sound: all three pass scaling, size consistency, and FD checks.
2. Algebraic $q^4$ suppression is too weak on He/H2; exponential suppression fixes He but badly over-suppresses Ne and blind atoms. This is a direct measurement of the unresolved one-orbital/multi-shell ambiguity.
3. The inverse-vW odds screen improves H2 and Al but still over-suppresses multi-shell response and contracts SCF densities. A synthesis needs an independently derived multi-shell/gapped-response equation, not further odds tuning.
4. No physical shell mechanism was found and no Gate 3 slot is justified.
