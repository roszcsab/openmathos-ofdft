# Worker 4 report — screened $(\bar s,\tilde q)$ + two-pole bulk hybrids

## 0. Bottom line and scope

Four final zero-fit candidates were evaluated with Verifier v3.0, `--suite solids_v3`.
**All four pass Gate 0 with Lindhard relative $L^2=0.058423$ and pass Gate 1;
none passes Gate 2. Gate 3 was not run.** The best frozen result is
`w4_screened_ratio_mix`: train/blind mean static-$T$ errors **0.0102916 /
0.0249441**. The best SCF mechanism diagnostic is the curvature-regulated
`w4_relgap_udenom_mix`: Si converges monotonically in 38 iterations with
$D_0=4.02257\%$, but both Al systems and Al4 still fail, so there is no valid
train or blind Gate-2 aggregate and no Gate-3-eligible candidate.

All eight evaluated modules (four final and four explicitly withdrawn
prototypes) have `empirical_parameters=[]`, both nonnegativity claims set to
`False`, `operator_import_check.status="OK"`, distinct non-baseline structural
SHAs, and 40/40 reference-integrity checks. No blind npz/EOS file was opened;
blind entries below are aggregate scalars copied from official machine reports.
No custom stencil, quadrature, spline, Kohn–Sham solver, or DFTpy driver was
created. Every evaluation used

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round round8 --suite solids_v3
```

`runs/round8/<stem>_report.json` is the source of every Gate metric below.
`machine_summary.json` collects the same permitted fields, and
`contract_checks.json` records the contract verification.

## 1. Common analytical construction

Let $G=|\nabla\ln\rho|^2$, $k_F^2=(3\pi^2)^{2/3}\rho^{2/3}$, and
$S_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}$ with

$$\ell_j^{-2}=a_j(k_F^2+G/9),\qquad
\delta=\sqrt{116/135},\quad
\alpha_1=4/3+\delta,\quad \alpha_2=\alpha_1+\delta,\quad a_j=4/\alpha_j.$$

With $u_j=S_j\rho$ and $C_{\rm TF}=\frac{3}{10}(3\pi^2)^{2/3}$, the bulk Pauli
energy density is

$$e_A=2C_{\rm TF}u_1^{5/3}-C_{\rm TF}u_2^{5/3}.$$

Since $\ell_2>\ell_1$, the positive-resolvent ordering gives $u_1\ge u_2$ and
hence $e_A\ge0$. Its exact UEG response is

$$\frac{K_s}{K_{\rm TF}}=3\eta^2+\frac{2}{(1+\alpha_1\eta^2)^2}
-\frac{1}{(1+\alpha_2\eta^2)^2}
=1+\frac{\eta^2}{3}+\frac{8}{45}\eta^4+O(\eta^6),$$

so UEG, GEA2, and GEA4 are fixed analytically. The machine Lindhard error is
0.058423 and $\min K_s/K_{\rm TF}\simeq1.00399>0$ on every final candidate.

The total energy is evaluated as $T_{\rm vW}+\int[(1-\lambda)e_A+\lambda e_B]$.
The vW term is the actual discrete $\frac12|\nabla\sqrt\rho|^2$ energy with its
exact sqrt-channel adjoint. For the full-ratio hybrids,

$$U=u_1,\qquad Z=\frac{S_1(\tau_{\rm vW})}{S_1(\tau_{\rm TF})},\qquad
Q=1-\rho/U,\qquad \lambda=\frac{X}{1+X},\quad
X=\frac{27\pi^2}{25}Z^2e^{2Q}.$$

Here $Z,Q=O(\varepsilon^2)$ about a UEG, while $e_A,e_B$ have the same UEG value
and first variation. Thus $\lambda=O(\varepsilon^4)$ cannot change quadratic
Lindhard response. The coefficient $(27\pi^2/25)=3\pi^2(3/5)^2$ is the exact
reduced-gradient conversion, not a fit.

For the cheaper five-solve hybrids,

$$Z=\frac{\tau_{\rm vW}}{C_{\rm TF}U^{5/3}},\qquad Q=1-\rho/U,$$
$$X=\frac{27\pi^2}{25}Z^2e^{-Q}+\frac{3\pi^2Q^4}{1+e^Q}.$$

The $Q^4/(1+e^Q)$ term is $O(\varepsilon^4)$ but remains active on spectral
Nyquist modes, where $\nabla\sqrt\rho=0$ and a purely gradient-based gate turns
off. Log-sum-exp evaluation avoids overflow. Only $U$ and one adjoint solve are
needed for these indicators.

**Adjoint construction.** Output weights are placed *inside* every Helmholtz
adjoint source and gradient flux. For example, the pole adjoint source is
$(1-\lambda)(5C_{\rm TF}/3)u_j^{2/3}$, not $(1-\lambda)$ times an unweighted
potential. Independent synthetic periodic checks preceded every CLI run; the
official Gate-0 FD4 values are listed below. This fixed an early rejected
weighted-adjoint error before any machine candidate evaluation.

## 2. High-gradient channels and final structures

### 2.1 `w4_screened_ratio_mix`

Uses the full $S_1(\tau_{\rm vW})/S_1(\tau_{\rm TF})$ ratio and

$$F_{\rm sech}(z)=\operatorname{sech}(4\sqrt z/3),\qquad z=\tau_{\rm vW}/\tau_{\rm TF}.$$

Since $-8/9\le F_z\le0$, the explicit vW coefficient satisfies
$1+F_z\ge1/9$ and the channel has exact GEA2. This is the best blind-static
candidate. Its nine resolvent solves per evaluation caused all Gate-2 systems
to hit the 60 s cap.

### 2.2 `w4_rational_ratio_mix`

Uses the same full ratio but replaces the high-gradient channel by

$$F_{\rm rat}(z)=(1+16z/9)^{-1/2},\qquad
F_z=-(8/9)(1+16z/9)^{-3/2},$$

which has exact GEA2, the same $1/9$ vW floor, and a stronger positive TF
remainder. It improves train smoothness and static errors, but also timed out
on every Gate-2 system.

### 2.3 `w4_curv4_udenom_mix`

Uses the five-solve $U^{5/3}$ screened denominator, the Nyquist-active $Q^4$
term, and $F_{\rm rat}$. Si improves from catastrophic collapse to monotone
convergence in 35 iterations, and Al_fcc converges, but metallic minima remain
wrong and Al4 times out.

### 2.4 `w4_relgap_udenom_mix`

Uses the same screened indicators but the response-derived regulator

$$F_{\rm rel}(S)=\operatorname{sech}(a\sqrt S)(1+3\pi^2S^2)^{-1/8},
\quad S=3z/5,\quad a=\sqrt{(3-B)/0.9}.$$

The exact pointwise-relative Lindhard $L^2$ minimization independently gives

$$B=\frac{\sum_iF_ix_i(1-F_i)}{\sum_iF_i^2x_i^2}
=1.6885144143956476,\qquad a=1.207147963684261,$$

where $x_i=\eta_i^2$. An independent scan gives
$\min(0.5+0.3F_S)=0.1542528217>0$. Si again converges, but the metallic and
cluster failures remain.

## 3. Final-candidate contract and Gate 0

| candidate | structural SHA-256 | scaling | size error | FD4 relative | Lindhard $L^2$ | Gate 0 / Gate 1 / Gate 2 |
|---|---|---:|---:|---:|---:|---|
| `w4_screened_ratio_mix` | `aeb506c98bd85b56ee1a425666a2914418ac44509d4e207c330514837e182c6f` | 5.06e-16 | 0 | 1.247e-12 | 0.0584231859 | PASS / PASS / FAIL |
| `w4_rational_ratio_mix` | `de5ed51895f618d4c99024e24d262726c47ecb2c0d704f9545f832c6404d3001` | 5.06e-16 | 0 | 3.013e-14 | 0.0584231859 | PASS / PASS / FAIL |
| `w4_curv4_udenom_mix` | `03f8f615d5c1cf8bef5e60a4bcb41f800967b93448e9d19150085f58892d6815` | 5.06e-16 | 0 | 9.882e-13 | 0.0584231859 | PASS / PASS / FAIL |
| `w4_relgap_udenom_mix` | `b0ccf18fbc9deca2f8cc617c1a21e7ef4232744122ad7472be03d02d8bedd15a` | 5.06e-16 | 0 | 3.481e-13 | 0.0584231859 | PASS / PASS / FAIL |

All seven Gate-0 checks pass, including Schema-2.0 decomposition, exact 3D
UEG/TF, positive response, adversarial logging, and operator compliance.
Reports: `runs/round8/w4_screened_ratio_mix_report.json`,
`runs/round8/w4_rational_ratio_mix_report.json`,
`runs/round8/w4_curv4_udenom_mix_report.json`, and
`runs/round8/w4_relgap_udenom_mix_report.json`.

## 4. Gate 1 machine results

Train per-system values are static-$T$ relative error / exact local Euler
residual $L^2$ / `vP_grad_L2`.

| candidate | Al_fcc | Al_bcc | Si_diamond | Al4 cluster | train mean $T$ / Euler |
|---|---|---|---|---|---|
| screened_ratio | 0.003590 / 1.46153 / 6.39545 | 0.000111 / 0.999608 / 4.82804 | 0.020151 / 4.35663 / 15.7827 | 0.017315 / 2.94764 / 7.69529 | **0.0102916 / 2.44135** |
| rational_ratio | 0.001352 / 1.14731 / 4.78366 | 0.002348 / 0.764041 / 3.40430 | 0.003595 / 4.46349 / 11.3689 | 0.039945 / 2.85283 / 5.85727 | **0.0118102 / 2.30692** |
| curv4_udenom | 0.001574 / 2.96823 / 20.6179 | 0.003483 / 2.20584 / 17.3319 | 0.026665 / 8.36734 / 47.0653 | 0.059170 / 4.17402 / 23.8093 | **0.0227229 / 4.42886** |
| relgap_udenom | 0.001941 / 3.56796 / 25.5293 | 0.003216 / 2.75124 / 22.8339 | 0.016513 / 10.1397 / 61.3607 | 0.037772 / 5.27173 / 33.9327 | **0.0148606 / 5.43265** |

Every train and blind system has finite potentials and satisfies
$T_s\ge T_{\rm vW}$. Minimum $T_P$ over all systems is respectively
0.206606, 0.206645, 0.204777, and 0.204659 Ha.

Blind **aggregate-only** results:

| candidate | mean static-$T$ rel. error | mean Euler $L^2$ | finite / vW bound | Gate 1 |
|---|---:|---:|---|---|
| screened_ratio | **0.0249441** | 9.69598 | yes / yes | PASS |
| rational_ratio | **0.0306859** | 8.46942 | yes / yes | PASS |
| curv4_udenom | **0.0467613** | 19.4957 | yes / yes | PASS |
| relgap_udenom | **0.0397391** | 22.8684 | yes / yes | PASS |

All four strictly beat tf_vw9's train/blind static bars and both LKT aggregate
means (train 0.0643220 and blind 0.0661517) by wide margins.

## 5. Gate 2 machine results and SCF diagnosis

### 5.1 Full-ratio candidates

`w4_screened_ratio_mix` and `w4_rational_ratio_mix` each report
`gate_timeout` for **all four train systems and all blind systems**. No
iterations, $D_0$, $\Delta E$, or monotonicity result is available, and no such
numbers are inferred here. Their blind aggregate entries have
`all_converged=False`, `all_monotone=False`, and null means. Their excellent
frozen statics therefore cannot be used as evidence of SCF suitability.

### 5.2 Curvature-regulated candidates

| candidate | system | status | iterations | monotone | $D_0$ (%) | signed $\Delta E$ (meV/atom) |
|---|---|---:|---:|---|---:|---:|
| curv4 | Al_fcc | PASS | 197 | yes | 12.9110 | -2035.31 |
| curv4 | Al_bcc | FAIL flag 2 | 199 | yes | 12.5351 | -1964.55 |
| curv4 | Si_diamond | PASS | 35 | yes | **4.11846** | **-183.324** |
| curv4 | Al4 | FAIL timeout | — | — | — | — |
| relgap | Al_fcc | PASS | 195 | yes | 12.8827 | -2071.18 |
| relgap | Al_bcc | FAIL flag 2 | 199 | yes | 12.6216 | -1992.03 |
| relgap | Si_diamond | PASS | 38 | yes | **4.02257** | **-802.945** |
| relgap | Al4 | FAIL timeout | — | — | — | — |

Both have blind aggregate `all_converged=False`, `all_monotone=False`, and null
$D_0$/energy means. No valid train means are computed from the incomplete set.
The completed energies are also far above the required error bars. The useful
positive result is narrower: the $Q^4$ channel prevents the former Si collapse,
but it does not repair Al metallic minima or the cluster cap.

## 6. Explicitly withdrawn prototypes

These files are archived in `round8_solids_v3/worker4_screened/withdrawn/` and
are **not final candidates**:

1. **`w4_screened_twopole`** — source-gated two-pole kernel. Gate 0/1 PASS;
   train/blind static 0.0645729/0.0525291. Gate 2 fails: Al_fcc 54.5735% at 65
   iterations, Al_bcc 10.3302% at 59, Si 5.87898% at 48, Al4 timeout. The source
   gate over-suppresses Si/cluster and slows SCF. Report:
   `runs/round8/w4_screened_twopole_report.json`.
2. **`w4_bulk_ablation`** — ungated diagnostic only, not a screened hybrid.
   Gate 0/1 PASS; train/blind static 0.0594086/0.0530713. Al_bcc is good
   (2.78484%, 34 iterations), but Al_fcc and Si collapse to 87.1705% and
   86.1076%; Al4 times out. Report:
   `runs/round8/w4_bulk_ablation_report.json`.
3. **`w4_qscreen_mix`** — raw reduced-gradient ratio plus curvature. Gate 0/1
   PASS; train/blind static 0.0249472/0.0277215. All periodic train systems
   fail at 199 iterations with 60.4578–86.2003% density errors; Al4 times out.
   Report: `runs/round8/w4_qscreen_mix_report.json`.
4. **`w4_sqrtgate_udenom_mix`** — third-order $\sqrt X$ activation. Gate 0/1
   PASS; train/blind static 0.0278117/0.0425822. Si converges in 30 iterations
   at 4.26772%, but Al_fcc/bcc fail at 199 iterations with 13.0780%/13.2726%
   and Al4 times out. Stronger activation did not fix the metallic minima.
   Report: `runs/round8/w4_sqrtgate_udenom_mix_report.json`.

No withdrawn module is presented as a success or as a new zero-fit final
structure. Their Gate-0 Lindhard errors are nevertheless all approximately
0.058423, so the failures are not attributed to response inaccuracy.

## 7. Conclusions for Stage 2

- Exact discrete adjoints, positive integrated Pauli energy, exact UEG/GEA
  response, and excellent frozen statics are not sufficient for DFTpy SCF.
- The ungated two-pole kernel has very smooth frozen Al potentials but wrong
  metallic/grid-scale minima. Masking adjoint outputs after the fact would be
  inconsistent; weights must be inside every resolvent.
- A purely $Z^2$ gate is blind when the spectral gradient vanishes at Nyquist.
  The $Q^4$ curvature channel repairs Si convergence but not Al or Al4.
- The full-ratio hybrid is the strongest static mechanism. It needs a genuine
  reduction in resolvent cost and a stable metallic backbone before any EOS
  work. The two full-ratio Gate-2 timeout records are not convergence claims.
- Worker 4 has no candidate eligible for coordinator Gate 3. Any synthesis
  should first demonstrate complete monotone Gate-2 convergence on metals and
  clusters while preserving the static gains; no EOS route is claimed here.

## 8. Artifacts and reproduction

Final modules are in `round8_solids_v3/candidates/`:

- `w4_screened_ratio_mix.py`
- `w4_rational_ratio_mix.py`
- `w4_curv4_udenom_mix.py`
- `w4_relgap_udenom_mix.py`

Worker scripts and diagnostics are in `round8_solids_v3/worker4_screened/`:

- `build_summary.py` and `machine_summary.json` (permitted metrics only)
- `check_contracts.py` and `contract_checks.json`
- `withdrawn/` (four diagnostic prototypes)
- this `REPORT_W4.md`

The contract checker reports `all_modules_pass=true`,
`unique_structural_shas=true`, and reproduces the relative-L2 constant to
$2.22\times10^{-16}$. Gate 3 was never invoked and its budget was not consumed.
