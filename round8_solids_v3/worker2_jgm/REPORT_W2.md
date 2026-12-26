# Worker 2 (m2) — parameter-free gapped-response / real-space JGM track

## 0. Scope and bottom line

Stage 1 used Verifier v3.0, Schema 2.0, and only

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round round8 --suite solids_v3
```

No `--allow-gate3` run was made. Verifier, controls, manifests, and reference data were not modified. No Kohn–Sham/orbital solver or custom DFTpy driver was created or run. Every evaluated module has `empirical_parameters=[]`, `claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, and `operator_import_check="OK"`. Blind results below are aggregate scalars only. `machine_summary.json` is an extraction of the machine reports, not an independent benchmark.

**No strict Gate-2 success was achieved.** The lead `w2_jgm_relgap8` passes Gates 0 and 1, converges monotonically on every train and blind system, passes both train Gate-2 accuracy bars and the blind energy bar, but misses the blind mean density threshold by **0.003344382 percentage points**. This is a nearest miss, not a pass. The multi-pole candidates achieve much better Lindhard response but are not SCF-safe.

Four structurally distinct final candidates are retained. Five other evaluated prototypes are explicitly withdrawn in §6.

## 1. Response theory and what was / was not constructed

The Levine–Louie jellium-with-gap response satisfies, with $\Delta=2E_g/k_F^2$ and $\eta=q/(2k_F)$,

$$F_{\rm GAP}\sim \frac{3\Delta^2}{16\eta^2}+\frac95\quad(\eta\to0),\qquad
F_{\rm GAP}=3\eta^2-\frac35+\frac{3\Delta^2}{16\eta^2}+O(\eta^{-4})\quad(\eta\to\infty),$$

and reduces to the exact Lindhard function at $\Delta=0$ (primary equations: [arXiv:1705.06034](https://arxiv.org/html/1705.06034v1), [arXiv:1802.02126](https://arxiv.org/html/1802.02126v2)). The low-$q$ term is an unscreened $q^{-2}$ response. A finite set of mass-screened Helmholtz resolvents cannot reproduce that singularity exactly; an honest finite-pole construction is necessarily a screened approximation. I therefore do **not** claim an exact real-space representation of $F_{\rm GAP}$.

For the local gap coordinate I used the scale-invariant quantities

$$S=s^2=\frac{|\nabla\log\rho|^2}{4k_F^2},\qquad
Q=1-\frac{\rho}{z},\quad z=L_g^{-1}\rho,\quad
\ell_g^{-2}=4k_F^2+|\nabla\log\rho|^2,$$

$$D=S^2e^{-Q}+\frac{Q^4}{1+e^Q},\qquad \gamma=3\pi^2.$$

$Q$ is the Helmholtz reduced-Laplacian channel, not a sharp switch. The pole vacuum screen and gap activation were treated separately. In exact vacuum, screening lengths are zero and separated compact supports decouple. These ingredients preserve coordinate scaling, and all variations use the exact discrete log-chain and Helmholtz-face adjoints.

## 2. Final candidate summary and structural identities

All statuses and numbers in this table come from the cited CLI reports.

| candidate | Gate 0 / Lindhard rel. $L^2$ | Gate 1 train / blind mean static error | Gate 2 outcome |
|---|---:|---:|---|
| `w2_jgm_relgap8` | PASS / 0.3659801989 | PASS / 0.0468782591 / 0.0482193556 | **nearest miss**: blind $D_0$ only |
| `w2_jgm_vw8` | PASS / 0.05842296792380663 | PASS / 0.0230291540 / 0.0254482566 | FAIL: SCF/not-converged |
| `w2_jgm_l2curv` | PASS / 0.0849614466 | PASS / 0.0443264565 / 0.0471133184 | FAIL: periodic collapse, cluster timeout |
| `w2_gapless_base` | PASS / 0.0584231859 | PASS / 0.0497712797 / 0.0390928688 | FAIL: metallic local minimum, timeouts |

| candidate | structural SHA-256 | machine report |
|---|---|---|
| `w2_jgm_relgap8` | `a1a1030dabbde470913991b0d0e189d6be26cf422fb7744005e436d06ed7f051` | `runs/round8/w2_jgm_relgap8_report.json` |
| `w2_jgm_vw8` | `6875df5c8121e0a2ee73546bec175e35511fb70336cb5b571149d066133af4dd` | `runs/round8/w2_jgm_vw8_report.json` |
| `w2_jgm_l2curv` | `efb18eb4544c2ade3628977efff0bafec4b49b5c9a0f0fa3613908f074b0b307` | `runs/round8/w2_jgm_l2curv_report.json` |
| `w2_gapless_base` | `3d39c2d7be9974e38ff4f74e03a923a8ddac241a9b5b2b2bacacff885bcaa633` | `runs/round8/w2_gapless_base_report.json` |

None duplicates a prohibited baseline SHA. The four final Gate-0 FD4 relative errors are respectively $2.04\times10^{-13}$, $1.51\times10^{-12}$, $8.75\times10^{-13}$, and $6.94\times10^{-12}$. Scaling errors are $5.06\times10^{-16}$, $4.75\times10^{-16}$, $6.74\times10^{-16}$, and $3.37\times10^{-16}$; all 21-Bohr size-consistency errors are below $10^{-13}$.

## 3. Analytical constructions

### 3.1 `w2_jgm_relgap8` — stable relative-L2 semilocal control

The energy is

$$T_s=T_{\rm vW}+\int \tau_{\rm TF}\,F(S)\,d^3r,\qquad
F(S)=\operatorname{sech}(a\sqrt S)(1+\gamma S^2)^{-1/8}.$$

The inverse-vW exponent $1/8$ supplies smooth large-gap suppression without a cliff. For any expansion $F=1+c_1S+O(S^2)$, the quadratic response is $K_s/K_{\rm TF}=1+B\eta^2$ with $B=3+1.8c_1$. Thus $B=3-0.9a^2$. Minimizing the **pointwise-relative** exact-Lindhard $L^2$ error gives the analytic, zero-fit constant

$$B=\frac{\sum_i x_i(F_i-1)/F_i^2}{\sum_i x_i^2/F_i^2}
=1.6885144143956479,\qquad
a=\sqrt{\frac{3-B}{0.9}}=1.207147963684261,$$

where $x_i=\eta_i^2$ and $F_i=F_{\rm Lind}(\eta_i)$. The resulting machine response is 0.365980, below both baseline values but above the campaign's preferred 0.15 target.

An independent analytical scan of the $\sqrt\rho$ gradient coefficient, not a benchmark fit, gives

$$C_\psi=\frac12+\frac{3}{10}\frac{\partial F}{\partial S}\ge 0.1542527>0,$$

so the control avoids the anti-diffusive floor seen in rejected variants. No global Pauli-potential positivity is claimed; the machine verifies $T_s\ge T_{\rm vW}$ on every evaluated system, with minimum $T_P=0.2048764835$ Ha.

### 3.2 `w2_jgm_vw8` — two-pole Fermi-floor JGM source

Let $\delta=\sqrt{116/135}$, $\alpha_1=4/3+\delta$, $\alpha_2=\alpha_1+\delta$, and $a_j=4/\alpha_j$. Then

$$T_s=T_{\rm vW}+2\Phi_1-\Phi_2,\qquad
\Phi_j=C_{\rm TF}\int u_j^{5/3}\,d^3r,\qquad
u_j=L_j^{-1}(\rho h),$$

$$h=(1+\gamma D)^{-1/8},\qquad
D_j=a_j\left(k_F^2+\frac{|\nabla\log\rho|^2}{9(1+S)}\right).$$

The exact gapless response is

$$\frac{K_s}{K_{\rm TF}}=3\eta^2+
\frac{2}{(1+\alpha_1\eta^2)^2}-\frac{1}{(1+\alpha_2\eta^2)^2},$$

which enforces exact UEG, GEA2, GEA4 and the high-$q$ vW leading term. The source begins at $1+O(\varepsilon^4)$ about a UEG, preserving that response. Crucially,

$$\frac{|\nabla\log\rho|^2}{1+S}\longrightarrow4k_F^2\quad(S\to\infty),$$

so steep valence regions retain a Fermi-scale pole rather than collapsing to local TF. The separate $L_g$ screen handles vacuum.

### 3.3 `w2_jgm_l2curv` — exact global-L2 sech plus curvature gap

This uses

$$F=\operatorname{sech}(a\sqrt S)(1+\gamma D)^{-1/4},$$

with $D$ from §1. The curvature contribution is higher order about a UEG. Minimizing the verifier's global norm $\|1+B\eta^2-F_{\rm Lind}\|_2/\|F_{\rm Lind}\|_2$ analytically gives

$$B=\frac{\sum_i x_i(F_i-1)}{\sum_i x_i^2}
=2.719213328117252,\qquad a=0.5585563453948323.$$

The predicted and machine-measured global error agree: 0.0849614. The large gradient barrier of the preceding control is absent here, and SCF collapses; this candidate is retained only as a response/mechanism diagnostic.

### 3.4 `w2_gapless_base` — $\Delta=0$ mechanism control

This is §3.2 with $h=1$. It isolates the underlying two-pole pole from the local gap source. It has exceptionally smooth frozen potentials but a catastrophic self-consistent metallic minimum, proving that smooth frozen $v_P$ alone is not evidence of SCF stability.

## 4. Gate 1 machine results

### 4.1 Static train errors, Euler residuals and potential smoothness

Percentages below are $100\,T_{\rm rel}$.

| candidate | system | static $T$ error (%) | Euler residual $L^2$ | $vP\_grad\_L2$ |
|---|---|---:|---:|---:|
| `relgap8` | Al_fcc | 1.120285 | 2.148904 | 14.0131 |
| | Al_bcc | 0.958845 | 1.473257 | 9.85839 |
| | Si_diamond | 5.704731 | 7.635819 | 23.6853 |
| | Al4_cluster_box | 10.967443 | 4.047314 | 15.6310 |
| `vw8` | Al_fcc | 1.223395 | 2.841416 | 21.9742 |
| | Al_bcc | 0.981400 | 1.662939 | 12.6288 |
| | Si_diamond | 2.816917 | 4.975643 | 27.0660 |
| | Al4_cluster_box | 4.189950 | 12.720706 | 107.0818 |
| `l2curv` | Al_fcc | 0.116166 | 2.826463 | 20.6675 |
| | Al_bcc | 0.285921 | 1.975240 | 15.4854 |
| | Si_diamond | 6.199535 | 8.320656 | 29.0412 |
| | Al4_cluster_box | 11.128960 | 4.849210 | 24.9749 |
| `gapless_base` | Al_fcc | 1.709428 | 1.102779 | **0.341279** |
| | Al_bcc | 1.967952 | 0.772993 | **0.238488** |
| | Si_diamond | 9.940100 | 5.422663 | **3.34744** |
| | Al4_cluster_box | 6.291031 | 1.867755 | **2.50713** |

Train mean Euler residuals are 3.826323, 5.550176, 4.492892, and 2.291548 in the same order. Blind aggregate mean static errors and Euler residuals are:

- `relgap8`: 0.0482193556 and 7.495296;
- `vw8`: 0.0254482566 and 274.3482500333273;
- `l2curv`: 0.0471133184 and 10.945201;
- `gapless_base`: 0.0390928688 and 31.935419.

Every final candidate passes Gate 1 and satisfies the physical lower bound on all evaluated systems. Their minimum $T_P$ values are 0.204876, 0.205297, 0.205412, and 0.207105 Ha.

## 5. Gate 2 machine results and diagnosis

### 5.1 Lead `w2_jgm_relgap8`: strict nearest miss

| train system | status | $D_0$ (%) | $|\Delta E|$ (meV/atom) | iterations | monotone |
|---|---|---:|---:|---:|---|
| Al_fcc | PASS | 2.384103 | 308.519 | 27 | yes |
| Al_bcc | PASS | 2.203498 | 276.971 | 34 | yes |
| Si_diamond | PASS | 6.220494 | 950.498 | 28 | yes |
| Al4_cluster_box | PASS | 6.188317 | 1516.482 | 67 | yes |
| **train mean** | | **4.249103** | **763.118** | | |

The train thresholds are 4.3319216% and 1259.0739 meV/atom, so both pass. Blind aggregate: all four systems converged and were monotone; mean $|\Delta E|=1251.591995$ meV/atom passes the 1764.3492 threshold. Blind mean $D_0=3.3091396932\%$ versus the strict $3.3057953112\%$ threshold, a miss of $0.0033443821$ percentage points. Gate 2 therefore remains **FAIL** (`does_not_beat_tf_vw9_and_lkt_scf_baselines`).

The Al phase difference is $+13.2400$ meV/atom against the reference $-18.3072$, an absolute error of 31.5472 meV/atom. This wrong sign, the blind $D_0$ miss, and the only moderate Lindhard response mean that Gate 3 is not justified without further synthesis.

### 5.2 Other final candidates

| candidate | system | $D_0$ (%) | $|\Delta E|$ (meV/atom) | iterations / failure |
|---|---|---:|---:|---|
| `vw8` | Al_fcc | 19.1644 | 2203.52 | 17, flag 1 |
| | Al_bcc | 6.47265 | 653.548 | 27, flag 1 |
| | Si_diamond | 5.52191 | 1263.91 | 8, flag 1 |
| | Al4_cluster_box | — | — | 60 s timeout |
| `l2curv` | Al_fcc | 86.7107 | 26746.5 | 199, flag 2 |
| | Al_bcc | 86.4908 | 26702.8 | 199, flag 2 |
| | Si_diamond | 62.2388 | 9538.05 | 199, flag 2 |
| | Al4_cluster_box | — | — | 60 s timeout |
| `gapless_base` | Al_fcc | 87.3351 | 14987.2 | 87, converged to a bad minimum |
| | Al_bcc | 2.78971 | 245.682 | 34, converged |
| | Si_diamond | — | — | 60 s timeout |
| | Al4_cluster_box | — | — | 60 s timeout |

All three have `all_converged=False` and no valid blind mean $D_0$ or energy. The gapless Al-fcc result is especially important: an optimizer can be finite and monotone yet converge to an unphysical minimum. Good Gate-0 adjoints and small static residuals do not prevent this.

## 6. Explicit withdrawals and negative results

The following files are in `round8_solids_v3/worker2_jgm/withdrawn/` and are **not final candidates**:

1. **`w2_jgm_firmscreen.py`** — exponential gap source. Gate 0 passes (0.0584214), but Gate 1 fails: train/blind static means 0.265688/0.212252, with severe over-suppression and three train timeouts. Report: `runs/round8/w2_jgm_firmscreen_report.json`.
2. **`w2_jgm_vw8_capped.py`** — excellent frozen statics (train 0.0136252, blind 0.0244443) but catastrophic Gate-2 SCF. Its structural SHA `0cde459b98c7439784d5e906735f59044ec575cf61afafbe12854d327091d43d` is also the Round-7 `worker3_jgm_q4` family after numeric exponents are erased, so it is a diagnostic prototype, not a new final structure. Report: `runs/round8/w2_jgm_vw8_capped_report.json`.
3. **`w2_jgm_sech_gap4.py`** — all systems converge, but train/blind $D_0$ are 7.26834%/7.35685%; its effective gradient coefficient also has a negative analytical minimum. Report: `runs/round8/w2_jgm_sech_gap4_report.json`.
4. **`w2_jgm_relcurv.py`** — curvature channel with the relative-L2 constant. Gate 1 passes (0.0285213/0.0425670), but all three periodic train systems collapse at 199 iterations and Al4 times out. Report: `runs/round8/w2_jgm_relcurv_report.json`.
5. **`w2_jgm_relgap4.py`** — all systems converge and energy bars pass, but train/blind $D_0$ are 6.39478%/5.45744%; its effective gradient floor is only 0.0122, inferior to the final inverse-vW regulator. Report: `runs/round8/w2_jgm_relgap4_report.json`.

Additional pre-candidate formulas were rejected without CLI submission: an exponential-in-$S^2$ Gaussian regulator and a second-order Padé regulator both produce a negative effective vW coefficient; a stronger quartic source over-suppresses Si and Al4. No constants were fitted to train or blind errors, and the near-pass was not followed by a threshold-tuning sweep.

## 7. Stage-2 implications

- Use `w2_jgm_relgap8` as the **stable synthesis starting point**, not as a claimed pass. The only aggregate Gate-2 blocker is the small blind density miss, but the wrong Al phase sign and 0.366 Lindhard error still need attention.
- Use `w2_jgm_vw8` only for its 0.0584 multipole response and Fermi-floor idea. Its filtered-density pole is not SCF-safe and should not be transferred wholesale.
- Use `w2_jgm_l2curv` only as proof that the exact global-L2 analytic constant gives 0.08496 response. Its curvature adjoint is Gate-0 exact but SCF-toxic.
- Do not use `w2_gapless_base` as a KEDF; it is a counterexample to equating frozen smoothness with variational robustness.
- A plausible next synthesis must preserve the lead's positive gradient floor while introducing a genuinely nonlocal but bounded semiconductor response. Simply changing exponents, the sech coefficient, or the gap scale would be benchmark tuning and was deliberately not done.

No Gate 3 run is requested from this worker.

## 8. Reproducibility artifacts

- `machine_summary.json`: permitted metrics extracted from all nine CLI reports.
- `analytic_checks.json`: exact-response constants, machine response comparison, and corrected ellipticity floors.
- `contract_checks.json`: imports, metadata, structural-SHA and machine-report linkage for the four final modules.
- `build_machine_summary.py`, `verify_analytics.py`, `check_final_contracts.py`: regenerate the three JSON artifacts.
- `inspect_train_gap.py`, `inspect_train_energies.py`, `inspect_train_sech.py`, `inspect_train_curv_sech.py`: train-only structural diagnostics; no blind files are opened.
