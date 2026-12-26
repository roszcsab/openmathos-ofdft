# Worker 3 — Nyquist-safe quadratic multi-pole kernels

## 0. Outcome and compliance

Four final `w3_` modules were evaluated through the required CLI with
`--round round9 --suite solids_v3`, never with `--allow-gate3`. Two additional
windowed prototypes were rejected and are not final candidates.
**All four PASS Gates 0 and 1 and FAIL Gate 2. There is no strict-success
claim and no Gate-3 recommendation.** Gate 3 was not run.

The closest result is `w3_pos2sq_floor16_floor35`: Gate 0
`pt_rms=0.2738885`, even-Nyquist minimum `0.0890586`, Gate-1 static
train/blind means `5.8839% / 5.0837%`, and all blind SCFs converged
monotonically with aggregate `D0=2.842326%` and
`|dE|=1474.679 meV/atom` (both blind bars pass). It nevertheless has an
Al-fcc wrong-minimum branch (`D0=49.5973%`) and an Al4-cluster timeout,
so its overall result is FAIL.

Every final module has `empirical_parameters=[]`, `locality="nonlocal"`,
`claims_vP_nonnegative=False`, `claims_vTF_excess_nonnegative=False`, and
machine `operator_import_check.status="OK"`. Every run verified reference
integrity `OK (40/40 files)`. No verifier/reference/prior-round file was
modified, no custom DFTpy driver or orbital solver was used, and no blind
file was opened or reconstructed. Blind values below are aggregate scalars
from machine JSON only.

## 1. Exact response identities and the PSD obstruction

For the symmetric quadratic energy
$T_P=C_{TF}\int f\,Kf\,d^3r$, $f=\rho^{5/6}$, with exact vW energy added,

$$\frac{K_s}{K_{TF}}=3\eta^2-\frac14+\frac54K(\eta).$$

At exact Lindhard $\eta=1$, $K_s/K_{TF}=2$ while the vW contribution is
$3$, so the quadratic kernel must satisfy

$$K(1)=-\frac35.$$

Consequently a positive-semidefinite kernel with $c_0>1/5$ cannot meet the
requested crossover target: it has $K(1)\ge c_0$ and therefore
$K_s(1)/K_{TF}>3$, a relative error greater than $1/2$. At the submitted
floor $c_0=1/4$, the lower bound is $3.0625$, or `0.53125` relative error.
This is a proof of incompatibility between **PSD**, $c_0>1/5$, and
`max_eta<=1 < 0.25`; it is not a claim about every possible signed or
nonlinear KEDF.

For a smooth envelope $F=f^2\Phi(U/f)$, $U=Kf$, with
$\Phi(1)=\Phi'(1)=1$ and $q=\Phi''(1)$, the response generalizes to

$$\frac{K_s}{K_{TF}}=3\eta^2-\frac14+\frac54K+
\frac{5q}{8}(K-1)^2.$$

UEG and GEA2 are unchanged; GEA4 is unchanged only for $q=0$. Moreover,
requiring exact $\eta=1$ gives $.625q(K-1)^2+1.25K+.75=0$, which has a real
solution only for $q\le5/16$. Thus large positive envelope curvature is
not a route around the PSD/crossover obstruction.

The actual even-grid check must use the finite-volume symbol, not the
constant-screening spectral shortcut. At a uniform density,

$$R_j(\mathbf q)=\left[1+\frac{a_j}{4k_F^2}
\sum_{\alpha=x,y,z}\frac{4\sin^2(q_\alpha h/2)}{h^2}\right]^{-1}.$$

This symbol is nonzero at an even-grid Nyquist checkerboard. The analytic
FV calculation reproduces the prior signed-cubic failure and was used for
all designs below.

## 2. Positive ordered-square construction

Choose the exact response floor $\delta=1/16$, $\mu=15/16$ and

$$K=\frac14I+\frac32R_1^2-\frac34R_2^2
=\frac14I+\frac34R_1^2+\frac34(R_1^2-R_2^2).$$

With $a_2>a_1$ and proportional screening lengths, $R_1\ge R_2\ge0$ and the
two resolvents commute. Hence the quadratic Pauli energy is positive
semidefinite and $T_s\ge T_{vW}$. The response is

$$\frac{K_P}{K_{TF}}=\frac1{16}+\frac{15}{16}(2R_1^2-R_2^2)
=\frac1{16}+\frac{15}{16}\left[R_1^2+(R_1^2-R_2^2)\right]
\ge\frac1{16}.$$

Exact UEG/GEA2/GEA4 impose

$$C_1a_1+C_2a_2=\frac{16}{15},\qquad
C_1a_1^2+C_2a_2^2=\frac{32}{675}.$$

Writing $M=4/(3\mu)=64/45$ and $Q=8/(135\mu)=128/2025$, the positive ordered
branch simplifies to

$$a_1=\frac{8(8+\sqrt{31})}{45}=2.4120470000,\qquad
a_2=\frac{16(4+\sqrt{31})}{45}=3.4018717717,$$

with $\ell_j^{-2}=(4/a_j)k_F^2$. Numerical moment residuals are below
$3\times10^{-15}$ in `response_analysis.json`. No constant was fitted to a
solid/cluster benchmark: $1/16$ is the simple exact floor satisfying the
requested `min_highq_nyquist >= 0.05` coercivity inequality.

## 3. Coercive envelopes and exact adjoints

All envelope modules preserve $T_P\ge c_{env}T_{TF}$ and leave the bare
quadratic response unchanged when $q=0$:

- `singlet`: $\Phi=1/2+z^3-z^4/2$, $T_P\ge T_{TF}/2$.
- `floor35`: $\Phi=3/5+z^4-3z^5/5$, with
  $\Phi'=z^3(4-3z)\ge0$ and
  $\Phi-z=(1-z)^3(3z^2+4z+3)/5\ge0$, so $T_P\ge3T_{TF}/5$.
  Its left/right value, slope, and curvature match at $z=1$; this is the
  maximum constant floor of the quintic monotone $C^2$ family.
- `convex`: $q=1/2$,
  $\Phi=1/2+5z^3/4-z^4+z^5/4$ inside and
  $\Phi=z+(z-1)^2/4$ above one. It is $C^2$, monotone, and
  $T_P\ge T_{TF}/2$. The UEG $(f,U)$ Hessian has determinant $2q-1=0$;
  only tangent convexity is claimed, not global convexity. Its response
  has the additional exact term $(5/16)(K-1)^2$, so GEA4 is not claimed.

For each squared pole, $u_1=Rf$, $u_2=Ru_1$, $v_1=R(f\Phi')$, and
$v_2=Rv_1$. The source uses $f(2\Phi-z\Phi')+K(f\Phi')$, with all adjoint
weights inside the solves. The screening sensitivity is

$$H_j=C_{TF}c_j\ell_j^4\left[
\operatorname{grad\_dot}(v_1,u_2)+
\operatorname{grad\_dot}(v_2,u_1)\right],$$

and is included in the local-$k_F$ derivative. A diagnostic $\Phi=z$
prototype isolated and removed an extra $\ell^2$ factor before the final
singlet run; final Gate-0 FD4 errors are $4.81\times10^{-13}$ to
$1.61\times10^{-12}$. Independent smooth-radial FD4 errors are
$1.38\times10^{-11}$ to $1.57\times10^{-11}$ (`adjoint_checks.json`).

## 4. Machine Gate 0/1 summary

`pt` is pointwise-relative RMS, `max` is `max_eta<=1`, `nyq` is
`min_Ks_over_TF_highq_nyquist`, static means are percentages, and
`vPgrad` lists Al_fcc/Al_bcc/Si/Al4. All rows PASS Gates 0 and 1.

| Candidate | pt | max | nyq | Lindhard L2 | static train/blind | Euler train/blind | vPgrad | total wall s |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `w3_pos2sq_floor16` | 0.273879 | 0.589357 | 0.088998 | 0.0622363 | 4.6307 / 3.5840 | 2.2336 / 6.4353 | 0.420 / 0.298 / 3.127 / 2.306 | 162.63 |
| `w3_pos2sq_floor16_singlet` | 0.273884 | 0.589366 | 0.089028 | 0.0622380 | 5.3669 / 4.4960 | 2.3727 / 6.5062 | 0.564 / 0.407 / 3.826 / 2.547 | 150.47 |
| `w3_pos2sq_floor16_floor35` | 0.273889 | 0.589376 | 0.089059 | 0.0622396 | 5.8839 / 5.0837 | 2.4781 / 6.5582 | 0.702 / 0.510 / 4.397 / 2.726 | 167.61 |
| `w3_pos2sq_floor16_convex` | 0.311597 | 0.656810 | 0.254991 | 0.0736449 | 5.9794 / 4.8695 | 2.5395 / 6.6082 | 0.754 / 0.540 / 4.214 / 2.581 | 168.89 |

All four strictly beat LKT (`pt=0.312245`) and `synth_a` (`pt=0.443224`)
on pointwise RMS, but none reaches the aspirational `pt<0.25` or
`max<0.35`. The first three meet `nyq>=0.05`; the convex module has a much
larger floor but a worse crossover. Gate-0 FD4 errors are respectively
$1.6060\times10^{-12}$, $6.4996\times10^{-13}$,
$4.8102\times10^{-13}$, and $6.4996\times10^{-13}$.

## 5. Structural identities

Current structural SHAs were revalidated by `check_adjoints.py` after the
 documentation-only corrections and match the machine reports.

| Candidate | Structural SHA-256 |
|---|---|
| `w3_pos2sq_floor16` | `c0fea54569d48c2436f10bec0e4730fab2d08ac1439d758d83c8205c0f51e3c6` |
| `w3_pos2sq_floor16_singlet` | `19e8343cb56ac486ec411b74569d20d3a6989a8821990989ae4a15ca22be4678` |
| `w3_pos2sq_floor16_floor35` | `0895fad4d428b68284c31197bb301f9b820739553fa81fa2b480b8ea61762688` |
| `w3_pos2sq_floor16_convex` | `908c3145fc9a75852efa50cb7da8882cf1ae34babe520597300ca06442470da5` |

None duplicates a forbidden baseline SHA.

## 6. Gate 2 train diagnostics and blind aggregates

`C` means DFTpy converged (not accuracy acceptance), `NC` means not
converged, and `TO` means the 60 s timeout with no reported D0/dE. All
completed train runs listed here were monotone. Signed dE is meV/atom.

| Candidate | System | Status | D0 % | dE | iterations | time s |
|---|---|---|---:|---:|---:|---:|
| bare | Al_fcc | NC | 87.3678 | -8868.10 | 142 | 21.94 |
| bare | Al_bcc | C | 2.8768 | +256.31 | 35 | 1.39 |
| bare | Si_diamond | C | 74.9656 | -1380.30 | 144 | 8.28 |
| bare | Al4_cluster_box | TO | — | — | — | 60.01 |
| singlet | Al_fcc | C, wrong minimum | 49.5679 | -2459.52 | 93 | 8.42 |
| singlet | Al_bcc | C | 2.9748 | +264.54 | 34 | 2.46 |
| singlet | Si_diamond | C | 6.7254 | +3103.10 | 27 | 1.73 |
| singlet | Al4_cluster_box | TO | — | — | — | 60.01 |
| floor35 | Al_fcc | C, wrong minimum | 49.5973 | -1752.52 | 175 | 33.55 |
| floor35 | Al_bcc | C | 3.0578 | +271.54 | 33 | 2.00 |
| floor35 | Si_diamond | C | 6.9633 | +3229.01 | 25 | 1.59 |
| floor35 | Al4_cluster_box | TO | — | — | — | 60.01 |
| convex | Al_fcc | NC, flag 2 | 49.4752 | -1337.15 | 199 | 28.92 |
| convex | Al_bcc | C | 3.1596 | +294.72 | 34 | 2.18 |
| convex | Si_diamond | C | 7.4285 | +3376.34 | 46 | 2.74 |
| convex | Al4_cluster_box | TO | — | — | — | 60.01 |

Because every row has a train failure or timeout, train aggregate D0/dE is
null; no partial mean is substituted. Blind machine aggregates are:

| Candidate | all converged/monotone | mean D0 % | mean abs dE | max system time |
|---|---|---:|---:|---:|
| bare | false / false | null | null | 60.02 s |
| singlet | false / false | null | null | 60.01 s |
| floor35 | true / true | 2.842326 | 1474.679 | 55.33 s |
| convex | true / true | 2.772033 | 1401.703 | 59.98 s |

The floor35 and convex blind aggregates beat both baselines, but the convex
maximum time is not “well inside” 60 s. Neither result repairs train Gate 2.
The stronger envelope fixes the bare Si collapse (74.97% to 6.73–7.43%)
and enables blind convergence, but Al_fcc remains a roughly 49.5% wrong
stationary state and Al4 remains the cost/stability blocker. Positive Pauli
energy and positive response are therefore not sufficient for global DFTpy
optimization.

Machine reports:

- `runs/round9/w3_pos2sq_floor16_report.json`
- `runs/round9/w3_pos2sq_floor16_singlet_report.json`
- `runs/round9/w3_pos2sq_floor16_floor35_report.json`
- `runs/round9/w3_pos2sq_floor16_convex_report.json`

## 7. Withdrawn constructions and limits of the negative result

1. **Signed exact-crossover cubic (analytic withdrawal, no final module).**
   With $c_0=1/4$, exact UEG/GEA2/GEA4/$K(1)=-3/5$ gives the unique positive
   root $\alpha=0.4684250792811792$ of
   $765\alpha^3+4320\alpha^2-1440\alpha-352=0$ and
   $(C_1,C_2,C_3)=(-10.7646365026,19.2250050386,-7.7103685360)$.
   The analytic FV ten-point result is excellent
   (`pt=0.106890`, `max=0.097048`), but even axial/corner responses are
   `-0.798866 / -1.993083`. It was not submitted as a candidate.
2. **Repeated-quartic and six-pole interpolation.** Satisfying both FV
   values exactly either had no real moderate-coefficient solution or
   produced coefficients $O(10^3)$–$O(10^4)$ and pointwise errors far above
   the positive floor. These branches are ill-conditioned and were dropped.
3. **Mixed two-pole and relaxed-GEA searches.** No moderate real solution
   simultaneously retained GEA2, the exact crossover, and both FV floors.
   This is a dead-end record for the tested low-order families, not a
   general nonexistence theorem for all signed kernels.
4. **Large-curvature crossover repair.** The exact real-root bound
   $q\le5/16$ rules out the intended large-$q$ mechanism. The separate
   $q=1/2$ module uses curvature only as a tangent-convexity/coercivity
   construction and does not claim exact crossover or GEA4.
5. **`w3_diag_bare_adjoint` diagnostic prototype.** This $\Phi=z$ prototype
   was used only to verify the squared-resolvent adjoint against the bare
   module; it is not a fifth final candidate and is excluded from acceptance.
6. **Partition-window transfers (Gate 0/1 PASS, Gate 2 FAIL).** The exact
   $8/9$ window repaired Al_fcc and Al4, but moved the wrong basin to Al_bcc.
   `w3_pos2sq_windowed` gave train D0 `2.8216 / 49.6117 / 28.8735 / 4.2429`%
   on fcc/bcc/Si/Al4 (mean `21.3874%`), while
   `w3_pos2sq_floor35_windowed` gave
   `2.8924 / 49.3625 / 20.1617 / 4.5584`% (mean `19.2437%`). Both had null
   blind aggregates because not all blind systems converged. They are under
   `worker3_nyquist/withdrawn/` or `prototypes/`, not in the final candidate
   set. Machine reports are `runs/round9/w3_pos2sq_windowed_report.json` and
   `runs/round9/w3_pos2sq_floor35_windowed_report.json`; train/blind-aggregate
   extraction is `windowed_diagnostics.json`.

## 8. Reproducibility and handoff

Every final evaluation used, individually:

```bash
python3 verifier/evaluate_candidate.py \
  round9_nonlocal_breakthrough/candidates/<name>.py \
  --round round9 --suite solids_v3
```

Worker artifacts in `round9_nonlocal_breakthrough/worker3_nyquist/`:

- `machine_summary.json`: exact extraction of Gate 0/1, train-only Gate 2,
  and aggregate-only blind metrics.
- `adjoint_checks.json` and `check_adjoints.py`: independent radial FD4 and
  current structural-SHA/operator checks.
- `response_analysis.json` and `response_analysis.py`: exact constants,
  moments, PSD obstruction, and analytic FV response calculations.

For Stage 2, the useful transferable mechanism is the positive
ordered-square channel plus a coercive envelope and full adjoints. The
unresolved blocker is the metallic wrong-minimum basin and Al4 cost/stability,
not Gate-0 Nyquist response. The window shifts that basin between fcc and bcc
for this kernel and is therefore not a standalone repair. No final module is eligible for Gate 3.
