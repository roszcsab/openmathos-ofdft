# Round 3 report: 3D size-consistent KEDF exploration, obstruction theory, and Gate 0–2 outcome

## 0. Compliance and scope

This report was produced under `ULTRAMATH_RULES.md`. `verifier/` and
`reference_data/` were treated as strictly read-only; no verifier threshold,
timeout, reference datum, or gate control was changed. No runtime Kohn–Sham or
orbital-diagonalizing solver was used. All candidate evaluations use the single
entry point

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round round3
```

with no `--allow-gate3` call during exploration. Only aggregate blind numbers
from machine reports are quoted below; no blind pointwise densities or per-blind
system errors were inspected. Train data (`reference_data/train/`) were used only
for the permitted shell diagnostic.

The 8-member Round 3 swarm ran under `deepseek/deepseek-v4.1-flash`. Member `m8`
submitted the formal obstruction-theory solution; the other seven member runs
ended without submitting a complete report, but their candidate modules remained
in `round3_size_consistent_3d/candidates/`. To complete the funnel evidence, the
coordinator evaluated the two candidates that had no prior report
(`m1_helmholtz_counter`, `m6_pauli_reg`) through the same CLI. There are now 48
machine-generated candidate reports in `runs/round3/`.

## 1. Executive outcome

**No structurally distinct new KEDF passed Gates 0–2.**

- Exactly two reports have overall `PASS`: the baseline control `tf_vw9` and
  `m2_y_b025m7`. Both have the identical canonical symbolic expression and
  structural SHA-256
  `1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b`,
  namely the exact 3D GEA2 functional
  $$T_s=T_{\rm TF}+\tfrac19T_{\rm vW}.$$
  `m2_y_b025m7` is a numerical/radial-discretization variant (blended spline and
  sixth-order log-grid finite differences) of the same analytic functional; it
  is **not** a structurally distinct candidate and cannot consume a Gate-3 slot
  under the harness deduplication rule.
- Consequently **Gate 3 was not run**. `runs/round3/gate3_budget.json` still has
  `entries: []` (`0 / 3` slots used), leaving all three slots unused and thereby
  satisfying the requirement to leave at least one slot free.
- **Gate-1 fallback check:** no structurally distinct candidate was found that
  was otherwise superior and blocked solely by the 0.14% lucky Be cancellation
  of `tf_vw9`. The potentially promising nonlocal `m4_frac_smooth` improves He
  radial density dramatically but fails SCF convergence on He and is worse than
  baseline on Be SCF kinetic energy and Ne density. All 43 reports sharing the
  baseline structural hash are the same analytic TF+vW/9 functional.

Two scoped 3D obstruction theorems and one adjoint mechanism were established by
`m8`, verified symbolically and numerically; they are summarized in §2.

## 2. 3D obstruction theorems and screening adjoint (m8)

Files: `round3_size_consistent_3d/m8_verify_obstructions.py`,
`m8_counterexamples.py`, `m8_adversarial_signs.py`, `m8_notes.md`
(22/22 SymPy checks passing).

### 2.1 D2a — 3D semilocal GGA/meta-GGA curvature obstruction

For $T_P=\int \rho^{5/3}G(p,q)\,d^3r$ with $p=|\nabla\rho|^2/(4c\rho^{8/3})$,
$q=\nabla^2\rho/(4c\rho^{5/3})$, $c=(3\pi^2)^{2/3}$, exact UEG fixes
$G(0,0)=C_{\rm TF}$ and exact GEA2 fixes $G_p(0,0)=-4c/9$. Its Euler derivative is

$$\frac{\delta T_P}{\delta\rho}
=\rho^{2/3}\!\left[\frac53G-\frac83pG_p-\frac53qG_q\right]
-\nabla\!\cdot\!\left[\frac{G_p}{2c\rho}\nabla\rho\right]
+\frac{1}{4c}\nabla^2G_q .$$

At any critical point $\nabla\rho=0$:

$$v_P^{\rm phys}=v_s-v_{\rm vW}
=v_{\rm TF}(\rho)+\frac{2}{9}\frac{\nabla^2\rho}{\rho},\qquad
v_s-v_{\rm TF}=-\frac{1}{36}\frac{\nabla^2\rho}{\rho}.$$

Thus a sharp density maximum makes $v_P^{\rm phys}\to-\infty$, and a sharp
minimum makes the schema excess $v_s-v_{\rm TF}\to-\infty$. If $G_{qq}(0,0)\ne0$
(exact 3D Lindhard GEA4 gives
$G_{qq}(0,0)=8\pi^{4/3}/(45\cdot 3^{1/3})\approx0.567157$), then at a symmetric
inflection point with $\nabla\rho=\nabla^2\rho=0$,

$$v_P^{\rm phys}(0)=v_{\rm TF}(\rho_0)
+\frac{G_{qq}(0,0)}{16c^2\rho_0^{5/3}}\nabla^4\rho(0)+o(\nabla^4\rho),$$

so either sign of $G_{qq}$ can be driven negative by smooth curvature. This rules
out global $v_P\ge0$ for smooth 3D semilocal GGAs with exact UEG+GEA2, and for
quartic meta-GGAs matching exact GEA4, independently of higher-order terms.

### 2.2 D2b — 3D fixed positive translation-invariant kernels

For $T_P=\iint \rho(\mathbf r)^aK(\mathbf r-\mathbf r')\rho(\mathbf r')^b\,d^3r\,d^3r'$
with fixed $K\ge0$, uniform scaling forces $K$ homogeneous of degree
$d_K=3(a+b)-8$. Exact UEG/TF fixes $a+b=5/3$, hence $d_K=-3$. Every nonzero
ordinary nonnegative degree-$-3$ kernel has logarithmic UV and IR divergences
($\int_\epsilon^R r^{-1}dr$). The only finite positive degree-$-3$ distribution
is $c\delta_0$, which collapses the functional to local TF and fails the
$N=2$ one-orbital condition. Thus no finite fixed positive kernel can satisfy
scaling, UEG, and nonlocality simultaneously.

### 2.3 D2c — Density-dependent Helmholtz screening and negative pockets

Let $L_\ell=1-\nabla\cdot(\ell^2\nabla)$, $u=L_\ell^{-1}\rho$, and
$\ell^{-2}=a c\rho^{2/3}+b|\nabla\rho|^2/\rho^2$ (scale-covariant and vanishing
in vacuum). For $\Phi=C\int u^{5/3}d^3r$ with
$w=L_\ell^{-1}(Cm u^{m-1})\ge0$,

$$\frac{\delta\Phi}{\delta\rho}
=w-\ell^2_\rho\nabla w\cdot\nabla u
+\nabla\cdot\!\left[(\nabla w\cdot\nabla u)\ell^2_{\nabla\rho}\right],$$

and

$$\ell^2_\rho>0\iff p>\frac{a}{12b}.$$

In such high-$p$ regions the adjoint term $-\ell^2_\rho\nabla w\cdot\nabla u$
is negative where $\nabla w$ and $\nabla u$ align. A genuine 3D planar-reduced
density gives $\min v_P=-4.7649$ at $p=0.1461>a/(12b)=8.3\times10^{-4}$ (discrete
adjoint FD relative error $2.4\times10^{-8}$). Holding $\ell$ fixed eliminates the
term ($v_P=w\ge0$), and a Danskin envelope over an independent scale-covariant
screening parameter likewise has positive derivative
$v_P= Cm\,L_{\ell_*}^{-1}(u_{\ell_*}^{m-1})\ge0$ (verified $\min w=4.785$, FD
error $2.4\times10^{-9}$).

## 3. Candidate architecture derivations and Gate 0–1 outcomes

- **m1_helmholtz_counter (Track A):** $T_s=T_{\rm vW}+C_{\rm TF}\int \rho^{5/3}g(x)d^3r$,
  with $u=(1-\nabla\cdot(\ell^2\nabla))^{-1}\sqrt\rho$,
  $\ell^{-2}=k_F^2+\tfrac19|\nabla\rho|^2/\rho^2$, dimensionless local count
  $x=(u^2/\rho)(1+\tfrac19s^2)^{-3/2}$, and symmetric quartic gate
  $g(x)=x^4/[x^4+(1-x)^4]$. It has exact UEG, scaling, 21-Bohr decoupling, and
  a full discrete adjoint including $\delta\ell^2/\delta\rho$. Gate 0 PASS;
  Gate 1 FAIL: radial SCF reaches maxiter for He/Be/Ne, with density $L^2$ errors
  0.575, 1.398, 3.688 versus baseline 0.436, 0.917, 2.659.
- **m4_frac_smooth (finite-range nonlocal iso-orbital gate):**
  $T_s=\int[\tau_{\rm vW}+g(\bar\eta)\tau_{\rm TF}]d^3r$ with
  $\bar\eta=S\tau_{\rm vW}/S\tau_{\rm TF}$, 9-Bohr compact Gaussian smoothing,
  and bounded-derivative gate $g(\eta)=(x+\sqrt{x^2+10^{-8}})/(1+\sqrt{1+10^{-8}})$,
  $x=1-(\eta/(10/9))^{21/20}$. Gate 0 PASS. He radial density error is
  $0.0173$ versus baseline $0.436$ and He SCF $T_s$ is closer to reference, but
  He hits maxiter without `optimizer_success`; Be SCF kinetic error is 0.967 vs
  baseline 0.578; Ne density error is 4.824 vs baseline 2.659. Gate 1 FAIL.
- **m6_prox_sos (3D Moreau-envelope Prox-SOS):**
  $T_P=\inf_{u\ge0}\int[C_{\rm TF}u^{5/3}+\frac{w}{2}(u-\rho)^2]d^3r$ with local
  scale-covariant $z=(40/27)s\exp((80/27)s)$, $G(W)$ from the envelope, exact
  UEG and GEA2. Gate 0 PASS. Gate 1 FAIL: He static relative $T$ error 0.2116,
  Ne density $L^2$ 7.359; Be passes individually.
- **m7_gea2psi:** amplitude-form implementation of the exact GEA2 functional
  $T_{\rm TF}+\tfrac19T_{\rm vW}$ (same structural hash as baseline). Gate 0
  PASS; Gate 1 FAIL by tiny density margins (Be density 0.91682 vs baseline
  0.91663; Ne kinetic error 13.53 vs baseline 13.34).
- **m8_boundary_gea2 / m8_boundary_quartic:** boundary witnesses of D2a. Both
  Gate 0 PASS. GEA2 witness fails Gate 1 narrowly (He $T$ error 0.100 vs baseline
  0.0867; Be kinetic 0.586 vs 0.578; Ne passes). Quartic witness fails SCF
  convergence and has large errors, as expected from negative $\nabla^4\rho$
  pockets.
- **m6_pauli_reg:** Gate 0 FAIL (functional derivative mismatch, relative error
  $4.62\times10^{-6}$), halted before Gate 1.
- **m2 exact-GEA2 numerical family:** 43 of the 48 reports share the baseline
  structural SHA `1f4dd8f...` (canonical $T_{\rm TF}+\tfrac19T_{\rm vW}$). The
  best variant `m2_y_b025m7` passes Gates 0–2 only because of improved numerical
  radial/grid discretization and is structurally identical to `tf_vw9`.
  `m2_w_blend015_m5` passes all three train atoms but fails the blind aggregate.

## 4. Gate 0–2 comparison table (from machine reports)

All numbers below are copied from `runs/round3/*_report.json` via
`round3_size_consistent_3d/summary_r3.csv`. Blind entries are aggregate-only.

| candidate | structural SHA prefix | Gate0 | Gate1 | Gate2 | train static rel. $T$ (He/Be/Ne) | train SCF density $L^2$ (He/Be/Ne) | blind aggregate (mean $T$ rel. / density rel. $L^2$) |
|---|---|---:|---:|---:|---|---|---|
| `tf_vw9` baseline | `1f4dd8f2bc33` | PASS | PASS | PASS | 0.001187 / 0.001419 / 0.007632 | 0.43625 / 0.91663 / 2.65882 | 0.005316 / 0.230410 |
| `m2_y_b025m7` | `1f4dd8f2bc33` | PASS | PASS | PASS | 0.001413 / 0.001193 / 0.007856 | 0.43619 / 0.91149 / 2.63340 | 0.005541 / 0.218605 |
| `m2_w_blend015_m5` | `1f4dd8f2bc33` | PASS | FAIL (blind) | NOT_RUN | 0.001413 / 0.001193 / 0.007856 | 0.43437 / 0.91130 / 2.63842 | 0.005541 / 0.226728 (FAIL) |
| `m8_boundary_gea2` | `1f4dd8f2bc33` | PASS | FAIL | NOT_RUN | 0.001413 / 0.001193 / 0.007856 | 0.43835 / 0.91552 / 2.61844 | 0.005541 / 0.233081 (FAIL) |
| `m4_frac_smooth` | `741c3fce2d05` | PASS | FAIL | NOT_RUN | 0.005160 / 0.000764 / 0.002647 | 0.01733 / 0.78239 / 4.82423 | 0.002137 / 0.250597 (FAIL) |
| `m6_prox_sos` | `306e05c9874d` | PASS | FAIL | NOT_RUN | 0.211639 / 0.179741 / 0.012030 | 0.18995 / 0.57915 / 7.35911 | 0.024080 / 0.713172 (FAIL) |
| `m7_gea2psi` | `1f4dd8f2bc33` | PASS | FAIL | NOT_RUN | 0.001187 / 0.001419 / 0.007632 | 0.43237 / 0.91682 / 2.65075 | 0.005316 / 0.228164 (FAIL) |
| `m1_helmholtz_counter` | `ace79cd43b64` | PASS | FAIL | NOT_RUN | 0.000560 / 0.003340 / 0.010278 | 0.57477 / 1.39759 / 3.68835 | 0.023995 / 0.205435 (FAIL) |
| `m8_boundary_quartic` | `f24a2203bb87` | PASS | FAIL | NOT_RUN | 0.116865 / 0.038980 / 0.009345 | 0.67604 / 2.19632 / 9.22705 | 0.006887 / 0.669397 (FAIL) |
| `m6_pauli_reg` | `4d25d61ba5f5` | FAIL (derivative) | NOT_RUN | NOT_RUN | — | — | — |

For the two Gate-2 PASS reports:

- `tf_vw9` baseline: `Al_fcc_4atom` relative error 0.1050387,
  `H2_box` 0.0215982, blind aggregate 0.0805986.
- `m2_y_b025m7`: `Al_fcc_4atom` 0.1050214, `H2_box` 0.0070501, blind aggregate
  0.0805986. The tiny Al improvement over baseline arises from discretization of
  the same analytic functional.

Complete 48-row metrics, report paths, report SHA-256s, and structural
fingerprints are in `round3_size_consistent_3d/summary_r3.csv`.

## 5. Atomic radial shell-structure analysis (Be, Ne; train only)

Using the same 300-point radial SCF solution as Gate 1, we analyzed
$n(r)=4\pi r^2\rho_{\rm SCF}(r)$ (`shell_analysis_r3.py`, results in
`shell_analysis_r3.json`). Only local maxima of $n(r)$ are listed; all OFDFT
densities are smooth and finite (no Dirac singularity).

| system/model | peaks $(r/\mathrm{Bohr},\, n(r))$ | shell interpretation |
|---|---|---|
| Be frozen KS reference | (0.2695, 3.923), (2.0431, 0.801) | distinct K and L maxima |
| Be `tf_vw9` baseline | (0.2566, 2.704) | single broad K-like peak; no L peak |
| Be `m2_y_b025m7` | (0.2634, 2.706) | same single peak; no L peak |
| Be `m8_boundary_gea2` | (0.2566, 2.702) | same single peak; no L peak |
| Ne frozen KS reference | (0.1034, 10.828), (0.6523, 7.876) | distinct K and L maxima |
| Ne `tf_vw9` baseline | (0.1779, 8.784) | single broad K-like peak; no L peak |
| Ne `m2_y_b025m7` | (0.1733, 8.824) | same single peak; no L peak |
| Ne `m8_boundary_gea2` | (0.1826, 8.840) | same single peak; no L peak |

All semilocal/positive-boundary candidates tested produce a single nodeless peak
in $4\pi r^2\rho_{\rm SCF}(r)$ and fail to develop the distinct L-shell maximum
seen in the frozen KS references at 2.04 Bohr (Be) and 0.65 Bohr (Ne). Weak
inflection shoulders can appear near 0.49–0.64 Bohr in Be, but no separate L
peak is formed. This confirms that the local curvature/positivity trade-off and
the absence of a shell-forming Pauli channel remain unresolved by the current
Gate 0–2 survivors.

## 6. Gate 3 budget status

`runs/round3/gate3_budget.json`:

```json
{
  "round": "round3",
  "max_unique_evaluations": 3,
  "entries": []
}
```

No coordinator `--allow-gate3` call was made because no structurally distinct
candidate passed Gates 0–2. Running Gate 3 on `m2_y_b025m7` would duplicate the
already-evaluated baseline structural family and violate the distinct-family
selection rule. All three Gate-3 budget slots remain free.

## 7. Honest limitations and open problems

1. **No new passing functional:** the only Gate 0–2 pass beyond the control is a
   discretization variant of the baseline exact-GEA2 functional. No 3D
   size-consistent candidate with nonnegative $v_P$ and realistic shell
   structure passed Gate 1.
2. **Obstruction scope:** D2a applies to isotropic semilocal functionals
   $\int\rho^{5/3}G(p,q)$; D2b to fixed nonnegative translation-invariant
   kernels; D2c to prescribed density-dependent Helmholtz screening. The Danskin
   envelope escapes the local screening-pocket term in the tested setting, but a
   fully 3D size-consistent envelope with shell accuracy and Gate 1–2 success
   was not found.
3. **Worker attrition:** seven member runs ended without final reports; their
   candidate modules were evaluated post hoc where possible. The formal
   obstruction solution (`m8`) is complete and reproducible.
4. **Blind discipline:** only aggregate blind summaries are quoted; no pointwise
   blind data were loaded or printed.
5. **Shell structure:** all tested Gate 0–2 candidates fail to produce the
   reference K/L shell maxima on Be and Ne; this is a key remaining scientific
   gap for Round 4.
