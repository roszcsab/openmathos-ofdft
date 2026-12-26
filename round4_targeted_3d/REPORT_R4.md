# Round 4 targeted 3-worker report: Danskin obstructions, thermodynamic no-go, and nonlocal-gate repair limits

## 0. Scope and compliance

Round 4 ran under `ULTRAMATH_RULES.md` with verifier commit `5368f41`
(`Lock v2 verifier operators and diagnostic Gate 2`). `verifier/` and
`reference_data/` were read-only; no gate thresholds or reference data were
modified. All Round-4 candidate modules import `verifier.operators`, all have
`empirical_parameters = []`, all were evaluated only via

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round round4
```

with no `--allow-gate3`, and no candidate uses the prohibited baseline
structural SHA-256 `1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b`.
Only aggregate blind summaries are quoted. **Gate 3 was not run**;
`runs/round4/gate3_budget.json` remains `entries: []` (`0 / 3` slots used).

The three workers produced three accepted, checked outcomes:

1. **Worker 1 (m1):** three operator-compliant revisions of `m4_frac_smooth`;
   all pass Gate 0, all fail Gate 1; two retain passing **diagnostic Gate 2**
   improvements over `tf_vw9`; no revision repairs shell structure.
2. **Worker 2 (m2):** rigorous schema-positivity pinning theorem plus localized
   Danskin collapse theorem; the unique collapsed TF witness passes Gate 0 and
   has distinct structural SHA-256, but fails Gates 1–2 as expected for pure TF.
3. **Worker 3 (m3):** thermodynamic-limit upgrade of the cone-monotonicity
   no-go under explicit $L^{5/3}$ continuity, including a 21-Bohr packet-dilation
   obstruction and exact smoothness-scope caveats.

## 1. Worker 2 — schema positivity pinning and localized Danskin collapse

Files: `round4_targeted_3d/worker2_danskin/m2_derivation.md`,
`m2_verify_danskin.py`, `m2_shell_analysis.py`, `m2_verification.json`
(9/9 checks PASS), and candidate
`round4_targeted_3d/candidates/m2_danskin_tf_collapse.py`.

### 1.1 Pinning theorem for the verifier-schema Pauli potential

Let $Q[\rho]=T_s[\rho]-T_{\rm TF}[\rho]$. The verifier's third return slot
(`v_P` in Gate 0/1) is the **schema** potential
$$\frac{\delta Q}{\delta\rho}=v_s-v_{\rm TF},$$
which is distinct from the physical Pauli potential
$\delta T_P/\delta\rho=v_s-v_{\rm vW}$ when $T_s=T_{\rm vW}+T_P$.

If $Q$ is Gateaux $C^1$ and $\delta Q/\delta\rho=v_P^{\rm schema}\ge0$
everywhere, then for $0\le\sigma\le\rho$,
$$Q[\rho]-Q[\sigma]
=\int_0^1\!\!\int v_P^{\rm schema}[(1-t)\sigma+t\rho]\,(\rho-\sigma)\,d^3r\,dt\ge0.$$
Thus $Q$ is pointwise-order monotone. If exact UEG/TF gives $Q[c]=0$ for every
uniform density $c>0$ (or even in the thermodynamic uniform limit for every
fixed positive profile), then for any bounded positive profile
$0<m\le\rho\le M$,
$$0=Q[m]\le Q[\rho]\le Q[M]=0.$$
Hence
$$\boxed{Q\equiv0,\qquad T_s=T_{\rm TF},\qquad v_P^{\rm schema}\equiv0.}$$
No non-TF functional can simultaneously satisfy exact continuum UEG/TF and an
honest global claim $v_s-v_{\rm TF}\ge0$. This resolves the terminology conflict
between Round 3's physical-Pauli positivity proof and the Gate-0 schema check.

The report demonstrates the distinction explicitly with $T_s=T_{\rm TF}+\alpha T_{\rm vW}$:
it scales and is exact on the UEG, but $v_P^{\rm schema}=\alpha v_{\rm vW}$,
where for $\rho=e^{-r^2}$ in 3D, $v_{\rm vW}=\frac32-\frac{r^2}{2}<0$ for
$r>\sqrt3$. Global schema positivity therefore forces $\alpha=0$.

### 1.2 Localized inf-convolution collapse

For a spatially varying screening field $\ell(\mathbf r)$ the scale-covariant
localized infimum is
$$E[\rho]=\inf_{\ell\in\mathcal A_\rho}
\left[C_{\rm TF}\int u_\ell^{5/3}d^3r
+\kappa\int\ell^{-2}\rho\,d^3r\right],
\qquad u_\ell=L_\ell^{-1}\rho.$$
The exact fixed-$\ell^2$ adjoint identity is
$$\delta\Phi=\int w\,\delta\rho\,d^3r-\int\delta\ell^2\,\nabla w\cdot\nabla u\,d^3r,
\qquad w=L_\ell^{-1}\!\left(\tfrac53C_{\rm TF}u^{2/3}\right).$$
Danskin removes only $\delta\ell_*/\delta\rho$ at a regular interior optimizer;
it does not make the verifier-schema potential positive.

On a constant-screening component, the resolvent identity
$R_bR_a^{-1}=\frac ab I+(1-\frac ab)R_b$ for $0<a<b$ shows that both $I$ and
$R_b$ are Markov, so Jensen's inequality gives
$\Phi_b\le\Phi_a$ while the cost $\kappa N/b<\kappa N/a$. Hence no finite
uniform minimizer exists; $b\to\infty$ homogenizes the component to
$E_\infty=C_{\rm TF}V\bar\rho^{5/3}$, whose schema potential is
$v_{\rm TF}(\bar\rho)-v_{\rm TF}(\rho)<0$ wherever $\rho>\bar\rho$.
The opposite supremum with a nonnegative cost vanishing at $\ell=0$ collapses
exactly to local TF. Making the homogenized limit size-consistent by
component-wise homogenization creates a discontinuity when components merge
across a narrow bridge, so it is not a $C^1$ full-cone functional.

### 1.3 Machine-checked collapsed witness

`m2_danskin_tf_collapse.py` is the unique collapsed TF witness:
`empirical_parameters=[]`, `operator_import_check=OK`, structural SHA-256
`c4e27cceabc34014c435ce4ac8c687a159c89901ccd142b9fbd29455c503ae2b`
(distinct from baseline). Gate 0 PASS with `claims_vP_nonnegative=True`:
scaling max rel. $3.37\times10^{-16}$, size consistency $0$, derivative rel.
$3.66\times10^{-13}$, UEG errors $\sim3.6\times10^{-16}$, adversarial infimum
$0$. Gate 1 and diagnostic Gate 2 FAIL, as expected for pure TF (metrics in §3).

## 2. Worker 3 — thermodynamic-limit packet no-go

Files: `round4_targeted_3d/worker3_theory/M3_REPORT.md`,
`m3_verify_no_go.py`, and `m3_no_go_verification.json` (all checks PASS;
imports `verifier.operators.grid3d_integrate`). No candidate module was created
because no witness exists under the proved continuity scope.

### 2.1 Theorem (scoped to $L^{5/3}$-continuous Pauli functionals)

Let $T_P=T_s-T_{\rm vW}$, normalized by $T_P[0]=0$, and assume:

1. unrestricted Gateaux Pauli-potential positivity
   $v_P=\delta T_P/\delta\rho\ge0$ on the positive density cone;
2. fixed $21$-Bohr size consistency;
3. exact coordinate scaling $T_P[\rho_\lambda]=\lambda^2T_P[\rho]$;
4. $T_P=0$ on every isolated two-electron single-orbital density.

Then no such $T_P$ that is continuous in $L^{5/3}$ at uniform periodic densities
can recover the 3D Thomas–Fermi thermodynamic limit at fixed positive density.

### 2.2 Proof structure

1. Positivity gives pointwise-order monotonicity. If $N[\sigma]<2$, choose a
   positive normalized background $\phi$ and set
   $\rho=\sigma+(2-N[\sigma])\phi$. Then $\rho\ge\sigma$, $N[\rho]=2$, and
   $\sqrt{\rho/2}$ is one spatial orbital, so $T_P[\rho]=0$ and hence
   $T_P[\sigma]=0$. Every density of mass $\le2$ has zero Pauli energy.
2. Fix $\rho_0>0$, $a=\rho_0^{-1/3}$ (one electron per pitch-$a$ cube), and the
   $C^\infty$ smoothstep $S$. Define periodic packet profiles on a torus of side
   $Ma$ whose nonzero supports are separated by vacuum gaps. Their masses are
   $\le1\le2$, so every packet has zero $T_P$; additivity gives zero total.
   Their pointwise square is majorized by the packet density and therefore also
   has zero $T_P$.
3. Undo the fixed-cell scaling by $x=\lambda y$: the dilated packets on a
   $\lambda Ma$ torus have exact $21$-Bohr gaps and packet mass
   $\rho_0(a-21/\lambda)^3\le1$. Scaling maps the square-majorized target to a
   $C^\infty$ density $u_{\lambda,M}$ on the fixed torus, with
   $T_P[u_{\lambda,M}]=0$ for every $\lambda$ and $M$.
4. The trench width is $O(\lambda^{-1})$, so $u_{\lambda,M}\to\rho_0$ in every
   finite $L^q$ as $\lambda\to\infty$. $L^{5/3}$ continuity forces
   $T_P[\rho_0\mathbf1_{Q_{Ma}}]=0$. Thermodynamic 3D TF instead requires
   $T_P[\,\cdot\,]/(Ma)^3\to C_{\rm TF}\rho_0^{5/3}>0$ as $M\to\infty$,
   a contradiction.

### 2.3 Exact scope and smoothness caveats

The result covers Fréchet-$C^1$ functionals on $L^{5/3}$ and any continuous
Gateaux-$C^1$ functional implying $L^{5/3}$ continuity. It does **not** rule out
purely affine-Gateaux-differentiable functionals with no sequential continuity,
or strong-kinetic-metric-only topologies where the packet trench sequence does
not converge. This is explicitly stated in the proof and is consistent with the
Kraisler–Schild derivative discontinuity: exact quantum mechanics is not a
smooth counterexample. The theorem upgrades Round 2's finite-box claim to
thermodynamic-limit TF and 3D size consistency within a precise functional
topology.

## 3. Gate 0–2 comparison table (strictly from `runs/round4/*_report.json`)

All candidates have `operator_import_check=OK`, `empirical_parameters=[]`, and
`claims_vP_nonnegative` as shown; none duplicates the baseline SHA. Blind rows
are aggregate-only.

| candidate | claims global $v_P$ | structural SHA prefix | Gate 0 | Gate 1 | Gate 2 diagnostic | Gate 1 blind mean $T$ rel. / density rel. $L^2$ | Gate 2 Al rel. $T$ | Gate 2 H2 rel. $T$ | Gate 2 blind summary |
|---|---:|---|---:|---:|---:|---|---:|---:|---:|
| `tf_vw9` baseline | False | `1f4dd8f2bc33` | PASS | PASS | PASS | 0.005316 / 0.230410 | 0.105039 | 0.021598 | 0.080599 |
| `m1_logradial` | False | `741c3fce2d05` | PASS | FAIL | PASS | 0.002137 / 0.247199 | 0.096327 | 0.009852 | 0.068332 |
| `m1_softswitch` | False | `741c3fce2d05` | PASS | FAIL | PASS | 0.002185 / 0.248550 | 0.096323 | 0.011886 | 0.068316 |
| `m1_gea2_quartic` | False | `35cd23f98729` | PASS | FAIL | FAIL | 0.049189 / 0.265884 | 0.105114 | 0.005886 | 0.085850 |
| `m2_danskin_tf_collapse` | True | `c4e27cceabc3` | PASS | FAIL | FAIL | 0.074829 / 0.486228 | 0.116367 | 0.104280 | 0.113863 |

Gate-0 exact-law metrics for the Worker-1/2 candidates:

| candidate | scaling max rel. | size abs. | derivative rel. | UEG max rel. | adversarial inf $v_P^{\rm schema}$ |
|---|---:|---:|---:|---:|---:|
| `m1_logradial` | $3.37\times10^{-16}$ | 0 | $6.85\times10^{-13}$ | $3.56\times10^{-16}$ | $-1.246\times10^6$ |
| `m1_softswitch` | $3.37\times10^{-16}$ | 0 | $6.09\times10^{-13}$ | $3.56\times10^{-16}$ | $-1.246\times10^6$ |
| `m1_gea2_quartic` | $5.06\times10^{-16}$ | 0 | $3.86\times10^{-13}$ | $3.56\times10^{-16}$ | $-1.964\times10^5$ |
| `m2_danskin_tf_collapse` | $3.37\times10^{-16}$ | 0 | $3.66\times10^{-13}$ | $\sim3.6\times10^{-16}$ | 0 |

### Worker-1 Gate-1 diagnosis and candidate metrics

The three revisions addressed switch stiffness and tail conditioning while
using `verifier.operators` throughout:

- `m1_logradial`: $u=\log(\rho+\epsilon)$, exact standardized adjoint. Gate 1
  FAIL (He maxiter 1500; Be T error 1.001 vs baseline 0.578; Ne density $L^2$
  4.827 vs baseline 2.659). Diagnostic Gate 2 PASS.
- `m1_softswitch`: $\delta=10^{-4}$ switch conditioning, sqrt-amplitude channel.
  Best He kinetic error 0.00153 and He density $0.02236$ vs baseline $0.436$,
  but all three atoms hit maxiter; Be/Ne errors remain. Diagnostic Gate 2 PASS.
- `m1_gea2_quartic`: $T_s=\int[(1-\frac89g)\tau_{\rm vW}+g\tau_{\rm TF}]d^3r$,
  $g=1/[1+(\eta/\eta_c)^4]$, joining the exact one-orbital vW endpoint to
  TF+vW/9 at $g=1$. Ne converges and density improves to 3.688, but Be kinetic
  error 1.118 and diagnostic Gate 2 worsen. No candidate passes Gate 1.

The key quantitative diagnosis is that the nonlocal adjoint's effective vW
coefficient drops to $0.0538$ on Ne (below GEA2 $1/9$), while Be is in the
opposite regime with $c_{\rm vW}^{\min}=0.2781$; one gate cannot satisfy both
with accurate SCF potentials.

## 4. Be/Ne radial shell analysis (train only)

$n(r)=4\pi r^2\rho_{\rm SCF}(r)$ from the same Gate-1 radial SCF solutions:

| system / model | principal peaks $(r/\mathrm{Bohr},\, n(r))$ | L shell? |
|---|---|---|
| Be frozen KS reference | (0.2695, 3.9226), (2.0431, 0.8005) | yes, at 2.043 Bohr |
| Ne frozen KS reference | (0.1034, 10.8277), (0.6523, 7.8761) | yes, at 0.652 Bohr |
| Be `m1_logradial` | (0.2849, 3.1837) | no |
| Ne `m1_logradial` | (0.1779, 8.3319) | no |
| Be `m1_softswitch` | (0.2775, 3.1858) | no |
| Ne `m1_softswitch` | (0.1733, 8.3827) | no |
| Be `m1_gea2_quartic` | (0.2924, 3.4512) | no |
| Ne `m1_gea2_quartic` | (0.1602, 9.5290) | no |
| Be `m2_danskin_tf_collapse` | (0.2372, 2.7124); diffuse (3.4218, 0.4476) | no (remote tail only) |
| Ne `m2_danskin_tf_collapse` | (0.1688, 8.7699); diffuse (3.6056, 0.7129) | no (remote tail only) |

None of the Round-4 candidates recovers the distinct L-shell maximum at
2.043 Bohr (Be) or 0.652 Bohr (Ne). The small remote maxima for pure TF are
diffuse tail features at $n\approx0.45$–$0.71$, not physical L shells.

## 5. Gate 3 budget and limitations

- `runs/round4/gate3_budget.json` remains `entries: []`; `0 / 3` slots used.
  No candidate strictly passed Gates 0, 1, and 2, so no Gate-3 call was earned.
- Worker 2's theorem shows that an honest global claim of verifier-schema
  $v_s-v_{\rm TF}\ge0$ plus exact UEG/TF forces pure TF; useful non-TF accuracy
  functionals must instead claim physical Pauli positivity or weaken exact UEG
  enforcement.
- Worker 3's theorem settles the thermodynamic-limit $L^{5/3}$-continuous
  version of the Cone-monotonicity obstruction, but explicitly leaves
  affine-Gateaux-without-continuity and strong-kinetic-topology functionals open.
- Worker 1's nonlocal-gate repair improves frozen 3D Gate-2 performance and
  diagnoses Be/Ne SCF failure, but no candidate passes Gate 1 or generates
  realistic K/L shell structure.
- All Round-4 candidates have zero empirical parameters and pass the standardized
  operator-import audit; no discretization-stencil gaming was used.
