# Round 7 Worker 4 (m4): variational two-fluid / auxiliary-field lifting

## Outcome

Two diagnostic candidates are retained. **Neither passes Gates 1–2, neither
creates physical K/L shell peaks, and Gate 3 was not run.** Both have zero
empirical parameters, `claims_vP_nonnegative=False`, Schema-2.0 4-tuples,
`operator_import_check=OK`, exact Gate-0 scaling/additivity/FD/UEG checks, and
strictly positive sampled $T_P$ on every Gate 1–2 system.

The main positive result is a new closed-form curvature envelope with machine
Lindhard relative $L^2=0.0418831$ and Al error $2.2834\%$. Its stable version
converges all train atoms and greatly reduces radial $v_P$ variation. The main
negative result is that response-invisible kinetic/midpoint suppression still
leaves large atomic errors and destabilizes Be/Ne SCF.

**Compliance caveat:** the stable radial Schema-vW baseline does not satisfy
my additional independent radial FD test ($1.77\%$ and $1.66\%$). Gate-0 3D FD
is exact, but these are diagnostic mechanisms for Stage 2, not fully compliant
final KEDFs under the stricter radial-adjoint requirement.

## 1. Attained two-fluid envelope

For fixed dimensionless orthogonality cost $P$, use an auxiliary fraction
$\rho_1=f\rho$, $\rho_2=(1-f)\rho$ and minimize

$$J(f)=\frac{C_{TF}\rho^{5/3}}{A_0}\left[(1-f)^{5/3}+Pf\right].$$

Full vW is retained outside this bulk/overlap lifting. With
$P_0=(5/3)(2/5)^{2/3}$ and $A_0=(7/5)(2/5)^{2/3}$, stationarity gives

$$f=1-\frac25y^{3/2},\qquad y=P/P_0,$$

and the attained minimum is $\tau_{TF}F(y)$ with

$$F(y)=\frac{25y-4y^{5/2}}{21},\qquad F(1)=1,\qquad
F_y(1)=\frac57,\qquad F_{yy}(1)=-\frac57.$$

The fraction at the UEG is $f_0=3/5$. The analytic stationarity check has
maximum residual $2.22\times10^{-16}$. For the retained range $0<y<1.06$,
$F>0$ and the minimum is strictly interior.

## 2. Curvature channel and exact Lindhard constraints

Let $u=S_\ell\rho$, $q=1-\rho/u$, $y=e^{cq+dq^2}$, and

$$\ell^{-2}=\frac4\alpha k_F^2+2|\nabla\ln\rho|^2.$$

For a UEG perturbation, $q=(R-1)\delta\rho/\rho_0+O(\delta\rho^2)$ with
$R=(1+\alpha\eta^2)^{-1}$. The special identity $F_{yy}(1)=-F_y(1)$
cancels the $c^2q^2$ term. The resulting exact quadratic response is

$$\frac{K_s}{K_{TF}}=1+3\eta^2+\frac{15}{7}c(R-1)+\frac97d(R-1)^2.$$

Imposing exact GEA2, GEA4, high-q vW, and the high-q constant $-3/5$ gives

$$c\alpha=\frac{56}{45},\qquad 15c+9d=\frac{56}{45\alpha^2},$$
$$1-\frac{15}{7}c+\frac97d=-\frac35.$$

The stable large-$\alpha$ branch is

$$\alpha=\frac{5+2\sqrt6}{3},\qquad c=\frac{56}{15}(5-2\sqrt6),\qquad
d=\frac{28}{45}(48-20\sqrt6).$$

All constants therefore come from exact UEG/GEA/Lindhard limits, not atomic
or solid benchmarks. Positivity follows for $x=\eta^2>0$ from

$$K_s/K_{TF}-1=
\frac{x\left[\frac13+(\frac{8}{45}+\frac{2\alpha}{3})x+3\alpha^2x^2\right]}
{(1+\alpha x)^2}>0.$$

The multichannel candidate replaces $y$ by

$$y=\frac{\exp(cq+dq^2-16q^4)}{1+z^2},\qquad
z=S_\ell(\tau_{vW})/\tau_{TF}.$$

Both extra factors are invisible to quadratic UEG response. The midpoint
factor uses the filtered-packet scale $|q|=1/2$; no stronger cutoff was tuned
to H2. The kinetic derivative obeys
$|2z/(1+z^2)^2|\le3\sqrt3/8$, bounding its vW adjoint.

## 3. Machine Gate 0 results

| Quantity | `m4_twofluid_lindhard` | `m4_twofluid_curvature` |
|---|---:|---:|
| Structural SHA-256 | `9740febdca5ee472366aac55b388a445c2d858bcbc4817c0f596aaf48c8c732f` | `1b451a46512ea8203dc60b7e4c67d2b008e0c87eae38a39904e5ee553270fc43` |
| Empirical parameters | 0 | 0 |
| Coordinate scaling | $5.0564\times10^{-16}$ | $5.0564\times10^{-16}$ |
| 21-Bohr additivity | 0 | 0 |
| Gate-0 FD4 relative error | $1.18199\times10^{-12}$ | $1.47932\times10^{-12}$ |
| Lindhard relative $L^2$ | **0.04188310** | **0.04188308** |
| Low-q / crossover / high-q error | 0.147649 / 0.185025 / **0.00903135** | 0.147649 / 0.185025 / **0.00903128** |
| $\min K_s/K_{TF}$ | 1.018654 | 1.018654 |
| Sampled adversarial $\inf v_P$ | -0.80674 | -8.86056 |
| Gate 0 | **PASS** | **PASS** |

Neither structural hash duplicates prohibited `tf_vw9` SHA
`1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b`.

## 4. Gate 1 machine results

| Quantity | Response candidate | Multichannel candidate |
|---|---:|---:|
| He / Be / Ne static error | 78.12% / 72.74% / 52.06% | **36.66% / 31.77% / 16.15%** |
| Blind aggregate static error | 45.77% | **13.67%** |
| Train convergence | **all PASS** (490 / 39 / 1035 iterations) | He only (50); Be 19 and Ne 5 FAIL |
| Blind aggregate convergence | FAIL | FAIL |
| Mean normalized train density error | 2.11369 | 2.21873 |
| Blind aggregate SCF density $L^2$ | 0.56007 | 0.58449 |
| Static $vP_{TV}$ He / Be / Ne | **10.63 / 49.75 / 340.36** | 42.78 / 438.51 / 2655.70 |
| SCF $vP_{TV}$ He / Be / Ne | **8.12 / 31.37 / 130.06** | 354.64 / 2133.80 / 3422.52 |
| Minimum $T_P$ | +2.16294 Ha | +1.01488 Ha |
| Gate 1 | FAIL | FAIL |

The response candidate's static radial $vP_{TV}$ is far below Round-6
`tf_vw9` (179 / 1728 / 10016), but its energy and density errors remain
unacceptable.

## 5. Diagnostic Gate 2 machine results

| System / aggregate | Response candidate | Multichannel candidate |
|---|---:|---:|
| Al_fcc_4atom static error | **2.2834%** | **3.7631%** |
| Al $T_P$ / $vP_{\rm grad}$ / $\min v_P$ | 3.11281 / 522.79 / -2.878 | 3.06017 / 1038.89 / -4.227 |
| H2_box static error | 80.74% | **44.78%** |
| H2 $T_P$ / $vP_{\rm grad}$ / $\min v_P$ | 0.88667 / 258.42 / -52.41 | 0.49083 / 956.78 / -83.83 |
| Blind aggregate relative error | 77.78% | **40.03%** |
| Minimum $T_P$, all systems | +0.88667 Ha | +0.49083 Ha |
| Gate 2 | FAIL | FAIL |

Al improves over the 10.50% baseline and H2 is smoother than the baseline
$vP_{\rm grad}=7928.95$, but single-orbital errors dominate.

## 6. Train-only Be/Ne shell analysis

From `shell_analysis.json`, using $4\pi r^2\rho_{SCF}$:

- **Response candidate, converged:** Be has one peak at
  $(r,n)=(0.56248,2.25064)$; Ne has one at $(0.30017,8.30682)$.
- **References:** Be has peaks at $(0.26951,3.92263)$ and
  $(2.04310,0.80051)$; Ne at $(0.10344,10.82775)$ and
  $(0.65230,7.87609)$.
- The response candidate therefore produces **no K/L splitting**.
- The multichannel candidate is unconverged on Be/Ne; its two/three small
  grid extrema are not physical shell evidence.

## 7. Adjoint and numerical-hygiene limitation

`verify_adjoints.py` uses a nonzero-mean radial perturbation. The exact
sqrt-rho adjoint versions passed radial FD4 ($1.17\times10^{-11}$ and
$7.45\times10^{-11}$) but drove SCF potentials to $10^8$ total variation.
The stable versions use `vw_potential_radial` as the constant-unit baseline
and the discrete adjoint only for variable-coefficient corrections. They
converge much better, but the independent radial residuals are

- response: FD4 `21.72615969365428`, integral `21.34072273602463`,
  relative error `0.0177406851`;
- multichannel: FD4 `23.273735282280935`, integral `22.888298323172073`,
  relative error `0.0165610270`.

A smooth exact-adjoint/Schema blend restored FD4 accuracy but reintroduced
SCF oscillations. Stage 2 must repair this radial log/sqrt convention issue
rather than assume the stable candidates are fully adjoint-compliant.
The baseline log-energy transpose also caused $10^{12}$ Ha tail spikes and
must not be reused.

## 8. Artifacts and execution

Final candidate modules are in `round7_full_constructive/candidates/`.
Machine reports are `runs/round7/m4_twofluid_lindhard_report.json` and
`runs/round7/m4_twofluid_curvature_report.json`, generated only with

```bash
python3 verifier/evaluate_candidate.py <candidate> --round round7
```

No `--allow-gate3`, runtime KS solver, blind pointwise data, verifier edits,
reference-data edits, or prior-round overwrite was used.
