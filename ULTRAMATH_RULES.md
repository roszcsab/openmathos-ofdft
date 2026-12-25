# Ultramath Rules — Orbital-Free KEDF Evaluation

These rules apply to every Ultramath worker and to the coordinator in this
repository.  They are binding, not advisory.  The machine-readable enforcement
lives in `verifier/evaluate_candidate.py` and `verifier/gate*.py`.

## 0. Non-negotiable compute boundary

- **No runtime Kohn–Sham DFT.**  Never invoke Quantum ESPRESSO, PySCF, or any
  other orbital-diagonalizing Kohn–Sham solver inside an agent run.  Ground
  truth is read-only frozen data produced offline:
  - `reference_data/` (legacy all-electron suite `--suite legacy_atoms`, 9
    SHA-256 verified files; never modified).
  - `reference_data_lpp/` (local-pseudopotential solids & clusters suite
    `--suite solids_v3`, 40 SHA-256 verified files locked read-only with
    `chmod -R a-w`, plus read-only control baselines `baselines_solids_v3.json`
    and `wt_bulk_ceiling_ref.json`).
  Strict SHA-256 manifest verification runs before any gate executes.
- **No student-managed pseudopotential or basis-set DFT.**  OFDFT through
  DFTpy 2.2.0 is the only SCF engine permitted, and only inside the verifier
  gates under the hard caps below (Gate 3 under `--suite legacy_atoms`;
  Gates 2 and 3 under `--suite solids_v3`).
- Gate timeouts, RAM caps, and optimizer iteration ceilings are hard limits; do
  not edit them to make a candidate pass.

## 1. Mandatory candidate interface

Every candidate module must export:

1. `METADATA`: dict containing `name`, `empirical_parameters` (an explicit list;
   use `[]` when there are none), `locality` (`local`, `semilocal`, or
   `nonlocal`), and optionally `claims_vP_nonnegative` (physical Pauli
   $v_P = v_s - v_{\mathrm{vW}} \ge 0$), `claims_vTF_excess_nonnegative`
   (schema TF-excess $v_s - v_{\mathrm{TF}} \ge 0$), and `is_baseline_control`.
2. `sympy_expression()`: canonical SymPy expression or structural signature.
   It is used for symbolic checks and SHA-256 structural deduplication.
3. `eval_1d_radial(r, rho)` and `eval_3d_grid(rho, grid)`, each returning a
   4-tuple `(T_s, v_s, v_P, v_TF_excess)` (schema `2.0`):
   - `T_s`: total kinetic energy (Ha).
   - `v_s`: total kinetic potential $\delta T_s / \delta \rho$.
   - `v_P`: **physical Pauli potential** $\delta T_P / \delta \rho = v_s - v_{\mathrm{vW}}$
     where $T_P = T_s - T_{\mathrm{vW}}$ and $v_{\mathrm{vW}} = -\nabla^2\sqrt{\rho}/(2\sqrt{\rho})$
     (on a uniform electron gas $v_{\mathrm{vW}} = 0$, so $v_P = v_{\mathrm{TF}} > 0$).
   - `v_TF_excess`: **Thomas–Fermi excess (schema) potential** $v_s - v_{\mathrm{TF}}$
     (on a uniform electron gas $v_{\mathrm{TF\_excess}} = 0$).
   Legacy 3-tuple returns are rejected so physical Pauli and TF-excess schema
   checks are never conflated.
4. **Standardized numerical operators (mandatory for Round 4+ candidates):**
   Every Round 4+ candidate MUST import its radial and 3D differential,
   integration, and Helmholtz operators from `verifier.operators` rather than
   implementing custom finite-difference, spline, or quadrature stencils for
   $\nabla\rho$ and $\nabla^2\rho$:
   - Radial log-grid operators (matching Gate 1's exact grid convention):
     `radial_grad(f, r)`, `radial_laplacian(f, r)`, `radial_integrate(f, r)`
     (plus exact discrete $W$-adjoint and Helmholtz helpers `radial_weights`,
     `radial_grad_adjoint`, `radial_divergence`, `radial_laplacian_adjoint`,
     `radial_helmholtz_solve`, `radial_helmholtz_grad_dot`).
   - 3D grid operators (matching Gate 2/3's periodic zero-Nyquist rFFTN
     convention, with automatic standardized 4th-order non-periodic handling
     for Gate 0 box checks): `grid3d_grad(f, grid)`, `grid3d_laplacian(f, grid)`,
     `grid3d_helmholtz_solve(rhs, ell2, grid)`, `grid3d_integrate(f, grid)`
     (plus `grid3d_div`, `grid3d_helmholtz_grad_dot`). As of verifier `v3.1`,
     periodic spectral operators use real-to-complex `rfftn`/`irfftn` (sharing
     one forward `rfftn` across all 3 gradient components), and spatially
     varying `grid3d_helmholtz_solve` uses strictly stateless, deterministic,
     SPD-preconditioned finite-volume Multigrid-PCG (geometric-scaled $2^3$
     aggregation V-cycle with symmetric Chebyshev-2 smoother and exact coarsest
     Cholesky via `verifier/_helmholtz_mg.so`, with pure-Python fallback)
     preserving the exact 7-point finite-volume operator to `< 1e-11`.
   - Custom spline derivatives (`scipy.interpolate.CubicSpline`, etc.), custom
     finite-difference matrices, or trapezoidal-in-$r$ radial integrals designed
     to shift discretization error are strictly prohibited (legacy controls in
     `verifier/controls/` are exempt).  `evaluate_candidate.py` statically
     audits candidate imports and records `operator_import_check` in report
     metadata.

See `verifier/schema.py` and `verifier/operators.py` for the exact radial/grid
conventions and units (atomic units: Hartree and Bohr).

## 2. Four-gate funnel and hard caps

Run only through the single entry point:

```bash
python3 verifier/evaluate_candidate.py <candidate.py> --round <round-id> [--suite legacy_atoms|solids_v3] [--allow-gate3]
```

Two suites are supported (verifier `v3.1`, schema `2.0`):
- `--suite legacy_atoms` (default): Rounds 1–7 all-electron radial atoms +
  frozen-3D static benchmark against `reference_data/`.
- `--suite solids_v3`: Local-pseudopotential periodic solids and finite vacuum
  clusters against read-only `reference_data_lpp/`, with full 3D DFTpy 2.2.0
  equilibrium SCF in Gate 2 and 7-point Birch–Murnaghan EOS curves in Gate 3.

Gates run sequentially in isolated subprocesses and write
`runs/<round>/<candidate>_report.json`:
- **Reference integrity failure** halts before any candidate code runs.
- **Gate 0 failure** halts immediately before Gate 1 and Gate 2.
- **Diagnostic Gate 2 on Gate 0 pass:** whenever Gate 0 passes, Gate 1 runs and
  Gate 2 **also** runs even if Gate 1 fails (marked
  `PASS (diagnostic_after_gate1_fail)` or `FAIL (diagnostic_after_gate1_fail)`
  so 3D periodic/cluster performance is always recorded).
- `overall` remains `FAIL` if either Gate 1 or Gate 2 fails, and **Gate 3
  (`--allow-gate3`) strictly requires Gate 0 PASS AND Gate 1 PASS AND Gate 2
  PASS**.

### Hard caps by suite

**`--suite legacy_atoms`** (all-electron, `reference_data/`):

| Gate | Scope | Timeout | RAM cap |
|---|---|---:|---:|
| 0 | Exact laws, symbolic contract, UEG/TF, UEG Lindhard response, adversarial `v_P` | 15 s | 2 GB |
| 1 | 3D spherical atoms on 300-point log radial grid (`train`: He, Be, Ne; `blind`: Mg, Ar) | 20 s | 2 GB |
| 2 | Static frozen-3D post-KS evaluation (no SCF; clean `SKIPPED_NO_REF_DATA` when absent) | 30 s | 4 GB |
| 3 | Periodic 3D OFDFT SCF via DFTpy, only with `--allow-gate3` | 60 s per cell | 4 GB |

**`--suite solids_v3`** (local-PP periodic solids & vacuum clusters, `reference_data_lpp/`):

| Gate | Scope | Timeout | RAM cap |
|---|---|---:|---:|
| 0 | Exact laws, $\rho_0$-free size consistency, UEG/TF, UEG Lindhard, adversarial `v_P`, hard `operator_import_check: OK` | 20 s | 2 GB |
| 1 | Frozen local-PP KS static $T_s$, exact local Euler residual, $T_s \ge T_{\mathrm{vW}}$, `vP_grad_L2` (`4` train + `4` blind eq. grids) | 30 s | 4 GB |
| 2 | Full 3D DFTpy 2.2.0 equilibrium SCF (frozen `v_loc`, LDA-PZ XC, `E_ewald`) on all `4` train + `4` blind grids incl. vacuum clusters | 60 s per system | 4 GB |
| 3 | Full 3D DFTpy 2.2.0 7-point Birch–Murnaghan EOS (`2` train + `2` blind curves), only with `--allow-gate3` | 180 s per EOS | 4 GB |

Both suites enforce a maximum of **200 optimizer iterations** per SCF system/cell.

### Gate 0 blockers (binary pass/fail, no weighted scoring)

1. Coordinate scaling: `T_s[rho_lambda] = lambda^2 T_s[rho]` to relative error
   `< 1e-10`.
2. Size consistency for two smooth compactly supported densities separated
   beyond the finite-difference stencil cutoff:
   `|T_s[rho_A + rho_B] - T_s[rho_A] - T_s[rho_B]| < 1e-10`.  Any global
   particle-number gating that breaks additivity fails immediately.
3. Functional derivative exactness: centered 4th-order directional finite
   difference matches the integral of `v_s` against the variation, including
   nonzero-mean variations, to relative error `< 1e-10`.
4. Potential decomposition consistency: on both a smooth inhomogeneous
   periodic 3D density and a smooth 1D radial interior, the physical Pauli
   slot matches `v_P = v_s - v_vW` (`< 1e-3` relative to `v_vW`) and the
   schema slot matches `v_TF_excess = v_s - v_TF` (`< 1e-10`).  Conflating
   `v_P` with `v_s - v_TF` fails immediately.
5. Exact 3D Thomas–Fermi / uniform-electron-gas limit on periodic grids with
   $N \ge 100$ particles: `T_s = T_TF`, `v_s = v_TF`, physical `v_P = v_TF`
   (since $v_{\mathrm{vW}} = 0$ on a uniform density), and schema
   `v_TF_excess = 0`, each to `< 1e-10`.
6. UEG Lindhard static linear-response & High-$q$ / Grid-Nyquist check (verifier
   `v2.1` / `v3.1`): on periodic cubic boxes at $\rho_0 = 1.0$
   ($k_F = (3\pi^2)^{1/3}$), extracts $\widehat{K}_s^{\mathrm{cand}}(q)$ at 10
   wavevectors spanning $\eta = q/(2k_F) \in [0.1, 3.0]$ via centered potential
   perturbation ($\varepsilon = 10^{-4}$) and compares against exact 3D Lindhard
   $\widehat{K}_s^{\mathrm{exact}}(\eta) = (\pi^2/k_F)/F_{\mathrm{Lind}}(\eta)$.
   Also probes the highest active discrete wavevectors at representative grid
   spacing $h = 0.35$ Bohr ($\rho_0 = 1.0$) on both an odd $11^3$ periodic box
   (axial $(k_{\max},0,0)$ and corner $(k_{\max},k_{\max},k_{\max})$) and an
   even $12^3$ periodic box (exact axial $(-1)^i$ and corner $(-1)^{i+j+k}$
   Nyquist checkerboard modes, catching signed multi-pole Pauli instabilities
   masked by $+K_{\mathrm{vW}}$ on odd grids).
   **Hard stability blockers:** fails immediately if
   $\min_\eta \widehat{K}_s^{\mathrm{cand}}(\eta) \le 0$
   (`ueg_lindhard_linearly_unstable`) **or** if
   $\min_{\mathbf{q}_{\mathrm{hi}}} \widehat{K}_s^{\mathrm{cand}}(\mathbf{q}_{\mathrm{hi}})/K_{\mathrm{TF}} \le 0$
   (`ueg_highq_nyquist_instability`). Logs legacy `lindhard_rel_L2_error`,
   pointwise-relative `lindhard_pointwise_rms_rel_error`,
   `lindhard_max_rel_error_eta_le_1` ($\eta \le 1.0$),
   `lindhard_low_q_rel_error` ($\eta \le 0.5$), `lindhard_crossover_rel_error`
   ($\eta \in [0.5, 1.5]$), `lindhard_high_q_rel_error` ($\eta > 1.5$),
   `min_Ks_over_TF`, and `min_Ks_over_TF_highq_nyquist`.
7. Adversarial positivity scan on sharp-curvature, heavy-tail, Round-1
   adversary, and narrow sharp-peak densities.  The sampled infima of physical
   `v_P = v_s - v_vW` and schema `v_TF_excess = v_s - v_TF` are logged
   separately as exact floats.  A candidate that sets `claims_vP_nonnegative`
   while $\inf v_P < -10^{-10}$, or sets `claims_vTF_excess_nonnegative` while
   $\inf v_{\mathrm{TF\_excess}} < -10^{-10}$, fails.

### Gate 1 requirements (verifier `v2.1`)

- Closed-shell atoms on a 300-point logarithmic radial grid (`train`: He, Be,
  Ne; `blind`: Mg, Ar).
- `tf_vw9.py` passes as `baseline_control: true` (its exact-bound violations
  and smoothness diagnostics are still logged).
- When frozen radial Kohn–Sham references are populated, every non-baseline
  candidate must satisfy **all four** conditions to PASS Gate 1:
  1. Monotone, finite SCF convergence (`converged == True`, no NaN/blowup) on
     all 3 train atoms (`He, Be, Ne`) and both blind atoms (`Mg, Ar`).
  2. Static $T_s$ relative error `< 0.03` (3% physical ceiling) on each train
     atom **and** blind aggregate `mean_static_T_rel_error < 0.03`.
  3. **Strictly beats `tf_vw9` on SCF density accuracy:** mean normalized train
     SCF density error
     $\frac{1}{3}\sum_{a\in\{\mathrm{He,Be,Ne}\}}\|\rho_a^{\mathrm{cand}}-\rho_a^{\mathrm{ref}}\|_2 / \|\rho_a^{\mathrm{base}}-\rho_a^{\mathrm{ref}}\|_2 < 1.0$
     **and** blind aggregate `mean_scf_density_rel_L2` strictly less than
     `tf_vw9`'s baseline (`0.230410`).
  4. Physical energy lower bound $T_s \ge T_{\mathrm{vW}}$ ($T_P = T_s - T_{\mathrm{vW}} \ge -10^{-10}$,
     evaluated with standardized $\sqrt{\rho}$ `verifier.operators`) holds on
     all evaluated atoms; `min_T_P_over_systems` is logged and violations are
     flagged.
- Smoothness diagnostic: `vP_total_variation` (interior `[8:-8]` radial total
  variation of physical $v_P$) is logged on Gate 1 train atoms.  Until
  references exist, Gate 1 records `SCF_ONLY_NO_REFERENCE_DATA`; that is not
  sufficient for final acceptance.

### Gate 2 requirements (verifier `v2.1`)

- Static evaluation on frozen 3D grids (`train`: `Al_fcc_4atom`, `H2_box`;
  `blind`: aggregate-only).  Non-baseline candidates must strictly beat
  `tf_vw9` on static $T_s$ relative error **and** satisfy the physical lower
  bound $T_P = T_s - T_{\mathrm{vW}} \ge -10^{-10}$ across all reference
  densities (`min_T_P_over_systems` logged and violations flagged).
- Smoothness diagnostic: `vP_grad_L2` ($\|\nabla v_P\|_{L^2}$ via standardized
  `grid3d_grad` / `grid3d_integrate`) is logged on Gate 2 train grids.

### Verifier `v3.0` (`--suite solids_v3`) controls and gate requirements

#### Standard OF-DFT literature controls (`verifier/controls/`)

All `solids_v3` controls implement Schema `2.0` and use `verifier/operators.py`:
- `tf_vw9.py` — Thomas–Fermi plus $\frac{1}{9}$ von Weizsäcker (`GEA2`, zero
  empirical parameters).  Baseline control (`PASS` Gates 0–3).
- `lkt.py` — Luo–Karasiev–Trickey (2018):
  $T_s = T_{\mathrm{vW}} + \int \tau_{\mathrm{TF}}\operatorname{sech}(1.3\,s)\,d^3r$
  (standard semilocal OF-DFT baseline in DFTpy, 1 empirical parameter).
  Baseline control (`PASS` Gates 0–3).
- `wt_bulk_ceiling.py` — Wang–Teter (1992) reciprocal-space Lindhard kernel
  evaluated at cell-average density $\rho_0 = N/V$.  Logged strictly as a
  **non-size-consistent bulk reference ceiling**; **must FAIL Gate 0** on the
  21-Bohr size-consistency check due to global $\rho_0$-dependence.  Its
  bulk-only DFTpy equilibrium and EOS numbers are stored read-only in
  `reference_data_lpp/wt_bulk_ceiling_ref.json` and summarized in
  `reference_data_lpp/baselines_solids_v3.json` for honest comparison.
- `ntf_r2_control.py` — Round-2 $a(N)$-gated negative control; **must FAIL fast
  at Gate 0** (`size_consistency_failure`).

#### Gate 0 (`--suite solids_v3`, 20 s, 2 GB)

- Enforces all 7 mathematical blockers above (coordinate scaling `< 1e-10`,
  21-Bohr $\rho_0$-free size consistency `< 1e-10`, FD4 directional derivative
  `< 1e-10`, Schema `2.0` 4-tuple decomposition, exact 3D UEG/TF at
  $N \ge 204.8$, strictly positive UEG Lindhard response over
  $\eta \in [0.1, 3.0]$ and at high-$q$/grid-Nyquist $h = 0.35$ Bohr,
  adversarial positivity) **plus** hard enforcement of
  `operator_import_check.compliant == True` (`status == "OK"` for non-controls;
  candidates without `verifier.operators` imports fail Gate 0 with
  `operator_import_check_failed`).

#### Gate 1 (`--suite solids_v3`, 30 s, 4 GB)

- Frozen local-pseudopotential KS static evaluation across all `train`
  equilibrium grids (`Al_fcc`, `Al_bcc`, `Si_diamond`, `Al4_cluster_box`) and
  `4` `blind` equilibrium grids (including a vacuum box; blind outputs are
  strictly aggregate).
- Logs static $T_s$ relative error, **exact local Euler potential residual**
  $\|v_s + v_{\mathrm{loc}} + v_H + v_{xc} - \mu\|_{L^2}$ (shifted by mean
  chemical potential, plus density-weighted RMS), physical lower bound
  $T_P = T_s - T_{\mathrm{vW}} \ge -10^{-10}$ (`min_T_P_over_systems`), and
  `vP_grad_L2`.
- **Pass criteria (non-baseline):** $T_s \ge T_{\mathrm{vW}}$ on all evaluated
  systems, finite potentials everywhere, **and** strictly beats `tf_vw9` on
  both mean `train` static $T_s$ relative error (`< 0.064666`) and aggregate
  `blind` static $T_s$ relative error (`< 0.065322`).

#### Gate 2 (`--suite solids_v3`, 60 s per system, 4 GB, max 200 optimizer iters)

- Full 3D self-consistent **DFTpy 2.2.0** density optimization (`LBFGS`) using
  the frozen `v_loc` 3D grid, LDA-PZ exchange–correlation (`libxc=False`), and
  `E_ewald` from `reference_data_lpp/` on all `4` `train` and `4` `blind`
  equilibrium systems (including both vacuum clusters).
- Computes converged OF-DFT total energy error $|\Delta E_{\mathrm{tot}}|$
  (meV/atom), density error
  $D_0 = \frac{100}{2N}\int |\rho_{\mathrm{OF}} - \rho_{\mathrm{KS}}|\,d^3r$
  (%), `Al` phase difference $\Delta E_{\mathrm{bcc-fcc}}$ (meV/atom),
  iteration count, and energy monotonicity.
- Runs diagnostically whenever Gate 0 passes (even if Gate 1 fails).
- **Pass criteria (non-baseline):** Monotone finite convergence on all `train`
  and `blind` systems (including both vacuum clusters), **and** strictly beats
  **both `tf_vw9` and `lkt`** on aggregate `train` and `blind` SCF density
  error $D_0$ (`train < 4.3319%`, `blind < 3.3058%`) **and** total energy
  error $|\Delta E_{\mathrm{tot}}|$ (`train < 1259.07 meV/atom`,
  `blind < 1764.35 meV/atom`), loaded from
  `reference_data_lpp/baselines_solids_v3.json`.

#### Gate 3 (`--suite solids_v3`, `--allow-gate3`, 180 s per EOS, 4 GB, max 200 iters/point)

- Strictly requires **Gate 0 PASS AND Gate 1 PASS AND Gate 2 PASS**, plus
  coordinator `--allow-gate3` and a free slot in the 3-unique-SHA/round ledger.
- Runs 7-point volume curves in DFTpy 2.2.0 on `Al_fcc` and `Si_diamond`
  (`train`) and `2` `blind` periodic solids, fitting 3rd-order Birch–Murnaghan
  $V_0$ (% error), $B_0$ (% error in GPa), and $E_0$ (meV/atom).  Blind EOS
  results are reported strictly as aggregate means without per-system curves or
  identifiers.

### Gate 3 budget and deduplication

- Gate 3 is disabled unless the coordinator passes `--allow-gate3` **and**
  Gates 0–2 have passed (under `--suite legacy_atoms`, Gate 2
  `SKIPPED_NO_REF_DATA` is treated as cleared).
- The persistent ledger is `runs/<round>/gate3_budget.json`.  At most **3
  unique Gate 3 evaluations per Ultramath round** are permitted.
- Candidates are deduplicated by `structural_sha256` of the canonical symbolic
  expression with numeric constants erased.  Parameter sweeps or constant
  tweaks of an already-evaluated structural family are rejected without
  consuming another slot.

## 3. Anti-goodharting and blind-split rules

- Train systems (`reference_data/train/`, `reference_data_lpp/train/`): full
  error breakdowns, residuals, and static/SCF/EOS diagnostics may appear in
  reports.
- Blind systems (`reference_data/blind/`, `reference_data_lpp/blind/`):
  reports and agent logs may contain **only aggregate pass/fail and summary
  errors**.  Never dump pointwise blind densities, per-system blind errors,
  per-system blind EOS curves, or per-system blind residuals into a report,
  transcript, or message.
- Never fit candidate constants to benchmark densities.  Prefer zero empirical
  parameters; declare every parameter explicitly in
  `METADATA["empirical_parameters"]`.

## 4. Coordinator acceptance criteria

1. **Machine report required.**  Every worker submission must attach the
   machine-generated JSON report from `verifier/evaluate_candidate.py`.
   Self-reported prose numbers are rejected.
2. **No benchmark fitting, no size-consistency failure.**  Never accept a
   candidate whose constants were fitted to benchmark densities or that fails
   Gate 0 size consistency.  Both `ntf_r2_control.py` ($a(N)$ gating) and
   `wt_bulk_ceiling.py` ($\rho_0 = N/V$ bulk ceiling) are non-size-consistent
   controls that fail Gate 0 and must never be accepted as valid KEDFs.
3. **Exploration separated from heavy validation.**  Workers may freely run
   Gates 0–2 during exploration (Gate 2 runs automatically whenever Gate 0
   passes, including diagnostically after a Gate 1 failure).  Only the
   coordinator approves `--allow-gate3` for the top 2–3 structurally distinct
   candidates per round, and the 3-slot per-round budget remains binding
   regardless of who invokes the CLI.
4. **Blind discipline.**  Workers do not inspect, request, or reconstruct
   pointwise blind reference data.  Coordinator reports blind results only as
   aggregates.
5. **No gate edits.**  Changing verifier thresholds, caps, reference data, or
   controls requires a separate infrastructure round; it is not a functional
   submission.
6. **Strict fail-fast.**  Do not re-run a failed candidate hoping for a
   different result, and do not bypass a gate by calling a later gate script
   directly.  The only supported entry point is `evaluate_candidate.py`.
7. **No stencil gaming (Round 4+).**  Every Round 4+ candidate must import
   differential, integration, and Helmholtz operators from `verifier.operators`
   (`operator_import_check.status == "OK"` in the machine report).  Reject any
   submission that modifies finite-difference/spline/quadrature stencils on an
   existing continuum functional to shift Gate 1 or Gate 2 errors.

## 5. Required artifacts for a worker solution

- The candidate module implementing `verifier/schema.py`.
- `runs/<round>/<candidate>_report.json` generated by the CLI.
- A concise note stating whether Gate 0 and Gate 1 passed, the structural
  SHA-256, empirical-parameter count, and (if applicable) coordinator-approved
  Gate 3 ledger slot.
