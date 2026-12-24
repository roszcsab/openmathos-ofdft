# Ultramath Rules — Orbital-Free KEDF Evaluation

These rules apply to every Ultramath worker and to the coordinator in this
repository.  They are binding, not advisory.  The machine-readable enforcement
lives in `verifier/evaluate_candidate.py` and `verifier/gate*.py`.

## 0. Non-negotiable compute boundary

- **No runtime Kohn–Sham DFT.**  Never invoke Quantum ESPRESSO, PySCF, or any
  other orbital-diagonalizing Kohn–Sham solver inside an agent run.  Ground
  truth is read-only frozen data under `reference_data/` produced offline.
- **No student-managed pseudopotential or basis-set DFT.**  OFDFT through DFTpy
  is the only SCF engine permitted, and only inside Gate 3 under the caps below.
- Gate timeouts, RAM caps, and Gate-3 iteration ceilings are hard limits; do not
  edit them to make a candidate pass.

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
   - 3D grid operators (matching Gate 2/3's periodic FFT convention, with
     automatic standardized 4th-order non-periodic handling for Gate 0 box
     checks): `grid3d_grad(f, grid)`, `grid3d_laplacian(f, grid)`,
     `grid3d_helmholtz_solve(rhs, ell2, grid)`, `grid3d_integrate(f, grid)`
     (plus `grid3d_div`, `grid3d_helmholtz_grad_dot`).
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
python3 verifier/evaluate_candidate.py <candidate.py> --round <round-id> [--allow-gate3]
```

Gates run sequentially in isolated subprocesses and write
`runs/<round>/<candidate>_report.json`:
- **Gate 0 failure** halts immediately before Gate 1 and Gate 2.
- **Diagnostic Gate 2 on Gate 0 pass:** whenever Gate 0 passes, Gate 1 runs and
  Gate 2 **also** runs even if Gate 1 fails (marked
  `PASS (diagnostic_after_gate1_fail)` or `FAIL (diagnostic_after_gate1_fail)`
  so 3D periodic/molecular static performance is always recorded).
- `overall` remains `FAIL` if either Gate 1 or Gate 2 fails, and **Gate 3
  (`--allow-gate3`) strictly requires Gate 0 PASS AND Gate 1 PASS AND Gate 2
  PASS**.

| Gate | Scope | Timeout | RAM cap |
|---|---|---:|---:|
| 0 | Exact laws, symbolic contract, UEG/TF, adversarial `v_P` | 15 s | 2 GB |
| 1 | 3D spherical atoms on 300-point log radial grid (`train`: He, Be, Ne; `blind`: Mg, Ar) | 20 s | 2 GB |
| 2 | Static frozen-3D post-KS evaluation (no SCF; clean `SKIPPED_NO_REF_DATA` when absent) | 30 s | 4 GB |
| 3 | Periodic 3D OFDFT SCF via DFTpy, only with `--allow-gate3` | 60 s per cell | 4 GB |

Gate 3 additionally enforces a maximum of 200 optimizer iterations per cell.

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
6. Adversarial positivity scan on sharp-curvature, heavy-tail, Round-1
   adversary, and narrow sharp-peak densities.  The sampled infima of physical
   `v_P = v_s - v_vW` and schema `v_TF_excess = v_s - v_TF` are logged
   separately as exact floats.  A candidate that sets `claims_vP_nonnegative`
   while $\inf v_P < -10^{-10}$, or sets `claims_vTF_excess_nonnegative` while
   $\inf v_{\mathrm{TF\_excess}} < -10^{-10}$, fails.

### Gate 1 requirements

- Closed-shell atoms on a 300-point logarithmic radial grid.
- Radial SCF must converge with finite densities and no energy oscillation.
- Once frozen radial Kohn–Sham references are populated, the candidate must
  beat the `TF + (1/9)vW` baseline on kinetic-energy error and radial-density
  L2 error.  Until references exist, Gate 1 records
  `SCF_ONLY_NO_REFERENCE_DATA`; that is not sufficient for final acceptance.

### Gate 3 budget and deduplication

- Gate 3 is disabled unless the coordinator passes `--allow-gate3` **and**
  Gates 0–2 have passed (Gate 2 `SKIPPED_NO_REF_DATA` is treated as cleared).
- The persistent ledger is `runs/<round>/gate3_budget.json`.  At most **3
  unique Gate 3 evaluations per Ultramath round** are permitted.
- Candidates are deduplicated by `structural_sha256` of the canonical symbolic
  expression with numeric constants erased.  Parameter sweeps or constant
  tweaks of an already-evaluated structural family are rejected without
  consuming another slot.

## 3. Anti-goodharting and blind-split rules

- Train systems (`reference_data/train/`): full error breakdowns, residuals,
  and static diagnostics may appear in reports.
- Blind systems (`reference_data/blind/`): reports and agent logs may contain
  **only aggregate pass/fail and a summary relative error**.  Never dump
  pointwise blind densities, per-atom blind errors, or per-atom blind residuals
  into a report, transcript, or message.
- Never fit candidate constants to benchmark densities.  Prefer zero empirical
  parameters; declare every parameter explicitly in
  `METADATA["empirical_parameters"]`.

## 4. Coordinator acceptance criteria

1. **Machine report required.**  Every worker submission must attach the
   machine-generated JSON report from `verifier/evaluate_candidate.py`.
   Self-reported prose numbers are rejected.
2. **No benchmark fitting, no size-consistency failure.**  Never accept a
   candidate whose constants were fitted to benchmark densities or that fails
   Gate 0 size consistency.  Round-2 NTF (`a(N)` gating) is a permanent negative
   control and must never be accepted.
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
