# Project Instructions — KEDF Verifier

Before evaluating or proposing any orbital-free kinetic energy density
functional, read and follow [`ULTRAMATH_RULES.md`](ULTRAMATH_RULES.md).

Key standing constraints inherited by every round:

- **No runtime KS-DFT / no orbital-diagonalizing solver** inside agent runs.
  Ground truth is frozen read-only data under `reference_data/`.
- All candidate validation goes through:
  `python3 verifier/evaluate_candidate.py <candidate.py> --round <id> [--allow-gate3]`
- Gates 0–3 are strict, sequential, fail-fast blockers with hard time and RAM
  caps.  Every worker submission must include the machine-generated JSON report.
- Never accept constants fitted to benchmark densities or any candidate failing
  Gate 0 size consistency (the Round-2 NTF control is a permanent negative
  control).
- Workers may run Gates 0–1 during exploration; only the coordinator approves
  `--allow-gate3` for at most the top 2–3 structurally distinct candidates per
  round.  The persistent `runs/<round>/gate3_budget.json` ledger allows at most
  3 unique Gate 3 evaluations per round, deduplicated by numeric-constant-free
  symbolic structure.
- Blind systems are aggregate-only in reports and logs: no pointwise blind
  densities or per-system blind residuals.
