# Round-5 variable-field certificate: formal retirement and quarantine

## Decision

The archived Round-5 variable-screening **13/13 record is retired as current numerical evidence**. It is retained unchanged as a historical, v2-operator record. The byte-identical verification script returns **11/13** with the current v3.1 operators, failing exactly:

- `numeric_full_field_22Bohr_additivity_failure`
- `numeric_midplane_ell_growth_under_refinement`

Every numerical field nested under those two checks in the archived, current, fallback, and hybrid JSON files is quarantined as evidence. This includes objectives, additivity errors, optimizer status and iteration counts, gradients, screening lengths, reflection errors, mass errors, and refinement sequences. The corresponding variable-field claims in both frozen Round-5 reports are also quarantined. No frozen file was edited.

This decision does **not** retire the analytical scalar-envelope bound, the analytical reflection-symmetric planar midplane contradiction, the separate scalar check `numeric_21Bohr_scalar_supremum_size_consistency_obstruction`, the separate fixed-field check `numeric_vacuum_midplane_EL_contradiction`, or unrelated certificates. The remaining individual checks are not repackaged as a valid 13/13 variable-field certificate.

## Hash identity

| File | SHA-256 | Disposition |
|---|---|---|
| `round5_closing/worker1_vsp/verify_vsp_r5.py` | `57af4bfa86aa1177c5e4cf525401c8ece87853c06d9d52e1668b70c50f938f54` | Byte-frozen script; unchanged |
| `round5_closing/worker1_vsp/vsp_verification.json` | `d5bb2f398968ee8415347dec34c368fb465ac73f82ceb405b9d794cacb8c8229` | Archived 13/13; retired as current evidence |
| `round5_closing/worker1_vsp/verification_stdout.txt` | `28770f16470057c292c3cf54826d6be6e62c67b667f9b6b8ad430e8170af4f78` | Archived console record; historical only |
| `round5_closing/worker1_vsp/REPORT_WORKER1_R5.md` | `7bcaca2888d550809ac1259b88f9c55802b411015aae0b444f9dbbfb503fe622` | Sections 7 and 8 variable-field claims quarantined |
| `round5_closing/REPORT_R5.md` | `4c5e3a337cb3f880259e6feb50bf0866d26438e72fe476df95274d9dae7a1e77` | Section 1 item 4 and reliant scope wording quarantined |
| Current `verifier/operators.py` | `173e168c3af8c024c7f57b9177ee0764b02e5b83fed7bde95c69bce7f64ca359` | Current v3.1 control input; unchanged |
| Current `verifier/schema.py` | `003c19c37c8a463c0a16f0d2c1bd4056ded9cfb3be9ca2fca241219473d41f6d` | Current control input; unchanged |
| Current `verifier/_helmholtz_mg.so` | `195118d5298857f6384e7eec42866efc48d659d580d238b6ade5a4b219d4e545` | Default current C kernel; unchanged |
| v2 `verifier/operators.py` from commit `5368f4178bd529a6a184b1a9723f9258f45f561f` | `ecf3edaee00e4ffff51b1ed17f548b1aee5663742ccf3115ec404746444371d2` | Historical control input; copied only into member scratch |
| New `current/vsp_verification.json` | `5ba5eb9f2e014e2505bf8bea3da298d9c551d84385e1a0a9eb874030f1c44b3b` | Current 11/13 evidence |
| New `v2_control/vsp_verification.json` | `d5bb2f398968ee8415347dec34c368fb465ac73f82ceb405b9d794cacb8c8229` | Byte-identical to the archived JSON |

The complete input hash list, including the C source and both schemas, is in `frozen_input_hashes.json` and `quarantine.json`.

## Root-cause controls

All controls used the same script hash above, Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1, SymPy 1.14.0, and single-thread BLAS/OpenMP environment variables. Each run was separate. Full outputs and hashes are in `operator_controls.json` and the listed subdirectories.

| Control | Raw exit | Outcome | Failed checks | Interpretation |
|---|---:|---:|---|---|
| v2 scalar + v2 variable-field | 0 | 13/13 | none | Reproduces every archived JSON byte; SHA-256 equals the archive |
| current scalar + current variable-field, default C | 1 | 11/13 | both named checks | Current default result |
| repeat of current default C | 1 | 11/13 | both named checks | JSON byte-identical to the first current result |
| current operators, Python fallback (C loader disabled in a new wrapper) | 1 | 11/13 | both named checks | Not solely a C-binary effect |
| v2 scalar + current variable-field | 1 | 11/13 | both named checks | Variable-field solver change is sufficient to lose the archived outcome |
| current scalar + v2 variable-field | 1 | 12/13 | additivity check only | Scalar solver change also affects the branch-sensitive trajectory |

The v2-to-v3.1 operator upgrade is commit `5a9c88aeb7821334689b6807172dde18d623b4b9`; the archive was published later in commit `1ae9039698b9e7347bff9722b7a26659f276a24f`. The immediate root cause is therefore **unpinned imported operator implementations combined with optimizer branch sensitivity**, not a changed verification script. The exact original workstation environment is not recoverable from the archive, so this record does not claim to identify its original Python/SciPy build. It does establish that the v2 control exactly reproduces the archive and that the current implementation does not.

Current failing diagnostics, which are themselves quarantined and not evidence for a continuum claim, include base A/B/AB runs reaching 600 iterations with `optimizer_success=false`; midplane values `30.2912228131 -> 289.3269973008 -> 265.6888320612` with the latter two runs unsuccessful and nonmonotone; and continuation reflection error `10.8844019317`. By contrast, the historical v2 sequence is monotone. These differences explain why the archived numerical values cannot be reused as current evidence.

## Quarantined frozen prose

Without altering frozen bytes, this record supersedes the following specific claims for any current manuscript or audit:

1. `round5_closing/worker1_vsp/REPORT_WORKER1_R5.md`, Section 7 (“Unrestricted variable-field numerical test”) and Section 8's “13/13 checks PASS” statement.
2. `round5_closing/REPORT_R5.md`, Section 1 item 4 (“Variable-field numerics”) and any reliance on those values in its following Scope paragraph.
3. Any manuscript or audit statement that treats the archived 13/13 result as a passing current certificate, or that uses values from either failed check as numerical support.

`REFEREE_REPORT_R1.md` and `FINAL_SIGNOFF.md` are independent historical review/signoff documents and are not rewritten by this record. Generated audit reports should be regenerated after integration rather than manually edited.

## Reproduction and verification

From the repository root, after integrating this entire directory as the **new** path `manuscript_prb/checks/vsp_quarantine/`:

```bash
python3 -B manuscript_prb/checks/vsp_quarantine/verify_quarantine.py --repo "$PWD"
out=.scratch/vsp_current_$$
python3 -B manuscript_prb/checks/vsp_quarantine/run_control.py \
  --mode current --output-dir "$out"
```

The raw verifier's expected exit is 1. `run_control.py` exits zero only when that expected raw outcome and an output JSON are obtained; its zero exit is not a certificate pass. It requires a new output directory below `.ultramath/` or `.scratch/`, copies the frozen script there, fixes thread environment variables to 1, and never writes to the frozen script, JSON, reports, verifier, references, or candidates.

The historical and hybrid controls can be reproduced one at a time with `--mode v2`, `--mode current_python`, `--mode hybrid_v2scalar_currentfield`, or `--mode hybrid_currentscalar_v2field`. The v2 and hybrid modes read the v2 operator through `git show` from commit `5368f4178bd529a6a184b1a9723f9258f45f561f` and write any control copy only inside the new output directory. They require the repository's Git metadata. No Kohn-Sham calculation or package installation is involved.
