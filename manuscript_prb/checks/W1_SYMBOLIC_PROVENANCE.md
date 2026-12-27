# W1 symbolic-versus-executed provenance quarantine

## Disposition

**Quarantined:** the archived `exact_sha256` and `structural_sha256` values for
`w1_coercive_q4_filteredconvex` are reproducible digests of an erroneous frozen
`sympy_expression()` string. They are **not semantically valid canonical
identities and are not valid structural-deduplication evidence**. The candidate
and report file-byte SHA-256 values remain valid byte identities. No frozen
source, report, manifest, summary, runner, result, or ledger is edited by this
note, and no replacement symbolic hashes are issued.

This sidecar is the controlling metadata note for manuscript and citation
provenance. Frozen narrative reports that call the archived structural value
"canonical" or use it to claim distinctness must be read subject to this
quarantine.

## Exact discrepancy

| Item | Frozen declaration | Executed `_core` |
|---|---|---|
| Source | `round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py:68-77` | same file, `:108-237`, especially `:118-132` and `:151-158` |
| Partition coordinate | `Z=S1(tau_vW)/S1(tau_TF)` | on `U_active`, `Z=w_vw/U53_safe`, with `U53=TF_C3*max(U,0)^(5/3)` |
| Filtered amplitude | `U=u1` | `U` is assigned from the first pole solve `u=solve(rho_p,ell)`, hence $U=R_1\rho$ in the manuscript's active-cell notation |
| Curvature coordinate | `Q=1-rho/U` | on `U_active`, `Q=1-rho_p/U_safe` |

Here `w_vw = 0.5*gpsi2 = |grad sqrt(rho)|^2/2` is the **local** von Weizsäcker
kinetic-energy density $\tau_{\mathrm{vW}}$; `t_vw=integrate(w_vw)` is the
integrated energy and is not the numerator. `TF_C3` is
$C_{\mathrm{TF}}=(3/10)(3\pi^2)^{2/3}$. Thus the executed active-branch formula is

$$Z=\frac{\tau_{\mathrm{vW}}}{C_{\mathrm{TF}}U^{5/3}},\qquad U=R_1\rho,$$

not $S_1(\tau_{\mathrm{vW}})/S_1(\tau_{\mathrm{TF}})$. The source variable `ell`
stores the screening squared-length supplied to the resolvent solver; with
`BETA=0`, the first pole uses `ell=1/(A1*kf2)`. Outside `U_active`, the code uses
numerical zero/safe-denominator guards. Those masks are not Gâteaux derivatives
and are outside the active-cell formula claim.

An AST audit finds **no call to `sympy_expression()` anywhere in the candidate**.
In particular, numerical `_core` does not call the helper. This metadata mismatch
therefore does **not by itself prove that the archived numerical `_core` energies
or potentials are wrong**. Their separate domain, vacuum, nonperiodic,
public-radial-slot, and numerical-cap limitations remain as stated in the
manuscript.

## Archived symbolic hashes and byte identities

| Value | SHA-256 | Meaning / disposition |
|---|---|---|
| Candidate file bytes | `6f6178b3f4a597a5ee5d6b77fbfd07b61605e55e3159b6446bb754bab8f3c214` | Valid byte identity only |
| W1 report file bytes | `a01c7afd0897882b46ff864b2ce0b07e4db09877122425b1253db22ce636d793` | Valid byte identity only |
| Archived `exact_sha256` | `51079a2b0182d0cc94fc94b888c9054c1543d6787b883bbaab2e925434031a8b` | Reproduces SHA-256 of the erroneous helper string; **quarantined as semantic provenance** |
| Archived `structural_sha256` | `c94282f2a68a5547487a2edae1dbca9436a6b7d1c388295e82abf6b338f75bd6` | Reproduces `SHA256("kedf-structure-v1:" + number_free_helper_string)`; **quarantined as semantic and deduplication evidence** |

The exact digest is over the verbatim 375-character helper return string. The
structural digest uses the schema's whitespace normalization and numeric-token
replacement. Both archived values were independently recomputed from the frozen
candidate without importing or executing it; both match the two symbolic copies
in the W1 report (`symbolic` and `gates.gate0.symbolic`), the Round-9 CSV row, the
runner expectations, and the external-results provenance. That agreement proves
**archived-record consistency, not formula correctness**.

## Affected frozen records (file-byte SHA-256)

| Frozen path | SHA-256 | Qualification |
|---|---|---|
| `round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py` | `6f6178b3f4a597a5ee5d6b77fbfd07b61605e55e3159b6446bb754bab8f3c214` | Contains both declarations; unchanged |
| `runs/round9/w1_coercive_q4_filteredconvex_report.json` | `a01c7afd0897882b46ff864b2ce0b07e4db09877122425b1253db22ce636d793` | Two archived symbolic copies; unchanged |
| `round9_nonlocal_breakthrough/summary_r9.csv` | `8f2f48046c919350f936fb4354e6d314dec543ade2f8dadb4cb897b0f9f07447` | W1 row repeats both symbolic digests; unchanged |
| `round9_nonlocal_breakthrough/worker1_coercive/machine_summary_w1.json` | `59acad288f5f911c3136a83637ab6fe02ec81510367cbe3333f01154ce5a7f74` | Repeats structural digest; unchanged |
| `round9_nonlocal_breakthrough/worker1_coercive/REPORT_W1.md` | `89dc9c54cf13bd0230b2f6f056ccbbf3f7bc65a31b34826d3e4161b447a46286` | Structural/distinctness narrative is semantically qualified by this note; unchanged |
| `round9_nonlocal_breakthrough/REPORT_R9.md` | `b1c313e4b703e45b9dd014f7225fa193730b552d25cdf5f2787eac0c1346acb2` | Full-fingerprint provenance narrative is semantically qualified by this note; unchanged |
| `external_validation_blps/run_blps_validation.py` | `90ee0d779458e87e78038bd24d9709b9a884999a7dfdb07e89bc650c1eb8b965` | `EXPECTED_FROZEN` and `matches_frozen_summary` check archive consistency only; unchanged |
| `external_validation_blps/results_blps.json` | `826da206d0a66cf51a024b28987b414258f97ce1bfd0efdbd59ce5bc65e10a87` | W1 provenance and `matches_frozen_summary=true` are not semantic validation; unchanged |
| `external_validation_blps/REPORT_BLPS_EXTERNAL.md` | `a9179c94da0d2947b2be4c0a7d59ccf9578a9d5e3976c8bc269059b63b3cc4ac` | "Canonical structural" / "Exact symbolic" columns are archived string digests, not validated identities; unchanged |
| `runs/round9/gate3_budget.json` | `c38296e1c995f28f629bc99c2f6cc6f0dd66010c8a2d572a1175dd2994162b2a` | Contains no W1 entry; unchanged |
| `verifier/schema.py` | `003c19c37c8a463c0a16f0d2c1bd4056ded9cfb3be9ca2fca241219473d41f6d` | Pins hash derivation mechanism; unchanged |
| `verifier/evaluate_candidate.py` | `232c745d3a9349b379ff26ea0893a5d4367ed6697dd87040c38bc0c5cf735486` | Pins Gate-3 deduplication mechanism; unchanged |

## Gate-3 consequence and limit of the evidence

The archived W1 report records `gate3.status=SKIPPED_DISABLED` with reason
`allow_gate3_not_passed`; its embedded budget snapshot has zero used entries.
The current `runs/round9/gate3_budget.json` contains slots for `synth_nl_a`,
`w2_windowed_vw_reg`, and `synth_nl_b`, and **no W1 entry**. The Round-9 CSV likewise
records `SKIPPED_DISABLED` and an empty W1 budget slot.

Accordingly, **no Gate-3 budget or outcome change is demonstrated**. This audit
does not reconstruct the historical counterfactual that would have followed from
a corrected fingerprint, and it does not revalidate any deduplication decision.
A future source correction requires a new, unfrozen candidate version, newly
generated reports and hashes, and a fresh deduplication/budget review; it must not
overwrite this archive.

## Required manuscript interpretation

Use the following meaning consistently in metadata, provenance tables, citations,
the appendix, limitations, constructions, and the change log:

> For W1, file-byte SHA-256 values identify the frozen bytes only. The archived
> exact and structural symbolic hashes digest a helper string whose $Z$ differs
> from executed `_core`; they are quarantined as semantic canonical-identity and
> deduplication evidence. The executed active-cell formula is
> $Z=\tau_{\mathrm{vW}}/(C_{\mathrm{TF}}U^{5/3})$ with $U=R_1\rho$. The helper is
> not called by `_core`, so this mismatch alone does not invalidate the archived
> numerical outputs. W1 was not evaluated in the structural-evaluation gate, and
> no structural-evaluation budget or outcome change is demonstrated. Frozen
> records are unchanged and no replacement symbolic hashes are issued.

The machine-readable companion is `W1_SYMBOLIC_PROVENANCE.json`. The read-only
verification script and original audit output are retained in the swarm member
record. The manuscript audit must check both the digest reproduction and the
quarantine language; a hash-match check alone is insufficient.
