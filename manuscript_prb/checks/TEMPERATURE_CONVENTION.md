# BLPS temperature/entropy convention: evidence and quarantine record

**Intended non-frozen location:** `manuscript_prb/checks/TEMPERATURE_CONVENTION.md`  
**Member evidence:** `.ultramath/smy52ong4/m11/temperature_convention_evidence.json`  
**Audit script:** `.ultramath/smy52ong4/m11/audit_temperature_convention.py`  
**Status:** archive-only matched-ensemble alignment and dataset-wide converged-zero-$T$ relabeling are **infeasible**. The supported framing is an **unmatched-temperature, mixed-occupation, stored-internal-energy diagnostic convention**, with an explicit diamond-Si exception. No KS or OF-DFT calculation was run for this audit.

## 1. Frozen inputs and hashes

| File | SHA-256 |
|---|---|
| `reference_data_blps/manifest.json` | `38e9c3a702b38d24705cf2a313fef703d2d71f0d0926ff22d238b6ba72e9bad6` |
| `reference_data_blps/README.md` | `c7db83fc1322a90fba1cb502e15d6113376b238d8e2bc4536f9c5b0436998400` |
| `reference_generator_scripts/generate_blps_ks_references.py` | `0d093d0817cee1fe5f02e5c5ab039e0aefdbcb9ede210c5412bf1fa11865800c` |
| `external_validation_blps/run_blps_validation.py` | `90ee0d779458e87e78038bd24d9709b9a884999a7dfdb07e89bc650c1eb8b965` |
| `external_validation_blps/results_blps.json` | `826da206d0a66cf51a024b28987b414258f97ce1bfd0efdbd59ce5bc65e10a87` |
| `external_validation_blps/build_blps_report.py` | `68d5bda306e9274c23cf6ed8350949e6d533ab6e7881b328e5ac4cc82bc37c47` |
| `external_validation_blps/REPORT_BLPS_EXTERNAL.md` | `a9179c94da0d2947b2be4c0a7d59ccf9578a9d5e3976c8bc269059b63b3cc4ac` |

All **58/58** payload hashes named by the BLPS manifest match. These files were read only and must remain byte-identical.

## 2. What the fields actually mean

* NPZ internal energy: `E_total`; NPZ free energy: `free_energy_Ha`. No NPZ contains an `E_free` field.
* EOS point JSON internal/free fields: `E_total` and `E_free`. Each EOS top-level fitted `energies` array equals the point `E_total` values, **not** `E_free`.
* `occs` stores per-spin $f\in[0,1]$; electron and kinetic sums contain an explicit spin factor two.
* For smeared files, the generator uses $f=[1+\exp((\epsilon-\mu)/\sigma)]^{-1}$, $S=-2\sum_{\mathbf k,n}w_{\mathbf k}[f\ln f+(1-f)\ln(1-f)]$, $TS=\sigma S$, and $F=E-TS$. Thus $\sigma=k_BT$ in atomic units; here $\sigma=0.01$ Ha.
* The executed OF runner forms `e_total = ts + eloc + eh + exc + ewald`. None of the 80 archived OF SCF records has an entropy, smearing, free-energy, or temperature field.

The independent recomputation passed **97/97 checks**. Maximum absolute residuals over all 36 NPZs were:

| Identity | Maximum residual |
|---|---:|
| $E_{\rm total}-(T_s+E_{\rm loc}+E_H+E_{\rm xc}+E_{\rm ewald})$ | $1.7763568394\times10^{-15}$ Ha |
| $F-(E-TS)$ | $0$ Ha |
| stored versus recomputed $S$ | $4.4408920985\times10^{-16}$ $k_B$ |
| stored versus recomputed $TS$ | $6.9388939039\times10^{-18}$ Ha |
| Fermi occupations | $3.7077855201\times10^{-18}$ |
| occupation electron count | $3.2152058793\times10^{-13}$ electrons |
| orbital kinetic sum | $3.5527136788\times10^{-15}$ Ha |

All four EOS JSON files also have zero $E_{\rm free}-(E_{\rm total}-TS)$ residuals at stored precision.

## 3. Occupation/entropy census and energy scale

| Base system | NPZ files | Smearing (Ha) | Archived benchmark $TS$ (meV/atom) |
|---|---:|---:|---:|
| Al fcc | 8 | 0.01 | 87.319 at the benchmark equilibrium; EOS range 75.221--96.418 |
| Al bcc | 1 | 0.01 | 91.357 |
| Li bcc | 8 | 0.01 | 73.964 at the benchmark equilibrium; EOS range 67.354--80.377 |
| Mg fcc | 8 | 0.01 | 100.901 at the benchmark equilibrium; EOS range 90.773--110.396 |
| Si diamond | 8 | 0 | 0 |
| Si $\beta$-Sn | 1 | 0.01 | 67.267 |
| Al$_4$ periodic array | 1 | 0.01 | 388.244 |
| Si$_2$ periodic array | 1 | 0.01 | 519.091 |

There are **28 smeared NPZs** with fractional occupations and nonzero $S,TS$, and **eight diamond-Si NPZs** with exactly binary per-spin occupations, fixed occupations, $S=TS=0$, $F=E$, positive stored occupied--unoccupied gaps, and archived SCF-converged flags. The minimum diamond-Si gap is **0.009765446122160404 Ha**. These flags establish only the archive's fixed-discretization internal SCF status, not independent solver correctness or grid/$k$-mesh/band convergence.

Seven of the eight benchmark systems are smeared; diamond Si alone is zero-smearing. The four-EOS aggregate likewise combines three smeared-metal EOS fits with zero-smearing diamond Si.

## 4. Feasibility decision

1. **Archive-only matched ensemble: infeasible.** Stored $F$ is a valid KS algebraic diagnostic, but substituting it for $E$ does not create a finite-temperature OF kinetic functional, an OF entropy, or a minimized finite-temperature OF density. A same-$T$ study could be developed only with a new finite-temperature OF treatment and new OF minimizations; no such treatment or outputs are archived.
2. **Zero-$T$ extrapolation for smeared systems: infeasible.** Every smeared base system has exactly one nonzero smearing and no zero-smearing counterpart. Volume series are not temperature series. Stored eigenvalues/occupations at one self-consistent finite-$T$ point cannot recover a self-consistent zero-$T$ density or energy.
3. **Dataset-wide converged zero-$T$ framing: infeasible.** It would require new reference calculations and convergence evidence.
4. **Diamond-Si subset:** the bytes support only “zero-smearing, fixed-integer-occupation references with archived SCF-converged flags at the archived discretization.” They do **not** support a discretization-converged zero-$T$ certificate because grid, $k$-mesh, band-count, and independent-solver validation studies are absent.

Accordingly, no numerical table needs an $E\rightarrow F$ substitution. Such a substitution would change the diagnostic, not repair its ensemble.

## 5. Quarantine register

### Q-T01 — `stable_phase_at_0K` metadata labels

`results_blps.json` contains four occurrences:

* `provenance.phase_reference.Al_bcc_minus_fcc.stable_phase_at_0K = fcc`;
* `provenance.phase_reference.Si_betaSn_minus_diamond.stable_phase_at_0K = diamond`;
* `phase_ordering.reference.Al_bcc_minus_fcc.stable_phase_at_0K = fcc`;
* `phase_ordering.reference.Si_betaSn_minus_diamond.stable_phase_at_0K = diamond`.

The Si record simultaneously stores `smearing_Ha: [0.0, 0.01]`. These labels are **quarantined as zero-$T$ evidence** and are not used by the manuscript. The frozen runner/results are not edited. Al has two smeared internal energies but still lacks a matched finite-$T$ OF comparison; Si additionally mixes reference occupation conventions.

### Q-T02 — stale external-report “0 K” wording

The following archived statements explicitly mislabel the convention:

* `external_validation_blps/build_blps_report.py:92`: “KS internal 0 K quantity”;
* `external_validation_blps/build_blps_report.py:209`: “converged 0 K total energies”;
* `external_validation_blps/REPORT_BLPS_EXTERNAL.md:5` and `:281`: the corresponding generated statements.

This sidecar supersedes those statements for interpretation. Exact replacement text is supplied in `proposed_edits.json`. The coordinator must not overwrite any file confirmed frozen; in that case the old report is excluded from submission evidence and this sidecar travels with it. The frozen runner, results, manifest, NPZs, and EOS JSON are never edited.

### Q-T03 — meaning of “converged” in `reference_data_blps/README.md`

The frozen README's “Converged” heading is interpreted only as archived fixed-discretization SCF flags and internal residual checks. It is not independent solver validation, a basis/$k$-mesh/band/smearing convergence study, or a dataset-wide zero-$T$ certificate.

## 6. Binding manuscript wording rules

* Never use unqualified “finite-smearing references,” “internal 0 K,” “converged 0 K total energies,” or “stable phase at 0 K.”
* State that seven benchmark systems are smeared and diamond Si alone has fixed integer occupations, zero smearing, and zero entropy.
* Call all-eight energy/$D_0$ aggregates mixed-occupation diagnostics, not matched-ensemble or converged-zero-$T$ errors. Static $T_s$ comparisons use the same archived densities and have the same qualification.
* Call four-EOS aggregates three-smeared-metal plus one-zero-smearing-diamond stored-$E$ fit diagnostics.
* For phase signs, Al compares two $0.01$-Ha-smeared KS internal energies; Si mixes zero-smearing diamond with $0.01$-Ha-smeared $\beta$-Sn. Stored $\Delta F$ is context only and is not an OF target.
* A matched-ensemble or converged-zero-$T$ accuracy claim remains outside this revision.

## 7. Reproduction

From the repository root after the coordinator installs the new non-frozen files:

```bash
python3 -B manuscript_prb/checks/audit_temperature_convention.py \
  --repo-root . \
  --output manuscript_prb/checks/temperature_convention_evidence.json
```

The member-run command and complete stdout are preserved as `audit_temperature_convention.stdout.json`. The script uses NumPy only to load archived arrays and recompute algebraic identities; it imports no KS/OF-DFT solver and executes no calculation.
