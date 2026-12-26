# SYNTH_A Stage-2 synthesis notes

## Outcome (final, machine evaluated)

`synth_a.py` is a **Gate-1 nearest miss, not a passing KEDF**.  The final command was exactly

```bash
python3 verifier/evaluate_candidate.py round7_full_constructive/candidates/synth_a.py --round round7
```

with no `--allow-gate3`.  Final artifacts:

- candidate: `round7_full_constructive/candidates/synth_a.py`
- authentic report: `runs/round7/synth_a_report.json`
- independent radial FD: `round7_full_constructive/stage2_synthesis/synth_a_independent_checks.json`
- train-only Be/Ne shell data: `round7_full_constructive/stage2_synthesis/synth_a_shell_peaks.json`
- candidate file SHA-256: `9e0b3bd21064b06d96bc6b4992fb0bad502c20f458841da209320785be2531b9`
- structural SHA-256: `53148555abca316467a6a7ffb9ea1a69b87acc3294f4a2838579f6e01b1fe51b` (distinct from the forbidden baseline)
- `empirical_parameters=[]`, `claims_vP_nonnegative=False`, operator audit `OK`, reference integrity `OK (9/9)`.
- Gate 0 **PASS**, Gate 1 **FAIL**, diagnostic Gate 2 **FAIL**, Gate 3 **NOT_RUN**.

## Functional and non-double-counting argument

Let `w=|grad(sqrt(rho))|^2/2`, `t=C_TF rho^(5/3)`, `z0=w/t`, and use the fixed linear odds `h=z0/(1+z0)`.  The local Pauli energy is

`e_P=(1-h) C_TF f U_+ + h B_+ F(A/B)`,

where `U=C1*u1+C2*u2+C3*u3` is the damped-three-pole bulk resolvent combination, `A=R_BF w`, `B=R_BF t`, and the subscript `+` denotes the positive part.  Thus `e_P>=0` pointwise in the positive-density branch.  The positive-part masks are inactive in the Gate-0 UEG neighborhood.

Both unmodified channels reduce to TF at UEG and have the same GEA2 normalization.  For `rho=rho0+eps*rho1`, `z0` and `h` are `O(eps^2)`, while the channel energies differ only at `O(eps^2)`.  Consequently the interpolation term is `O(eps^4)` and cannot alter the quadratic response.  This is why the exact bulk UEG/GEA2/GEA4/all-order Lindhard response is retained without adding a second GEA2/GEA4 channel.  Coordinate homogeneity is exact and vacuum screening decouples separated supports.

All constants are inherited from exact-limit constructions, not fitted here: the three-pole coefficients and positive crossover root from UEG/GEA2/GEA4/`K_hat(1)=-3/5`; `beta=1/9` from GEA2; `3*pi^2` from the response-invisible source normalization; BF screen `120` from its GEA4 filter; `Zc=9/8` from the inverse GEA2 slope; and the bounded quartic BF slope `80/81`, giving the analytic direct-vW floor `1/81`.  The crossover itself has no scale parameter.

The first structural trial used quadratic odds `h=z0^2/(1+z0^2)` without positive-part masks.  It passed Gate 0 but locally weighting the signed bulk density produced negative reported Pauli energies on rough SCF iterates.  It was rejected.  The final, second structural variant uses positive parts and linear odds.  Restoring the verifier's sqrt-rho common vW energy (while retaining log chains for screening/sources) removed every final Gate-1/2 lower-bound violation.  No third functional or parameter sweep was tried.

## Exact discrete adjoints

A local `h` cannot be pulled outside a nonlocal integral.  The implementation therefore uses genuine output-weighted adjoints rather than `(1-h)*v_bulk+h*v_BF`:

- bulk: with `g=1-h` on the active positive-part mask, form `v_j=R_bulk^j(g f)`, `U_adj=sum Cj*v_j`, and `M=C_TF*(g U+U_adj)`.  The ellipticity sensitivity uses the symmetric pairs `gd(v1,u1)`, `gd(v1,u2)+gd(v2,u1)`, and `gd(v1,u3)+gd(v2,u2)+gd(v3,u1)`.
- BF: the output-`h` adjoints are `R_BF(h F_z)` and `R_BF(h(F-z F_z))`, including the exact face-gradient ellipticity chain.
- crossover: `lambda=(e_BF-e_bulk) h'(z0)` and `delta z0=delta w/t-z0 delta t/t`; for linear odds `h' z0=h(1-h)`.
- source and screen derivatives use exact discrete `q=G(log rho)` chains.  The common vW/BF amplitude uses the exact sqrt-rho adjoint `G^*(c G(sqrt rho))/(2 sqrt rho)`, matching the energy used by Gate 1.
- logarithmic logistic formulas avoid forming `z0^2` or overflowing in tails.  The `1e-30` identity-screen guard and `1e-14` relative radial-potential roundoff guard are numerical only.  A one-entry exact-array cache removes the verifier callback's duplicate objective evaluation without changing results.

Independent centered FD4 checks (five points, `eps=2e-4`, guard inactive):

| radial case | FD4 | `integral v_s*eta` | relative error |
|---|---:|---:|---:|
| smooth positive 300-point log grid | 5823.936454641322 | 5823.936454211979 | **7.3720e-11** |
| normalized exponential tail | 0.18490932350412786 | 0.18490932350549466 | **7.3917e-12** |

The final Gate-0 3D FD4 relative error is **6.5038e-14**.  Coordinate scaling max relative error is **3.3729e-16**, size-consistency error is **0**, UEG energy/potential max errors are **9.6611e-16 / 1.4202e-15**.

## Exact final gate diagnostics

### Gate 0

- Lindhard relative L2: **0.08110023779046975** (the requested `<0.08` goal is narrowly missed); low-q `0.0156211`, crossover `0.189799`, high-q `0.0712348`.
- minimum `K_s/K_TF`: **1.003955324188621**, linearly stable.
- potential decomposition and adversarial finite-value checks: **PASS**.

### Gate 1

| train atom | static `T_s` error | static `vP_TV` | SCF | scaled gradient | normalized density ratio |
|---|---:|---:|---|---:|---:|
| He | **8.031635%** | 119.2919 | maxiter 1500 | 0.002357 | 0.229766 |
| Be | **4.604198%** | 1501.6135 | maxiter 1500 | 0.009028 | 0.612682 |
| Ne | **2.524393%** (passes 3% ceiling) | 12911.4233 | maxiter 1500 | 0.058862 | 1.697599 |

- mean normalized train density error: **0.846682 < 1** (passes that subcriterion).
- blind aggregate static error: **4.729933%**; blind density L2: **0.313814**, worse than baseline **0.230410**; blind SCF not converged.
- minimum `T_P`: **0.2223675 Ha** over reference systems and **0.1250899 Ha** over SCF systems.  Every Gate-1 vW lower-bound check passes.

### Diagnostic Gate 2

| system | relative `T_s` error | `T_P` (Ha) | `vP_grad_L2` | result |
|---|---:|---:|---:|---|
| Al fcc 4 atom | **8.887570%** | 2.87788 | 11872.4 | beats TF+(1/9)vW baseline 10.5039% |
| H2 box | **12.089437%** | 0.130917 | 695.342 | FAIL |

- blind aggregate relative error: **13.310036%**, FAIL.
- minimum `T_P`: **0.1309167 Ha**; every Gate-2 vW lower-bound check passes.
- Al `min_vP=-34.7174`; H2 `min_vP=-90.4042`.  The low-potential-gradient goal was not achieved.

## Train-only Be/Ne `n(r)=4*pi*r^2*rho_SCF` shell audit

The independent train-only rerun used the same 300-point radial SCF protocol; no blind density was inspected.  Both candidates hit maxiter 1500, so their oscillatory profiles are **not converged physical densities**.

- Be: **94 raw interior local maxima**; global maximum at `r=0.300169 Bohr`, height `4.28383`.  KS train reference: two peaks at `(0.269509,3.92263)` and `(2.043103,0.800515)`.
- Ne: **103 raw interior local maxima**; global maximum at `r=0.164432 Bohr`, height `14.94579`.  KS train reference: two peaks at `(0.103444,10.82775)` and `(0.652304,7.87609)`.

The numerous maxima are optimizer/grid oscillations, not K/L shell peaks.  No physical shell-structure claim is made.  Full raw and prominence-tagged data are in `synth_a_shell_peaks.json`.

## Remaining obstacle

The response-invisible coupling works mathematically and the positive-part/sqrt-energy repairs enforce the evaluated energy lower bound, but the BF/bulk combination remains too stiff for radial SCF and does not separate He/H2 from multi-shell systems.  Static Ne, train-average density, and Al improve without fitting, but He/Be/H2, blind transfer, convergence, and smoothness still fail.  Gate 3 was neither requested nor run.
