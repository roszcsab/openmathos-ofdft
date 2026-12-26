# Round 7 Stage 1 — Worker 5 (`m5`): Screened Kinetic-Ratio Functionals

## Outcome

Four structurally clean, zero-fit candidates were implemented and evaluated only through
`python3 verifier/evaluate_candidate.py <candidate> --round round7` (Gate 3 was never enabled).
All four passed Gate 0, had `operator_import_check: OK`, `empirical_parameters=[]`,
`claims_vP_nonnegative=False`, and nonnegative Pauli energy on all evaluated systems.
None passed Gates 1 and 2. The best candidate is **`m5_ratio_erfc`**:

- Gate 0: PASS; scaling $3.37\times10^{-16}$, 21-Bohr size error $0$, FD4
  $6.38\times10^{-13}$; Lindhard relative $L^2=0.828401$.
- Gate 1: mean normalized train density **0.81138** and blind aggregate density
  **0.207657** (baseline 0.230410), but all train SCF runs reached 1500 iterations without
  convergence. Static He/Be/Ne errors were **27.7316% / 23.1691% / 8.0596%**;
  blind aggregate static error was **5.5189%**.
- Gate 2: Al **9.3787%** (beats 10.5039% baseline), H2 **33.8354%**, blind aggregate
  **27.9018%**; hence Gate 2 FAIL. $T_P$ remained positive (minimum 0.370309 Ha on Gate 2
  and 0.767788 Ha on Gate 1).
- After the diagnosed tail-roundoff repair, train `vP_TV` was
  **126.128 / 1370.307 / 8271.161**, all below the baseline
  179.048 / 1727.479 / 10015.602. H2 `vP_grad_L2` was 81.37 versus 7928.95 baseline,
  but Al remained rough at 6722.15 versus 95.91 baseline.
- The direct vW coefficient on frozen train references had minima
  **He 0.318271, Be 0.295944, Ne 0.266153**, safely above $1/9$; the inherited Ne 0.054
  collapse is removed. This does not by itself make the full nonlocal adjoint elliptic.
- No physical Be/Ne K/L peak pair was obtained.

Machine report: `runs/round7/m5_ratio_erfc_report.json`.
Structural SHA-256: `b75aa14784f7988078fbd0c0f63b1757b0944827d0eeff96d5b87a50101ab304`.
No Gate 3 ledger slot was used.

## Construction and exact adjoint

Let $w=\tfrac12|\nabla\sqrt\rho|^2$, $t=C_{TF}\rho^{5/3}$, and
$A=S_\ell(w)$, $B=S_\ell(t)$, $z=A/B$, using the same positivity-preserving self-adjoint
Helmholtz resolvent. The screening is scale covariant,

$$\ell^{-2}=k_F^2+2|\nabla\log\rho|^2,\qquad \ell^2=0\ \text{in exact vacuum}.$$

The key change from Rounds 3 and 6 is to filter the **energy density**, not only the ratio:

$$T_s[\rho]=T_{vW}[\rho]+\int B\,F(A/B)\,d^3r.$$

At fixed $\ell$,

$$\delta E=\int F'(z)\,\delta A+[F(z)-zF'(z)]\,\delta B.$$

Thus, with $H=S_\ell(F')$ and $J=S_\ell(F-zF')$,

$$C_w=1+H,\qquad v_{TF\text{-channel}}=J\,v_{TF},$$
$$\frac{\delta E}{\delta\ell^2}
=-\nabla H\cdot\nabla A-\nabla J\cdot\nabla B,$$

implemented by `radial_helmholtz_grad_dot` / `grid3d_helmholtz_grad_dot`.
The $\ell^{-2}$ adjoint uses $-{\ell^4}\delta(k_F^2+2q)$ and the exact discrete
log-density chain `radial_grad_adjoint(...)/rho` (or `grid3d_div` in 3D).
Since $S_\ell$ is positivity preserving,

$$-8/9\le F'\le0\quad\Longrightarrow\quad \boxed{1/9\le C_w=1+S_\ell(F')\le1}.$$

Also $BF\ge0$, so $T_s\ge T_{vW}$ by construction. Coordinate scaling is exact because
$A,B$ have the same density scaling and $z$ is invariant. Exact vacuum gives $\ell^2=0$,
so compact supports decouple across 21 Bohr.

For $F(0)=1$ and $F'(0)=-8/9$, the quadratic UEG energy is
$T_{TF}+(1-8/9)T_{vW}=T_{TF}+T_{vW}/9$: exact UEG and GEA2. Higher powers of $z$
do not affect quadratic response.

## Why changing the gate cannot fix the single-orbital error

The same two properties needed for GEA2 and the coefficient floor imply, for every $z\ge0$,

$$F(z)=1+\int_0^zF'(y)\,dy\ge1-\frac89z.$$

Consequently, in small-$z$ single-orbital cores a strictly positive TF contribution is
unavoidable under this class. Making the decay faster at large $z$ (critical quadratic,
error function, or a two-channel cutoff) cannot remove this lower bound. This explains the
persistent He/H2 error and is the central negative result for Stage 2: **do not spend more
candidates on reshaping $F$ alone**. A successful synthesis needs an independent bulk
response and a mechanism outside this slope-bound/GEA2 conflict.

There is a second response obstruction. Around a UEG with constant screening,
self-adjointness and constant preservation give $\int S_\ell(w)=\int w$ and
$\int S_\ell(t)=\int t$. Hence the filtered ratio has exactly the same quadratic response
as local `tf_vw9`, independent of the Helmholtz pole. This accounts for the unchanged
0.828401 Lindhard error. A genuinely independent bulk channel is required; the ratio filter
itself cannot supply it.

## Candidate comparison (machine reports)

| Candidate | SHA-256 (12) | Gate 0 FD4 | Gate 1 mean norm train density | Blind aggregate density | He / Be / Ne static | Al | H2 | Gate 2 blind aggregate |
|---|---|---:|---:|---:|---|---:|---:|---:|
| `m5_ratio_cinfty` | `de147392c50f` | $9.95\times10^{-14}$ | 1.13652 | 0.307264 | 38.157 / 33.363 / 17.686% | 8.847% | 42.601% | 37.561% |
| `m5_ratio_critical` | `0a65ed5bec30` | $6.64\times10^{-13}$ | 0.83428 | 0.215071 | 28.479 / 23.884 / 8.743% | 9.356% | 34.432% | 28.574% |
| **`m5_ratio_erfc`** | `b75aa14784f7` | $6.38\times10^{-13}$ | **0.81138** | **0.207657** | 27.732 / 23.169 / 8.060% | 9.379% | 33.835% | 27.902% |
| `m5_ratio_fixedpoint` | `c7be03d159f5` | $1.65\times10^{-12}$ | 1.37612 | 0.496802 | 49.634 / 44.775 / 34.914% | **7.470%** | 52.908% | 46.908% |

All scaling errors were $\le5.06\times10^{-16}$ and size errors
$\le8.89\times10^{-16}$. None duplicates prohibited baseline SHA
`1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b`.
The corresponding machine reports are `runs/round7/<candidate>_report.json`.

### Gates tested

- `m5_ratio_cinfty`: $F=e^{-az}$, $a=8/9$. Simple entire reference gate; too little
  large-$z$ suppression.
- `m5_ratio_critical`: $F=e^{-az-a^2z^2/2}$. The quadratic coefficient is the critical
  nonfitted value for which $|F'|$ decreases from $a$:
  $\partial_z\log|F'|=-a^2z(2+az)/(1+az)\le0$.
- `m5_ratio_erfc`: $F=\operatorname{erfc}(a\sqrt\pi z/2)
  =1-a\int_0^ze^{-\pi a^2y^2/4}dy$. Best density and static results.
- `m5_ratio_fixedpoint`: a two-channel entire gate with
  $-F'/a=h(z)=e^{-81z^2}+(1-e^{-81z^2})e^{-(z-9/8)^2/\sigma^2}$.
  Here $0\le h\le1$, $h(0)=1$, and $\sigma=0.5831029650398198$ is fixed solely by
  $\int_0^\infty h=9/8$ (independent quadrature: 1.1250000000000002).
  Its low-$z$ plateau confirms the lower-bound obstruction and is rejected for synthesis.

## Numerical hygiene finding

Before repair, `m5_ratio_erfc` had He `vP_TV=6303` and global tail potentials near
$-1.97\times10^8$ Ha at $\rho\sim10^{-86}$. The origin was the discrete vW adjoint flux
divided by $\sqrt\rho$, not the energy or TF channel. Below the existing energy-negligible
floor $\rho<10^{-14}\rho_{max}$, the repaired code uses standardized `vw_potential_radial`
(the stable log-density form) and zeroes the nonlocal tail flux. Gate 0 FD is unchanged;
He `vP_TV` fell to 126.128 and Ne to 8271.161. Inner-grid one-sided-stencil extrema remain,
and Al is still rough, so this is not a complete smoothness proof.

## Train-only Be/Ne shell analysis

Generated by `worker5_ratio/shell_analysis.py`; data in
`worker5_ratio/shell_analysis.json`. No blind radial data were accessed.

| System | KS reference peaks $(r,4\pi r^2\rho)$ | Best candidate SCF result |
|---|---|---|
| Be | $(0.2695,3.9226)$ K; $(2.0431,0.8005)$ L | Not converged (1500). Three small core ripples at $r=0.3333,0.3512,0.3701$, maximum height about 2.894; no L-shell peak. |
| Ne | $(0.1034,10.8277)$ K; $(0.6523,7.8761)$ L | Not converged (1500). Multiple numerical ripples (22 at the diagnostic prominence threshold), main core near $r=0.178$ and height 9.53; no physical K/L pair. |

`m5_ratio_critical` likewise produced core/outer ripples rather than shells. These peaks
must not be interpreted as shell structure because the underlying SCF is nonconverged.

## Stage 2 handoff

Carry forward only the following verified components from this worker:

1. The $B F(A/B)$ energy and its exact adjoint, which gives a genuine positivity-preserving
   $C_w\in[1/9,1]$ rather than the unbounded local-$t/B$ weighting of Round 3.
2. The far-tail standardized-vW repair, which reduced atomic `vP_TV` below baseline.
3. `m5_ratio_erfc` as a diagnostic density-improvement module, **not** as a passing KEDF.

Required new physics: an independent Lindhard bulk response and a way around
$F\ge1-(8/9)z$ in one-orbital regions. Reusing the same local
$\ell^{-2}=k_F^2+2|\nabla\log\rho|^2$ also did not recover Round 3's successful long-range
9-Bohr averaging; separating physical long-range screening from vacuum clamping remains an
open numerical/structural requirement.
