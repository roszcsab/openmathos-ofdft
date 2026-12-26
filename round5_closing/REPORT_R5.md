# Round 5 closing report: right-sign VSP supremum obstruction and hardened thermodynamic packet no-go

## 0. Scope and compliance

Round 5 ran as a lean 2-worker swarm under `ULTRAMATH_RULES.md` and Schema 2.0.
`verifier/` and `reference_data/` were treated as read-only; no gate threshold,
timeout, reference datum, or control was changed. All verification used only
synthetic/train-free data or permitted train diagnostics; no blind pointwise
data were inspected. No runtime Kohn–Sham solver was used and no worker passed
`--allow-gate3`.

No Schema 2.0 candidate module was submitted because both workers closed their
assigned questions as rigorous obstructions. Consequently no `--round round5`
candidate report exists and **Gate 3 was not run**.
`runs/round5/gate3_budget.json` is initialized with `entries: []` (`0 / 3` slots
used).

## 1. Worker 1 — right-sign 3D VSP supremum obstruction

Files:
- `round5_closing/worker1_vsp/REPORT_WORKER1_R5.md`
- `round5_closing/worker1_vsp/verify_vsp_r5.py`
- `round5_closing/worker1_vsp/vsp_verification.json` (13/13 checks PASS)

### 1.1 Functional and exact derivative

The tested scale-covariant supremum is

$$E[\rho]=\sup_{\ell>0}\left[
C_{\rm TF}\int u_\ell^{5/3}d^3r
-\kappa\int \ell^{-5}d^3r\right],\qquad
L_\ell u_\ell=(1-\nabla\!\cdot\ell^2\nabla)u_\ell=\rho,$$

with $T_s=T_{\rm vW}+E$. Exact covariance
$\ell_\lambda(x)=\lambda^{-1}\ell(\lambda x)$,
$u_\lambda(x)=\lambda^3u(\lambda x)$ gives
$E[\rho_\lambda]=\lambda^2E[\rho]$ (numerical max relative error
$2.22\times10^{-16}$).

For simultaneous variations $\delta\rho$ and $\delta q$ with $q=\ell^2$,
$m=5/3$, $f=mC_{\rm TF}u^{m-1}$, and $w=L_q^{-1}f$,

$$\delta J=\int w\,\delta\rho\,d^3r
+\int\left[-\nabla w\cdot\nabla u+\frac{5\kappa}{2}\ell^{-7}\right]\delta q\,d^3r.$$

Thus a regular interior maximizer obeys the Euler–Lagrange condition

$$\boxed{\nabla w\cdot\nabla u=\frac{5\kappa}{2}\ell^{-7}>0.}$$

At such a maximizer Danskin's theorem gives physical
$v_P=\delta E/\delta\rho=w\ge0$, while the Schema-2.0 slots are

$$v_P=w,\qquad
v_{\rm TF\_excess}=v_{\rm vW}+w-v_{\rm TF}.$$

The latter is not asserted nonnegative. Re-optimized directional FD agrees with
$\int w\eta$ to relative error $4.72\times10^{-12}$; full variable-field
adjoint has relative error $7.84\times10^{-9}$; $\min w=4.7853898946>0$ in the
smooth periodic test.

### 1.2 Obstructions to a finite, localized, size-consistent maximizer

1. **Uniform density:** $u_\ell=\rho_0$ for every field, so
   $J[\rho_0,\ell]=T_{\rm TF}-\kappa\int\ell^{-5}<T_{\rm TF}$ for every finite
   field, while constant fields give $J=T_{\rm TF}-\kappa V\ell^{-5}\to T_{\rm TF}$
   as $\ell\to\infty$. Thus $E[\rho_0]=T_{\rm TF}$ only by non-attained
   infinite screening; no finite maximizer exists. The limiting physical
   potential is nevertheless the correct $v_{\rm TF}$.
2. **Vacuum midplane non-attainment (planar symmetric case):** For two identical
   compact packets invariant under reflection through a vacuum midplane, a
   smooth reflection-symmetric finite maximizer has all gradients vanishing on
   the midplane in the planar reduction, contradicting
   $\nabla w\cdot\nabla u=(5\kappa/2)\ell^{-7}>0$. A maximizing sequence must
   send $\ell\to\infty$ at the bridge, lose regularity, or fail to converge in
   the finite-field class. The numerical midplane gradient product is
   $\le4.09\times10^{-34}$ while the required RHS is $0.9980$.
3. **Scalar-envelope exact size-consistency failure:** For two identical
   translated compact packets on the same periodic box, let
   $E_A^{sc}=\max_\ell J_A(\ell)$ with finite maximizer $\ell_A$. Linearity,
   positivity of the resolvent, and strict convexity of $z^{5/3}$ give the
   rigorous bound
   $$E_{AB}^{sc}-2E_A^{sc}\ge
   C_{\rm TF}\int\big[(u_A+u_B)^{5/3}-u_A^{5/3}-u_B^{5/3}\big]d^3r
   +\kappa V\ell_A^{-5}>0.$$
   Numerically the lower bound is $0.0829578262$ Ha and the measured difference
   is $0.0939422951$ Ha, far above Gate 0's $10^{-10}$ Ha tolerance.
4. **Variable-field numerics:** On synthetic two-packet 3D planar densities
   separated by 22 Bohr, a symmetric converged local branch gives
   $E_{AB}-E_A-E_B=0.0503922621$ Ha; reflection-odd restarts find higher
   boundary-seeking sequences ($\ell_{\max}=1.20\times10^6$), with
   $E_{AB}-E_A-E_B=0.0533030221$ Ha. Under longitudinal refinement the optimized
   midplane screening grows $30.29\to47.79\to77.43$, consistent with continuum
   non-attainment rather than a finite localized maximizer.

**Scope:** the midplane contradiction is proved for smooth symmetry-preserving
(planar) maximizers and the standard unique-regular-maximizer Danskin
hypothesis; the scalar size-consistency bound is exact for the constant-field
subclass. The variable-field global extremum is numerical evidence for
boundary-seeking behavior, not a separate universal theorem about every
non-attained set-valued extended supremum. Even with this explicit caveat, no
regular finite-field VSP implementation can satisfy exact 21-Bohr Gate-0
additivity, so no candidate was built.

## 2. Worker 2 — hardened thermodynamic packet no-go theorem

Files:
- `round5_closing/THEOREM_HARDENED.md`
- `round5_closing/verify_theorem_r5.py`
- `round5_closing/worker2_theorem/VERIFICATION_R5.json` (47/47 checks PASS)

### 2.1 Main theorem on $\mathbb R^3$

Let $F=T_P=T_s-T_{\rm vW}$, $F[0]=0$, and $q=5/3$. The theorem assumes:

- **A1:** affine-path continuity and interior Gâteaux derivative
  $\int(\rho-\sigma)v_P\ge0$ on every segment used (positive Pauli response);
- **A2:** $F[2\psi^2]=0$ for every admissible normalized single spatial orbital
  $\psi\in H^1(\mathbb R^3)$ (two-electron singlet sector);
- **A3:** $F[A+B]=F[A]+F[B]$ for compactly supported $A,B$ with separation
  $\ge21$ Bohr;
- **A4:** exact scaling $F[S_\lambda\rho]=\lambda^2F[\rho]$;
- **A5:** thermodynamic TF law $F[U_M]/|\Omega_M|\to C_{\rm TF}\rho_0^{5/3}>0$
  for cube targets $U_M=\rho_0\mathbf 1_{(0,Ma)^3}$;
- **A6:** packetwise sequential lower semicontinuity
  $F[U_M]\le\liminf_{\lambda\to\infty}F[u_{\lambda,M}]$ for the explicit packet
  sequence below (implied by $L^{5/3}$ continuity or Fréchet $C^1$ in
  $L^1\cap L^{5/3}$).

Then A1–A6 are mutually incompatible. In particular no $L^{5/3}$-continuous
Pauli functional can satisfy positivity, size consistency, scaling, the
two-electron singlet condition and the 3D thermodynamic TF limit.

### 2.2 Key proof steps

1. **Monotonicity and low-mass zero sector:** A1 implies pointwise-order
   monotonicity. If $N[\sigma]<2$, the explicit Gaussian majorant
   $Q=\sigma+(2-N[\sigma])\pi^{-3/2}e^{-|x|^2}$ is a strictly positive
   two-electron single-orbital density ($\sqrt{Q/2}\in H^1(\mathbb R^3)$), so
   $0\le F[\sigma]\le F[Q]=0$. Every smooth compact packet of mass $<2$ has zero
   Pauli energy, with no periodic-box identification.
2. **Scaling-implies-any-gap lemma:** With the mass-preserving expanding dilation
   $D_s\rho(x)=s^{-3}\rho(x/s)$, $F[D_s\rho]=s^{-2}F[\rho]$ and all support
   distances expand by $s$. Given a positive gap $\varepsilon>0$, choose
   $s=21/\varepsilon$; fixed-21 additivity on $D_sA,D_sB$ and scaling back give
   $F[A+B]=F[A]+F[B]$ for **every** positive gap $\varepsilon>0$.
3. **Compactly supported packet array:** On $\Omega_M=(0,Ma)^3$ with
   $a=\rho_0^{-1/3}$, $C^\infty$ smoothstep packets have flat cores and exact
   adjacent vacuum gaps $21/\lambda$. Dilating by $\lambda$ produces exact
   21-Bohr gaps with packet masses
   $\rho_0(a-21/\lambda)^3<1<2$. Every dilated majorant packet therefore has
   zero $F$; iterated size consistency makes the whole array zero; monotonicity
   makes the squared packet target zero; scaling back gives
   $F[u_{\lambda,M}]=0$ for every finite $\lambda,M$.
4. **Thermodynamic contradiction:** $u_{\lambda,M}\to U_M$ in every finite
   $L^r$ as $\lambda\to\infty$ (trench volume
   $M^3[a^3-(a-23/\lambda)^3]\to0$), so A6 forces $F[U_M]=0$ for every $M$,
   contradicting A5.
5. **Topology strengthening:** A pointwise energy-density bound
   $0\le\tau_P[\rho]\le C\rho^{5/3}$ gives a dominated majorant and closes the
   theorem **if** the energy densities converge a.e. or weakly in $L^1$ along
   the packet sequence; the upper bound alone does not imply that convergence.
   For any fixed finite-jet semilocal law
   $\tau_P=f(\rho,\nabla\rho,\dots,D^k\rho)$, flat packet cores force
   $f(\rho_0,0,\dots,0)=0$ and $f(0,0,\dots,0)=0$ directly, so the contradiction
   follows without any limiting topology.
6. **Why exact quantum mechanics escapes:** On the packet trenches,
   $T_{\rm vW}[u_{\lambda,M}]\ge \rho_0M^3\lambda I_S(a-23/\lambda)^2\to\infty$;
   thus the sequence does not converge in the strong $H^1$/kinetic metric, and
   the exact functional need not satisfy A6 in that topology. Exact ensemble
   theory has $T_P=0$ for $N\le2$ and a Kraisler–Schild integer-$N$ derivative
   discontinuity at $N=2$, so it is not an unrestricted smooth counterexample to
   A1–A6.

The verification script checks 47 symbolic and numerical assertions, including
smoothstep identities, exact gap propagation, packet mass bounds, shell-volume
limits, monotone packet convergence, scaling algebra, the $T_{\rm vW}$ trench
divergence, and thermodynamic normalization.

## 3. Closing assessment

- **Right-sign VSP supremum:** closed as an obstruction for regular
  finite-field/Danskin implementations: no finite UEG maximizer, planar vacuum
  midplane EL contradiction, and exact scalar size-consistency failure with
  $0.094$ Ha defect; variable-field numerics show non-additivity and
  boundary-seeking $\ell\to\infty$ behavior. No candidate or Gate 3 slot.
- **Thermodynamic no-go:** now a self-contained $\mathbb R^3$ theorem using
  compact cube clusters, proof of any-gap additivity from fixed-21 scaling, and
  precise topology statements. It pairs cleanly with the literature audit for a
  mathematical-physics publication.
- **Gate-3 budget:** `runs/round5/gate3_budget.json` has `entries: []`
  (`0 / 3` used).
- **No empirical fitting, no baseline-SHA duplication, no verifier edits.**
