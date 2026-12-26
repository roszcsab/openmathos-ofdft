# Worker 2 (m2): hardened theorem delivery

## Outcome

Delivered a self-contained $\mathbb R^3$ proof in `../THEOREM_HARDENED.md`; there is no constructive candidate.

The hardened result is stronger than the Round-4 statement in four respects:

1. All $M^3$ packets are smooth compactly supported cubes in ordinary $\mathbb R^3$. The two-electron majorant is built with a normalized strictly positive Gaussian, so neither the majorization nor the array uses periodic wraparound.
2. With $D_s\rho(x)=s^{-3}\rho(x/s)$, an $\varepsilon$-gap is dilated by $s=21/\varepsilon$ to exactly 21 Bohr. Fixed-gap additivity and degree-two scaling then imply additivity across every positive vacuum gap by exact cancellation.
3. Full $L^{5/3}$ continuity is replaced by packetwise sequential **lower** semicontinuity. A bound $0\le\tau_P[\rho]\le C\rho^{5/3}$ supplies a dominated majorant but not convergence by itself; almost-everywhere or weak-$L^1$ convergence of the energy density is sufficient. For a fixed semilocal finite-jet law, flat packet cores force $f(\rho_0,0,\ldots)=0$ directly, with no limit topology.
4. The smooth flat-top version avoids sharp-boundary $H^1$ objections. The explicit estimate
   $$T_{\rm vW}[u_{\lambda,M}]\ge\rho_0M^3\lambda I_S(a-23/\lambda)^2$$
   proves that the trenches leave the strong kinetic metric. The Kraisler–Schild integer jump is cited only for failure of unrestricted $C^1$, not overused as a proof against the weaker interior-path monotonicity hypothesis.

## Verification

Command (from the directory containing `round5_closing/`):

```bash
python3 round5_closing/verify_theorem_r5.py > round5_closing/worker2_theorem/VERIFICATION_R5.json
```

Result: **47/47 checks PASS**. The script imports `grid3d_integrate` from the read-only verifier for all 3D numerical integrals and uses no reference/blind data or fitted parameters.

Notable values at $\rho_0=0.8$:

- $I_S=1.6382705813946994$ (quadrature error estimate $2.44\times10^{-13}$).
- Nonperiodic $64^3$ sampled $L^{5/3}$ errors for $\lambda=24,32,48,64$: $3.1801753,3.0832120,2.8315217,2.5158868$; analytic bounds: $3.1822880,3.1139119,2.8456704,2.5802540$.
- The vW lower-bound/asymptote ratios at $\lambda=64,128,256,512,1024$ are $0.444070,0.694210,0.840149,0.918335,0.958733$, confirming the symbolic linear-in-$\lambda$ asymptotic.

## Scope and gate status

The theorem does not claim a no-go for pure affine-Gâteaux functionals lacking packetwise lower semicontinuity, or for continuity only in a metric controlling $\|\nabla\sqrt\rho\|_2$. The exact-quantum discussion explicitly separates the strong-topology escape, restricted representability domain, and $N=2$ derivative discontinuity.

No candidate was created; therefore there is no structural SHA or candidate machine report. `evaluate_candidate.py` was not run, and no Gate-3 evaluation was attempted. No file under `verifier/` or `reference_data/` was modified.
