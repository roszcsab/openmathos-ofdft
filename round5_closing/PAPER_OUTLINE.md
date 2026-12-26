# Standalone obstruction paper — working outline

**Working title:** *Which Exact Laws Can a Positive Pauli Potential Obey? No-Go Theorems for Size-Consistent Three-Dimensional Orbital-Free Kinetic Functionals*

**Authors:** [placeholder]
**Target venues:** *Journal of Mathematical Physics* / *Physical Review B* / *Journal of Chemical Theory and Computation* (mathematical-physics framing first)
**Status:** outline v0.1, built from Rounds 1–5 and `LITERATURE_AUDIT.md`.

---

## Abstract (draft, ~180 words)

Orbital-free density functional theory rests on approximating the noninteracting kinetic energy as a density functional $T_s[\rho]=T_{\rm vW}[\rho]+T_P[\rho]$. Exact constraints commonly imposed on $T_P$ include uniform coordinate scaling, the Thomas–Fermi uniform-electron-gas limit, size consistency across separated fragments, exact vanishing on two-electron single-orbital densities, and global nonnegativity of the Pauli potential. We prove that these requirements are mutually incompatible under precise functional-analytic hypotheses in three dimensions. The central result is a thermodynamic packet no-go theorem on $\mathbb R^3$: any Pauli functional satisfying unrestricted one-sided positivity, exact two-electron singlet vanishing, fixed-gap size consistency, exact $\lambda^2$ scaling, and the 3D Thomas–Fermi thermodynamic law must fail packetwise lower semicontinuity. We further establish local GGA/meta-GGA curvature obstructions through fourth order, a fixed-positive-kernel UV/IR obstruction, and an adjoint sign-reversal obstruction for vacuum-regularized Helmholtz screening, together with a precise analysis of variational Danskin escapes. We identify which exact axiom must yield, delimit the escape routes, and explain why exact ensemble quantum mechanics evades the theorem through non-smooth integer-electron behavior and strong-kinetic divergence.

---

## 1. Introduction and positioning

### 1.1 Scientific setting
- OF-DFT hierarchy: $T_s[\rho]=T_{\rm vW}[\rho]+T_P[\rho]$, $T_{\rm vW}=\frac12\int|\nabla\sqrt{\rho}|^2$.
- Why Pauli positivity matters: $v_P=\delta T_P/\delta\rho$ governs the bosonic/Pauli Euler equation and SCF stability; negative pockets are not forbidden for every exact ground-state density but are often imposed as a design axiom for off-shell functionals.
- Distinguish **physical Pauli potential**
  $$v_P^{\rm phys}=\frac{\delta T_P}{\delta\rho}=v_s-v_{\rm vW}$$
  from the **Thomas–Fermi excess / schema potential**
  $$v_P^{\rm TFex}=v_s-v_{\rm TF}.$$
  On a UEG, $v_P^{\rm phys}=v_{\rm TF}>0$ while $v_P^{\rm TFex}=0$. This distinction is essential and was separated in Schema 2.0.

### 1.2 Exact constraints audited
1. Uniform scaling $T_s[\rho_\lambda]=\lambda^2T_s[\rho]$, $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$.
2. Exact 3D UEG/TF limit $T_P[\rho_0\mathbf 1_\Omega]\to C_{\rm TF}\rho_0^{5/3}|\Omega|$ (thermodynamic version, not finite-box $N\le2$).
3. Fixed-gap size consistency across a 21-Bohr vacuum gap (Gate 0 convention).
4. Exact two-electron singlet sector: $T_P[2\psi^2]=0$ for normalized one-orbital $\psi\in H^1$.
5. Global positivity of $v_P^{\rm phys}$ (or of the TF excess, where stated).
6. Smoothness/regularity of the first variation in a named functional topology.

### 1.3 Contributions / novelty statement
- **Theorem A (hardened thermodynamic packet no-go):** incompatibility of one-sided positivity, two-electron singlet vanishing, fixed-gap size consistency, scaling, thermodynamic TF, and packetwise lsc on compactly supported clusters in $\mathbb R^3$. Apparently novel; upgrades finite-box cone-monotonicity result.
- **Theorem B (3D semilocal curvature obstruction through GEA4):** explicit critical-point and symmetric-inflection-point formulas; part (i) overlaps prior GGA literature, part (ii) gives a sharp $\nabla^4\rho$ theorem.
- **Theorem C (fixed positive kernel UV/IR obstruction):** scaling + UEG force degree $-3$ kernel; only $c\delta_0$/local TF survives. Compact lemma, partially overlapping standard scaling/harmonic analysis.
- **Theorem D (density-dependent Helmholtz adjoint sign reversal and variational escapes):** threshold $\ell^2_\rho>0\iff p>a/(12b)$, explicit negative pockets, and complete obstruction analysis of localized Danskin infimum/supremum variants. Genuinely novel; no published `yGGA`/Yukawa construction uses this self-adjoint vacuum-regularized adjoint or reports the pocket threshold.
- **Clarification E (schema positivity pinning):** exact UEG/TF plus global $v_s-v_{\rm TF}\ge0$ forces pure TF. Short remark; prevents conflation of the two potentials.

### 1.4 Literature context (short, not a review)
Cite verified sources from `LITERATURE_AUDIT.md`:
- Levy & Ou-Yang (1988) for Pauli potential positivity and singlet vanishing.
- Lieb (1983) on exact convex Levy–Lieb functional and ensembles.
- Kraisler & Schild (2020) on integer-$N$ discontinuities of $v_P$.
- Karasiev/Trickey/Luo and Constantin/Fabiano/Della Sala for GGA/meta-GGA negativity observations.
- Blanc & Cancès (2005) for fixed-kernel instability.
- Sarcinella et al. (2021, 2023), Fabiano et al. (2022) for real-space Yukawa KEDFs (`yGGA`, `Yuk1`–`Yuk4`).
- Majumdar, Shi & Vignale (2025) for periodic-solid Pauli potential constructions.
- Mi, Luo, Trickey & Pavanello (2023) review for standard OF-DFT scaling/kernel conventions.

**Positioning sentence:** the paper does not claim to rule out all OF-DFT functionals; it proves sharp impossibility frontiers for the major local, fixed-kernel, and localized variational architectures, and isolates the exact axioms that any survivor must weaken.

---

## 2. Definitions, density cone, and functional-analytic hypotheses

### 2.1 Functional and scaling
- $F[\rho]=T_P[\rho]$, $F[0]=0$.
- Scaling operator $S_\lambda\rho(x)=\lambda^3\rho(\lambda x)$ and expanding dilation $D_s\rho(x)=s^{-3}\rho(x/s)=S_{1/s}\rho(x)$.
- $F[D_s\rho]=s^{-2}F[\rho]$, mass preserved, support distances multiplied by $s$.

### 2.2 Potential conventions
- Physical Pauli $v_P^{\rm phys}=v_s-v_{\rm vW}$.
- TF-excess $v_P^{\rm TFex}=v_s-v_{\rm TF}$.
- UEG values: $v_P^{\rm phys}=v_{\rm TF}=(5/3)C_{\rm TF}\rho_0^{2/3}>0$, $v_P^{\rm TFex}=0$.
- Related lemma: if $T_s=T_{\rm TF}+Q$ and $\delta Q/\delta\rho\ge0$ globally with $Q[c]=0$ for uniform $c$, then $Q\equiv0$ on bounded positive periodic densities (schema pinning).

### 2.3 Hypotheses used by the main theorem (A1–A6)
State cleanly:
- **A1:** affine-path continuity and interior Gateaux derivative $\int(\rho-\sigma)v_P^{\rm phys}[(1-t)\sigma+t\rho]\ge0$ on every segment used.
- **A2:** $F[2\psi^2]=0$ for every admissible normalized $\psi\in H^1(\mathbb R^3)$.
- **A3:** $F[A+B]=F[A]+F[B]$ for compact supported $A,B$ with $\operatorname{dist}(\operatorname{supp}A,\operatorname{supp}B)\ge21$ Bohr.
- **A4:** exact $\lambda^2$ scaling.
- **A5:** thermodynamic TF law for compact cube targets $U_M=\rho_0\mathbf 1_{(0,Ma)^3}$: $F[U_M]/|\Omega_M|\to C_{\rm TF}\rho_0^{5/3}>0$.
- **A6:** packetwise sequential lower semicontinuity $F[U_M]\le\liminf_{\lambda\to\infty}F[u_{\lambda,M}]$ for the explicit packet sequence.

**Topology remark:** A6 follows from $L^{5/3}$ continuity or Fréchet $C^1$ in $L^1\cap L^{5/3}$. A pointwise bound $0\le\tau_P\le C\rho^{5/3}$ alone does not imply A6; it does so with a.e./weak $L^1$ energy-density convergence. Fixed finite-jet semilocal laws need no limiting topology.

---

## 3. Preliminary lemmas

- **Lemma 3.1 (order monotonicity):** A1 gives $0\le\sigma\le\rho\implies F[\sigma]\le F[\rho]$, using one-dimensional mean-value theorem along affine segment.
- **Lemma 3.2 (low-mass zero sector on $\mathbb R^3$):** for smooth compact $\sigma$ with $N[\sigma]<2$, choose Gaussian $\phi=\pi^{-3/2}e^{-|x|^2}$ and $Q=\sigma+(2-N[\sigma])\phi$; then $\psi=\sqrt{Q/2}\in H^1$ and $0\le F[\sigma]\le F[Q]=0$. Explicitly avoids periodic-torus $N\le2$ ambiguity.
- **Lemma 3.3 (scaling implies any-gap additivity):** A3+A4 imply additivity for every positive gap $\varepsilon>0$: dilate by $s=21/\varepsilon$, apply fixed-21 A3, scale back.
- **Lemma 3.4 (SOS energy positivity $\ne$ potential positivity):** counterexample from Round1 SR(4): $T_P=\int\Phi^2\ge0$ yet $v_P(0)=-1.156536$ on adversarial density. Use to frame why Theorem A uses derivative sign, not energy density sign.

---

## 4. Main theorem: thermodynamic packet no-go on $\mathbb R^3$

### 4.1 Compact packet construction
- Fixed $\rho_0>0$, $a=\rho_0^{-1/3}$, cube cluster $\Omega_M=(0,Ma)^3$, $M^3$ pitch-$a$ cells.
- $C^\infty$ smoothstep $S(t)=e^{-1/t}/(e^{-1/t}+e^{-1/(1-t)})$; properties $0\le S\le1$, $S'≥0$, flat endpoints.
- $b_{\lambda,M}=\sum_j\prod_\alpha S(\lambda(a/2-|x_\alpha-c_{j\alpha}|)-21/2)$; supports are disjoint cubes of side $a-21/\lambda$, flat cores side $a-23/\lambda$, gap $21/\lambda$; $0\le b\le1$.
- $p_{\lambda,M}=\rho_0 b_{\lambda,M}$, $u_{\lambda,M}=\rho_0 b_{\lambda,M}^2$, pointwise $0\le u\le p$.

### 4.2 Zero-energy identity and contradiction
- Dilate by $D_\lambda$: packet gaps become exactly 21 Bohr, packet masses $\rho_0(a-21/\lambda)^3<1<2$.
- Each packet $F=0$ by Lemma 3.2; iterated size consistency/P Lemma 3.3 gives $F[D_\lambda p]=0$; monotonicity gives $F[D_\lambda u]=0$; scaling back gives $F[u_{\lambda,M}]=0$.
- Shell volume bound $M^3[a^3-(a-23/\lambda)^3]$ gives $u_{\lambda,M}\to U_M$ in every $L^r$, fixed $M$.
- A6 forces $F[U_M]=0$ for all $M$, contradicting A5.
- Smooth flat-top targets $U_M=\rho_0h_M^2$ extend the same proof; sharp cube boundary is not a loophole.

### 4.3 Topology corollaries and scope
- Corollary: no $L^{5/3}$-continuous or Fréchet $C^1$ $T_P$ satisfies A1–A5.
- Pointwise Pauli density bound: if $0\le\tau_P[\rho]\le C\rho^{5/3}$ and energy densities converge a.e./weakly, DCT closes contradiction; bound alone does not imply convergence (give abstract counterexample on a sequence, not a KEDF).
- Semilocal finite-jet corollary: if $\tau_P=f(\rho,\nabla\rho,\dots,D^k\rho)$ with $f\ge0$, flat cores force $f(\rho_0,0,\dots,0)=0$; no topology limit needed.
- Exact quantum escape: $T_s$ exact fails A6 in strong topology because $T_{\rm vW}[u_{\lambda,M}]\ge \rho_0M^3\lambda I_S(a-23/\lambda)^2\to\infty$; exact ensemble is not $C^1$ across $N=2$ (Kraisler–Schild). Explain carefully that A1 only needs interior-path differentiability, so the integer jump alone is not a contradiction, but exact constrained-search theory lacks the full off-shell A1–A6 package.
- Remark: size consistency only at gap 21 is enough; Lemma 3.3 propagates every positive gap. Periodic torus is not needed.

---

## 5. Three-dimensional semilocal curvature obstruction (Theorem B / D2a)

### 5.1 Setup
$T_P=\int \rho^{5/3}G(p,q)d^3r$, $p=|\nabla\rho|^2/(4c\rho^{8/3})$, $q=\nabla^2\rho/(4c\rho^{5/3})$, $c=(3\pi^2)^{2/3}$; exact UEG $G(0,0)=C_{\rm TF}$, GEA2 $G_p(0,0)=-4c/9$.

### 5.2 Exact Euler derivative and critical-point formulas
- State Euler derivative equation.
- At $\nabla\rho=0$:
  $$v_P^{\rm phys}=v_{\rm TF}(\rho)+\frac{2}{9}\frac{\nabla^2\rho}{\rho},\qquad
  v_s-v_{\rm TF}=-\frac{1}{36}\frac{\nabla^2\rho}{\rho}.$$
- Sharp maxima/minima drive each sign negative; explicit Gaussian and $(1+a r^2)e^{-r^2/2}$ examples.

### 5.3 Fourth-order inflection theorem
- If $G_{qq}(0,0)\ne0$, at symmetric inflection point $\nabla\rho=\nabla^2\rho=0$:
  $$v_P^{\rm phys}(0)=v_{\rm TF}(\rho_0)+\frac{G_{qq}(0,0)}{16c^2\rho_0^{5/3}}\nabla^4\rho(0)+o(\nabla^4\rho).$$
- Exact Lindhard GEA4 gives $G_{qq}(0,0)=8\pi^{4/3}/(45\cdot 3^{1/3})\approx0.567157$, so exact UEG+GEA2+GEA4 impossible with global positivity.
- Literature overlap paragraph (Karasiev–Trickey–Luo; Constantin et al.; Laricchia et al.; DSLP 2025). Position as sharpened lemma, not primary novelty.

---

## 6. Fixed positive kernel obstruction (Theorem C / D2b)

- Class: $T_P=\iint \rho(x)^a K(x-y)\rho(y)^b dxdy$, fixed $K\ge0$, $a,b\ge0$, $a+b>0$.
- Scaling forces $d_K=3(a+b)-8$; UEG forces $a+b=5/3$ and $d_K=-3$.
- Any nonzero ordinary nonnegative degree-$-3$ kernel $|z|^{-3}\Omega(\hat z)$ has UV and IR log divergences; finite homogeneous positive distribution only $c\delta_0$ (local TF).
- Thus no fixed positive nonlocal kernel satisfies scaling+UEG+N=2 singlet condition.
- Dimension note: in 3D $a+b=5/3$, unlike 1D; mention Round2 1D version and known WT/signed kernel contrasts (Blanc–Cancès 2005).
- Literature overlap paragraph; treat as structural lemma.

---

## 7. Vacuum-regularized Helmholtz screening and variational escapes (Theorem D / D2c–R5)

### 7.1 Prescribed screening length
- $L_\ell=1-\nabla\cdot(\ell^2\nabla)$, $u=L_\ell^{-1}\rho$, $\Phi=C\int u^{5/3}$.
- Exact adjoint: $w=L_\ell^{-1}(\frac53C u^{2/3})$,
  $$\delta\Phi=\int w\,\delta\rho-\int\delta\ell^2\nabla w\cdot\nabla u.$$
- Scale-covariant vacuum regularization $\ell^{-2}=ac\rho^{2/3}+b|\nabla\rho|^2/\rho^2$; compute
  $$\frac{\partial\ell^2}{\partial\rho}=\frac{2\rho(3b|\nabla\rho|^2-ac\rho^{8/3})}{3(ac\rho^{8/3}+b|\nabla\rho|^2)^2},$$
  so $\ell^2_\rho>0\iff p>a/(12b)$; negative pockets when $\nabla w\cdot\nabla u>0$. Include explicit planar-periodic example $\min v_P=-4.7649$.
- Compare bare TF $\ell\propto\rho^{-1/3}$ ($\ell^2_\rho<0$, positivity-reinforcing but vacuum-divergent) vs unregularized `yGGA` $k_F(\mathbf r)$; novelty statement.

### 7.2 Variational Danskin responses
- General envelope: at unique regular optimizer, $\delta\ell_*/\delta\rho$ drops out; $v_P=w_{\ell_*}\ge0$.
- Fixed-$\ell$ positivity and Danskin envelope exemption.
- Localized infimum with cost $\kappa\int\ell^{-2}\rho d^3r$ (R4): no finite uniform minimizer; constant component homogenizes to $C_{\rm TF}N^{5/3}V^{-2/3}$ with negative schema potential; opposite supremum collapses to local TF; component-merging discontinuity.
- Right-sign localized supremum with $-\kappa\int\ell^{-5}d^3r$ (R5):
  - same $\lambda^2$ scaling; interior EL $\nabla w\cdot\nabla u=(5\kappa/2)\ell^{-7}>0$.
  - UEG no finite maximizer ($\ell\to\infty$), limiting $v_P=v_{\rm TF}$.
  - planar symmetric vacuum midplane contradiction for finite regular maximizer.
  - exact scalar-envelope size-consistency failure of $0.09394$ Ha (rigorous lower bound $0.08296$ Ha).
  - variable-field evidence: symmetric branch nonadditivity $0.05039$ Ha; boundary-seeking sequences $0.05330$ Ha; midplane $\ell$ grows under refinement.
  - scope caveat: a non-attained symmetry-broken set-valued global supremum is not ruled out by a general theorem; what is ruled out is every regular finite-field Danskin implementation satisfying 21-Bohr additivity.

---

## 8. Related architectures and what is not ruled out

- **Global $N$-gated structural functionals:** exact $N=2$ vanishing requires a switch at $N=2$; breaks 21-Bohr size consistency (Round 2 NTF, Round 3 gated candidates; explicit two-fragment defect). Not universal for all nonlocal/structural functionals, but rules out the natural class.
- **Global-moment functionals $I_\alpha^\beta N^{1-\beta}$:** global $N$ and moment mixing break additivity; Round2/3 candidate fails size consistency.
- **Running-max / order-statistic envelopes:** monotonicity can be exact but functional derivative has Dirac atoms at record maxima and non-Gâteaux ties; potential TV diverges $1/\Delta x$, SCF fails (Round3 ENV15). Mention as regularity obstruction, not theorem-level.
- **Schema positivity pinning remark:** if one imposes $v_s-v_{\rm TF}\ge0$ globally plus exact UEG, only $T_s=T_{\rm TF}$ survives. Emphasize physical $v_P$ is the meaningful positivity notion.
- **Escape routes:** nonlocal density-dependent finite-range kernels without global descriptors; strong-kinetic-topology functionals outside A6; explicit discontinuous or set-valued extensions; weakening exact UEG on all finite cells (thermodynamic only) or relaxing $N\le2$ singlet exactness on off-shell densities. State these as open.

---

## 9. Discussion and implications for OF-DFT

- Which exact axiom must yield: cannot have all of (i) global physical Pauli positivity on positive cone, (ii) exact all-orbital $N\le2$ vanishing, (iii) 21-Bohr size consistency, (iv) exact $\lambda^2$ scaling, (v) exact thermodynamic 3D TF, and (vi) packetwise lower semicontinuity/Fréchet smoothness.
- Why this matters for functional design: local GGA/meta-GGA curvature and fixed-kernel constraints are not merely technical; exact UEG/GEA2/GEA4 puts unavoidable negative curvature/pockets. Vacuum regularization of Helmholtz screening flips adjoint sign exactly where density is steep; a variational optimizer suppresses the adjoint term only if finite/unique and size-consistent, which fails in localized constructions.
- Constructive implication: any viable smooth 3D OF-DFT candidate must explicitly sacrifice at least one axiom (usually global off-shell positivity or $N\le2$ exactness or fixed-gap additivity) or be formulated in a topology where packet sequences are excluded. This is a design map, not a claim that all approximations are futile.
- Relation to exact DFT: exact Levy–Lieb functional is convex in ensemble sense but has integer discontinuities; ground-state positivity is not an arbitrary off-shell $C^1$ cone positivity. Explain.

---

## 10. Limitations, open problems, and claims we do not make

- No universal no-go for pure affine-Gâteaux functionals without A6/energy-density convergence or strong kinetic topologies.
- Variable-field right-sign VSP global existence/uniqueness remains open (only regular/symmetric/scalar cases theorem-level; variable field numerical).
- No claim against signed kernels, non-translation-invariant/density-dependent finite-range kernels, or global-moment/structural descriptors outside demonstrated classes.
- No constructive 3D Gate 0–3 candidate currently exists; literature audit's bottom line remains: pair these obstructions with a working candidate only if aiming at a broad PRB/JCTC paper; standalone math-physics paper should foreground the hardened theorem and D2c/D2a(ii), not overclaim Carl-Friedrich or practical accuracy.
- No claims about 1D/2D beyond dimension-marked lemmas; periodic finite-box exact TF is deliberately replaced by thermodynamic formula.

---

## 11. Figures, tables, and supplementary material

**Main tables**
1. **Axiom obstruction map:** rows = architectures (3D semilocal GGA/mGGA, fixed positive kernel, prescribed Helmholtz, localized Danskin inf/sup, global N-gated, running envelope); columns = scaling, UEG/TF, size consistency, $N=2$ exact, global $v_P$, smoothness; entries theorem/counterexample/obstruction. Cite lemma/theorem numbers.
2. **Packet geometry and mass/volume limits:** $a, R, H$, gap, mass bound $\rho_0(a-21/\lambda)^3$, shell volume expansion, $T_{\rm vW}$ lower-bound.
3. **Verification matrix:** claim ID, SymPy script, check count (22, 13, 47, etc.), key numerical values, report path.
4. **Literature grading table:** four claims (`APPARENTLY_NOVEL`, `PARTIAL_OVERLAP`, etc.), closest citations.

**Figures**
- Schematic of 2D/3D smooth packet array with gap $21/\lambda$ and dilation to 21 Bohr; pointwise majorization $u\le p$.
- Plot of D2c negative pocket: $\ell^2_\rho$ sign / $v_P$ on planar density, threshold $p>a/(12b)$.
- Plot of D2a curvature counterexamples: sharp Gaussian maximum/minimum, inflection $\nabla^4\rho$.
- Optional: VSP midplane $\ell_{\max}$ growth under mesh refinement.

**Appendices**
- Appendix A: detailed packet algebra and $L^r$ shell bound; proof of Lemma 3.3.
- Appendix B: exact Euler derivative derivations and SymPy verification code locations.
- Appendix C: topological counterexample $f(x,y)=x^2y/(x^4+y^2)$ for affine-line-Gateaux vs sequential continuity (clearly labeled not a KEDF).
- Appendix D: reproducibility manifest of scripts and reports.
- Appendix E (optional): Lean formalization of finite-dimensional scaling algebra/packet inequalities; not required for paper-level proof.

---

## 12. Draft theorem/proof checklist (what is already checked vs needed before submission)

| Item | Status | Evidence / script |
|---|---|---|
| Main hardened Theorem A (A1–A6 incompatible, R³ packets, any-gap additivity, topology scoping) | Proved; 47/47 checks | `round5_closing/THEOREM_HARDENED.md`, `verify_theorem_r5.py` |
| D2a GGA critical-point and quartic $\nabla^4\rho$ theorem | Proved; 22/22 SymPy checks | `round3_size_consistent_3d/m8_verify_obstructions.py`, `m8_counterexamples.py` |
| D2b fixed positive kernel degree $-3$ log divergence | Proved; symbolic/numeric cutoff checks | `m8_verify_obstructions.py`, `m8_counterexamples.py` |
| D2c prescribed Helmholtz sign-reversal threshold and negative pocket | Proved; alpha/high-p example | `m8_notes.md`; `m8_verify_obstructions.py` |
| R4 localized Danskin infimum collapse & schema pinning | Proved; 9/9 checks | `round4_targeted_3d/worker2_danskin/m2_verify_danskin.py` |
| R5 right-sign VSP supremum obstructions | UEG/midplane/scalar exact; variable field numerical | `round5_closing/worker1_vsp/verify_vsp_r5.py` (13/13) |
| Uniform scaling / UEG / 21-Bohr Gate-0 lemmas | Machine-checked in candidate reports/verifier | `runs/round4/*_report.json`, `round4_targeted_3d/summary_r4.csv` |
| Literature grading and citations | 37 verified references, 0 UNVERIFIED | `round3_size_consistent_3d/LITERATURE_AUDIT.md` |
| Open: variable-field VSP global set-valued extremum | Only numerical/boundary-seeking evidence | state honestly as open |
| Open: constructive 3D Gate 0–3 shell-forming candidate | Not found | state as companion need, not claimed |

---

## 13. One-paragraph elevator summary for journal cover letter

We prove that several exact requirements routinely imposed on orbital-free kinetic-energy functionals cannot coexist. On compactly supported $\mathbb R^3$ clusters, we show that unrestricted Pauli-potential positivity, exact two-electron singlet vanishing, fixed-gap size consistency, exact $\lambda^2$ scaling, and the thermodynamic three-dimensional Thomas–Fermi limit contradict packetwise lower semicontinuity; the proof uses smooth low-mass packets, a scaling-implies-any-gap additivity lemma, and a dilation argument with no periodic wraparound. We complement this with sharp semilocal curvature no-go theorems through GEA4, a fixed-positive-kernel UV/IR obstruction, and a complete analysis of vacuum-regularized Helmholtz screening and variational Danskin escapes. The results explain which exact axiom a viable three-dimensional OF-DFT approximation must relax, and why exact ensemble DFT avoids the contradiction through non-smooth integer-electron behavior and strong-kinetic divergence.
