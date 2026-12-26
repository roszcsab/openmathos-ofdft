# The thermodynamic packet no-go theorem on $\mathbb R^3$

## 1. Result and exact scope

We consider a Pauli functional $F=T_P=T_s-T_{\rm vW}$, normalized by $F[0]=0$, on a specified cone $\mathcal D$ of nonnegative densities on **ordinary Euclidean space** $\mathbb R^3$. No density is periodically identified. The cone must contain the zero density, the explicit packets and their dilates below, the affine segments used in the majorization argument, and the uniform (or smooth flat-top) cube targets. All operations used below are assumed to stay in $\mathcal D$.

Put $q=5/3$, and let $R=21$ Bohr. The following hypotheses are deliberately off-shell and unrestricted; positivity only on Kohn--Sham ground-state densities is not Hypothesis A1.

* **A1 (affine path regularity and potential positivity).** On every closed affine segment used below, $t\mapsto F[\sigma+t(\rho-\sigma)]$ is continuous, and in its interior it is Gâteaux differentiable with derivative
  $$\int_{\mathbb R^3}(\rho-\sigma)(x)\,v_P[(1-t)\sigma+t\rho](x)\,dx\ge0.$$
  Norm-$C^1$ regularity is not required here.
* **A2 (two-electron singlet sector).** $F[2\psi^2]=0$ for every admissible normalized $\psi\in H^1(\mathbb R^3)$ representing one doubly occupied spatial orbital. The explicit majorants below have smooth, strictly positive $\psi$.
* **A3 (fixed-gap size consistency).** If $A,B\in\mathcal D$ have compact supports and $\operatorname{dist}(\operatorname{supp}A,\operatorname{supp}B)\ge R$, then $F[A+B]=F[A]+F[B]$. The proof also works verbatim if equality is required only at gap exactly $R$.
* **A4 (exact coordinate scaling).** With $S_\lambda\rho(x)=\lambda^3\rho(\lambda x)$,
  $$F[S_\lambda\rho]=\lambda^2F[\rho]\qquad(\lambda>0).$$
* **A5 (thermodynamic Thomas--Fermi law).** For the compact-cube targets $U_M$ below,
  $$\frac{F[U_M]}{|\Omega_M|}\longrightarrow C_{\rm TF}\rho_0^{5/3}>0\qquad(M\to\infty).$$
  Here $E$ in the thermodynamic statement is the **Pauli energy** $F$; on a uniform interior $T_{\rm vW}=0$, so this is the usual TF requirement without assigning a distributional vW energy to a sharp cube boundary.

The main theorem uses only the following one-sided topology condition, which is weaker than $L^{5/3}$ continuity.

* **A6 (packetwise sequential lower semicontinuity).** For each fixed $M$, the explicit sequence $u_{\lambda,M}\to U_M$ constructed in §4 satisfies
  $$F[U_M]\le\liminf_{\lambda\to\infty}F[u_{\lambda,M}].$$

**Theorem 1.** A1--A6 are mutually incompatible. In particular, A1--A5 cannot hold together with $L^{5/3}$ continuity at the targets $U_M$, nor with Fréchet differentiability in $L^1\cap L^{5/3}$.

Two further topology statements are proved in §7:

1. A pointwise energy-density bound $0\le\tau_P[\rho]\le C\rho^{5/3}$ gives a dominated majorant and hence proves the theorem **if** the energy densities themselves converge almost everywhere (or converge weakly in $L^1$ to the correct limit) along the packet sequence. The bound alone does not imply that convergence.
2. If $\tau_P[\rho](x)=f(\rho(x),\nabla\rho(x),\ldots,D^k\rho(x))$ is genuinely semilocal with one fixed law $f$, then the flat packet cores make the contradiction immediate. In that special case no sequential-continuity hypothesis is needed at all.

The theorem does not rule out a functional differentiable only in a strong kinetic metric in which the packet sequence does not converge, nor a pure affine-Gâteaux functional lacking A6 or an equivalent energy-density convergence statement.

## 2. Monotonicity and the compactly supported low-mass lemma

### Lemma 1 (order monotonicity).

If $0\le\sigma\le\rho$ and A1 applies to their joining segment, then $F[\sigma]\le F[\rho]$. Indeed, the scalar function $g(t)=F[\sigma+t(\rho-\sigma)]$ has $g'(t)\ge0$, so the one-dimensional mean value theorem gives $g(1)\ge g(0)$. Taking $\sigma=0$ also gives $F[\rho]\ge F[0]=0$. No global norm continuity is used in this step.

### Lemma 2 (mass below two has zero energy).

Let $\sigma\in\mathcal D$ be smooth and compactly supported with $m=\int\sigma<2$. Then A1--A2 imply $F[\sigma]=0$.

**Proof on $\mathbb R^3$.** Choose the strictly positive normalized Gaussian
$$\phi(x)=\pi^{-3/2}e^{-|x|^2},\qquad \int_{\mathbb R^3}\phi=1,$$
and set $c=2-m>0$ and
$$Q=\sigma+c\phi,\qquad \int Q=2,\qquad Q>0.$$
On compact sets $Q$ is bounded below by a positive constant. Outside $\operatorname{supp}\sigma$, $\sqrt{Q}=\sqrt c\,\sqrt\phi$, whose $H^1$ norm is finite. Thus $\psi=\sqrt{Q/2}\in H^1(\mathbb R^3)$ is an admissible normalized single spatial orbital. Since $\sigma\le Q$, Lemma 1 and A2 yield
$$0\le F[\sigma]\le F[Q]=0.$$
This majorization uses no periodic box and no constant background on a torus. $\square$

Only the smooth packet majorants below are needed; no assertion is required about every arbitrary $L^1$ density of mass less than two.

## 3. Fixed-gap additivity plus scaling implies additivity across every positive gap

It is convenient to define the mass-preserving **expanding dilation**
$$D_s\rho(x)=s^{-3}\rho(x/s)=S_{1/s}\rho(x),\qquad s>0.$$
Then
$$\int D_s\rho=\int\rho,\qquad F[D_s\rho]=s^{-2}F[\rho],\qquad S_s(D_s\rho)=\rho,$$
and supports and all their Euclidean distances expand by the factor $s$.

### Lemma 3 (scaling implies any-gap additivity).

Assume A3--A4. If $A,B\in\mathcal D$ have compact supports separated by an arbitrary distance $\varepsilon>0$, then
$$F[A+B]=F[A]+F[B].$$

**Proof.** Choose $s=R/\varepsilon$ (or any $s\ge R/\varepsilon$ when A3 applies to gaps at least $R$). The supports of $D_sA$ and $D_sB$ are separated by exactly $R$. Also $D_s(A+B)=D_sA+D_sB$. Therefore
$$s^{-2}F[A+B]=F[D_s(A+B)]=F[D_sA]+F[D_sB]=s^{-2}(F[A]+F[B]).$$
Multiplying by $s^2$ proves the claim. Scaling back by $S_s$ is exactly the same computation. Compact support, smoothness, and positive support distance are preserved by these bijective coordinate maps. There is no wraparound and no identification of the two ends of a periodic cell. Iterating the pairwise statement gives finite-array additivity, since the union of already collected compact supports remains compact and keeps the same minimum distance from the next packet. $\square$

## 4. Explicit compact cube arrays in $\mathbb R^3$

Fix $\rho_0>0$ and define
$$a=\rho_0^{-1/3},\qquad \Omega_M=(0,Ma)^3,\qquad U_M=\rho_0\mathbf 1_{\Omega_M}.$$
Thus $|\Omega_M|=M^3a^3$ and, for the sharp target, $\int U_M=M^3$. Smooth flat-top targets are treated in §6.

Let $S(t)$ be the standard smooth rise
$$S(t)=\begin{cases}
0,&t\le0,\\[2pt]
\dfrac{e^{-1/t}}{e^{-1/t}+e^{-1/(1-t)}},&0<t<1,\\[4pt]
1,&t\ge1.
\end{cases}$$
It obeys $S(t)+S(1-t)=1$, $0\le S\le1$, and
$$S'(t)=S(t)(1-S(t))\left(\frac1{t^2}+\frac1{(1-t)^2}\right)>0\quad(0<t<1).$$
All derivatives vanish at the two endpoints: near $t=0$, for example, every derivative is controlled by $e^{-1/t}$ times a negative power of $t$. Hence $S\in C^\infty(\mathbb R)$.

Index the pitch cells by $j\in\{0,\ldots,M-1\}^3$:
$$K_j=\prod_{\alpha=1}^3(j_\alpha a,(j_\alpha+1)a),\qquad c_{j\alpha}=(j_\alpha+\tfrac12)a.$$
For $\lambda>H/a$, where $H=R+2=23$, define in cell $K_j$
$$\beta_{\lambda,j}(x)=\prod_{\alpha=1}^3 S\!\left(\lambda\left(\frac a2-|x_\alpha-c_{j\alpha}|\right)-\frac R2\right),$$
and define it to be zero outside $K_j$. The apparent nonsmoothness of $|\,\cdot\,|$ at a cell center is harmless: there the argument of $S$ exceeds one, so $S$ is locally constant. The support boundary is also smooth because $S$ is flat there. Set
$$b_{\lambda,M}=\sum_j\beta_{\lambda,j},\qquad
u_{\lambda,M}=\rho_0b_{\lambda,M}^2,\qquad
p_{\lambda,M}=\rho_0b_{\lambda,M}.$$
The supports of distinct $\beta_{\lambda,j}$ are disjoint compact cubes. Consequently $0\le b_{\lambda,M}\le1$ and $0\le u_{\lambda,M}\le p_{\lambda,M}$.

For one coordinate of packet $j$, its support interval and the interval on which the profile equals one are respectively
$$\left[j_\alpha a+\frac{R}{2\lambda},\,(j_\alpha+1)a-\frac{R}{2\lambda}\right],$$
$$\left[j_\alpha a+\frac{H}{2\lambda},\,(j_\alpha+1)a-\frac{H}{2\lambda}\right].$$
Thus every packet has support side $a-R/\lambda$, every flat cube core has side $a-H/\lambda>0$, and adjacent packet supports have Euclidean vacuum gap exactly $R/\lambda$ (larger for nonadjacent packets). All supports remain inside $\Omega_M$; there is no periodic neighbor across $\partial\Omega_M$.

## 5. Exact zero energies and the thermodynamic contradiction

Dilate the configuration by $D_\lambda$. Its adjacent packet gap is now exactly
$$\lambda\frac R\lambda=R=21\ \text{Bohr}.$$
The mass of one dilated majorant packet is invariant under dilation and obeys
$$m_{\lambda,j}\le \rho_0\left(a-\frac R\lambda\right)^3<\rho_0a^3=1<2.$$
Lemma 2 therefore gives zero energy for every individual majorant packet. Lemma 3, or directly A3 at the dilated gap $R$, iterated over the finite array gives
$$F[D_\lambda p_{\lambda,M}]=0.$$
Since $0\le D_\lambda u_{\lambda,M}\le D_\lambda p_{\lambda,M}$, monotonicity and nonnegativity give
$$F[D_\lambda u_{\lambda,M}]=0.$$
Scaling back with $S_\lambda$ yields the exact identity
$$\boxed{F[u_{\lambda,M}]=\lambda^2F[D_\lambda u_{\lambda,M}]=0}$$
for every fixed $M$ and every $\lambda>H/a$. No approximation or large-gap limit occurs in this identity.

Next, $u_{\lambda,M}=U_M$ on every flat core and $0\le u_{\lambda,M}\le U_M$. The per-cell set on which they can differ is contained in a cubic shell of volume at most $a^3-(a-H/\lambda)^3$. Hence, for every finite $r\ge1$,
$$\boxed{\|U_M-u_{\lambda,M}\|_{L^r(\mathbb R^3)}^r
\le \rho_0^rM^3\left[a^3-\left(a-\frac H\lambda\right)^3\right].}$$
In particular,
$$a^3-\left(a-\frac{23}{\lambda}\right)^3
=\frac{69a^2}{\lambda}-\frac{1587a}{\lambda^2}+\frac{12167}{\lambda^3}\longrightarrow0,$$
so $u_{\lambda,M}\to U_M$ in $L^{5/3}$ (and in $L^1$) at fixed $M$. Moreover $S'\ge0$ implies that $b_{\lambda,M}$, and hence $u_{\lambda,M}$, increases pointwise with $\lambda$.

A6 now forces $F[U_M]=0$ for every $M$. Therefore
$$0=\frac{F[U_M]}{|\Omega_M|}\longrightarrow C_{\rm TF}\rho_0^{5/3}>0,$$
a contradiction. This completes Theorem 1. The limits are taken in the required order: first $\lambda\to\infty$ at fixed compact cluster size $M$, then $M\to\infty$.

## 6. Sharp cubes versus smooth kinetic domains

The sharp $U_M$ is a legitimate target whenever $F$ is defined on the stated $L^1\cap L^{5/3}$ cone; only $F$, not $T_{\rm vW}[U_M]$, enters A5. If a particular formulation insists that $\sqrt{U_M}\in H^1$, replace it by a smooth flat-top target
$$U_M=\rho_0h_M^2,$$
where $h_M\in C_c^\infty(\Omega_M)$, $0\le h_M\le1$, $h_M=1$ throughout the cube outside a boundary layer of fixed width independent of $M$, and the face/edge boundary profiles are independent of $M$. Assume A5 for these smooth targets. For the total energy $E=T_s$, this is the same bulk TF hypothesis: vW vanishes in the uniform bulk and its fixed-profile boundary contribution is only $O(M^2)$.

The identical proof applies by changing only the target and majorized density to
$$u_{\lambda,M}=U_Mb_{\lambda,M}^2,\qquad p_{\lambda,M}=\rho_0b_{\lambda,M}.$$
Indeed $0\le u_{\lambda,M}\le p_{\lambda,M}$, the majorant packet masses are unchanged, and
$$|U_M-u_{\lambda,M}|=U_M(1-b_{\lambda,M}^2),$$
so precisely the same shell bound and $L^r$ convergence hold. The vW energy of $U_M$ is finite, and its boundary cost is $O(M^2)$ for a fixed boundary profile; it cannot alter the bulk TF density in A5. Thus the use of compact cubes creates no hidden sharp-boundary loophole.

## 7. What the pointwise Pauli-energy-density bound does and does not prove

Suppose that on the densities under consideration
$$F[\rho]=\int\tau_P[\rho](x)\,dx,\qquad
0\le\tau_P[\rho](x)\le C\rho(x)^{5/3}.$$

### 7.1 Dominated-convergence criterion

Because $0\le u_{\lambda,M}\le\rho_0\mathbf1_{\Omega_M}$ (and likewise for the smooth flat-top version),
$$0\le\tau_P[u_{\lambda,M}]\le C\rho_0^{5/3}\mathbf1_{\Omega_M}\in L^1(\mathbb R^3).$$
Therefore, **if**
$$\tau_P[u_{\lambda,M}](x)\longrightarrow\tau_P[U_M](x)
\quad\text{for almost every }x,$$
then dominated convergence and §5 give
$$F[U_M]=\lim_{\lambda\to\infty}F[u_{\lambda,M}]=0.$$
The thermodynamic contradiction follows. Weak $L^1$ convergence of these energy densities to $\tau_P[U_M]$ is also sufficient. Although the densities themselves have an almost-everywhere convergent subsequence, a functional-valued $\tau_P[\rho]$ (especially one depending on gradients) need not inherit that convergence. The stated energy-density convergence is only packetwise: it does not require $F$ to be continuous in a gradient norm, nor does it require $\nabla u_{\lambda,M}$ to converge in $L^{5/3}$.

The upper bound alone controls $F[\rho]$ by $C\|\rho\|_{5/3}^{5/3}$ and implies continuity at the zero density. It does **not** control $F[U_M]-F[u_{\lambda,M}]$ at a nonzero target. To see the precise logical failure, take any $\rho_n\ne U$ with $\rho_n\to U$ in $L^{5/3}$ and define an abstract energy assignment only on $\{U\}\cup\{\rho_n\}$ by $\tau[U]=CU^{5/3}$ and $\tau[\rho_n]=0$. Its integrated energies obey the pointwise bound, yet $F[\rho_n]=0$ and $F[U]=C\|U\|_{5/3}^{5/3}>0$. This is solely a counterexample to the claimed dominated-convergence implication, **not** a scaling- or size-consistent KEDF witness. The semilocal case below explains why such an assignment cannot be replaced by one fixed local $f$.

The minimal scalar missing condition is the one-sided inequality A6. At the density level, a sufficient substitute is
$$\tau_P[U_M](x)\le\liminf_{\lambda\to\infty}\tau_P[u_{\lambda,M}](x),$$
together with Fatou's lemma. An upper semicontinuity statement has the wrong direction and is not enough.

### 7.2 Semilocal energy densities need no limiting topology

Now specialize to a fixed finite-jet law
$$\tau_P[\rho](x)=f(\rho(x),\nabla\rho(x),\ldots,D^k\rho(x)),$$
with $f$ Borel measurable and the same nonnegative pointwise bound (with the jet interpreted almost everywhere for a sharp cube). For each $\lambda$, §5 gives $F[u_{\lambda,M}]=0$, and nonnegativity of the integrand then gives $\tau_P[u_{\lambda,M}]=0$ almost everywhere. On every positive-volume flat cube core,
$$u_{\lambda,M}=\rho_0,\qquad \nabla u_{\lambda,M}=0,\qquad\ldots,\qquad D^ku_{\lambda,M}=0.$$
Consequently $f(\rho_0,0,\ldots,0)=0$. The bound also gives $f(0,0,\ldots,0)=0$.

For a sharp uniform cube this immediately yields $F[U_M]=0$, without taking the $\lambda$ limit. For a smooth flat-top cube, the bulk and exterior energies vanish and the remaining fixed-width boundary contribution is $O(M^2)$ by the pointwise bound; hence $F[U_M]/M^3\to0$, again contradicting A5. Thus, for a genuinely semilocal energy density with the stated nonnegative gauge, flat-core constancy is stronger than any dominated-convergence argument. Nonlocal functional-valued densities $\tau_P[\rho]$ still require A6 or a convergence statement such as §7.1.

## 8. Why the strong-kinetic and exact-quantum cases are outside the theorem

### 8.1 The vanishing trenches have divergent vW energy

For the sharp-target packet $u_{\lambda,M}=\rho_0b_{\lambda,M}^2$,
$$T_{\rm vW}[u_{\lambda,M}]
=\frac12\int|\nabla\sqrt{u_{\lambda,M}}|^2dx
=\frac{\rho_0}{2}\int|\nabla b_{\lambda,M}|^2dx.$$
Define the fixed positive number
$$I_S=\int_0^1S'(t)^2dt>0.$$
On one right (or left) transition edge of a one-coordinate profile, the transition width is $1/\lambda$ and
$$\int_{\rm one\ edge}|\partial_x\beta_\lambda|^2dx=\lambda I_S.$$
Take the transverse coordinates in the flat core square of side $L_\lambda=a-H/\lambda$. On every such cross section, both axial edges contribute $2\lambda I_S$. Restricting the full gradient integral to these cross sections gives the rigorous lower bound
$$\boxed{T_{\rm vW}[u_{\lambda,M}]
\ge \rho_0M^3\lambda I_S\left(a-\frac{23}{\lambda}\right)^2
\sim \rho_0M^3a^2I_S\,\lambda\longrightarrow\infty.}$$
The same estimate applies to interior packets of the smooth flat-top version, where $h_M=1$ and $\nabla h_M=0$.

Hence $\sqrt{u_{\lambda,M}}$ does not converge in $H^1$ to a finite-kinetic-energy target. Continuity or differentiability of $T_s$ only in a metric controlling $\|\nabla\sqrt\rho\|_2$ therefore says nothing about A6 along this $L^{5/3}$ packet sequence. This is a precise escape, not an assertion that $T_P$ itself must diverge.

### 8.2 The exact $N\le2$ sector and the integer derivative discontinuity

For exact spin-unpolarized ensemble quantum mechanics with $N=\int\sigma\le2$ and $\sqrt\sigma\in H^1$, the normalized orbital $\psi=\sqrt{\sigma/N}$, occupied with total weight $N\le2$, gives
$$N\frac12\int|\nabla\psi|^2dx
=\frac12\int|\nabla\sqrt\sigma|^2dx=T_{\rm vW}[\sigma].$$
It therefore attains the vW lower bound and $T_P^{\rm exact}[\sigma]=0$. This exact low-mass zero sector does not supply the unrestricted smooth cone required by A1.

More specifically, Kraisler and Schild prove that when the electron number crosses an integer, the exact ensemble Pauli potential jumps by a spatially uniform constant (the Kohn--Sham gap): E. Kraisler and A. Schild, *Phys. Rev. Research* **2**, 013159 (2020), [doi:10.1103/PhysRevResearch.2.013159](https://doi.org/10.1103/PhysRevResearch.2.013159). At the spin-compensated $N=2$ closure this defeats unrestricted $C^1$ dependence through the majorization endpoint. Because A1 requires only interior-path differentiability, however, the jump does **not** by itself negate A1 or order monotonicity. The precise statement is that exact quantum mechanics is not a $C^1$ counterexample to Theorem 1, and that the full simultaneous off-shell package A1--A6 is not available from exact constrained-search theory: strong-kinetic continuity gives no A6 along these packets, and ground-state representability does not provide the unrestricted smooth cone. Together, the strong-kinetic topology, the restricted domain, and the integer discontinuity explain why the theorem is consistent with exact quantum mechanics without overclaiming a consequence of the jump alone.

## 9. Reproducibility and non-claims

The companion script `verify_theorem_r5.py` checks symbolically and numerically the smoothstep identities, support/core geometry, exact dilation gap, mass bounds, pointwise majorization, shell-volume and $L^{5/3}$ limits, scaling algebra, monotonicity of the packet family, the vW lower-bound asymptotic, and the thermodynamic normalization. Its machine-readable output is stored in `worker2_theorem/VERIFICATION_R5.json`.

No reference or blind density is read, no empirical parameter is introduced, and no Kohn--Sham solver is run. No constructive witness arises from this obstruction proof, so there is no candidate module, structural hash, or Gate-0/1/2 report to claim. `evaluate_candidate.py` was not run and Gate 3 was not attempted.
