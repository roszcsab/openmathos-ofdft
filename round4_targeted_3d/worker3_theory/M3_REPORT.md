# Worker 3: scaled-packet thermodynamic no-go, with exact smoothness scope

## Result

Let $T_P=T_s-T_{\rm vW}$, normalized by $T_P[0]=0$. Assume unrestricted Pauli-potential positivity, $21$-Bohr size consistency, exact coordinate scaling, and $T_P=0$ on every isolated two-electron single-orbital density.

**No such functional can recover the 3D Thomas–Fermi thermodynamic limit if $T_P$ is continuous in $L^{5/3}$ at uniform periodic densities.** In particular, this rules out every Fréchet-$C^1$ functional on $L^{5/3}$ (or on $L^1\cap L^{5/3}$ with its usual norm), and every functional whose continuous-Gâteaux $C^1$ hypothesis implies such continuity.

The conclusion is stronger than the Round-2 finite-box argument: it uses only thermodynamic TF, and the $21$-Bohr separation is fixed exactly, not sent to infinity. The new ingredient is to dilate the packet configuration before applying coordinate scaling. This shrinks the vacuum trenches while preserving every packet mass and every zero packet energy.

This is not a claim about pure affine-Gâteaux-differentiable functionals with no sequential continuity, nor about a topology in which the packet sequence below does not converge. Those scopes are stated precisely in §5. On a torus, size consistency means the same additivity for disconnected periodic packets; equivalently one may use finite $\mathbb R^3$ truncations and then the usual boundary-insensitive thermodynamic limit. A numerical interface that defines unrelated functionals on periodic and nonperiodic grids, with no common thermodynamic extension, is outside this continuum theorem.

## 1. Positivity and the low-mass zero sector

For $0\le\sigma\le\rho$, unrestricted Gâteaux positivity gives

$$
T_P[\rho]-T_P[\sigma]
=\int_0^1\!\!dt\int_{\mathbb R^3}(ho-\sigma)(x)\,
 v_P[(1-t)\sigma+t\rho](x)\,d^3x\ge0.
$$

Thus $T_P$ is pointwise-order monotone and $T_P[\rho]\ge T_P[0]=0$.

If $N[\sigma]=\int\sigma<2$, choose a strictly positive, normalized, smooth one-orbital background $\phi$ and set

$$
\rho=\sigma+(2-N[\sigma])\phi.
$$

Then $\rho\ge\sigma$, $\int\rho=2$, and $\sqrt{\rho/2}$ is an admissible single spatial orbital. The singlet condition gives $T_P[\rho]=0$, so

$$
0\le T_P[\sigma]\le T_P[\rho]=0.
$$

Consequently **every** packet of mass at most $2$ has zero Pauli energy (the mass-$2$ case is assumed directly).

## 2. Explicit smooth packet family

Fix $\rho_0>0$ and put $a=\rho_0^{-1/3}$, so a pitch-$a$ cube at density $\rho_0$ contains exactly one electron. Define the standard $C^\infty$ rise

$$
S(t)=\begin{cases}
0,&t\le0,\\[2pt]
\dfrac{e^{-1/t}}{e^{-1/t}+e^{-1/(1-t)}},&0<t<1,\\[4pt]
1,&t\ge1.
\end{cases}
$$

It satisfies $0\le S\le1$, $S(t)+S(1-t)=1$, and, in the interior,

$$
S'(t)=\frac{e^{-1/t}e^{-1/(1-t)}
\bigl(t^{-2}+(1-t)^{-2}\bigr)}
{\bigl(e^{-1/t}+e^{-1/(1-t)}\bigr)^2}>0.
$$

For $\lambda>23/a$, on each pitch-$a$ interval, let $d(x)\in[0,a/2]$ be distance from its center and define

$$
\beta_\lambda(x)=S\!\left(\lambda\left(\frac a2-d(x)\right)-\frac{21}{2}\right).
$$

Periodize in all three coordinates and set $b_\lambda(x)=\prod_{\alpha=1}^3\beta_\lambda(x_\alpha)$. On the torus of side $Ma$, define

$$
u_{\lambda,M}=\rho_0 b_\lambda^2,\qquad p_{\lambda,M}=\rho_0 b_\lambda.
$$

Both are $C^\infty$ and $0\le u_{\lambda,M}\le p_{\lambda,M}$.

The nonzero packets of $p_{\lambda,M}$ have disjoint cubic supports of side $a-21/\lambda$. Adjacent supports have vacuum gap $21/\lambda$. Since $b_\lambda=1$ inside concentric cubes of side $a-23/\lambda$,

$$
\boxed{\quad
\|u_{\lambda,M}-\rho_0\|_{L^q(Q_{Ma})}^q
\le \rho_0^q M^3\left[a^3-\left(a-\frac{23}{\lambda}\right)^3\right]
\longrightarrow0
\quad}
$$

for every finite $q\ge1$. Also,

$$
a^3-(a-23/\lambda)^3
=69a^2\lambda^{-1}-1587a\lambda^{-2}+12167\lambda^{-3}.
$$

The sampled family increases pointwise with $\lambda$, although monotonicity of this approximating sequence is not needed for the contradiction.

## 3. Dilation makes every zero-energy statement exact

Undo the fixed-cell scaling by setting $x=\lambda y$ and

$$
\widetilde b_\lambda(x)=b_\lambda(x/\lambda),\qquad
\widetilde u=\rho_0\lambda^{-3}\widetilde b_\lambda^2,\qquad
\widetilde p=\rho_0\lambda^{-3}\widetilde b_\lambda.
$$

These live on the torus of side $\lambda Ma$. Every packet of $\widetilde p$ now has a **21-Bohr vacuum gap**, support side $\lambda a-21$, and mass bounded by

$$
N_{\rm packet}
\le \rho_0\lambda^{-3}(\lambda a-21)^3
=\rho_0(a-21/\lambda)^3
\le \rho_0a^3=1.
$$

Thus every packet has zero $T_P$. Iterated size consistency gives $T_P[\widetilde p]=0$. Since $0\le\widetilde u\le\widetilde p$, order monotonicity and nonnegativity give $T_P[\widetilde u]=0$.

Coordinate scaling $\rho\mapsto\lambda^3\rho(\lambda\cdot)$ maps $\widetilde u$ to $u_{\lambda,M}$. Exact degree-$2$ scaling therefore yields

$$
T_P[u_{\lambda,M}]=\lambda^2T_P[\widetilde u]=0
$$

for every $\lambda>23/a$ and every integer $M$.

## 4. Thermodynamic contradiction

If $T_P$ is $L^{5/3}$-continuous at the constant density $\rho_0$ on $Q_{Ma}$, §2 and §3 imply

$$
T_P[\rho_0{\bf1}_{Q_{Ma}}]
=\lim_{\lambda\to\infty}T_P[u_{\lambda,M}]=0.
$$

On a uniform density $T_{\rm vW}=0$, so thermodynamic TF would require

$$
\frac{T_P[\rho_0{\bf1}_{Q_{Ma}}]}{(Ma)^3}
\longrightarrow C_{\rm TF}\rho_0^{5/3}>0
\qquad(M\to\infty).
$$

Here $N=\rho_0(Ma)^3=M^3\to\infty$ at fixed $\rho_0$. The left side is identically zero, a contradiction. This proves the boxed result.

Only continuity of $T_P$, not continuity of the full $T_s=T_{\rm vW}+T_P$, is used. In particular, this covers standard local/nonlocal $L^{5/3}$-continuous Pauli corrections even when vW itself is treated in a separate kinetic-energy space.

## 5. Exact scope: Gâteaux and kinetic-topology caveats

### Pure affine Gâteaux

Directional differentiability on every affine line does not imply sequential continuity along a curved, support-changing density family. For example,

$$
f(x,y)=\frac{x^2y}{x^4+y^2},\qquad f(0,0)=0,
$$

has limit zero along every line $y=mx$, but $f(x,x^2)=1/2$. This calculus example is **not** asserted to be order monotone or to be a KEDF witness. It identifies the exact logical step that a pure-Gâteaux extension would have to justify.

Therefore this report does not claim a no-go for wholly unrestricted affine-Gâteaux-smooth $T_P$ with no continuity assumption. Continuous Gâteaux differentiability in the usual norm-$C^1$ sense, Fréchet differentiability, Hadamard differentiability, or an explicit $L^{5/3}$-continuity assumption closes that gap.

### Strong kinetic metric

The trenches have width $O(\lambda^{-1})$, so their vW energies can grow. The packet sequence is not asserted to converge in a strong metric containing $\|\nabla\sqrt\rho\|_2$. If "$C^1$" is meant only in such a stronger topology and $T_P$ is not separately $L^{5/3}$-continuous, the theorem does not apply. A publishable claim must name its density topology; the old finite-box majorization argument alone does not settle the pure-Gâteaux/strong-metric question.

### Relation to the exact ensemble

The scoped no-go is consistent with the Kraisler–Schild derivative discontinuity: exact quantum mechanics is not a smooth counterexample. The present packet family also shows where any attempted smooth thermodynamic extension must lose continuity. It does not prove that a discontinuous or strong-metric-only witness is impossible.

## 6. Reproducible verification and Gate status

Run from this directory:

```bash
python3 m3_verify_no_go.py > m3_no_go_verification.json
```

The script imports `grid3d_integrate` from `verifier.operators` for every numerical integral. It uses no benchmark or blind data and has no empirical parameters. It checks the smoothstep identities, exact packet mass bound, pointwise majorization, increasing targets, shell-volume expansion and limit, sampled $L^{5/3}$ convergence, and the Gâteaux-continuity warning.

The machine report contains **17/17 PASS checks**. At $\rho_0=0.8$, the sampled relative $L^{5/3}$ trench errors for $\lambda=24,32,48,64$ are

$$
0.998138,\quad0.971828,\quad0.882235,\quad0.797652,
$$

with exact packet-mass upper bounds

$$
0.0066152,\quad0.0596809,\quad0.2094375,\quad0.3362761.
$$

The analytic shell bound tends to zero by the displayed cubic expansion; the finite sampled range is only an illustration.

**No candidate module was created and `evaluate_candidate.py` was not run.** There is no constructive witness under the proved $L^{5/3}$-continuity scope, so there is no structural SHA-256 or Gate-0/1/2 result to report honestly. `verifier/` and `reference_data/` were only read; no tracked files there were modified. The script sets `sys.dont_write_bytecode=True` before importing `verifier.operators`. No Gate-3 evaluation was attempted.
