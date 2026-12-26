# Worker 2 — localized Danskin envelope: exact collapse and schema-positivity no-go

## 1. Result

A non-Thomas–Fermi functional cannot simultaneously have exact 3D UEG/TF on
uniform densities and an honestly claimed **global verifier-schema**
$v_P=v_s-v_{TF}\ge0$ on the positive density cone. On every strictly positive
periodic density the axioms force
$$T_s[\rho]=T_{TF}[\rho],\qquad v_s=v_{TF}(\rho),\qquad v_P=0.$$
Size consistency and a localized variational field do not evade this theorem.
Round 3's Danskin calculation instead proves positivity of the **physical**
Pauli derivative $\delta T_P/\delta\rho$ when $T_s=T_{vW}+T_P$; that is a
different statement from $v_s-v_{TF}\ge0$.

There is also a concrete localized-envelope obstruction. The scale-covariant,
vacuum-additive infimum
$$E[\rho]=\inf_{\ell\in\mathcal A_\rho}\left\{\Phi[\rho,\ell]+\Pi[\rho,\ell]
\right\},\quad
\Phi=C_{TF}\int u_\ell^{5/3}\,d^3r,\quad
\Pi=\kappa\int\ell^{-2}\rho\,d^3r,$$
where $u_\ell=(1-\nabla\!\cdot\ell^2\nabla)^{-1}\rho$, has no finite uniform
minimizer. In its constant-per-component subclass it collapses exactly to
infinite screening and component homogenization, whose schema potential is
negative above the mean density. The opposite supremum with a nonnegative
screening cost vanishing at $\ell=0$ instead collapses to local TF.

Accordingly, the only honest constructive Gate-0 witness supplied here is the
collapsed functional `m2_danskin_tf_collapse.py`, namely pure TF with $v_P=0$.
It passes Gate 0 but, as expected, fails Gates 1 and 2. It is a theorem witness,
not an accuracy proposal.

## 2. Conventions and the exact localized adjoint

Let $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$, $m=5/3$,
$$L_\ell=1-\nabla\!\cdot(\ell^2\nabla),\qquad u_\ell=L_\ell^{-1}\rho,
\qquad w_\ell=L_\ell^{-1}(C_{TF}m\,u_\ell^{m-1}).$$
On a periodic or natural-boundary component, $L_\ell$ is self-adjoint and
positivity preserving, so $\rho\ge0$ implies $u_\ell,w_\ell\ge0$. For fixed
$\rho$ and a variation $\delta\ell^2$,
$$L_\ell\delta u=\delta\rho+
\nabla\!\cdot(\delta\ell^2\nabla u),$$
and therefore
$$\delta\Phi=\int w\,\delta\rho\,d^3r
-\int\delta\ell^2\,\nabla w\!\cdot\!\nabla u\,d^3r.$$
This is precisely D2c's potentially negative second term when $\ell[\rho]$ is
prescribed. At a regular interior minimizer $\ell_*$ of $\Phi+\Pi$, Danskin's
theorem removes only the $\delta\ell_*/\delta\rho$ contribution. The explicit
density derivative of the cost remains, giving
$$\delta E=w_{\ell_*}+\kappa\ell_*^{-2}\ge0$$
in the physical-Pauli sense. If $T_s=T_{vW}+E$, however, the verifier's third
return slot is
$$v_P=v_{vW}+w_{\ell_*}+\kappa\ell_*^{-2}-v_{TF}(\rho),$$
which has no positive lower bound from this argument.

The implementation of any surviving discrete version must use the exact
$W$-adjoint Helmholtz solves and face products in `verifier.operators`; the
machine-checked TF witness needs only `radial_integrate` and
`grid3d_integrate` and passes the mandatory import audit.

## 3. Scaling and vacuum additivity of the localized envelope

The admissible field transforms as
$$\ell_\lambda(\mathbf r)=\lambda^{-1}\ell(\lambda\mathbf r),\qquad
u_\lambda(\mathbf r)=\lambda^3u(\lambda\mathbf r).$$
Consequently $\Phi[\rho_\lambda]=\lambda^2\Phi[\rho]$. Also
$$\ell_\lambda^{-2}\rho_\lambda\,dV_\lambda
=(\lambda^2\ell^{-2})(\lambda^3\rho)(\lambda^{-3}dV),$$
so $\Pi[\rho_\lambda]=\lambda^2\Pi[\rho]$. The transformed admissible family is
the full admissible family, hence $E[\rho_\lambda]=\lambda^2E[\rho]$ (with the
same extended-infimum convention).

For two compactly supported components separated by vacuum, restrict
admissible $\ell$ to vanish in the vacuum gap, with the continuous convention
$\ell^{-2}\rho=0$ on $\{\rho=0\}$ and $\ell>0$ inside each support. There is
then no diffusive flux between components: $L_\ell$ and its inverse are block
diagonal, while $\Phi$
and $\Pi$ are integrals of component-local densities. The variational fields
form a product, so
$$\inf_{\ell_A,\ell_B}(J_A+J_B)=\inf_{\ell_A}J_A+\inf_{\ell_B}J_B.$$
This proves 21-Bohr additivity without any global scalar variational
parameter. It does **not** prove smoothness at changing compact supports.

On a uniform periodic density, $u_\ell=\rho_0$ for every admissible $\ell$, so
$$J[\rho_0,\ell]=T_{TF}[\rho_0]+\kappa\ell^{-2}N[\rho_0].$$
Thus $E[\rho_0]=T_{TF}[\rho_0]$ exactly, but only as the limit
$\ell\to\infty$. There is no attained uniform minimizer, so the usual
regular-Danskin hypothesis fails precisely at the UEG point. The limiting
potential is nevertheless $v_{TF}(\rho_0)$.

## 4. Exact constant-component collapse

On one connected periodic component, write $s=\ell^2$ and
$R_s=(1-s\Delta)^{-1}$. For $0<a<b$,
$$R_bR_a^{-1}=(1-a\Delta)(1-b\Delta)^{-1}
=\frac ab I+\left(1-\frac ab\right)R_b.$$
In Fourier variables this is the elementary identity
$$\frac{1+ak^2}{1+bk^2}=\frac ab+
\frac{1-a/b}{1+bk^2},$$
verified symbolically in `m2_verify_danskin.py`. Both $I$ and $R_b$ are
symmetric Markov operators: they preserve positivity and constants and are
mass preserving. Their convex combination is doubly stochastic. Jensen's
inequality for $z^{5/3}$ therefore gives
$$\Phi_b=\!C_{TF}\!\int(R_b\rho)^{5/3}
\le C_{TF}\!\int(R_a\rho)^{5/3}=\Phi_a.$$
Meanwhile $\Pi_b=\kappa N/b<\kappa N/a$. Hence
$$J(b)=\Phi_b+\kappa N/b<J(a)\quad\text{when }a<b$$
(the cost is strictly decreasing). No finite constant-per-component minimizer
exists. As $b\to\infty$, every nonzero Fourier mode is suppressed and
$$E_\infty[\rho]=C_{TF}V\bar\rho^{5/3}
=C_{TF}N^{5/3}V^{-2/3},\qquad \bar\rho=N/V.$$
For the full variable-field envelope, the rigorously supported conclusion is
only $E[\rho]\le J(s)$ for every constant $s$, hence $E[\rho]\le E_\infty$;
we do not claim that every nonuniform variable-field minimizer must be at
infinity.

On a fixed-support homogenized component,
$$\frac{\delta E_\infty}{\delta\rho}=v_{TF}(\bar\rho),$$
so, even without a vW term,
$$v_P=v_{TF}(\bar\rho)-v_{TF}(\rho)<0
\quad\text{wherever }\rho>\bar\rho.$$
Thus physical positivity of $\delta E_\infty$ coexists with negative schema
$v_P$.

Making this limit size consistent by homogenizing each support component
independently destroys $C^1$ when components merge. If a density has support
volume $|A|$, perturb on an adjacent vacuum shell $B$ (or on a region attached
by a fixed narrow bridge) so that $B$ joins the same connected component for
every nonzero amplitude. The component volume jumps immediately to $|A|+|B|$,
while the added mass tends to zero. Therefore
$$E_\varepsilon\to C_{TF}N^{5/3}(|A|+|B|)^{-2/3}
\ne C_{TF}N^{5/3}|A|^{-2/3}=E_0.$$
By contrast, a perturbation on a genuinely disconnected new component is
continuous, since its energy scales as (added mass)$^{5/3}$; this is why the
21-Bohr additivity argument itself is consistent. The component-homogenized
limit is not continuous across component-merging variations on the full
density cone. Its FD derivative on a fixed strictly positive periodic box is
exact; that does not cure the support discontinuity.

For the opposite sign convention, suppose $\Pi\ge0$, $\Pi(0)=0$, and consider
$\sup_\ell(\Phi-\Pi)$ with $\ell=0$ admissible. Positivity preservation,
self-adjointness and $L_\ell1=1$ make $L_\ell^{-1}$ doubly stochastic; Jensen
again gives $\Phi_\ell\le\Phi_0=T_{TF}$. Thus every objective is at most TF,
while $\ell=0$ attains TF. This supremum is exactly local TF.

## 5. General schema-positivity pinning theorem

Let $Q[\rho]=T_s[\rho]-T_{TF}[\rho]$, and suppose $Q$ is Gateaux $C^1$ with
$\delta Q/\delta\rho=v_P\ge0$. If $\sigma\le\rho$ pointwise, then
$$Q[\rho]-Q[\sigma]
=\int_0^1\!\!\int v_P[(1-t)\sigma+t\rho](\mathbf r)
\,(\rho-\sigma)(\mathbf r)\,d^3r\,dt\ge0.$$
Exact UEG/TF means $Q[c]=0$ for every uniform density $c>0$. For an arbitrary
strictly positive periodic $\rho$, choose constants
$0<m\le\rho\le M$. The monotonicity inequality in both directions gives
$$0=Q[m]\le Q[\rho]\le Q[M]=0.$$
Hence $Q[\rho]=0$ and $v_P=0$. This uses neither finite-box particle-number
gating nor an $N\le2$ assumption. Requiring TF only in the thermodynamic limit
also suffices for every fixed strictly positive periodic profile: in a
sequence of sufficiently large boxes both bounding uniform systems have
$mV,MV\gg2$.

This is a theorem about the stated continuum exact laws, not a claim that the
finite Gate-0 test suite proves universality by itself: the verifier samples
three uniform densities on one box. A numerical function could in principle
pass those samples without satisfying the continuum hypothesis. The no-go
applies whenever exact TF holds for every uniform density, or in the
thermodynamic-limit sense described above, together with the requested global
analytical positivity proof.

A simple nonzero example showing why the pinning is necessary is
$T_s=T_{TF}+\alpha T_{vW}$. It is exactly scaling, size consistent and exact on
the UEG, but $v_P=\alpha v_{vW}$. For $\rho=e^{-r^2}$ in 3D,
$$v_{vW}=\frac{|\nabla\rho|^2}{8\rho^2}
-\frac{\nabla^2\rho}{4\rho}=\frac32-\frac{r^2}{2},$$
which is negative for $r>\sqrt3$. Global schema positivity therefore forces
$\alpha=0$.

## 6. Reproducible symbolic/numerical evidence

Run from this directory:
```bash
python3 m2_verify_danskin.py
python3 m2_shell_analysis.py
```
`m2_verification.json` records **9/9 PASS** checks and accesses no blind data.
The genuine 3D planar-periodic test density is
$\rho=1+0.7\cos x+0.15\cos2x$ (constant in $y,z$), with $\kappa=1$. Its
constant-screening objective decreases from $648.8465$ at $\ell^2=0.01$ to
$18.10357$ at $\ell^2=100$ and $18.0404953463$ at $\ell^2=10^8$; the analytical
homogenized limit is $18.0404952835$ (relative error $3.48\times10^{-9}$).
Mass conservation error is below $8.9\times10^{-16}$. The physical derivative
is $4.7853900003>0$, but the sampled schema minima are $-2.4262132093$ without
vW and $-2.2505375336$ with vW. The collapsed-limit four-point directional FD
and adjoint integral differ by relative error $3.23\times10^{-12}$.

## 7. Machine evaluation of the unique collapsed witness

Canonical command (no Gate 3):
```bash
python3 verifier/evaluate_candidate.py \
  .ultramath/smy0w0bu5/m2/m2_danskin_tf_collapse.py --round round4
```
Canonical machine report: `runs/round4/m2_danskin_tf_collapse_report.json`;
an unchanged copy is `m2_danskin_tf_collapse_report.json` here.

- Operator import check: **OK**; empirical parameters: **0**.
- Structural SHA-256:
  `c4e27cceabc34014c435ce4ac8c687a159c89901ccd142b9fbd29455c503ae2b`,
  distinct from prohibited baseline hash `1f4dd8f2...`.
- **Gate 0 PASS:** scaling max relative error $3.37393\times10^{-16}$;
  size-consistency absolute error $0$; derivative relative error
  $3.65936\times10^{-13}$; UEG energy relative error
  $3.56127\times10^{-16}$, potential error $0$, $\max|v_P|=0$;
  adversarial sampled $\inf v_P=0$.
- **Gate 1 FAIL:** all three train SCFs converged with monotone energy and no
  energy increase. He/Be/Ne iterations were 461/752/1208. SCF kinetic absolute
  errors were 1.071228/3.043053/4.390065 Hartree versus baseline
  0.086690/0.577737/13.337659; radial density L2 errors were
  1.458192/3.350183/8.847105 versus baseline 0.436252/0.916633/2.658815.
  Only Ne kinetic error beats baseline; no atom meets both criteria.
  Blind aggregate only: mean static relative $T$ error 0.07482865 and mean SCF
  density relative L2 0.48622776, aggregate FAIL.
- **Diagnostic Gate 2 FAIL:** Al_fcc_4atom relative $T$ error 0.11636713
  versus baseline 0.10503871; H2_box 0.10427997 versus baseline 0.02159817.
  Blind aggregate summary relative error 0.11386348, FAIL.
- Overall **FAIL** at Gate 1; Gate 3 **NOT_RUN**.

### Be/Ne train-only shell diagnostic

`m2_shell_analysis.json` uses $n(r)=4\pi r^2\rho_{SCF}(r)$:

| system | frozen KS peaks $(r,n)$ | collapsed-TF peaks $(r,n)$ |
|---|---|---|
| Be | (0.26951, 3.92263), (2.04310, 0.80051) | (0.23718, 2.71240), (3.42176, 0.44758) |
| Ne | (0.10344, 10.82775), (0.65230, 7.87609) | (0.16879, 8.76991), (3.60561, 0.71294) |

The outer candidate maxima are diffuse-tail features far from the KS L-shell
locations, not recovered K/L shell structure. Both train diagnostics converged
with monotone energies. No blind pointwise data were accessed.

## 8. Conclusion

A localized variational field removes the prescribed-screening adjoint pocket
only at a regular optimizer and only for the partial derivative dictated by the
chosen envelope. It does not make the verifier's schema potential nonnegative.
The natural scale-covariant localized infimum has an infinite-screening/UEG
attainment obstruction; its constant-component limit is homogenized and
schema-negative, while the reverse supremum collapses to TF. More generally,
exact UEG plus global schema positivity pins every smooth functional to TF.
Further tuning of this Danskin architecture cannot produce a non-TF candidate
meeting all Worker-2 axioms; a viable accuracy functional must drop or weaken
the global schema-positivity claim (or abandon exact TF on the full uniform
positive-density cone).
