# m8 — Track D2: 3D obstruction theorems, adjoint identities, and boundary candidates

Member: m8 (swarm `smy0rh4dv`).  Direction: D2 — 3D kernel, semilocal and
scale-covariant resolvent obstruction theorems, with SymPy verification and
verified boundary candidates.

Artifacts:
- `round3_size_consistent_3d/m8_verify_obstructions.py` — SymPy verification (22/22 PASS)
- `round3_size_consistent_3d/m8_counterexamples.py` — 3D numerical counterexamples
- `round3_size_consistent_3d/m8_adversarial_signs.py` — both Pauli conventions on Gate-0 adversaries
- `round3_size_consistent_3d/candidates/m8_boundary_gea2.py` + `runs/round3/m8_boundary_gea2_report.json`
- `round3_size_consistent_3d/candidates/m8_boundary_quartic.py` + `runs/round3/m8_boundary_quartic_report.json`

All candidates have `empirical_parameters = []`, `is_baseline_control = False`,
`claims_vP_nonnegative = False`, and were evaluated only through
`python3 verifier/evaluate_candidate.py <candidate> --round round3` (no `--allow-gate3`).

---

## 0. Conventions

For $T_s[\rho] = T_{\rm vW}[\rho] + T_P[\rho]$ define

$$
v_P^{\rm phys} := \frac{\delta T_P}{\delta \rho} = v_s - v_{\rm vW},
\qquad
v_P^{\rm schema} := v_s - v_{\rm TF},
\qquad
v_P^{\rm schema} = v_P^{\rm phys} + v_{\rm vW} - v_{\rm TF}.
$$

The verifier's third return slot is $v_P^{\rm schema}$ (so that uniform density
gives $v_s=v_{\rm TF}$ and $v_P^{\rm schema}=0$).  We keep both conventions
separate throughout.

Constants:
$c := (3\pi^2)^{2/3}$,
$C_{\rm TF} = \frac{3}{10}c$,
$C_{\rm TF}\rho^{5/3}$ is the 3D TF density, and
$T_{\rm vW}=\int \frac{|\nabla\rho|^2}{8\rho}\,d^3r = \int \frac{c}{2}\rho^{5/3} p\,d^3r$
with
$$
p := \frac{|\nabla\rho|^2}{4c\,\rho^{8/3}},\qquad
q := \frac{\nabla^2\rho}{4c\,\rho^{5/3}} .
$$
$p$ and $q$ are invariant under $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda \mathbf r)$.
The exact 3D GEA2 functional is $T_{\rm TF}+\frac{1}{9}T_{\rm vW}$, i.e.
$T_P=T_{\rm TF}-\frac{8}{9}T_{\rm vW}$.

---

## 1. Theorem D2a — 3D semilocal meta-GGA / laplacian positivity obstruction

### 1.1 Setting and exact Euler-Lagrange formula

Let $\rho>0$ be smooth and decaying (or periodic smooth positive) and consider

$$
T_P[\rho] = \int_{\mathbb R^3} \rho^{5/3} G(p,q)\,d^3r,
\qquad G\in C^2 \text{ near }(0,0).
$$

Exact UEG/TF means $G(0,0)=C_{\rm TF}$.
Exact GEA2 means, writing $G_p=\partial G/\partial p$,

$$
G_p(0,0) = -\frac{4c}{9}
\quad\Longleftrightarrow\quad
G(p,0)=C_{\rm TF}-\frac{40}{27}C_{\rm TF}\,p+O(p^2)
\;\;\text{(since } C_{\rm TF}=\tfrac{3c}{10}\text{)}.
$$

For compactly supported/periodic variations, differentiation gives

$$
\boxed{
\frac{\delta T_P}{\delta \rho}
= \rho^{2/3}\Big[\frac53 G-\frac83 p\,G_p-\frac53 q\,G_q\Big]
-\nabla\cdot\!\Big[\frac{G_p}{2c\rho}\nabla\rho\Big]
+\frac{1}{4c}\,\nabla^2 G_q .}
\tag{D2a-1}
$$

SymPy verifies (D2a-1) identically (`m8_verify_obstructions.py`, check
"D2a EL formula").  Notice that the coefficient of the Laplacian test field is
$\partial(\rho^{5/3}G)/\partial(\nabla^2\rho)=G_q/(4c)$, independent of $\rho$.

### 1.2 Part (i): GGA with exact UEG + exact GEA2 cannot be positive

Assume $G=G_0(p)$ (no $q$ dependence) with $G_0(0)=C_{\rm TF}$ and
$G_0'(0)=-4c/9$.  At **any** critical point $\mathbf r_0$ of $\rho$
($\nabla\rho(\mathbf r_0)=0$) one has $\nabla p(\mathbf r_0)=0$, and
$\nabla\cdot[(G_0'/(2c\rho))\nabla\rho]=(G_0'(0)/(2c\rho))\nabla^2\rho$
exactly.  Therefore (D2a-1) yields the exact identities (no approximation):

$$
\boxed{
v_P^{\rm phys}(\mathbf r_0)
= v_{\rm TF}(\rho(\mathbf r_0)) + \frac{2}{9}\,\frac{\nabla^2\rho(\mathbf r_0)}{\rho(\mathbf r_0)} }
\tag{D2a-2}
$$

$$
\boxed{
v_P^{\rm schema}(\mathbf r_0)
= v_s(\mathbf r_0)-v_{\rm TF}(\rho(\mathbf r_0))
= -\frac{1}{36}\,\frac{\nabla^2\rho(\mathbf r_0)}{\rho(\mathbf r_0)} .}
\tag{D2a-3}
$$

Proof of (D2a-3): at a critical point $v_{\rm vW}=-\nabla^2\rho/(4\rho)$ and
$v_P^{\rm phys}+v_{\rm vW}-v_{\rm TF}=(\frac29-\frac14)\nabla^2\rho/\rho$.

Consequences (sharp obstruction):
* A sharp **local maximum** has $\nabla^2\rho<0$.  For
  $\rho_\sigma(\mathbf r)=A e^{-|\mathbf r|^2/(2\sigma^2)}$,
  $\nabla^2\rho(0)/\rho(0)=-3/\sigma^2$, so
  $v_P^{\rm phys}(0)=v_{\rm TF}(A)-\frac{2}{3\sigma^2}\to-\infty$ as $\sigma\to0$.
  Thus no smooth 3D GGA with exact UEG and exact GEA2 can have
  $v_P^{\rm phys}\ge0$ globally.
* A sharp **local minimum** has $\nabla^2\rho>0$.  For
  $\rho_a(\mathbf r)=(1+a|\mathbf r|^2)e^{-|\mathbf r|^2/2}$ ($a>1/2$),
  $\nabla^2\rho_a(0)=6a-3$ and
  $v_P^{\rm schema}(0)=-(a-\frac12)/6\to-\infty$ as $a\to\infty$.
  Thus the schema excess $v_s-v_{\rm TF}$ cannot be globally nonnegative either.

This is exact at critical points and independent of all higher-order terms in
$G_0$.  (The only exception would be a hypothetical functional whose GGA
coefficient is tuned to $G_0'(0)=-c/2$, giving a zero coefficient in (D2a-3);
that violates exact GEA2 $G_0'(0)=-4c/9$.)

### 1.3 Part (ii): fourth-order laplacian obstruction ($G_{qq}\neq0$)

Assume $G_{qq}(0,0)\neq0$.  Take a radial smooth density with, at the origin
$\mathbf r=0$:

$$
\rho(0)=\rho_0>0,\qquad \nabla\rho(0)=0,\qquad \nabla^2\rho(0)=0,
\qquad \nabla^4\rho(0)=\text{free}.
$$

For a radial function at the origin $\nabla^2\rho(0)=0$ implies the Hessian
vanishes, so $\nabla p(0)=0$, $\nabla^2 p(0)=0$, $\nabla q(0)=0$; also
$\nabla^2 q(0)=\nabla^4\rho(0)/(4c\rho_0^{5/3})$.  Evaluating (D2a-1):

$$
\boxed{
v_P^{\rm phys}(0)
= v_{\rm TF}(\rho_0)
+ \frac{G_{qq}(0,0)}{16c^2\rho_0^{5/3}}\,\nabla^4\rho(0)+o(\nabla^4\rho(0)) .}
\tag{D2a-4}
$$

The same coefficient enters $v_P^{\rm schema}$ (since $v_{\rm vW}=0$ at this
point).  Hence, for either sign of $G_{qq}(0,0)$, one can choose a smooth,
strictly positive, rapidly decaying density with $\nabla^4\rho(0)$ of the
opposite sign and arbitrarily large magnitude, making $v_P(0)\to-\infty$.

Explicit family (used numerically):
$$
\rho_\sigma(\mathbf r)=\rho_0 e^{-r^2}(1+r^2)+\varepsilon\frac{r^4}{\sigma^4}e^{-r^2/\sigma^2},
\qquad r=|\mathbf r|,
\tag{D2a-5}
$$
with fixed $0<|\varepsilon|$ small enough (e.g. $|\varepsilon|\le0.3\rho_0$)
so that $\rho_\sigma>0$ for all $0<\sigma<1$; at the origin
$\rho_\sigma(0)=\rho_0$, $\nabla\rho_\sigma(0)=0$, $\nabla^2\rho_\sigma(0)=0$,
and $\nabla^4\rho_\sigma(0)=-60\rho_0+120\varepsilon\sigma^{-4}$.
Choosing $\mathrm{sign}(\varepsilon)=-\mathrm{sign}(G_{qq}(0,0))$ sends
$\nabla^4\rho_\sigma(0)\to\mp\infty$ and $v_P(0)\to-\infty$.
(The numerical version adds a small positive floor for spectral accuracy.)

*Affine $q$:* if $G(p,q)=G_0(p)+B q$ with constant $B$, then
$\int \rho^{5/3}Bq\,d^3r = \frac{B}{4c}\int\nabla^2\rho\,d^3r=0$ for decaying
or periodic densities, reducing to a pure GGA covered by Part (i).  If
$B=B(p)$ then $G$ is still affine in $q$ but after integration by parts the
term produces higher gradients of $p$; the general mechanism (a non-affine
$q$-dependence or a $p$-dependent $q$-coefficient) produces curvature terms
that can be made negative by sharp features.

### 1.4 Lindhard expansion: exact GEA4 forces $G_{qq}(0,0)\neq0$

The 3D static Lindhard function is
$\chi_0(q)=-\frac{k_F}{\pi^2}L(x)$, $x=q/(2k_F)$,
$L(x)=\frac12+\frac{1-x^2}{4x}\ln\frac{1+x}{1-x}$.  SymPy expansion:
$$
L(x)=1-\frac{x^2}{3}-\frac{x^4}{15}-\frac{x^6}{35}-\cdots,\qquad
\frac{1}{L(x)}=1+\frac{x^2}{3}+\frac{8}{45}x^4+\frac{104}{945}x^6+\cdots .
$$
The exact second functional derivative at uniform density is
$K(q)=-1/\chi_0(q)=K(0)[1+\frac{x^2}{3}+\frac{8}{45}x^4+\cdots]$,
$K(0)=\pi^2/k_F$.  Comparing with
$T_s=T_{\rm TF}+\int a_2|\nabla\rho|^2/\rho+\int a_4(\nabla^2\rho)^2/\rho^{5/3}+\cdots$
gives
$$
a_2=\frac{1}{72}=\frac{C_{\rm TF}}{18}\frac{2}{c} \quad(\text{i.e. }\tfrac19 T_{\rm vW}),\qquad
a_4=\frac{1}{180\,3^{5/3}\pi^{4/3}}\approx1.93490\times10^{-4}.
$$
In $G(p,q)$ normalization,
$(1/2)G_{qq}(0,0)q^2\rho^{5/3} = a_4(\nabla^2\rho)^2/\rho^{5/3}$
implies
$$
G_{qq}(0,0)=32c^2a_4=\frac{8\pi^{4/3}}{45\,3^{1/3}}\approx0.567157\neq0 .
\tag{D2a-6}
$$
Thus any semilocal functional matching exact UEG, GEA2 **and** GEA4 falls under
($\text{D2a-4}$) and cannot have global $v_P^{\rm phys}\ge0$ or global
$v_P^{\rm schema}\ge0$.

### 1.5 Numerical verification (3D spectral grid, `m8_counterexamples.py`)

Quartic MGGA $G=C_{\rm TF}+c_1p+\tfrac12 G_{qq}q^2$ with $G_{qq}=1$ on a
$128^3$ periodic grid ($L=8$): at $\sigma=0.5,0.4,0.35,0.3,0.27,0.25$,
$\nabla^4\rho(0)$ ranges from $-983$ to $-1.39\times10^4$,
$(v_P(0)-v_{\rm TF})\sigma^4/(\varepsilon\cdot 120/(16c^2))\to 1.0075$,
and $v_P(0)$ crosses to $-4.72$ at $\sigma=0.25$, in agreement with (D2a-4).

GGA exact GEA2 ($T_s=T_{\rm TF}+\frac19T_{\rm vW}$): at sharp maxima
$\sigma=0.8,0.6,0.5,0.4,0.35,0.3$ the measured $v_P^{\rm phys}(0)$ equals
$(2/9)\nabla^2\rho/\rho+v_{\rm TF}$ to all printed digits (e.g.
$v_P^{\rm phys}(0)=-2.54794$ at $\sigma=0.3$, while schema is $+0.91667$);
for local minima $a=1,3,10$ the schema $v_P(0)$ is negative
($-0.08251,-0.41254,-1.56502$) while $v_P^{\rm phys}(0)>0$.

---

## 2. Theorem D2b — 3D fixed positive scale-covariant kernels

Let $K:\mathbb R^3\to[0,\infty)$ be a fixed measurable kernel and

$$
T_P[\rho]=\iint_{\mathbb R^3\times\mathbb R^3}
\rho(\mathbf r)^a K(\mathbf r-\mathbf r')\rho(\mathbf r')^b\,d^3r\,d^3r',
\qquad a,b\ge0,\;a+b>0 .
\tag{D2b-1}
$$

**Step 1 (scaling degree).**  For $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$,
changing variables $\mathbf u=\lambda\mathbf r$, $\mathbf v=\lambda\mathbf r'$:

$$
T_P[\rho_\lambda]
=\lambda^{3(a+b)-6}\iint \rho(\mathbf u)^a\rho(\mathbf v)^b
K\!\Big(\frac{\mathbf u-\mathbf v}{\lambda}\Big)d^3u\,d^3v .
$$

Requiring $T_P[\rho_\lambda]=\lambda^2 T_P[\rho]$ for all $\lambda>0$ and
admissible $\rho$ forces $K(\lambda^{-1}\mathbf r)=\lambda^{8-3(a+b)}K(\mathbf r)$
a.e., i.e. $K$ is homogeneous of degree
$d_K=3(a+b)-8$.  (If $K$ has a finite-range cutoff or any scale, scaling fails.)

**Step 2 (UEG/TF fixes $a+b=5/3$ and $d_K=-3$).**  On a uniform density
$\rho_0$ in a region $B$,
$T_P[\rho_0\mathbf1_B]/|B| \sim \rho_0^{a+b}\int K$
for a homogeneous kernel (with the understanding that the constant integral is
regularized).  Exact 3D TF requires this to equal $C_{\rm TF}\rho_0^{5/3}$ for
all $\rho_0$, hence $a+b=5/3$ and therefore $d_K=3\cdot\frac53-8=-3$.
So $K$ is homogeneous of degree $-3$.

**Step 3 (UV/IR logarithmic divergence).**  Write (for a nonnegative function
$K\in L^1_{\rm loc}(\mathbb R^3\setminus\{0\})$ homogeneous of degree $-3$)
$K(\mathbf r)=|\mathbf r|^{-3}\Omega(\hat{\mathbf r})$ with
$\Omega\ge0$ on $S^2$ and $\int_{S^2}\Omega\,d\sigma>0$.  Then for any point
$\mathbf r_0$ with $\rho(\mathbf r_0)>0$ (assume $b>0$; if $b=0$ same with
$\rho^0=1$), choosing directions where $\Omega\ge\delta>0$ and a small radius
$\epsilon$ where $\rho(\mathbf r_0+\mathbf r)^b\ge \rho(\mathbf r_0)^b/2$:

$$
\int_{|\mathbf r|<\epsilon}K(\mathbf r)\rho(\mathbf r_0+\mathbf r)^b\,d^3r
\ge \frac{\rho(\mathbf r_0)^b}{2}\int_0^\epsilon\frac{dr}{r}\int_{S^2}\Omega\,d\sigma
=+\infty .
$$

Thus $T_P[\rho]=+\infty$ for every density positive on a set of positive
measure.  Equivalently, in measure language a nonnegative degree-$-3$
kernel is a scale-invariant measure; any positive scale-invariant measure
not supported at $\{0\}$ has infinite mass in every ball (each dyadic annulus
has the same positive mass), so the inner integral is infinite.  The **only**
positive scale-invariant (degree $-3$) distribution supported at the origin is
$c\,\delta_0$ (since $\delta(\lambda A)=\delta(A)$ as a measure).  Hence
finiteness forces
$K=c\,\delta_0$ and
$T_P[\rho]=c\int\rho(\mathbf r)^{a+b}d^3r=c\int\rho^{5/3}d^3r$,
i.e. pure local TF (with $c=C_{\rm TF}$ by UEG).  Pure $T_{\rm TF}$ is
incompatible with the 2-electron singlet condition $T_P=0$ on smooth mass-2
densities.

**IR divergence.**  Even if the UV singularity were artificially cut off, the
radial integral $\int_\epsilon^R r^{-1}dr=\log(R/\epsilon)$ diverges both as
$\epsilon\to0$ (UV) and as $R\to\infty$ (IR); for a uniform density on a ball
of radius $R$ this yields $T_P\sim V_R\,4\pi\log R$.  A finite-range kernel
cures both but breaks the exact $\lambda^2$ scaling.  Symbolic check:
$\int_\epsilon^R r^{-3}r^2 dr=\log R-\log\epsilon$ with both limits infinite.

Numerical check (`m8_counterexamples.py`): for a fixed Gaussian kernel
$K=e^{-r^2}$ with $a=b=5/6$ on a 3D box, $T_P[\rho_s]\,s^2$ varies by a
factor $1.869$ when $s$ changes from $0.5$ to $1.0$ (exact scaling would
require constant $=1$); the homogeneous-shell integral grows as
$4\pi\log(1/\epsilon)=28.9,57.9,86.8,115.7,173.6$ for
$\epsilon=10^{-1},\dots,10^{-6}$.

---

## 3. Theorem D2c — self-adjoint density-dependent Helmholtz screening

### 3.1 Adjoint identities

Let $\ell=\ell[\rho]>0$ (screening length), and define the self-adjoint
positive operator

$$
L_\ell := 1-\nabla\cdot(\ell^2\nabla),\qquad u:=L_\ell^{-1}\rho>0 .
$$

$L_\ell$ is formally self-adjoint: 
$\int fL_\ell g=\int gL_\ell f$ (SymPy check).  For a variation $\delta\rho$
and $\delta\ell^2=\ell^2_\rho\delta\rho+\ell^2_{\nabla\rho}\cdot\nabla\delta\rho$:

$$
L_\ell\,\delta u = \delta\rho+\nabla\cdot(\delta\ell^2\,\nabla u).
\tag{D2c-1}
$$

**(a) Quadratic functional** $\Phi[\rho]=\frac12\int\rho u\,d^3r
=\frac12\int(u^2+\ell^2|\nabla u|^2)d^3r$.
Using $L_\ell u=\rho$ and (D2c-1),

$$
\delta\Phi
=\int u\,\delta\rho\,d^3r-\frac12\int\delta\ell^2\,|\nabla u|^2\,d^3r ,
$$
hence (for local $\ell^2=\ell^2(\rho)$; with gradient dependence an extra
divergence appears)

$$
\boxed{
v_P[\rho] = u-\frac12\,\ell^2_\rho\,|\nabla u|^2 }
\qquad
\Big(\text{general } \ell^2(\rho,\nabla\rho):\;
v_P=u-\frac12\ell^2_\rho|\nabla u|^2+\frac12\nabla\cdot[\ell^2_{\nabla\rho}|\nabla u|^2]\Big).
\tag{D2c-2}
$$

This is the exact identity behind the term $-\,|\nabla u|^2\,\delta\ell^2/\delta\rho$.

**(b) Scale-degree-2 functional** $\Phi[\rho]=C\int u^m d^3r$ with $m=5/3$:
under scaling $\int u^{5/3}d^3r$ has degree 2 in 3D, and on UEG $u=\rho$
gives $C_{\rm TF}\int\rho^{5/3}$ for $C=C_{\rm TF}$.  Let
$w:=L_\ell^{-1}(Cm\,u^{m-1})\ge0$.  Then
$$
\delta\Phi=\int Cm u^{m-1}\delta u
=\int w\,L_\ell\delta u
=\int w\,\delta\rho-\int\delta\ell^2\,\nabla w\cdot\nabla u ,
$$
so

$$
\boxed{
v_P[\rho]=w-\ell^2_\rho\,\nabla w\cdot\nabla u
+\nabla\cdot\!\big[(\nabla w\cdot\nabla u)\,\ell^2_{\nabla\rho}\big] .}
\tag{D2c-3}
$$

SymPy verifies the differential forms of (D2c-2) and (D2c-3) with variable
$\ell^2(x)$ and $\delta\ell^2(x)$; the 3D discrete adjoint identity is
verified numerically to $2.4\times10^{-8}$ (planar reduction) and
$1.7\times10^{-10}$ (full 3D bump) in `m8_counterexamples.py`.

### 3.2 Scale-covariant regularization and the sign of $\ell^2_\rho$

A genuinely scale-covariant screening length (required by
$\ell[\rho_\lambda](\mathbf r)=\lambda^{-1}\ell[\rho](\lambda\mathbf r)$) is

$$
\ell^{-2} = a\,c\,\rho^{2/3}+b\,\frac{|\nabla\rho|^2}{\rho^2},
\qquad a,b>0 .
\tag{D2c-4}
$$

Both terms scale as $\lambda^2$ under $\rho_\lambda$, so $\ell^2$ scales as
$\lambda^{-2}$; also $\ell\to0$ in regions where $|\nabla\rho|/\rho$ diverges
(vacuum), which is the finite-range/compact-support decoupling mechanism.

Symbolically,
$$
\frac{\partial\ell^2}{\partial\rho}
=\frac{2\rho\big(3b|\nabla\rho|^2-ac\,\rho^{8/3}\big)}
{3\big(ac\,\rho^{8/3}+b|\nabla\rho|^2\big)^2}
\tag{D2c-5}
$$
and therefore, with $p=|\nabla\rho|^2/(4c\rho^{8/3})$,

$$
\boxed{\ell^2_\rho>0\iff p>\frac{a}{12b}.}
\tag{D2c-6}
$$

So the physical local part ($\ell^2\sim\alpha^2\rho^{-2/3}$, $\ell^2_\rho<0$)
gives a positive quadratic correction
$v_P=u+\frac{\alpha^2}{3}\rho^{-5/3}|\nabla u|^2>0$ (no pockets), but the
gradient regularization creates regions $p>a/(12b)$ where $\ell^2_\rho>0$.
In such regions the adjoint terms
$-\ell^2_\rho\nabla w\cdot\nabla u$ (and
$-\frac12\ell^2_\rho|\nabla u|^2$ for the quadratic form) are negative where
$\nabla w$ and $\nabla u$ align, which happens on monotone steep density
profiles; hence negative potential pockets.

### 3.3 Explicit 3D negative-pocket example

Take the 3D planar-extended periodic density
$\rho(\mathbf r)=\rho_1(x)$ (independent of $y,z$), which is a genuine 3D
density and reduces the 3D Helmholtz PDE exactly to a 1D periodic PDE.  With

$$
\rho_1(x)=1+6e^{-(x-\pi)^2/(2\cdot0.18^2)},\qquad
a=0.01,\quad b=1.0,\quad m=5/3,
$$
on a periodic box $L=2\pi$ ($N_x=256$, $N_y=N_z=4$), solving $L_\ell u=\rho$
and $L_\ell w=C_{\rm TF}m u^{2/3}$ gives

$$
\min v_P = -4.7649 \quad\text{at } x=2.675,
$$
where $\rho=1.2093$, $p=0.1461>a/(12b)=8.3\times10^{-4}$,
$\ell^2_\rho=+0.2505$ (positive), and $\nabla w\cdot\nabla u>0$.
The discrete adjoint identity matches the direct energy finite difference to
relative error $2.4\times10^{-8}$.

### 3.4 Fixed-$\ell$ positivity and the envelope exemption (Danskin)

If $\ell$ is held fixed (independent of $\rho$, not a density functional), then
(D2c-3) reduces to

$$
\boxed{v_P[\rho] = w = L_\ell^{-1}\!\big(Cm\,u^{m-1}\big)\ge0}
\tag{D2c-7}
$$

because $L_\ell$ is a Sturm-Liouville/M-matrix operator with a positivity-preserving
inverse (maximum principle).  Numerical check: $\min w=4.785>0$.

Now define an **envelope** functional over an independent admissible family of
screening lengths (e.g. scalar $\ell=\lambda\ell_0$ with fixed $\ell_0$ and a
scale-covariant penalty):

$$
T_P^{\rm env}[\rho]
=\sup_{\lambda>0}\Big[C_{\rm TF}\int u_{\lambda\ell_0}^{5/3}d^3r
-\frac{\kappa}{\lambda^2}\Big].
\tag{D2c-8}
$$

Assume the maximizer $\lambda_*(\rho)$ is unique, interior and $C^1$.  By
Danskin's theorem the derivative with respect to $\rho$ is the partial
derivative at fixed $\lambda=\lambda_*$, so the $\delta\lambda_*/\delta\rho$
(and hence the negative $\delta\ell^2/\delta\rho$) term is absent:

$$
\boxed{
\frac{\delta T_P^{\rm env}}{\delta\rho}
= C_{\rm TF}\frac53\,L_{\lambda_*\ell_0}^{-1}\!\big(u_{\lambda_*\ell_0}^{2/3}\big)\ge0 .}
\tag{D2c-9}
$$

Numerical check (`m8_counterexamples.py`, $N=512$, $\ell_0=0.15$,
$\kappa=0.05$): optimal $\lambda_*=0.29619$; the finite-difference derivative
of the envelope matches $\int w\,\delta\rho$ to relative error
$2.4\times10^{-9}$, and $\min w=4.785>0$.  Thus the envelope is a positive
exemption from the density-dependent screening-pocket obstruction; the price
is a nonlocal (through $\lambda_*(\rho)$) variational definition and the need
to establish existence/uniqueness of the optimizer.

#### Remark on the quadratic identity and scaling degree

The exact form $-\frac12\ell^2_\rho|\nabla u|^2$ (D2c-2) belongs to
$\Phi=\frac12\int\rho u$, which has scaling degree 3 in 3D (not directly a
kinetic functional).  The degree-2 functional $\int u^{5/3}$ has the analogous
term $-\ell^2_\rho\nabla w\cdot\nabla u$, and we verified explicitly that it
also produces negative pockets in 3D planar reduction.  This shows that the
positivity obstruction is not an artifact of the degree-3 toy: it is the
density-dependence of $\ell$, not the exponent, that creates the negative term;
holding $\ell$ fixed or using a Danskin envelope removes it.

---

## 4. Verified boundary candidates

### 4.1 Primary boundary candidate: `m8_boundary_gea2.py`

Functional: $T_s=T_{\rm TF}+\frac19T_{\rm vW}$ — the canonical exact-GEA2
functional sitting exactly on the boundary of Theorem D2a (it satisfies exact
UEG, GEA2, scaling and size consistency, but by (D2a-2)/(D2a-3) cannot have
globally nonnegative $v_P^{\rm phys}$ or $v_P^{\rm schema}$).

Discretization: periodic grids use the exact self-adjoint $\psi=\sqrt\rho$ form
$T_{\rm vW}=\frac12dV\langle\psi,-\nabla^2_{\rm FFT}\psi\rangle$,
$v_{\rm vW}=(-\nabla^2\psi)/(2\psi)$, which removes the Gibbs-ringing
overestimate of the gradient-of-$\rho$ form on `H2_box`; non-periodic grids use
$T_{\rm vW}=\frac12 dV\sum|D_{\rm FD4}\psi|^2$ with the exact transpose
$D_{\rm FD4}^T=-D_{\rm FD4}$ (stencil radius 2 Bohr $\ll$ 21 Bohr gap; Gate-0
size-consistency error exactly 0).  Radial Gate-1 evaluation uses the standard
cubic-spline $\ln\rho$ continuum Euler derivative.

Gate-0 (`PASS`, 0.46 s):
| check | result |
|---|---|
| coordinate scaling | max rel. err. $6.7466\times10^{-16}$ |
| size consistency (21 Bohr) | abs. err. $0.0$ (rel. $0.0$) |
| 4th-order functional derivative | rel. err. $2.7011\times10^{-12}$ |
| UEG/TF | energy rel. $3.0934\times10^{-16}$, potential rel. $5.1282\times10^{-16}$, $\max|v_P^{\rm schema}|=2.88\times10^{-16}$ |
| adversarial positivity | PASS (claims False); $\inf v_P^{\rm schema}$ sampled $-1.96462\times10^{5}$ |

Gate-1 (`FAIL`, reason `radial_scf_or_baseline_comparison_failed`, 3.62 s):
all SCFs converged cleanly (`max_energy_increase=0`, `gradient_scaled` =
0.00177, 0.00139, 0.0339 for He, Be, Ne; iterations 1085, 443, 565).
| atom | SCF $T_s$ | $T_{\rm ref}$ | $|T_s-T_{\rm ref}|$ | baseline err | L2 | baseline L2 | static rel $T$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| He | 2.868776 | 2.768644 | 0.100132 | 0.086690 | 0.438349 | 0.436252 | 0.001413 |
| Be | 13.723582 | 14.310024 | 0.586442 | 0.577737 | 0.915517 | 0.916633 | 0.001193 |
| Ne | 115.307466 | 127.668574 | 12.361108 | 13.337659 | 2.618438 | 2.658815 | 0.007856 |

Ne meets all Gate-1 criteria (PASS); Be beats baseline density but misses
kinetic by 1.5%; He misses both narrowly.  Blind aggregate (only aggregate
quoted as required): `aggregate_status=FAIL`, `systems_evaluated=2`,
`mean_static_T_rel_error=0.00554121`, `mean_scf_density_rel_L2=0.233081`.

Gate-2: `NOT_RUN` (halted by Gate 1).

Metadata: `empirical_parameters=[]` (count 0), `locality=semilocal`,
`claims_vP_nonnegative=False`, `is_baseline_control=False`.
Structural SHA-256: `1f4dd8f2bc339d9c07a311d8d8010a45e3bdc562a3c01e7b2cdea388bf448f2b`
(identical structural family to the exact-GEA2 control, as expected).

Both Pauli conventions on the three Gate-0 adversaries
(`m8_adversarial_signs.py`; sampled interior minima):
| density | $\inf(v_s-v_{\rm TF})$ | $\inf(v_s-v_{\rm vW})$ |
|---|---:|---:|
| round1_adversary | $-1106.9184$ | $+55.7042$ |
| sharp_curvature | $-196461.9544$ | $-7096.5066$ |
| heavy_tail | $-2.76464$ | $+0.64243$ |
| global | $-196461.9544$ | $-7096.5066$ |

(The positive physical-Pauli value on round1 and heavy_tail is consistent with
the GGA critical-point formula; the sharp-curvature case makes the physical
Pauli potential negative as predicted by (D2a-2) at a sharp maximum.)

### 4.2 Second boundary witness: `m8_boundary_quartic.py`

Functional:
$T_s=T_{\rm vW}+\int\rho^{5/3}G(p,q)$ with
$G=C_{\rm TF}+c_1p+\frac12G_{qq}q^2$, $c_1=-4c/9$ (exact GEA2),
$G_{qq}=32c^2a_4\approx0.567157$ (exact GEA4).  This directly realizes the
quartic obstruction of Theorem D2a Part (ii).

Gate-0 (`PASS`, 0.46 s): scaling $5.06\times10^{-16}$, size consistency 0.0,
functional derivative $8.47\times10^{-13}$, UEG energy $3.56\times10^{-16}$,
potential $4.27\times10^{-15}$, $\max|v_P^{\rm schema}|=2.78\times10^{-15}$,
adversarial positivity PASS (claims False; sampled global
$\inf v_P^{\rm schema}=-5.628\times10^{18}$).  Structural SHA-256:
`f24a2203bb87ae44a31e6a9cbc439130169caad78e340340de98db10d208cba1`.
Gate-1: fails convergence (outer iterations 17/21/51 for He/Be/Ne) as predicted
by the negative potential pockets (He/Be/Ne iterations 17/21/51, gradient
scaled 2.90/4.47/1.56, static relative $T$ errors 0.1169/0.0390/0.0093 all
$<0.25$).  Gate-2: `NOT_RUN`.  Both adversarial infima:
`(v_s-v_TF)` global $-5.628\times10^{18}$, `(v_s-v_vW)` global
$-5.628\times10^{18}$ (per-case round1 $-2.43\times10^4$, sharp curvature
$-5.628\times10^{18}$, heavy tail $-7.41\times10^9$).

---

## 5. What the D2 results establish / limitations

* **D2a** shows that exact UEG+GEA2 already forces negative Pauli potential for
  smooth 3D GGA functionals (sharp maxima for $v_P^{\rm phys}$, sharp minima
  for the schema excess), and any nonzero fourth-order laplacian curvature
  $G_{qq}(0,0)\neq0$ (e.g. the exact Lindhard GEA4 coefficient) forces
  $v_P\to-\infty$ at symmetric inflection points with tunable $\nabla^4\rho$.
  This is a genuine obstruction for semilocal MGGA/laplacian functionals;
  relaxing global $v_P\ge0$ (as our boundary candidates do, honestly declaring
  `claims_vP_nonnegative=False`) is one consistent escape.
* **D2b** rules out any finite fixed positive translation-invariant kernel
  bilinear form with exact scaling and UEG: scaling+UEG force homogeneity
  $-3$ and $a+b=5/3$, for which every nonzero nonnegative kernel has
  logarithmic UV and IR divergences; the only finite positive degree $-3$
  distribution is $c\delta_0$ (pure local TF, incompatible with the singlet
  condition).  A genuine finite-range/nonlocal kernel must therefore be
  density-dependent (scale-covariant) or accept a cut-off that breaks exact
  scaling.
* **D2c** gives the exact adjoint identities for density-dependent Helmholtz
  screening; the term $-\ell^2_\rho\nabla w\cdot\nabla u$ (or
  $-\frac12\ell^2_\rho|\nabla u|^2$ for the quadratic form) creates negative
  potential pockets in high-$p$ regions ($p>a/(12b)$) of the scale-covariant
  regularization \eqref{D2c-4}; we exhibit a genuine 3D planar-reduced density
  with $\min v_P=-4.7649$.  In contrast, holding $\ell$ independent of $\rho$
  gives $v_P=w\ge0$, and a Danskin envelope over an independent screening
  parameter restores positivity at the optimizer (positive envelope exemption),
  verified numerically to $2.4\times10^{-9}$.
* **Scope / honesty.**  The obstruction theorems are stated for the standard
  isotropic semilocal form $\int\rho^{5/3}G(p,q)$, for fixed nonnegative
  kernels, and for prescribed local density-dependent Helmholtz screening;
  more general anisotropic/derivative functionals or signed kernels are outside
  the statements.  None of our boundary candidates passes Gate 1 fully, so
  Gate 2 was not reached; we report exact machine statuses rather than editing
  thresholds.  No constants were fitted to benchmark densities; all boundary
  candidate constants ($C_{\rm TF}, 1/9, a_4$) are exact theoretical
  coefficients.  Blind data were never inspected; only the aggregate blind
  summary printed by `evaluate_candidate.py` is quoted.

## 6. Reproduction

```bash
cd /workspace/nucleus/work/projects/p-c81752497e19498ca2c83c8c9e58eecd/repo
python3 round3_size_consistent_3d/m8_verify_obstructions.py
python3 round3_size_consistent_3d/m8_counterexamples.py
python3 round3_size_consistent_3d/m8_adversarial_signs.py
python3 verifier/evaluate_candidate.py round3_size_consistent_3d/candidates/m8_boundary_gea2.py --round round3
python3 verifier/evaluate_candidate.py round3_size_consistent_3d/candidates/m8_boundary_quartic.py --round round3
```

### 4.1b Train radial shell diagnostics for `m8_boundary_gea2` (Be, Ne)

Using the same 300-point radial SCF solution as Gate 1, the radial density
distribution $n(r)=4\pi r^2\rho_{\rm SCF}(r)$ is smooth and finite everywhere
(no Dirac-like singularities).  Peak/inflection analysis (train split only):

| atom | candidate $n(r)$ peaks $(r,n)$ | reference KS peaks $(r,n)$ | candidate inflections (Bohr) |
|---|---|---|---|
| Be | $(0.2566,\,2.702)$ | $(0.2695,\,3.923)$, $(2.0431,\,0.801)$ | 0.028, 0.494, 0.520, 0.641 |
| Ne | $(0.1826,\,8.840)$ | $(0.1073,\,10.824)$, $(0.6523,\,7.876)$ | 0.017, 0.237, 0.250, 0.263, 0.278, 0.292, 0.325, 0.400, 0.481, 0.534 |

Thus this GEA2-boundary candidate develops only one broad K-like peak and
weak inflection shoulders (around 0.49–0.64 Bohr in Be; several weak
inflections in Ne) but **no** distinct L-shell peak: the L-shell maximum at
2.04 Bohr (Be) and 0.65 Bohr (Ne) seen in the frozen KS references is absent.
This is consistent with the nodeless single-orbital-like bias of the local
semilocal GEA2 form (and with Theorem D2a: improving sharp-core structure with
local gradient/laplacian terms is blocked by the Pauli-positivity curvature
obstruction).
