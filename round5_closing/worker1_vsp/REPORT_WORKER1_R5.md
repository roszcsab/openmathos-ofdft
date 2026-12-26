# Round 5 Worker 1: right-sign 3D VSP supremum — obstruction

## Executive result

**Outcome (b), with the precise scope stated below: no constructive survivor was
found.** Exact coordinate covariance is not the problem. The obstruction is the
optimizer in vacuum and the resulting size-consistency failure.

For
\[
E[\rho]=\sup_{\ell>0}J[\rho,\ell],\qquad
J=C_{TF}\int u_\ell^{5/3}\,d^3r-\kappa\int\ell^{-5}\,d^3r,
\qquad u_\ell=L_\ell^{-1}\rho,\quad L_\ell=1-\nabla\!\cdot\ell^2\nabla,
\]
the exact adjoint gives the stated nonnegative physical Pauli potential only at
a regular attained maximizer. That hypothesis fails on a symmetric vacuum
bridge: the pointwise Euler--Lagrange equation cannot hold at the bridge
midplane for any finite $\ell$. The zero-cost limit $\ell\to\infty$ increases
screening/diffusion; it does **not** implement vacuum decoupling. Exact
decoupling would require $\ell=0$ across the bridge, which sends the objective
to $-\infty$.

There are two independent numerical additivity obstructions on synthetic 3D
planar densities with two $N=1.2$ compact packets and 22-Bohr direct and wrapped
vacuum gaps:

* the exactly optimized **constant-screening** envelope has
  $E_{AB}-E_A-E_B=0.0939422951$ Ha, with a rigorous positive lower bound
  $0.0829578262$ Ha;
* a converged symmetric **variable-field discrete local branch** gives
  $0.0503922621$ Ha. Reflection-odd restarts find higher, boundary-seeking
  non-attained branches; the largest tested AB value gives
  $0.0533030221$ Ha relative to the isolated-packet maxima.

Both errors are vastly above Gate 0's $10^{-10}$ Ha tolerance. Adding an exactly
additive continuum $T_{vW}$ does not cancel a nonzero Pauli-envelope error.
Accordingly no candidate module was submitted, and Gates 1--2 and shell
analysis were not run on an architecture already failing the exact laws.

## 1. Exact scaling

Let $y=\lambda x$, $\rho_\lambda(x)=\lambda^3\rho(\lambda x)$, and transform the
entire admissible field by
\[
\ell_\lambda(x)=\lambda^{-1}\ell(\lambda x),\qquad
u_\lambda(x)=\lambda^3u(\lambda x).
\]
Then $L_{\ell_\lambda}u_\lambda=\rho_\lambda$, and
\[
u_\lambda^{5/3}(x)\,d^3x=\lambda^2u(y)^{5/3}\,d^3y,
\qquad
\ell_\lambda(x)^{-5}d^3x=\lambda^2\ell(y)^{-5}d^3y.
\]
The field transformation is bijective, so
\[
\boxed{E[\rho_\lambda]=\lambda^2E[\rho].}
\]
Numerical re-optimization at $\lambda=0.55,1.37,2$ gave maximum relative energy
error $2.22\times10^{-16}$. The fitted optimizer ratios agreed with
$\ell_\lambda/\ell\simeq\lambda^{-1}$ to optimization accuracy.

## 2. Adjoint, optimizer chain rule, and Schema 2.0 potentials

Write $q=\ell^2$, $m=5/3$, and $f=mC_{TF}u^{m-1}$. For simultaneous variations
$\delta\rho$ and $\delta q$,
\[
L_q\delta u=\delta\rho+\nabla\!\cdot(\delta q\,\nabla u).
\]
With periodic or natural no-flux boundaries and
$w=L_q^{-1}f$, self-adjointness and integration by parts yield
\[
\boxed{
\delta J=\int w\,\delta\rho\,d^3r
+\int\left[-\nabla w\!\cdot\!\nabla u
+\frac{5\kappa}{2}\ell^{-7}\right]\delta q\,d^3r .
}
\]
Equivalently, in terms of $\delta\ell$,
\[
\delta J=\int w\,\delta\rho
+\int\left[-2\ell\nabla w\!\cdot\!\nabla u
+5\kappa\ell^{-6}\right]\delta\ell .
\]
Thus an interior smooth maximizer obeys
\[
\boxed{\nabla w\!\cdot\!\nabla u=\frac{5\kappa}{2}\ell^{-7}.} \tag{EL}
\]
At such a maximizer the $\delta q_*=(\delta q_*/\delta\rho)\delta\rho$
contribution vanishes identically; this is the complete optimizer chain rule.
The explicit density derivative of $-\kappa\int\ell^{-5}$ is zero. Hence
\[
\frac{\delta E}{\delta\rho}=w_*,
\qquad
v_s=v_{vW}+w_*,
\]
and the two Schema-2.0 slots must be
\[
\boxed{v_P=v_s-v_{vW}=w_*\ge0,}
\]
\[
\boxed{v_{TF\_excess}=v_s-v_{TF}=v_{vW}+w_*-v_{TF}(\rho).}
\]
The latter is **not** the physical Pauli potential and is not asserted
nonnegative. Positivity of $w_*$ follows from positivity preservation of
$L_{q_*}^{-1}$ and $f\ge0$.

Checks with standardized `verifier.operators` gave:

* nonzero-mean, re-optimized fourth-order directional FD versus $\int w\eta$:
  relative error $4.72\times10^{-12}$;
* simultaneous arbitrary $\delta\rho$ and spatially varying $\delta q$:
  relative error $7.84\times10^{-9}$;
* $\min w=4.7853898946>0$ in the smooth periodic test.

These checks verify the derivative formula; they do not repair attainment or
size consistency.

## 3. Uniform density: exact TF only by non-attained infinite screening

For $\rho=\rho_0$ on a periodic box of volume $V$, $u=\rho_0$ for every positive
variable field. Therefore
\[
J[\rho_0,\ell]=T_{TF}[\rho_0]-\kappa\int\ell^{-5}d^3r<T_{TF}[\rho_0]
\]
for every finite field on a positive-measure set, while constant fields give
\[
J(\ell)=T_{TF}[\rho_0]-\kappa V\ell^{-5}\longrightarrow T_{TF}[\rho_0]
\quad(\ell\to\infty).
\]
Thus $E[\rho_0]=T_{TF}[\rho_0]$, but **no finite maximizer exists**. On the
uniform density $w=(5/3)C_{TF}\rho_0^{2/3}=v_{TF}$ for every $\ell$, so the
limiting physical potential is correct. This direct limit argument, not the
attained-maximizer Danskin theorem, is what recovers UEG/TF.

## 4. Constant-screening asymptotics and finite inhomogeneous maximizers

On a periodic box let $s=\ell^2$ and $R_s=(1-s\Delta)^{-1}$. For constant
$\ell$,
\[
R_s\rho=\bar\rho+s^{-1}(-\Delta)^{-1}(\rho-\bar\rho)+O(s^{-2})
\]
on nonzero Fourier modes. Defining
$H=C_{TF}V\bar\rho^{5/3}$, strict expansion of $z^{5/3}$ gives
\[
J(\ell)=H+B\ell^{-4}-\kappa V\ell^{-5}+O(\ell^{-6}),
\]
where, with $\eta=(-\Delta)^{-1}(\rho-\bar\rho)$,
\[
B=\frac12C_{TF}\frac53\frac23\bar\rho^{-1/3}\int\eta^2d^3r\ge0.
\]
For one mode $\rho=\rho_0+a\cos(kx)$,
\[
\boxed{B=\frac{5C_{TF}Va^2\rho_0^{-1/3}}{18k^4}>0.}
\]
Consequently a nonuniform periodic scalar problem has $J>H$ for all sufficiently
large finite $\ell$. Since $J\to-\infty$ as $\ell\to0$ and $J\to H$ as
$\ell\to\infty$, its global constant-screening maximum is attained at finite
$\ell$. In the numerical single-mode example,
$\ell_*=48.4419567$, $J_*-H=1.31146\times10^{-9}$, and
$\ell^4(\Phi-H)$ converged to the exact $B=0.0360556417$ (last relative error
$5.32\times10^{-5}$, limited by subtraction of nearly equal energies).

This contrasts sharply with the uniform case $B=0$, where
$J'=5\kappa V\ell^{-6}>0$ and the maximizer escapes to infinity.

## 5. Vacuum midplane non-attainment theorem

Consider two identical compact packets invariant under reflection $R$ through a
vacuum midplane $S$, with an open vacuum slab around $S$. Suppose $q_*$ is a
smooth, finite, reflection-symmetric interior maximizer. This symmetry is
automatic under the usual **unique regular maximizer** hypothesis used for a
single-valued Danskin derivative, since $J[\rho,Rq]=J[\rho,q]$. Then $u_*$ and
$w_*$ are reflection even, so their normal derivatives vanish on $S$; for the
planar reduction all gradients vanish there. Evaluation of (EL) on $S$ gives
\[
0=\nabla w_*\!\cdot\!\nabla u_*
=\frac{5\kappa}{2}\ell_*^{-7}>0,
\]
a contradiction for every finite $\ell_*$. Therefore no such regular attained
maximizer exists. A maximizing sequence must degenerate at $S$ (for example
$\ell_*(S)\to\infty$), lose regularity, or fail to converge in the admissible
finite-field class.

The numerical continuum-gradient check with a variable positive coefficient
had $|\nabla w\!\cdot\!\nabla u|\le4.09\times10^{-34}$ at the midplane while the
required right side was $0.9980177734$.

**Why the two limiting signs do not rescue the construction.** On a vacuum
region, $q=0$ makes $L_q=1$ and blocks diffusive coupling, but
$-\kappa\int q^{-5/2}\to-\infty$. Taking $q\to\infty$ removes that cost; in the
constant-screening limit it suppresses nonzero resolvent modes and promotes
spreading/homogenization. It is not a compact-support or vacuum-localized limit.

For constant screening on the full finite box, the limit is explicitly
$u\to\bar\rho$ and $E\to H=C_{TF}N^{5/3}V^{-2/3}$. For two identical packets in
the same box,
\[
H_{AB}-2H_A=(2^{5/3}-2)H_A>0.
\]
The packet test gave $H_A=0.2145271505$ and error $0.2520269477$ Ha.

### Exact scope of this theorem

The midplane contradiction is a proof for every smooth symmetry-preserving
maximizer, and hence under the standard unique-regular-maximizer Danskin
hypothesis. It does not, by itself, logically exclude a nonconvex unrestricted
problem having only pairs of symmetry-broken maximizers. Such multiplicity also
invalidates the usual unique-optimizer chain-rule justification unless all
maximizers exceptionally have the same adjoint $w$. The unrestricted numerical
optimization below addresses this loophole directly: a symmetric start finds a
symmetric local branch with growing midplane $\ell$ under refinement, while
reflection-odd starts find still higher symmetry-broken boundary sequences
rather than a finite global maximizer. I therefore close the proposed
regular-Danskin implementation, but do not claim a separate universal theorem
about every conceivable non-attained, set-valued extended supremum.

## 6. Exact scalar-envelope size-consistency obstruction

Let $A$ and $B$ be identical translated compact packets on the same periodic
box, and let $E_A^{sc}$ be the optimized constant-screening energy. Its finite
maximizer $\ell_A$ exists by Section 4. For any fixed $\ell$, linearity gives
$u_{AB}=u_A+u_B$. Since the constant-field resolvent is positivity preserving,
$u_A,u_B>0$ on the box, and strict convexity of $z^{5/3}$ gives
\[
(u_A+u_B)^{5/3}-u_A^{5/3}-u_B^{5/3}>0
\]
on a positive-measure set. Evaluating the combined problem at $\ell_A$ yields
the rigorous bound
\[
\begin{aligned}
E_{AB}^{sc}-2E_A^{sc}
&\ge J_{AB}(\ell_A)-2J_A(\ell_A)\\
&=C_{TF}\int\left[(u_A+u_B)^{5/3}-u_A^{5/3}-u_B^{5/3}\right]d^3r
+\kappa V\ell_A^{-5}>0.
\end{aligned}
\]
The final term is the cost-sign remainder $-K-2(-K)=+K$. Numerically,
\[
\ell_A=4.282649945,\qquad
E_A^{sc}=0.3682279302,\qquad E_{AB}^{sc}=0.8303981556,
\]
\[
\text{cross energy}=0.0293448751,\qquad
\text{positive lower bound}=0.0829578262,
\]
\[
\boxed{E_{AB}^{sc}-2E_A^{sc}=0.0939422951\ \mathrm{Ha}.}
\]
The minimum resolved $u_A=u_B$ was $1.9365\times10^{-4}>0$, so this is not a
vacuum-underflow artifact.

## 7. Unrestricted variable-field numerical test

The verification script also maximizes over $\ell(x)$, not merely a scalar,
using `grid3d_helmholtz_solve` and the exact discrete variation density from
`grid3d_helmholtz_grad_dot`. It uses the same synthetic 22-Bohr packets, $64$
longitudinal planes and three transverse planes, with fixed physical transverse
cell. L-BFGS-B optimizes $\log\ell$.

From a constant-field start, all three A, B and AB runs converged (519, 490 and
109 iterations), with maximum absolute adjoint gradient $6.95\times10^{-9}$:
\[
E_A=0.0781814415313,\quad E_B=0.0781814415188,\quad
E_{AB}^{sym}=0.206755145121,
\]
\[
\boxed{E_{AB}^{sym}-E_A-E_B=0.0503922620713\ \mathrm{Ha}.}
\]
These are converged **local** maxima of the standardized finite-volume
discretization, not a stand-alone proof about every continuum global maximizer.

Reflection-odd restarts then found higher AB values, $0.2096616850$ and
$0.2096616909$, with maximum absolute adjoint gradients $8.19\times10^{-9}$ and
$8.99\times10^{-9}$ but $\ell_{max}$ at the imposed value $e^{10}=22026.5$.
They are boundary-seeking sequences, not converged attained maximizers.
Continuing with $\log\ell\le14$ increased the value again to
\[
E_{AB}^{seq}=0.209665905195,\qquad
\ell_{max}=1.20260\times10^6,\qquad \|\nabla J\|_\infty=2.44\times10^{-8}.
\]
The two relative mass-conservation errors of the final Helmholtz solves were
$9.13\times10^{-12}$ and $1.20\times10^{-11}$. Relative to the isolated-packet
maxima above, this best tested sequence gives
\[
\boxed{E_{AB}^{seq}-E_A-E_B=0.0533030221445\ \mathrm{Ha}.}
\]
Thus the unrestricted tests do not rescue a finite global Danskin optimizer;
they find a higher non-attained branch. These runs remain numerical evidence,
not an analytical global-supremum proof; the analytic scalar bound and midplane
theorem supply the exact obstruction portions.

The symmetric-start AB local optimizer was exactly reflection symmetric. Its
midplane screening grew under refinement with fixed physical transverse cell:

| longitudinal $h$ (Bohr) | 1.625 | 0.8125 | 0.40625 |
|---|---:|---:|---:|
| optimized $\ell(0)$ | 30.2909780 | 47.7885723 | 77.4298548 |

All three runs converged. The finite-volume face product is only $O(h^4)$ at a
smooth extremum, rather than exactly zero as in the continuum, so a finite
 discrete stationary $\ell(0)$ is expected on each mesh. Its growth is
consistent with the exact continuum non-attainment result, not with a localized
finite continuum optimizer.

## 8. Reproducibility, compliance, and candidate status

Run from the repository root:
```bash
python3 .ultramath/smy1cpelm/m1/verify_vsp_r5.py
```
The script uses only synthetic data, imports all 3D differential/integration/
Helmholtz operations from `verifier.operators`, and writes
`vsp_verification.json`. Result: **13/13 checks PASS**. Console output is in
`verification_stdout.txt`. No blind data were accessed. No KS solver was run.
No verifier or Round 1--4 artifact was changed.

No candidate was created because neither the attained-Danskin construction nor
its tested variable-field discretization satisfies exact size consistency.
Consequently there is no new structural SHA and no `runs/round5` candidate
report; Gate 3 was not run. Producing a collapsed or differently defined
functional and labeling it this supremum would be misleading.
