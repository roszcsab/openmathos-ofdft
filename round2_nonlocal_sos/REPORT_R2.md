# Round 2 Ultramath report: globally positive nonlocal/structural kinetic functionals

## 1. Executive summary

The Round 2 swarm explored nonlocal Yukawa/resolvent averaging, positive-by-construction
proximal/SOS envelopes, order-statistic envelopes, global moments, amplitude-resolvent
tails, and architecture-level no-go theorems. All eight members delivered accepted,
reproducible scoped results.

**Top overall candidate: NTF (N-resolved Thomas–Fermi), member m6.**
It satisfies the Round 2 static accuracy and SCF-objective most strongly while proving
global $v_P\ge0$ including the global particle-number chain rule:

$$T_s[\rho]=T_{\rm vW}[\rho]+a(N)T_{\rm TF}[\rho],\qquad N=\int\rho\,dx.$$

Its absolute static HO energy errors are $1.1\times10^{-16}$, $5.85\times10^{-3}$,
and $9.37\times10^{-4}$ for $N=2,4,6$, far below both SR(4) and TF. Its undamped
projected-Newton SCF converges from a non-exact Gaussian in 3, 4, and 4 full steps
with monotone energy and residual sequences. The Round-1 adversarial density gives
a strictly positive Pauli potential.

**Best strictly nonlocal/SOS positive-by-construction alternatives:**
- **Prox-SOS** (member m8): a Moreau envelope of a TF-plus-quadratic SOS density,
  with a rigorous global $v_P\ge0$ proof, static errors $0, 0.02479, 0.06178$, and
  stable constrained SCF (SLSQP and monotone projected gradient).
- **VSP** (member m4): a variational Yukawa/Helmholtz screened TF functional whose
  envelope derivative makes $v_P=g\,3C_F A_{\ell_*}((A_{\ell_*}\rho)^2)+g'Q\ge0$,
  with static errors $0, 0.03506, 0.07832$ and stable SCF.

**Important scope limitation shared by all positive approximations found:** they use a
global particle-number gate that vanishes at $N=2$ and approaches one as $N\to\infty$.
Consequently exact TF holds in the thermodynamic homogeneous limit $N\to\infty$, not
for every finite homogeneous cell; the functionals are not size consistent; and their
self-consistent $N=4,6$ energies do not beat plain TF's special 1D HO coincidence
($T_{\rm SCF}=N^2/8$), although their densities are closer to the exact densities.

## 2. Mathematical no-go context from Round 2

1. **Strong finite-box order no-go (m2).** If unrestricted $C^1$ positivity
   $v_P\ge0$ and $T_P=0$ on every positive mass-2 one-orbital density are assumed,
   pointwise-order monotonicity forces $T_P=0$ on all densities of mass $<2$. This
   contradicts exact TF on every finite uniform box ($\sigma=1/L\le\rho=2/L$).
   The theorem does **not** apply when exact TF is imposed only as $N\to\infty$, which
   is the setting used by NTF, Prox-SOS, VSP, and the $g(N)$-gated candidates.
2. **Fixed positive kernel no-go (m7).** For
   $T_P=\iint \rho(x)^aK(x-y)\rho(y)^b\,dx\,dy$ with fixed $K\ge0$ and $a,b\ge1$,
   degree-2 scaling plus the TF limit force $a+b=1+2/d$ and a degree-$-d$ kernel.
   Every nonzero ordinary nonnegative such kernel has logarithmic diagonal and
   far-field divergences; only the local $\delta$/TF representative survives.
3. **Running-envelope obstruction (m5).** The order-monotone ENV15 functional has
   excellent static energies but its adjoint contains positive Dirac atoms at record
   maxima; potential peaks and total variation diverge as $1/\Delta x$, record ties are
   non-Gâteaux, and $N=4,6$ SCF fails. Thus order positivity alone does not imply
   classical regularity or stable SCF.
4. **SOS energy positivity is not potential positivity.** SR(4) is an SOS energy
   functional, yet $v_P(0)=-1.156536$ on the Round-1 adversarial density. Every
   positive candidate here has a direct potential-sign proof, not an SOS-energy
   inference.

## 3. Top candidate: NTF

### 3.1 Formula

Define $C_F=\pi^2/24$, $T_{\rm vW}=\int \rho_x^2/(8\rho)\,dx$,
$T_{\rm TF}=C_F\int\rho^3dx$, and $N=\int\rho\,dx$. Let

$$b(N)=1-\pi N^{-3/2},$$

$$\delta=\pi\,2^{-3/2}-1,\qquad
k=\frac{3\pi}{4(\pi-2\sqrt2)}=7.523798991839379.$$

The shell coefficient is

$$\boxed{
a(N)=
\begin{cases}
0, & 0<N\le 2,\\[2pt]
b(N)+\delta(3-N)^k, & 2<N<3,\\[2pt]
b(N), & N\ge 3.
\end{cases}}$$

The bridge satisfies $a(2)=a'(2)=0$, is $C^1$ at $N=2,3$, and is monotone:
$a(N)\ge0$, $a'(N)\ge0$, $a(2)=0$, $a(N)\to1$ as $N\to\infty$. The final functional is

$$\boxed{T_s^{\rm NTF}[\rho]=T_{\rm vW}[\rho]+a(N[\rho])\,T_{\rm TF}[\rho].}$$

### 3.2 Exact functional derivative and global positivity

For a variation $\eta$,

$$\delta T_s=\int v_{\rm vW}\,\eta\,dx
+a(N)\int\frac{\pi^2\rho^2}{8}\eta\,dx
+a'(N)T_{\rm TF}[\rho]\int\eta\,dx,$$

with

$$v_{\rm vW}=\frac{\rho_x^2}{8\rho^2}-\frac{\rho_{xx}}{4\rho}.$$

Hence the full unrestricted functional derivative is

$$\boxed{\frac{\delta T_s^{\rm NTF}}{\delta\rho(x)}
=v_{\rm vW}(x)+v_P(x),}$$

$$\boxed{v_P(x)=a(N)\frac{\pi^2\rho(x)^2}{8}
+a'(N)T_{\rm TF}[\rho]\ge0.}$$

Every term is nonnegative for $\rho\ge0$ and $N>0$, because $a\ge0$, $a'\ge0$,
$T_{\rm TF}\ge0$. The last term is spatial-constant but must be retained in the
unrestricted derivative; on a fixed-$N$ sector it is absorbed into the chemical
potential. Since $a=0$ on $N\le2$, NTF gives $T_s=T_{\rm vW}$ and $v_P=0$ throughout
the nodeless single-orbital $N=2$ sector.

### 3.3 Exact scaling and limits

- **Scaling:** under $\rho_\lambda(\mathbf r)=\lambda^d\rho(\lambda\mathbf r)$,
  $N$ is invariant and both $T_{\rm vW}$ and $T_{\rm TF}$ have degree 2:
  $T_s[\rho_\lambda]=\lambda^2T_s[\rho]$.
- **Homogeneous TF limit:** on a uniform periodic box $T_{\rm vW}=0$ and
  $T_s=a(N)T_{\rm TF}\to T_{\rm TF}$ as $N,L\to\infty$ at fixed density.
- **Rapid-gradient limit:** relative vW dominance holds under steepening with bounded
  moments, though absolute $T_P\to0$ is not claimed for all $N>2$ sequences.
- **Single-orbital limit:** exact $T_s=T_{\rm vW}$ for every $N\le2$ density.

### 3.4 Adversarial counterexample immunity

For the Round-1 adversary
$\rho_{\rm adv}(x)=\exp(x+\tfrac{99}{2}x^2-x^4)$,

$$\log_{10}N=267.444447574631,\qquad
\log_{10}T_{\rm TF}=803.208260353509.$$

Here $a=1$ to machine precision and $a'(N)T_{\rm TF}>0$, giving

$$\inf_x v_P(x)=a'(N)T_{\rm TF}
=10^{135.270382548681}>0.$$

The sector term alone has minimum zero in the tails and $v_P(0)=\pi^2/8=1.23370055$.
An independent sharp-curvature test $A\exp(-99x^2/2-x^4)$ normalized to $N=4,6$ gives
full $v_P(0)=224.283$ and $593.757$, with positive global infima $35.286$ and $43.217$.

## 4. Verification: symbolic, adjoint, finite differences

`verify_r2_functional.py` performs:

- SymPy checks of the bridge derivative, $a(2)=0$, $C^1$ continuity at $N=2,3$,
  monotonicity ingredient $k>9/4$, uniform-scaling exponent, homogeneous limit,
  and the vW Euler–Lagrange identity.
- Centered fourth-order full directional derivatives including the non-zero-mean
  $N$-chain term on periodic densities:

| branch | tested $N$ | relative error |
|---|---:|---:|
| $a=0$ | 1.884955592154 | $8.409\times10^{-12}$ |
| bridge | 2.513274122872 | $8.439\times10^{-13}$ |
| regular | 5.026548245744 | $3.112\times10^{-13}$ |

All are below the requested $10^{-10}$. The discrete functional, exact derivative,
adversarial logarithmic moments, and sharp-density checks are reproduced by
`verify_r2_functional.py` and `benchmark_r2_static_and_scf.py`.

## 5. Static 1D HO benchmark ($N=2,4,6$)

Exact density $\rho_N=2\sum_{n=0}^{N/2-1}|\psi_n|^2$, exact $T=N^2/8$, $\mu=(N-1)/2$.
Energies use Simpson quadrature on $[-14,14]$, $h=0.005$. Residual is unweighted
$L^2([-6,6])$, $h=0.002$; $v_P$ total variation uses $[-4,4]$.

### NTF vs baselines

| $N$ | exact $T$ | NTF $T$ | NTF abs. error | TF error | SR(4) error |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.500000 | 0.500000000000 | $1.11\times10^{-16}$ | 0.104599788 | 0.482381758 |
| 4 | 2.000000 | 1.994148493845 | 0.005851506 | 0.149688135 | 0.634361781 |
| 6 | 4.500000 | 4.500937414197 | 0.000937414 | 0.180050211 | 0.735752211 |

| $N$ | NTF sector residual | NTF full residual | TF residual | SR(4) residual | min full $v_P$ | TV($v_P$) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | $5.80\times10^{-15}$ | $5.80\times10^{-15}$ | 26.6329 | 1.305075 | 0 | 0 |
| 4 | 1.048504 | 1.542539 | 24.2065 | 1.520665 | 0.316568 | 3.707107 |
| 6 | 1.491716 | 1.780188 | 21.9004 | 1.678140 | 0.250100 | 7.142496 |

The fixed-$N$ sector residual is the relevant Euler equation after absorbing the
constant $a'T_{\rm TF}$ into $\mu$; both conventions are reported in
`diagnostics_r2.csv`. Held-out static errors are $0.008411$ at $N=8$ and $0.024562$
at $N=10$, versus TF errors $0.203611$ and $0.223176$.

## 6. Actual constrained SCF

Set $u=\sqrt\rho$, normalize $\int u^2dx=N$, and minimize

$$E[u]=\frac12\int u_x^2dx+\int Vu^2dx+aC_F\int u^6dx,
\qquad V(x)=\frac12x^2.$$

NTF uses a full-step projected Newton–KKT solver: exact sparse Jacobian, step length 1,
only normalization onto the constraint manifold, no line search, no density mixing,
and no artificial damping. Start: normalized Gaussian amplitude of width $\sigma=1.5$.
Grid: $[-12,12]$ interior Dirichlet, $h=0.005$.

| $N$ | iterations | final $\|F\|_2$ | $T_s$ | kinetic error | total $E$ | total error | density $L^2$ | TF density $L^2$ | max energy rise |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | $7.55\times10^{-12}$ | 0.500000000001 | $1.31\times10^{-12}$ | 0.999998437 | $1.56\times10^{-6}$ | $2.08\times10^{-6}$ | 0.289128 | 0 |
| 4 | 4 | $8.34\times10^{-12}$ | 1.928755528416 | 0.071244472 | 3.857509842 | 0.142490158 | 0.276813 | 0.311161 | 0 |
| 6 | 4 | $1.40\times10^{-11}$ | 4.401548204441 | 0.098451796 | 8.803095003 | 0.196904997 | 0.286795 | 0.321308 | 0 |

Convergence is monotone in energy and residual, with normalization error zero to
displayed precision and no step reduction. Plain TF has the closed-form HO solution
$\rho_{\rm TF}=2\pi^{-1}\sqrt{N-x^2}$ and accidentally exact HO energies $E=N^2/4$;
therefore NTF improves static energies and SCF densities but does not beat TF's SCF
energy at $N=4,6$. This is a 1D HO coincidence, not a hidden failure of the Newton
solve.

## 7. Comparative Round 2 candidates

All listed models below have direct global positivity proofs; ENV15 is positive only
in the distributional/order sense and fails classical regularity.

| model | formula sketch | static errors $N=2,4,6$ | SCF stability | SCF kinetic errors $N=2,4,6$ | key limitation |
|---|---|---|---|---|---|
| **NTF (m6)** | $T_{\rm vW}+a(N)T_{\rm TF}$ | $0,\ 0.00585,\ 0.00094$ | 3,4,4 full Newton steps | $1.3\times10^{-12},0.0712,0.0985$ | benchmark-informed $a$; size inconsistent |
| **Prox-SOS (m8)** | $\inf_{u\ge0}\int[C_Fu^3+\frac{w}{2}(\rho-u)^2]$, $w=\kappa g(N)I$ | $0,\ 0.02479,\ 0.06178$ | SLSQP 76–104; projected gradient 969–1478 | $2.0\times10^{-7},0.0620,0.1413$ | 1D-only scaling proof; in-sample $\kappa$; size inconsistent |
| **VSP (m4)** | $T_{\rm vW}+g(N)\sup_{\ell>0}[C_F\int(A_\ell\rho)^3-b/\ell^2]$ | $0,\ 0.03506,\ 0.07832$ | L-BFGS 222–250; no-line-search 284–581 | $1.5\times10^{-8},0.0836,0.1335$ | size inconsistent; finite-$N$ homogeneous gap; sensitive to $b$ |
| **GM4 (m1)** | $T_{\rm vW}+g(N)C_FI_4^{2/3}N^{1/3}$ | $0,\ 0.04242,\ 0.03282$ | L-BFGS 185–229; fixed-step 10k–14k | $3.0\times10^{-8},0.0396,0.0998$ | size inconsistent; loses to TF by $N=40$ |
| **g(N)-SOS (m3)** | $T_{\rm vW}+[1-(2/N)^\alpha]T_{\rm TF}$ | $0,\ 0,\ 0.05078$ | L-BFGS+Newton 8, 634, 583 total | $2.0\times10^{-11},0.0682,0.1249$ | conventional linearized SCF two-cycles |
| **ENV15 (m5)** | running-max envelope $(C_Fg(N)\int(\rho M\rho)^{3/2})$ | $0,\ 0.05706,\ 0.00061$ | fails $N=4,6$ | not converged | Dirac record atoms; TV diverges as $1/\Delta x$ |
| **TF** | $C_F\int\rho^3$ | $0.10460,\ 0.14969,\ 0.18005$ | analytic exact HO energy | $0$ (HO coincidence) | wrong density; poor static residual |
| **SR(4) Round 1** | $T_{\rm vW}+C_F\int\rho^3/(1+4p)$ | $0.48238,\ 0.63436,\ 0.73575$ | no stable continuum SCF in tested controls | — | adversarial $v_P=-1.156536$ |

## 8. Reproducibility

From `round2_nonlocal_sos/`:

```bash
python3 verify_r2_functional.py
python3 benchmark_r2_static_and_scf.py
```

Files:
- `verify_r2_functional.py`: SymPy identities, full-chain directional derivatives,
  adversarial logarithmic checks; writes `verification_r2.json`, `adversarial_r2.csv`.
- `benchmark_r2_static_and_scf.py`: static benchmark, held-out $N=8,10$, constrained
  Newton SCF, grid convergence, and adversarial rows in `diagnostics_r2.csv`.
- `ntf_r2.py`: shared NTF formula, exact HO density, static/SCF routines.
- `diagnostics_r2.csv`: complete static/SCF/counterexample metric table, including
  explicit `counterexample_vP_at_0` and `counterexample_global_inf_vP` columns.

## 9. Honest limitations

- NTF's $a(N)=1-\pi N^{-3/2}$ for $N\ge3$ was selected after inspecting the benchmark
  coefficients; held-out $N=8,10$ tests are useful but not independent theory.
- All gated functionals here are not size consistent and recover exact TF only as
  $N\to\infty$ for homogeneous systems.
- SCF runs are 1D harmonic-oscillator tests; no 3D atomic or SCF density-optimization
  claims are made.
- The self-consistent $N=4,6$ ground state of NTF is a single nodeless amplitude and
  cannot reproduce HO shell oscillations; its SCF density error remains substantial.
