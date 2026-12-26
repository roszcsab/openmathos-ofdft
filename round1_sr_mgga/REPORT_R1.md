# Round 1 report: screened-residual rational meta-GGA and positivity obstructions

## 1. Executive result

Eight members explored generalized-gradient/meta-GGA, nonlocal Lindhard-response,
Fisher–Shannon/information, and amplitude-resolvent constructions. All eight
delivered checked scoped results. The central mathematical finding is negative:

- Global $v_P(\mathbf r)\ge 0$ is **impossible** for the entire smooth first-order
  1D GGA family with exact TF and exact 1D GEA2 ($T_{\rm GEA2}=T_{\rm TF}-T_{\rm vW}/3$).
  At any critical point $\rho'=0$, such a functional obeys
  $$v_P=3C_F\rho^2+\frac{\rho''}{3\rho}.$$
  Sharp maxima drive this negative.
- Exact second-order Lindhard response in the nonlocal LSR family also forces
  negative Pauli tails under fixed-amplitude dilation.
- The Gaussian-smoothed Fisher, screened-Laplacian amplitude, and Fisher–Rényi
  families have explicit negative-$v_P$ counterexamples or unbounded Gaussian tails.
- No tested candidate satisfies every strict constraint globally. The best
  balanced smooth candidate on the physical harmonic-oscillator densities is the
  unfitted **SR(4) screened-residual rational meta-GGA** below: it satisfies
  scaling, exact 1D/3D TF, exact 1D/3D GEA2, full large-gradient vW asymptotics,
  has a regular closed-form derivative, nonnegative $v_P$ on all three HO
  densities, and $v_P\to 0^+$ in Gaussian tails. Its energies are not as accurate
  as plain TF, and its global positivity is ruled out by an explicit smooth
  counterexample.

## 2. Recommended analytical functional: SR(4)

Let $d\in\{1,3\}$, $\gamma_d=1+2/d$, $k_F=c_d\rho^{1/d}$,
$\mathbf w=\nabla\rho$, $h=\Delta\rho$, and
$$p=s^2=\frac{|\mathbf w|^2}{4c_d^2\rho^{\gamma_d+1}},\qquad
q=\frac{h}{4c_d^2\rho^{\gamma_d}}.$$
Set
$$T_{\rm SR}[\rho]=C_d\int \rho^{\gamma_d}F_d(p,q)\,d^dr,$$
$$F_d(p,q)=\frac{5}{3}p+\frac{1}{1+\frac{40}{27}p}+\frac{\frac{20}{9}q}{1+p}\quad(d=3),$$
and in 1D (where the $q$ coefficient vanishes)
$$F_1(p)=3p+\frac{1}{1+4p},\qquad
T_{\rm SR}^{1D}=\frac{\pi^2}{24}\int\rho^3\left(3p+\frac{1}{1+4p}\right)dx
=T_{\rm vW}+\frac{\pi^2}{24}\int\frac{\rho^3}{1+4p}\,dx,$$
with $p=\rho_x^2/(\pi^2\rho^4)$ and $C_1=\pi^2/24$. In 3D,
$$C_3=\frac{3}{10}(3\pi^2)^{2/3},\qquad
T_{\rm SR}^{3D}=C_3\int\rho^{5/3}\left[
\frac53 p+\frac{1}{1+\frac{40}{27}p}
+\frac{\frac{20}{9}q}{1+p}\right]d^3r.$$

### Exact limits

- Homogeneous gas: $p=q=0$, $F_d=1$, $T_{\rm SR}=T_{\rm TF}$ strictly.
- Second-order gradient expansion: $F_d=1+B_dp+A_dq+O(p^2,pq)$ with
  $(B_1,A_1)=(-1,0)$, $(B_3,A_3)=(5/27,20/9)$. Hence
  $T_{\rm GEA2}^{1D}=T_{\rm TF}-\frac13T_{\rm vW}$ and
  $T_{\rm GEA2}^{3D}=T_{\rm TF}+\frac19T_{\rm vW}$ (the 3D
  $(1/6)\int\Delta\rho$ term is a total divergence at this order).
- Large-gradient/vW limit: $C_d\rho^{\gamma_d}(5/3\text{ or }3)p
  =|\nabla\rho|^2/(8\rho)=\tau_{\rm vW}$ and all other terms are subleading.
- Uniform scaling: for $\rho_\lambda(\mathbf r)=\lambda^d\rho(\lambda\mathbf r)$,
  $p$ and $q$ are invariant and $d\gamma_d-d=2$, so
  $T_{\rm SR}[\rho_\lambda]=\lambda^2T_{\rm SR}[\rho]$.

## 3. Exact functional derivative

Define $R_a=(1+ap)^{-1}$, with $a=b_d=D_d-B_d$: $b_1=4$, $b_3=40/27$,
and $\kappa=1$, $R_\kappa=(1+p)^{-1}$. Also
$$K_A=\frac{A_dC_d}{4c_d^2},\qquad K_b=\frac{b_dC_d}{4c_d^2},$$
so $(K_A,K_b)=(0,1/6)$ in 1D and $(1/6,1/9)$ in 3D. Then
$$T_{\rm SR}=T_{\rm TF}+T_{\rm vW}
+K_A\int hR_\kappa\,d^dr
-K_b\int\frac{|\mathbf w|^2}{\rho}R_a\,d^dr,$$
and, for compact/decaying admissible variations,
$$\boxed{\frac{\delta T_{\rm SR}}{\delta\rho}
=v_{\rm TF}+v_{\rm vW}+K_AJ_\kappa-K_bS_a}$$
with
$$v_{\rm TF}=\gamma_dC_d\rho^{\gamma_d-1},\qquad
v_{\rm vW}=\frac{|\mathbf w|^2}{8\rho^2}-\frac{h}{4\rho},$$
$$J_\kappa=
\frac{(\gamma_d+1)\kappa p hR_\kappa^2}{\rho}
+\nabla\!\cdot\!\left[
\frac{2\kappa hR_\kappa^2\mathbf w}{4c_d^2\rho^{\gamma_d+1}}\right]
+\Delta R_\kappa,$$
$$S_a=
\frac{|\mathbf w|^2}{\rho^2}(\gamma_dap-1)R_a^2
-\nabla\!\cdot\!\left(\frac{2\mathbf wR_a^2}{\rho}\right).$$

In 1D the derivative simplifies explicitly to
$$\frac{\delta T_{\rm SR}^{1D}}{\delta\rho}
=\frac{\pi^2\rho^2}{8}
+\frac{\rho_x^2}{8\rho^2}-\frac{\rho_{xx}}{4\rho}
-\frac16 S_4,$$
$$S_4=\frac{\rho_x^2}{\rho^2}\frac{12p-1}{(1+4p)^2}
-\frac{d}{dx}\left[\frac{2\rho_x}{\rho(1+4p)^2}\right],\qquad
p=\frac{\rho_x^2}{\pi^2\rho^4}.$$
The Pauli potential is $v_P=v_{\rm TF}-S_4/6$, equivalently
$$\boxed{v_P=
\frac{\pi^4\rho^6}{24(\pi^2\rho^4+4\rho_x^2)^3}
\left[
3\pi^4\rho^8+8\pi^2\rho^5\rho_{xx}
+32\pi^2\rho^4\rho_x^2
-96\rho\rho_x^2\rho_{xx}
+336\rho_x^4
\right].}$$
For Gaussian tails this gives
$v_P\sim 5\pi^4\rho^4/(128x^2)>0$.

### Global positivity obstruction

For the whole 1D family parameterized by $a>0$, the coefficient of $\rho_{xx}$
in $v_P$ is generically nonzero, so arbitrary local curvature can make $v_P<0$.
For SR(4), the smooth, positive, integrable density
$$\rho(x)=\exp\left(x+\frac{99}{2}x^2-x^4\right)$$
has $\rho(0)=\rho_x(0)=1$, $\rho_{xx}(0)=100$, and
$v_P(0)=-1.15653620796<0$. Thus positivity on the three HO densities is a
physical-density result, not a global theorem. A broader theorem (member m2)
shows the same obstruction at critical points for every smooth first-order 1D
GGA with exact GEA2.

## 4. 1D harmonic-oscillator benchmark

For $M=N/2$, exact densities are
$\rho_N=2\sum_{n=0}^{M-1}|\psi_n(x)|^2$, with
$T_{\rm exact}=N^2/8$ and $\mu=(N-1)/2$. Energies use Simpson quadrature on
$[-14,14]$ with $h=0.005$. Residual norms are unweighted
$\|\delta T_s/\delta\rho+x^2/2-\mu\|_{L^2([-6,6])}$ with $h=0.002$.
$v_P$ total variation is computed on $[-4,4]$.

| N | exact $T$ | SR(4) $T$ | SR(4) error | TF error | TF+vW/9 error | TF+vW/5 error | TF+vW error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.500000 | 0.982382 | 0.482382 | 0.104600 | 0.160155 | 0.204600 | 0.604600 |
| 4 | 2.000000 | 2.634362 | 0.634362 | 0.149688 | 0.226204 | 0.287416 | 0.838329 |
| 6 | 4.500000 | 5.235752 | 0.735752 | 0.180050 | 0.271304 | 0.344308 | 1.001337 |

| N | SR(4) residual $L^2$ | TF | TF+vW/9 | TF+vW/5 | TF+vW | min core $v_P$ | TV($v_P$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.305075 | 26.6329 | 23.6803 | 21.3192 | 1.47874 | $3.6\times10^{-33}$ | 3.1242 |
| 4 | 1.520665 | 24.2065 | 21.5209 | 19.3742 | 1.84580 | $6.8\times10^{-33}$ | 5.0865 |
| 6 | 1.678140 | 21.9004 | 19.4695 | 17.5273 | 2.10965 | $1.6\times10^{-32}$ | 6.7359 |

SR(4) has lower residual and total variation than TF+vW, but larger energy
errors than TF on these densities.

## 5. Reproducibility and files

Run from the repository root:

```bash
python3 round1_sr_mgga/verify_r1_sr_mgga.py
```

- `round1_sr_mgga/verify_r1_sr_mgga.py`: self-contained SymPy verification of TF
  constants, GEA2 coefficients, scaling, 1D and 3D Cartesian Euler–Lagrange
  derivatives, closed $v_P$, tail asymptotics, and the counterexample.
- `round1_sr_mgga/sr_mgga_benchmark_r1.csv`: numeric benchmark table above.

## 6. Scope and caveats

This report does not claim a globally positive $v_P$ functional: that condition
is proven incompatible with exact first-order GGA/GEA2. The recommended SR(4)
member is a smooth, regular, physically nonnegative candidate with exact
analytic limits and a small residual on the harmonic benchmark, but it is less
accurate than TF for integrated energies, retains shell-scale extrema, has not
been tested self-consistently or in 3D atoms, and fails global positivity on the
explicit smooth counterexample above.
