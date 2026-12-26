# Round 8 — solids_v3 constructive campaign report

## 0. Scope, compliance, and bottom line

Round 8 followed `ULTRAMATH_RULES.md` with Verifier **v3.0** under
`--suite solids_v3` (local-pseudopotential periodic solids and vacuum
clusters). Five Stage-1 workers (`m1`–`m5`) and a two-member Stage-2 synthesis
pass (`synth_a`, `synth_b`) ran on `moonshotai/kimi-k3.1-pro` with
`reasoning_effort=max` and full step budget.

Compliance: `verifier/`, `reference_data/`, `reference_data_lpp/`, and
`ULTRAMATH_RULES.md` were strictly read-only; every run reports reference
integrity `OK (40/40 files)` and 40 SHA-256 verified files. Every final module
declares `empirical_parameters=[]`, `claims_vP_nonnegative=False`,
`claims_vTF_excess_nonnegative=False`, uses `verifier.operators` exclusively
(`operator_import_check.status == "OK"`), and returns the Schema-2.0 4-tuple.
No runtime Kohn–Sham/orbital solver or custom DFTpy driver was used; no
`--allow-gate3` flag was passed during Stage 1 or Stage 2; blind outputs are
reported only as aggregate scalars from machine JSON.

**Bottom line.** Twenty-two final candidate modules were evaluated (20 Stage-1
plus `synth_a`, `synth_b`) plus the `tf_vw9` and `lkt` baselines. All 22 pass
Gate 0; 21 pass Gate 1 (`w3_twofluid_port` fails Gate 1); **one candidate,
`synth_a`, strictly passes Gate 0, Gate 1 and Gate 2** and was therefore
evaluated at Gate 3 with coordinator approval. **`synth_a` also PASSES Gate 3**
(7-point DFTpy Birch–Murnaghan EOS on 2 train + 2 blind curves), using slot
1 of the 3-slot Gate-3 ledger (`runs/round8/gate3_budget.json`, 1/3 used).
`synth_b` is an honest nearest miss (Gate 0/1 PASS, Gate 2 FAIL only on train
mean $D_0$: 4.4776% vs 4.3319%).

The closest Stage-1 candidate was `w2_jgm_relgap8`: all eight DFTpy SCF systems
converged monotonically, train $D_0=4.2491\%$ and train $|dE|=763.1$ meV/atom
passed, blind $|dE|=1251.6$ meV/atom passed, and blind $D_0=3.30914\%$ missed
the LKT bar 3.305795% by only 0.003344 percentage points. `synth_a` improves
that near miss to a strict Gate-2 pass (train $D_0=4.3039\%$, train
$|dE|=939.1$ meV/atom, blind $D_0=3.2637\%$, blind $|dE|=1349.2$ meV/atom;
all eight SCFs converged monotone), with a zero-fit exact-Lindhard minimax
constant. Margins on the two $D_0$ bars are small (0.0280 and 0.0421
percentage points); this is a strict machine pass, not a wide-margin
breakthrough.

Machine reports are in `runs/round8/*_report.json`; the 24-row aggregate table
(22 candidates + `tf_vw9` + `lkt`) is `round8_solids_v3/summary_r8.csv` (built
by `build_summary_r8.py`). Full worker notes are in
`round8_solids_v3/worker{1_multipole,2_jgm,3_twofluid,4_screened,5_wsc}/REPORT_W*.md`
and Stage-2 notes in `round8_solids_v3/stage2_synthesis/synth_{a,b}_notes.md`.

## 1. Stage-1 analytical derivations and outcomes

### 1.1 Worker 1 — clean multi-pole Helmholtz Lindhard KEDF

Final candidates: `w1_twopole_tf_half.py`,
`w1_twopole_inversion_tail.py`, `w1_twopole_singlet_tail.py`,
`w1_damped3_tf_half_sqrtvw.py`.

The two-pole bare Pauli energy is $2\Phi_1-\Phi_2$, with
$u_j=R_j\rho$, $R_j=(1-\nabla\cdot\ell_j^2\nabla)^{-1}$,
$\ell_j^{-2}=a_jk_F^2$, $a_j=4/\alpha_j$, and
$$\delta=\sqrt{116/135},\quad \alpha_1=\frac43+\delta,\quad
\alpha_2=\alpha_1+\delta.$$
Its exact linear response is
$$\frac{K_s}{K_{\rm TF}}=3\eta^2+\frac{2}{(1+\alpha_1\eta^2)^2}
-\frac{1}{(1+\alpha_2\eta^2)^2},$$
fixing UEG, GEA2 and GEA4 analytically. The stabilized modules replace
$C_{\rm TF}\rho^{5/3}z$ with $C_{\rm TF}\rho^{5/3}\Phi(z)$, where
$z=2(u_1/\rho)^{5/3}-(u_2/\rho)^{5/3}$ and
$$\Phi(z)=\begin{cases}1/2,&z\le0,\\ 1/2+z^3-z^4/2,&0<z<1,\\ z,&z\ge1.\end{cases}$$
$\Phi$ is $C^2$ at both joins, satisfies $\Phi(z)\ge\max(z,1/2)$ and
preserves the quadratic response. `singlet_tail` multiplies the Pauli energy
by $\chi(S)=(1+S^2)^{-1}$ with $S=|\nabla\ln\rho|^2/(4k_F^2)$
($\chi-1=O(s^4)$). `inversion_tail` caps only positive screening inversions via
$\nu(q_0)=q_0^3/(1+q_0^3)$ with $q_0=1-\rho/(R_0\rho)$ and
$\ell_j^{-2}=a_j(k_F^2+\nu(q_0)|\nabla\ln\rho|^2/9)$. The exact three-pole
module uses $f=\rho^{5/6}$, $U=(C_1R+C_2R^2+C_3R^3)f$, the same $\Phi(U/f)$,
$\ell^{-2}=(4/\alpha)(k_F^2+|\nabla\ln\rho|^2/9)$, positive root
$\alpha=0.4761291249010596$ of
$-\frac35\alpha^3-\frac{24}{5}\alpha^2+\frac85\alpha+\frac{88}{225}=0$, and
$(C_1,C_2,C_3)=(-9.8143701567,\,18.1481630460,\,-7.3337928894)$.

Outcomes: all four pass Gate 0 and Gate 1. `w1_twopole_tf_half` gives
Lindhard 0.05844, Gate-1 static train/blind 5.771%/4.603%, Euler 2.5144, and
low train `vP_grad_L2` 1.30/0.95/5.38/2.83 on Al_fcc/Al_bcc/Si/Al4; all three
periodic train solids converge monotonically in Gate 2 (Al_fcc D0 3.2036%,
dE +244.36 meV/atom; Al_bcc 3.2255%, +290.12; Si 7.0174%, +3312.45) but
Al4_cluster_box times out at 60 s. `w1_twopole_singlet_tail` has the best
frozen static means (1.596%/1.588%) but Euler 71.99/16627 and Al4
`vP_grad_L2` 2076, so it is rejected for SCF stiffness.
`w1_damped3_tf_half_sqrtvw` reaches Lindhard 0.08104 and an excellent Al_bcc
Gate-2 point (D0 1.8714%, dE −8.86 meV/atom) but Al_fcc collapses (49.7%
flag 2) and Al4 times out. Independent radial FD4 is 1.17e-11–7.45e-11.

### 1.2 Worker 2 — parameter-free real-space Jellium-with-Gap (JGM) track

Final candidates: `w2_jgm_relgap8.py`, `w2_jgm_vw8.py`, `w2_jgm_l2curv.py`,
`w2_gapless_base.py`.

The JGM response has $F_{\rm GAP}\sim 3\Delta^2/(16\eta^2)+9/5$ at small
$\eta$ and $3\eta^2-3/5+3\Delta^2/(16\eta^2)+O(\eta^{-4})$ at large $\eta$;
a finite Helmholtz-pole set cannot reproduce the $q^{-2}$ singularity exactly,
so these are honest screened approximations. With $S=s^2$,
$Q=1-\rho/L_g^{-1}\rho$, $\ell_g^{-2}=4k_F^2+|\nabla\ln\rho|^2$,
$D=S^2e^{-Q}+Q^4/(1+e^Q)$ and $\gamma=3\pi^2$:

- `w2_jgm_relgap8` uses $T_s=T_{\rm vW}+\int\tau_{\rm TF}F(S)$ with
  $F(S)=\operatorname{sech}(a\sqrt S)(1+\gamma S^2)^{-1/8}$, where the exact
  relative-Lindhard $L^2$ condition gives
  $B=1.6885144143956479$ and $a=\sqrt{(3-B)/0.9}=1.207147963684261$.
- `w2_jgm_vw8` uses $T_s=T_{\rm vW}+2\Phi_1-\Phi_2$ with a Fermi-floor pole
  and source
  $h=(1+\gamma D_j)^{-1/8}$, $D_j=a_j(k_F^2+|\nabla\ln\rho|^2/(9(1+S)))$,
  preserving the exact gapless response; `w2_gapless_base` is the same with
  $h=1$.
- `w2_jgm_l2curv` uses $F=\operatorname{sech}(a\sqrt S)(1+\gamma D)^{-1/4}$
  with global-$L^2$ constants $B=2.7192133281$, $a=0.5585563454$.

Outcomes: all pass Gate 0/1. `w2_jgm_relgap8` has Lindhard 0.36598, Gate-1
train/blind static 4.688%/4.822%, train/blind Euler 3.826/7.495, and is the
**only Stage-1 candidate with complete Gate-2 aggregate means**: all eight SCFs
converged monotone; train $D_0=4.249103\%$, mean $|dE|=763.118$ meV/atom
(pass); blind $|dE|=1251.592$ meV/atom (pass); blind $D_0=3.309140\%$ vs
3.305795% (miss by 0.003344 pp); Al bcc−fcc phase error 31.55 meV/atom.
`w2_jgm_vw8` gives the best static with a nonlocal two-pole response
(Lindhard 0.05842, static 2.303%/2.545%) but Gate-2 SCF fails;
`w2_jgm_l2curv` has Lindhard 0.08496 and collapses in Gate 2.

### 1.3 Worker 3 — two-fluid / curvature-envelope KEDF

Final candidates: `w3_twofluid_port.py`, `w3_twofluid_s4.py`,
`w3_twofluid_qs4.py`, `w3_twofluid_kinetic.py`.

For fraction $f\rho$ and $(1-f)\rho$, the closed-form two-fluid envelope is
$$f=1-\frac25y^{3/2},\qquad F(y)=\frac{25y-4y^{5/2}}{21},\qquad
F(1)=1,\ F_y(1)=\frac57,\ F_{yy}(1)=-\frac57.$$
With $u=R\rho$, $R=(1-\nabla\cdot\ell^2\nabla)^{-1}$, $q=1-\rho/u$,
$\ell^{-2}=(4/\alpha)k_F^2+2|\nabla\ln\rho|^2$, and $Y(q)=e^{cq+dq^2}$,
exact UEG/GEA2/GEA4/high-$q$ response gives
$$\alpha=\frac{5+2\sqrt6}{3},\quad
c=\frac{56}{15}(5-2\sqrt6),\quad
d=\frac{28}{45}(48-20\sqrt6),$$
and $K_s/K_{\rm TF}=1+3\eta^2+\frac{15c}{7}(R_q-1)+\frac{9d}{7}(R_q-1)^2$,
$R_q=(1+\alpha\eta^2)^{-1}$, strictly positive. The regulators are:
algebraic $h=(1+\gamma S^2)^{-1/4}$, curvature
$D=S^2e^{-q}+q^4/(1+e^q)$ with $h=(1+\gamma D)^{-1/4}$, and kinetic overlap
$z=R\tau_{\rm vW}/\tau_{\rm TF}$,
$y=e^{cq+dq^2-16q^4}/(1+z^2)$ with a rigorous positive vW coefficient floor
0.1808.

Outcomes: all pass Gate 0; `port` fails Gate 1 (train 11.087%), the three
regulated variants pass Gate 1 with best `kinetic` static train/blind
3.908%/3.655%, Lindhard 0.041883, radial FD4 1.17e-11–7.45e-11 (fixing the
Round-7 radial defect). All fail Gate 2 (periodic flag-2/199-iteration
collapse or Al4 timeout; `s4`/`qs4` means D0 18–24%).

### 1.4 Worker 4 — screened $(\bar s,\tilde q)$ + two-pole bulk hybrids

Final candidates: `w4_screened_ratio_mix.py`, `w4_rational_ratio_mix.py`,
`w4_curv4_udenom_mix.py`, `w4_relgap_udenom_mix.py`.

With $G=|\nabla\ln\rho|^2$, $k_F^2=(3\pi^2)^{2/3}\rho^{2/3}$,
$\ell_j^{-2}=a_j(k_F^2+G/9)$, $\delta=\sqrt{116/135}$,
$\alpha_1=4/3+\delta$, $\alpha_2=\alpha_1+\delta$, $a_j=4/\alpha_j$,
$u_j=S_j\rho$, the bulk Pauli density is $e_A=2C_{\rm TF}u_1^{5/3}-C_{\rm TF}u_2^{5/3}$
with exact response
$K_s/K_{\rm TF}=1+\eta^2/3+8\eta^4/45+O(\eta^6)$. The total energy is
$T_s=T_{\rm vW}+\int[(1-\lambda)e_A+\lambda e_B]$; for the full-ratio hybrid
$U=u_1$, $Z=S_1(\tau_{\rm vW})/S_1(\tau_{\rm TF})$, $Q=1-\rho/U$,
$\lambda=X/(1+X)$, $X=(27\pi^2/25)Z^2e^{2Q}$, with $e_B$ using either
$F_{\rm sech}(z)=\operatorname{sech}(4\sqrt z/3)$ or
$F_{\rm rat}(z)=(1+16z/9)^{-1/2}$, $z=\tau_{\rm vW}/\tau_{\rm TF}$
(each has exact GEA2 and a $1/9$ vW floor). The cheaper five-solve hybrids use
$Z=\tau_{\rm vW}/(C_{\rm TF}U^{5/3})$, $Q=1-\rho/U$, and the Nyquist-active
$\frac{27\pi^2}{25}Z^2e^{-Q}+\frac{3\pi^2Q^4}{1+e^Q}$ indicator.

Outcomes: all four pass Gate 0 (Lindhard 0.0584232) and Gate 1.
`w4_screened_ratio_mix` has the best frozen statics (train 1.0292%, blind
2.4944%, Euler 2.4414, low `vP_grad_L2` 6.40/4.83/15.78/7.70) but nine
resolvent solves per evaluation drive every Gate-2 system to the 60 s timeout.
`w4_rational_ratio_mix` gives 1.1810%/3.0686% and also times out. The
curvature-regulated `curv4_udenom_mix` and `relgap_udenom_mix` repair Si SCF
to monotone convergence (35/38 iterations; D0 4.118%/4.023%, dE −183.3/−802.9
meV/atom) but Al_fcc ~12.9%, Al_bcc flag 2, Al4 timeout; Gate 2 FAIL.

### 1.5 Worker 5 — $\rho_0$-free density-weighted real-space WGC/HC analogue

Final candidates: `w5_hc_positive2sq.py`, `w5_hc_purekf2sq.py`,
`w5_hc_purekf2.py`, `w5_hc_floor2sq.py`.

For a cross pair $E_P=C_{\rm TF}\int f_\alpha\mathcal Kf_\beta$ with
$f_\alpha=\rho^\alpha$, $f_\beta=\rho^\beta$, $\alpha+\beta=5/3$,
symmetric $\alpha=\beta=5/6$ gives $B=9\alpha\beta/5=5/4$, $A=-1/4$ in
$K_P/K_{\rm TF}=A+B\widehat{\mathcal K}$. The final positive ordered-pole
squared family uses $f=\rho^{5/6}$,
$\ell_j^{-2}=(4/a_j)(k_F^2\text{ or }k_F^2+|\nabla\ln\rho|^2/9)$,
$E_P=C_{\rm TF}\int f[(\frac15+\frac45\delta)f+\frac{8\mu}{5}R_1^2f-\frac{4\mu}{5}R_2^2f]$,
$\mu=1-\delta$, and
$K_P/K_{\rm TF}=\delta+\mu(2R_1^2-R_2^2)\ge\delta$ for $a_2>a_1$. Exact
GEA2/GEA4 give $\mu(2a_1-a_2)=4/3$, $\mu(2a_1^2-a_2^2)=8/135$; the positive
branch is $a_1=M+\frac12\sqrt{2(M^2-Q)}$, $a_2=M+\sqrt{2(M^2-Q)}$ with
$M=4/(3\mu)$, $Q=8/(135\mu)$. The unsquared kernel uses
$E_P=C_{\rm TF}\int f[\frac15f+\frac85R_1f-\frac45R_2f]$ with
$a_1=8/3+2\sqrt{13/15}$, $a_2=8/3+4\sqrt{13/15}$.

Outcomes: all four pass Gate 0/1 (Lindhard 0.05842–0.06526). A train-only
Al_fcc mode scan found the signed three-pole family has negative Nyquist
response $K_s/K_{\rm TF}=-3.27698$; the positive squared kernel lifts it to
+0.004091, and the $1/9$-floor kernel to +0.225118. `w5_hc_purekf2sq` has
best static train/blind 4.328%/3.349%, train Euler 3.116, blind Euler 810.88,
but Gate 2 converges only Al_bcc (D0 2.789%, dE +243.78 meV/atom); Al_fcc/Si/
Al4 fail or time out. All four Gate 2 FAIL; Gate 3 not eligible.

### 1.6 Gate-2 diagnosis shared across Stage 1

The dominant blockers are not Gate-0 response accuracy (many candidates reach
Lindhard 0.04–0.06) but (i) radial/3D SCF stability of nonlocal kernels on
metallic and cluster grids, (ii) vacuum-cluster cost/timeout (Al4 cluster box
is 48³ and stiff), and (iii) Nyquist modes invisible in the ten-point Gate-0
Lindhard scan. The clearest stable mechanism is the semilocal
`w2_jgm_relgap8` envelope (all eight SCFs monotone), and the best frozen
statics are the full-ratio screened hybrids (`w4`) whose nine solves are too
expensive; `synth_a` combines the stable envelope with an exact-minimax
low-S response.

## 2. Stage-2 targeted syntheses

Stage-2 files: `round8_solids_v3/candidates/synth_a.py`, `synth_b.py`; notes
in `round8_solids_v3/stage2_synthesis/synth_{a,b}_notes.md`. Withdrawn
prototypes are outside `candidates/` and listed in the notes.

### 2.1 `synth_a.py` — minimax-Lindhard bridge (strict Gate 0–3 PASS)

With $S=s^2=|\nabla\ln\rho|^2/(4k_F^2)=|\nabla\sqrt\rho|^2/(C_F\rho^{5/3})$,
$\gamma=3\pi^2$, $C_F=(3\pi^2)^{2/3}$, $C_{\rm TF}=3C_F/10$,
$$T_s=T_{\rm vW}+\int\tau_{\rm TF}F(S)\,d^3r,\quad
w(S)=\frac1{1+\gamma S^2},\quad
F(S)=\left[wH_*(S)+(1-w)H_r(S)\right](1+\gamma S^2)^{-1/8},$$
$$H_*(S)=\operatorname{sech}(a_*\sqrt S),\quad
H_r(S)=\operatorname{sech}(a_r\sqrt S),\quad
a_*=0.6338668120995088,\quad a_r=1.207147963684261.$$
The low-S coefficient is fixed by exact Lindhard minimax absolute error:
with $K(\eta)=1/F_{\rm Lind}(\eta)$, $K(1)=2$ and
$K(3)=[1/2-(2/3)\ln2]^{-1}$, balancing $e(1)=1+B-K(1)$ and
$e(3)=1+9B-K(3)$ gives
$$B_*=\frac{K(3)}{10}=\frac{1}{10(\frac12-\frac23\ln2)}
=2.6383915780669254,\qquad
a_*=\sqrt{\frac{3-B_*}{0.9}}.$$
Since $w-1=O(S^2)$ and $(1+\gamma S^2)^{-1/8}-1=O(S^2)$, the bridge is
$H_*+O(S^2)$ about a UEG and the low-S quadratic response is exact. As
$S\to\infty$, $w\to0$ and it recovers the stable `w2_jgm_relgap8` envelope.
The sampled effective coefficient $C_\psi=\frac12+\frac3{10}F_S$ has minimum
0.1556146>0. The actual discrete $\frac12|\nabla\sqrt\rho|^2$ vW energy and its
exact adjoint are used; `vP` is implemented with `radial_grad_adjoint` /
`grid3d_div`.

Machine result: **Gate 0 PASS, Gate 1 PASS, Gate 2 PASS, Gate 3 PASS.**
- Gate 0: scaling 5.053e-16, size error 0, FD4 2.8248e-13, Lindhard rel
  $L^2=0.0894295783$ (low 0.32243, crossover 0.33276, high 0.05205),
  min $K_s/K_{\rm TF}=1.02638$; independent radial/periodic FD4
  6.58e-12 / 1.94e-11 in the notes. Adversarial infima are logged while
  `claims_vP_nonnegative=False`.
- Gate 1: train mean static 5.5486%, blind 5.5475%, train/blind Euler
  4.1735/7.8167, min $T_P=0.20552$ Ha. Train per system (static % / Euler /
  `vP_grad_L2`): Al_fcc 0.6958/2.5372/18.427; Al_bcc 0.9025/1.7518/13.341;
  Si 7.9803/7.7760/25.501; Al4 12.6157/4.6289/23.261. It beats tf_vw9 and
  the aggregate LKT static means; its Euler is better than tf_vw9 but worse
  than LKT.
- Gate 2: all 4 train + 4 blind SCFs converged and monotone. Train per system
  (D0% / signed dE in meV/atom / iterations): Al_fcc 2.3517 / +3.316 / 33;
  Al_bcc 2.2283 / +34.474 / 44; Si 6.3062 / +1937.431 / 33; Al4 6.3295 /
  +1781.029 / 69. Train mean D0 4.30390% (<4.33192), mean $|dE|$ 939.062
  meV/atom (<1259.07). Blind aggregate: mean D0 3.26373% (<3.30580), mean
  $|dE|$ 1349.167 meV/atom (<1764.35); all converged monotone. Both
  `tf_vw9` and `lkt` baseline comparisons `beats_all` are true.
- Al bcc−fcc phase ordering remains wrong: +12.8505 meV/atom vs reference
  −18.3072, absolute error 31.1577 meV/atom. Disclosed; not hidden by the pass.
- Gate 3 (slot 1, `--allow-gate3`): PASS; EOS metrics in §6.

### 2.2 `synth_b.py` — minimax bulk / rational single-orbital tail (nearest miss)

`synth_b` uses the same $H_*(S)$ and $B_*=K(3)/10$, with
$z=\tau_{\rm vW}/\tau_{\rm TF}=5S/3$, $w=1/(1+z^2)$,
$R(S)=(1+\frac{80}{27}S)^{-1/2}=(1+\frac{16}{9}z)^{-1/2}$, and
$F(S)=(1+\gamma S^2)^{-1/8}[wH_*(S)+(1-w)R(S)]$. $R_z(0)=-8/9$ gives the
exact GEA2 vW coefficient $1/9$; the tail crossover is centered at the exact
single-orbital condition $z=1$. Its sampled $C_\psi$ minimum is 0.21843>0.

Machine result: Gate 0 PASS (Lindhard 0.0894296, FD4 1.6455e-13, scaling
6.738e-16, size 0); Gate 1 PASS (train/blind static 6.4217%/6.1573%, Euler
3.8547/7.4634, min $T_P$ 0.20574); Gate 2 FAIL only on train mean $D_0$:
- all 4 train + 4 blind SCFs converged and monotone;
- train per system (D0% / signed dE / iterations): Al_fcc 2.6489 / +62.653 /
  28; Al_bcc 2.6435 / +100.788 / 31; Si 6.3843 / +2660.954 / 29; Al4
  6.2336 / +2042.233 / 69; train mean D0 4.47758% > 4.33192% (miss 0.14566
  pp), mean $|dE|$ 1216.657 passes;
- blind aggregate mean D0 3.25752% passes, mean $|dE|$ 1634.405 passes;
- Al bcc−fcc is +19.827 vs −18.307 meV/atom (abs error 38.134 meV/atom).
Gate 3 NOT_RUN. `machine_summary` and `rational_z1_adjoint_checks.json`
verify the same numbers and structural SHA `ac6a3c1d...`.

## 3. Exact UEG Lindhard linear-response table ($\eta\in[0.1,3.0]$)

Values are $K_s(\eta)/K_{\rm TF}$ from machine Gate-0 reports; the exact row
is computed by the verifier. All candidates sample the same ten $\eta$ points.

| $\eta$ | 0.10 | 0.25 | 0.50 | 0.75 | 1.00 | 1.25 | 1.50 | 2.00 | 2.50 | 3.00 | `rel_L2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Exact Lindhard** | 1.0034 | 1.0216 | 1.0965 | 1.2759 | 2.0000 | 3.9555 | 6.0716 | 11.3610 | 18.1262 | 26.3839 | 0 |
| `tf_vw9` | 1.0033 | 1.0208 | 1.0833 | 1.1875 | 1.3333 | 1.5208 | 1.7500 | 2.3333 | 3.0833 | 4.0000 | 0.8284 |
| `lkt` | 1.0148 | 1.0924 | 1.3698 | 1.8319 | 2.4790 | 3.3109 | 4.3278 | 6.9160 | 10.2438 | 14.3110 | 0.4367 |
| `synth_a` | 1.0264 | 1.1649 | 1.6596 | 2.4841 | 3.6384 | 5.1225 | 6.9364 | 11.5536 | 17.4899 | 24.7455 | 0.0894 |
| `synth_b` | 1.0264 | 1.1649 | 1.6596 | 2.4841 | 3.6384 | 5.1225 | 6.9364 | 11.5536 | 17.4899 | 24.7455 | 0.0894 |
| `w3_twofluid_kinetic` | 1.0187 | 1.0973 | 1.3513 | 1.9486 | 3.0094 | 4.5289 | 6.4797 | 11.6004 | 18.2831 | 26.4944 | 0.0419 |
| `w1_twopole_tf_half` | 1.0040 | 1.0310 | 1.2640 | 1.9532 | 3.1353 | 4.7596 | 6.7908 | 12.0155 | 18.7571 | 27.0038 | 0.0584 |
| `w2_jgm_relgap8` | 1.0169 | 1.1055 | 1.4221 | 1.9498 | 2.6885 | 3.6383 | 4.7992 | 7.7541 | 11.5532 | 16.1966 | 0.3660 |
| `w4_screened_ratio_mix` | 1.0040 | 1.0310 | 1.2640 | 1.9531 | 3.1352 | 4.7594 | 6.7905 | 12.0152 | 18.7567 | 27.0034 | 0.0584 |
| `w5_hc_purekf2sq` | 1.0040 | 1.0310 | 1.2640 | 1.9531 | 3.1352 | 4.7594 | 6.7905 | 12.0152 | 18.7567 | 27.0034 | 0.0584 |

## 4. Gate 0–2 comparison (machine reports)

All 24 rows are derived from machine reports; `summary_r8.csv` contains the
complete per-system fields and report/hash linkage. `G2` entries marked `—`
mean Gate 2 did not produce aggregate means (a system timed out or collapsed);
no missing value is inferred.

| Candidate | Lindhard L2 | G1 | G1 train/blind static (%) | G1 Euler | G2 train D0% / dE | G2 blind D0% / dE | G2 | Overall |
|---|---:|---|---:|---:|---|---|---|---|
| `synth_a` | 0.0894 | PASS | 5.549 / 5.547 | 4.17 | 4.304 / 939.1 | 3.264 / 1349.2 | PASS | **PASS** |
| `synth_b` | 0.0894 | PASS | 6.422 / 6.157 | 3.85 | 4.478 / 1216.7 | 3.258 / 1634.4 | FAIL | FAIL |
| `w1_damped3_tf_half_sqrtvw` | 0.0810 | PASS | 3.894 / 4.723 | 2.28 | — | — | FAIL | FAIL |
| `w1_twopole_inversion_tail` | 0.0584 | PASS | 5.936 / 4.914 | 6.00 | — | — | FAIL | FAIL |
| `w1_twopole_singlet_tail` | 0.0584 | PASS | 1.596 / 1.588 | 71.99 | — | — | FAIL | FAIL |
| `w1_twopole_tf_half` | 0.0584 | PASS | 5.771 / 4.603 | 2.51 | — | — | FAIL | FAIL |
| `w2_gapless_base` | 0.0584 | PASS | 4.977 / 3.909 | 2.29 | — | — | FAIL | FAIL |
| `w2_jgm_l2curv` | 0.0850 | PASS | 4.433 / 4.711 | 4.49 | — | — | FAIL | FAIL |
| `w2_jgm_relgap8` | 0.3660 | PASS | 4.688 / 4.822 | 3.83 | 4.249 / 763.1 | 3.309 / 1251.6 | FAIL | FAIL |
| `w2_jgm_vw8` | 0.0584 | PASS | 2.303 / 2.545 | 5.55 | — | — | FAIL | FAIL |
| `w3_twofluid_kinetic` | 0.0419 | PASS | 3.908 / 3.655 | 4.32 | — | — | FAIL | FAIL |
| `w3_twofluid_port` | 0.0419 | FAIL | 11.087 / 9.803 | 3.90 | — | — | FAIL | FAIL |
| `w3_twofluid_qs4` | 0.0419 | PASS | 4.213 / 4.349 | 7.67 | 23.037 / 5437.6 | 23.051 / 5273.4 | FAIL | FAIL |
| `w3_twofluid_s4` | 0.0419 | PASS | 4.445 / 4.707 | 7.33 | 24.015 / 6134.6 | 18.301 / 3557.0 | FAIL | FAIL |
| `w4_curv4_udenom_mix` | 0.0584 | PASS | 2.272 / 4.676 | 4.43 | — | — | FAIL | FAIL |
| `w4_rational_ratio_mix` | 0.0584 | PASS | 1.181 / 3.069 | 2.31 | — | — | FAIL | FAIL |
| `w4_relgap_udenom_mix` | 0.0584 | PASS | 1.486 / 3.974 | 5.43 | — | — | FAIL | FAIL |
| `w4_screened_ratio_mix` | 0.0584 | PASS | 1.029 / 2.494 | 2.44 | — | — | FAIL | FAIL |
| `w5_hc_floor2sq` | 0.0653 | PASS | 4.880 / 3.796 | 3.23 | — | — | FAIL | FAIL |
| `w5_hc_positive2sq` | 0.0584 | PASS | 6.003 / 5.426 | 4.02 | — | — | FAIL | FAIL |
| `w5_hc_purekf2` | 0.0637 | PASS | 5.243 / 4.140 | 3.27 | — | — | FAIL | FAIL |
| `w5_hc_purekf2sq` | 0.0584 | PASS | 4.328 / 3.349 | 3.12 | — | — | FAIL | FAIL |
| `tf_vw9` (baseline) | 0.8284 | PASS | 6.467 / 6.532 | 6.56 | 9.985 / 3242.9 | 10.193 / 3912.6 | PASS | PASS |
| `lkt` (baseline) | 0.4367 | PASS | 6.432 / 6.615 | 3.16 | 4.332 / 1259.1 | 3.306 / 1764.3 | PASS | PASS |

Stage-1/Stage-2 Gate-2 details of the closest misses:
- `w2_jgm_relgap8`: all eight SCFs converged monotone; train D0 4.2491%,
  dE 763.1; blind dE 1251.6; blind D0 3.30914% misses by 0.00334 pp.
- `synth_b`: all eight SCFs converged monotone; blind D0 3.2575% and blind
  dE 1634.4 pass; only train D0 4.4776% fails (by 0.1457 pp); train dE 1216.7
  passes.
- `w4_screened_ratio_mix` and `w4_rational_ratio_mix` have the best frozen
  static means (1.03/%2.49 and 1.18/%3.07) but all Gate-2 systems time out
  (nine Helmholtz solves per evaluation).
- `w1_twopole_tf_half` converges all periodic train solids but Al4 times out.

**WT bulk ceiling reference (not a valid KEDF).** `wt_bulk_ceiling` fails Gate
0 on 21-Bohr size consistency because it depends on $\rho_0=N/V$; its bulk-only
reference values are in `reference_data_lpp/wt_bulk_ceiling_ref.json`. For
equilibrium bulk train systems (Al_fcc, Al_bcc, Si_diamond), WT gives mean
$D_0=2.0433\%$, mean $|dE|=294.13$ meV/atom, and Al bcc−fcc error 28.34
meV/atom. `synth_a` is worse than that bulk ceiling (train $D_0=4.3039\%$,
$|dE|=939.06$ meV/atom, phase error 31.16) but is $\rho_0$-free and passes all
eight train/blind systems including both vacuum clusters.

## 5. Physical $v_P$ smoothness and SCF diagnostics

The table gives Gate-1 train mean Euler $L^2$, train per-system
`vP_grad_L2` on Al_fcc/Al_bcc/Si/Al4, and Gate-2 train iteration ranges for
the key candidates. The complete fields are in `summary_r8.csv`.

| Candidate | Train Euler | vP_grad L2 (Al_fcc/Al_bcc/Si/Al4) | min $T_P$ (Ha) | Gate-2 train notes |
|---|---:|---|---:|---|
| `synth_a` | 4.17 | 18.43 / 13.34 / 25.50 / 23.26 | 0.20552 | all four converge 33/44/33/69 it; all blind converge |
| `synth_b` | 3.85 | 15.30 / 11.33 / 22.76 / 18.82 | 0.20574 | all four converge 28/31/29/69 it; all blind converge |
| `w2_jgm_relgap8` | 3.83 | 14.01 / 9.86 / 23.69 / 15.63 | 0.20488 | all four converge 27/34/28/67 it; all blind converge |
| `w1_twopole_tf_half` | 2.51 | 1.30 / 0.95 / 5.38 / 2.83 | 0.20712 | fcc/bcc/Si converge 46/33/34 it; Al4 timeout |
| `w4_screened_ratio_mix` | 2.44 | 6.40 / 4.83 / 15.78 / 7.70 | 0.20661 | all Gate-2 train/blind timeout (9 solves) |
| `w3_twofluid_kinetic` | 4.32 | 6.90 / 5.32 / 29.97 / 30.81 | 0.20679 | periodic train fail flag 2 at 199 it; Al4 timeout |
| `w5_hc_purekf2sq` | 3.12 | 7.33 / 2.14 / 6.53 / 38.96 | 0.20710 | only Al_bcc converges (43 it); others timeout/fail |
| `tf_vw9` | 6.56 | 24.4 / 17.2 / 30.3 / 24.4 | — | all 8 converge (baseline) |
| `lkt` | 3.16 | 5.62 / 3.94 / 13.58 / 6.75 | — | all 8 converge (baseline) |

`synth_a` is smoother than `tf_vw9` on all four train grids and on Al_fcc/Al_bcc
than `lkt`, but has larger `vP_grad_L2` than `lkt` on Si and Al4. Its Gate-2
train iterations (33/44/33/69) are below the 200 cap and all energies are
monotone. The adversarial Gate-0 scan logs negative sampled `v_P` values
(e.g. inf v_P −9.62 for `synth_a`); `claims_vP_nonnegative=False` is retained
and only the scalar energy lower bound $T_s\ge T_{\rm vW}$ is physical.

## 6. Gate-3 DFTpy Birch–Murnaghan EOS

Only `synth_a` was Gate-3 eligible; coordinator ran
`--suite solids_v3 --allow-gate3` through the CLI. It passed Gate 3 in
23.6 s total CLI wall time (Gate-3 train EOS wall time 2.260 s for Al_fcc and
2.109 s for Si_diamond; all 7 points per EOS converged, BM fits valid; blind
aggregate all_converged/all_fits_valid true). Ledger:
`runs/round8/gate3_budget.json` slot 1 used, 1/3, 2 slots free.

### 6.1 Train EOS systems (reference values from frozen KS-DFT data)

| System / model | V0 (bohr³/cell) | V0 err % | B0 (GPa) | B0 err % | E0 ref (Ha/atom) | E0 abs err (meV/atom) |
|---|---:|---:|---:|---:|---:|---:|
| **Al_fcc exact** | 656.3498 | 0 | 38.5406 | 0 | −1.995667 | 0 |
| `synth_a` | 611.7611 | 6.793 | 36.1947 | 6.087 | — | 9.910 |
| `tf_vw9` | 789.1115 | 20.227 | 19.2102 | 50.156 | — | 2247.09 |
| `lkt` | 622.2079 | 5.202 | 61.3407 | 59.159 | — | 137.21 |
| WT bulk ceiling | 671.7249 | 2.343 | 28.1908 | 26.854 | — | 72.41 |
| **Si_diamond exact** | 1059.5361 | 0 | 85.2139 | 0 | −4.059644 | 0 |
| `synth_a` | 1216.4798 | 14.812 | 91.4091 | 7.270 | — | 1822.14 |
| `tf_vw9` | 1562.3677 | 47.458 | 27.0433 | 68.264 | — | 5971.03 |
| `lkt` | 1079.6705 | 1.900 | 92.1186 | 8.103 | — | 2533.22 |
| WT bulk ceiling | 2238.6844 | 111.289 | 0.7188 | 99.156 | — | 471.45 |

Train means over the two systems: `synth_a` V0 10.803%, B0 6.679%, E0
916.03 meV/atom; `tf_vw9` 33.842%, 59.210%, 4109.06; `lkt` 3.551%, 33.631%,
1335.22; WT ceiling 56.816%, 63.005%, 271.93. Thus `synth_a` beats both
baselines on B0 and E0, but its train V0 error (10.8%) is worse than LKT's
3.55% (though much better than tf_vw9's 33.84% and WT's 56.82%). WT's low E0
error comes with huge V0/B0 errors and WT is not a valid KEDF. All E0 entries
are absolute errors against the exact reference per-atom energies shown.

### 6.2 Blind EOS aggregate and equilibrium comparison

Blind EOS aggregate (aggregate-only scalars from machine report): `synth_a`
mean V0 error 1.8389%, mean B0 error 22.3129%, mean E0 error 98.547
meV/atom; `tf_vw9` 7.7210% / 35.8023% / 547.828; `lkt` 0.4575% / 12.4335% /
109.534; WT bulk ceiling 0.6023% / 1.2947% / 61.635 (bulk-only reference,
not size-consistent). `synth_a` therefore passes Gate 3 and improves E0 over
LKT/tf, but is worse than LKT on blind V0/B0 and does not rival the WT bulk
ceiling on blind EOS.

Equilibrium Gate-2 comparison (full 8 systems for `synth_a`, 3 bulk solids for
WT): LKT train/blind D0 4.3319/3.3058%, dE 1259.07/1764.35 meV/atom; `synth_a`
4.3039/3.2637%, dE 939.06/1349.17; WT bulk train D0 2.0433%, dE 294.13.
Vacuum-cluster convergence: `synth_a` and `synth_b` both converge all 4 train
+ 4 blind systems; `w2_jgm_relgap8` also converged all 8; all other Stage-1
candidates fail or time out on at least one train/blind system. Al
bcc−fcc difference: `synth_a` +12.85 vs ref −18.307 meV/atom (abs error
31.16); `tf_vw9` +5.84 (24.15); `lkt` +19.39 (37.70); WT +10.03 (28.34).
No model reproduces the correct negative phase ordering.

### 6.3 Aggregate benchmark summary (Gate 2 equilibrium, Gate 3 EOS, vacuum, wall time)

Vertical bars in the prose denote absolute errors; all Gate-2 means are from the full 4 train
and 4 blind systems except the WT bulk-only reference (3 periodic solids, no
vacuum clusters; it also fails Gate 0 size consistency and is not a valid
KEDF). Phase error is $|(E_{\rm bcc}-E_{\rm fcc})-(-18.3072)|$ in meV/atom.
Wall time is the reported CLI evaluation wall time (for `synth_a`, Gate-3
train EOS wall time was 2.260 s/2.109 s for Al_fcc/Si_diamond).

| Model | G2 train/blind D0 (%) | G2 train/blind abs dE (meV/atom) | Al phase abs err (meV/atom) | Vacuum clusters converged | G3 train V0/B0/E0 err | G3 blind V0/B0/E0 err | Wall time |
|---|---:|---:|---:|---|---:|---:|---:|
| KS-DFT exact | 0 / 0 | 0 / 0 | 0 (ref −18.3072) | reference | 0 | 0 | — |
| `synth_a` | 4.3039 / 3.2637 | 939.06 / 1349.17 | 31.16 | YES (all 8 systems) | 10.803% / 6.679% / 916.03 | 1.839% / 22.313% / 98.55 | 23.2 s total; G3 train 2.26/2.11 s |
| `synth_b` | 4.4776 / 3.2575 | 1216.66 / 1634.40 | 38.13 | YES (all 8 systems) | not run (Gate 2 FAIL) | not run | 13.9 s (Gates 0–2) |
| `w2_jgm_relgap8` | 4.2491 / 3.3091 | 763.12 / 1251.59 | 31.55 | YES (all 8 systems) | not run (Gate 2 FAIL) | not run | — |
| `tf_vw9` | 9.9848 / 10.1926 | 3242.94 / 3912.59 | 24.15 | YES (all 8 systems) | 33.842% / 59.210% / 4109.06 | 7.721% / 35.802% / 547.83 | 14.2 s total |
| `lkt` | 4.3319 / 3.3058 | 1259.07 / 1764.35 | 37.70 | YES (all 8 systems) | 3.551% / 33.631% / 1335.22 | 0.458% / 12.434% / 109.53 | 21.1 s total |
| WT bulk ceiling | 2.0433 / 0.5377 | 294.13 / 47.40 | 28.34 | n/a (bulk only; fails Gate 0) | 56.816% / 63.005% / 271.93 | 0.602% / 1.295% / 61.63 | n/a (reference) |

## 7. Honest synthesis and limitations

1. **What succeeded.** Round 8 produced the first strict all-four-gate pass for
   a zero-fit, $\rho_0$-free, size-consistent solids_v3 KEDF: `synth_a`.
   Its Gate-0 Lindhard response is 0.0894 (vs 0.8284 tf_vw9, 0.4367 LKT), all
   eight equilibrium SCFs converge monotonically, and both train and blind
   aggregate Gate-2 D0/dE bars beat both tf_vw9 and LKT. It is a semilocal
   functional (`T_vW + ∫τ_TF F(S)`), with no Helmholtz solves and only exact
   `verifier.operators` derivatives.
2. **What is weak.** `synth_a` has small Gate-2 margins (train D0 4.304 vs
   4.332%; blind D0 3.264 vs 3.306%), wrong Al bcc−fcc phase sign, train
   Euler 4.17 (worse than LKT 3.16), and a single-orbital/static improvement
   that does not rival the WT bulk-only equilibrium or EOS ceiling. Its Gate-3
   train V0 error is 10.8% (worse than LKT 3.55%) and blind B0/V0 are worse
   than LKT; it improves B0 and E0 on train and E0 on blind. No physical K/L
   shell claim was made in this solids_v3 campaign (no radial shell analysis
   was required or computed).
3. **Mechanism conclusions.** The exact minimax-Lindhard low-S response
   (`B_*=K_Lind(3)/10`) and the quartic bridge to the stable
   `w2_jgm_relgap8` high-S envelope were decisive; the minimax choice is a
   closed-form exact-Lindhard construction, not a Gate-1/2 parameter fit.
   Nonlocal Helmholtz multi-pole and density-weighted kernels achieved much
   better Gate-0 Lindhard (0.042–0.065) and excellent frozen statics, but
   their SCF potentials remained too stiff or too expensive on clusters; signed
   kernels also suffer Nyquist instabilities (w5's −3.277) invisible to Gate 0.
4. **Gate-3 budget/disposition.** `synth_a` used slot 1/3; two slots remain
   unused. `synth_b` and all Stage-1 candidates are not Gate-3 eligible.
   Further work should target larger Gate-2 margins, correct Al phase
   ordering, and cheaper/cluster-robust nonlocal response; no claim is made
   that this is yet a publishable WT-rivaling frontier functional.

## 8. Reproducibility

Every evaluation used the single supported CLI:

```bash
python3 verifier/evaluate_candidate.py round8_solids_v3/candidates/<name>.py --round round8 --suite solids_v3
```

`synth_a` Gate 3 used the same command with `--allow-gate3`. Reports are
`runs/round8/<name>_report.json`; the complete 24-row aggregate table is
`round8_solids_v3/summary_r8.csv`, built by
`round8_solids_v3/build_summary_r8.py`. Stage-2 notes and withdrawn prototypes
are in `round8_solids_v3/stage2_synthesis/`; Stage-1 worker notes are in the
five `worker*` directories. `verifier/`, `reference_data/`, and
`reference_data_lpp/` were not modified; all candidate reports show reference
integrity 40/40 and operator compliance, and every final module declares
`empirical_parameters=[]`.
