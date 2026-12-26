# m2 Path 2 — screened-$s$ smooth TF–vW bridge

## Outcome

Three operator-compliant, zero-empirical-parameter candidates were evaluated through the required CLI. **None satisfies the Round-6 acceptance criteria**, and none is recommended for Gate 3. All pass Gate 0. The first two improve its Lindhard metrics relative to `tf_vw9`; the ratio candidate retains the exact-GEA2 baseline response. The first is the best Al/vP-gradient case; the second improves He/Be static energies and H2 but is anti-diffusive; the third converges on Be/Ne and has the best train density mean, but He still reaches maxiter and all static/Gate-2 thresholds are not met. No Gate-3 flag was passed and no blind files were inspected.

Reports:
- `m2_screened_exp`: candidate `round6_constructive_3d/candidates/m2_screened_exp.py`; overall `FAIL`, failed gate `gate1`; report `runs/round6/m2_screened_exp_report.json`; structural SHA-256 `ca9532f0f85a2d87fba1eef682bc9a81236578805a2a5fc5d6141dae8f8dbefd`; operator check `OK`; empirical parameters `[]`; both nonnegativity claims `False`.
- `m2_screened_exp_s9`: candidate `round6_constructive_3d/candidates/m2_screened_exp_s9.py`; overall `FAIL`, failed gate `gate1`; report `runs/round6/m2_screened_exp_s9_report.json`; structural SHA-256 `b901f33657183bb0d5db7a40a0731b8097f95aee8f3400c70c41e11feb910634`; operator check `OK`; empirical parameters `[]`; both nonnegativity claims `False`.
- `m2_ratio_convex`: candidate `round6_constructive_3d/candidates/m2_ratio_convex.py`; overall `FAIL`, failed gate `gate1`; report `runs/round6/m2_ratio_convex_report.json`; structural SHA-256 `f596ac6782e7b82d4d3291c72246658c1bc7c1425bce0b1ba31fa7b00755f172`; operator check `OK`; empirical parameters `[]`; both nonnegativity claims `False`.

## Exact functional and analytical constants

Let $C_{\rm TF}=(3/10)(3\pi^2)^{2/3}$, $w=\tau_{\rm vW}=|\nabla\sqrt\rho|^2/2$, $t=\tau_{\rm TF}=C_{\rm TF}\rho^{5/3}$, and $z=w/t$. Define

$$y=S_\ell\sqrt\rho,\qquad S_\ell=(1-\nabla\!\cdot\ell^2\nabla)^{-1},\qquad \bar z=\frac{|\nabla y|^2}{2C_{\rm TF}y^{10/3}},$$

$$\ell^{-2}=120k_F^2+2|\nabla\ln\rho|^2,\qquad k_F^2=(3\pi^2)^{2/3}\rho^{2/3},$$

with $\ell^2=0$ in exact vacuum. The common energy is $T_s=T_{\rm vW}+\int t f$. Candidate `m2_screened_exp` uses $f=e^{-(8/9)\bar z}$; `m2_screened_exp_s9` uses $f=e^{-(8/9)\bar z-9z^2}$. Since $f>0$, $T_P=\int tf\ge0$ and $T_s\ge T_{\rm vW}$. No global $v_P\ge0$ claim is made.

The $8/9$ is the exact GEA2 Pauli-vW coefficient. The $120$ is fixed below by exact GEA4. The tail coefficient $b=2$ is the smallest integer in the exact asymptotic resolvent-stability range $b>1$: for $\rho\sim e^{-2\kappa r}$, the gradient-dominated tail equation gives $(1-1/b)y\sim\sqrt\rho$, hence $y\sim2\sqrt\rho$ at $b=2$ rather than a flattened tail. The second candidate's scale $3$ is the inverse of the exact low-$q$ GEA2 coefficient $1/3$; its $z^2$ factor is $O(\varepsilon^4)$ about UEG and does not alter linear response.

Under $\rho_\lambda(\mathbf r)=\lambda^3\rho(\lambda\mathbf r)$, $k_F^2$ and $|\nabla\ln\rho|^2$ scale as $\lambda^2$, $\ell^2$ as $\lambda^{-2}$, $y$ as $\lambda^{3/2}$, and $z,\bar z$ are invariant. The energy densities scale as $\lambda^5$ and $d^3r$ as $\lambda^{-3}$, proving $T_s[\rho_\lambda]=\lambda^2T_s[\rho]$. In vacuum the Helmholtz operator is the identity, so supports separated by a 21-Bohr zero-density gap decouple exactly.

## Third candidate: Fermi-scale ratio and bounded-slope convex ramp

The third candidate instead uses $A=S_\ell w$, $B=S_\ell t$, $\bar z=A/B$, and $\ell^{-2}=k_F^2+2q$ with $q=|\nabla\ln\rho|^2$. With $c=1+9^{-2}=82/81$,

$$F(z)=\left(1-\frac{8z}{9c}\right)^c=\left(1-\frac{36z}{41}\right)^{82/81}\quad(0\le z<41/36),\qquad F=0\quad(z\ge41/36).$$

It has $F(0)=1$, $F'(0)=-8/9$, and $F'(z)=-(8/9)(1-36z/41)^{1/81}$ in the ramp, hence $-8/9\le F'\le0$ and local GEA2 ellipticity $1+F'\ge1/9$. At the GEA2 zero $z=9/8$, $F=82^{-82/81}\approx0.01165$; it reaches zero at $41/36$. The ramp is convex and $C^1$, but higher derivatives diverge at the cutoff, a smoothness limitation recorded below. No continuous parameter optimization or fitted numerical parameter is used; $c$ is fixed algebraically by the GEA2 denominator.

## Linear response

For constant screening about UEG put $x=\eta^2$ and $H(x)=(1+x/30)^{-1}$. Screening the amplitude before squaring gives

$$\frac{K_s}{K_{\rm TF}}=1+3x-\frac{8}{3}xH(x)^2=1+\frac{x}{3}+\frac{8}{45}x^2+O(x^3).$$

Thus UEG, GEA2, and GEA4 are matched for the first two candidates. Also $K_s/K_{\rm TF}\ge1+x/3>0$. The high-$q$ Pauli limit is not exact: $K_P/K_{\rm TF}=K_s/K_{\rm TF}-3x\to1$, rather than $-3/5$. For the ratio candidate, constant screening gives $\int S_\ell w=\int w$ and therefore the exact-GEA2 kernel $1+x/3$ (the same response as `tf_vw9`), not an improved high-$q$ kernel.

### Gate-0 wavevectors (verbatim machine values)

| candidate | $\eta$ | $K_s^{cand}/K_{\rm TF}$ | $K_s^{exact}/K_{\rm TF}$ | relative error |
|---|---:|---:|---:|---:|
| `m2_screened_exp` | 0.1 | 1.0033507007372333 | 1.0033512219086351 | 5.194306743091691e-07 |
| `m2_screened_exp` | 0.25 | 1.021509989972457 | 1.021555826739129 | 4.486956607970201e-05 |
| `m2_screened_exp` | 0.5 | 1.0940616626415307 | 1.0965157454762713 | 0.002238073502241121 |
| `m2_screened_exp` | 0.75 | 1.2410014779901526 | 1.275870566881881 | 0.027329644398761812 |
| `m2_screened_exp` | 1.0 | 1.4989499092292096 | 2.0 | 0.2505250453853952 |
| `m2_screened_exp` | 1.25 | 1.9147114966061307 | 3.955504763460159 | 0.5159375070676954 |
| `m2_screened_exp` | 1.5 | 2.541564691721395 | 6.071629383062064 | 0.5814031899226983 |
| `m2_screened_exp` | 2.0 | 4.651088982822927 | 11.361003741569327 | 0.5906093256703339 |
| `m2_screened_exp` | 2.5 | 8.245384110860604 | 18.126245322846202 | 0.5451135100511867 |
| `m2_screened_exp` | 3.0 | 13.649264609236157 | 26.383915780669252 | 0.48266721578771166 |
| `m2_screened_exp_s9` | 0.1 | 1.0033507006696067 | 1.0033512219086351 | 5.194980750640048e-07 |
| `m2_screened_exp_s9` | 0.25 | 1.0215099873349143 | 1.021555826739129 | 4.487214796751831e-05 |
| `m2_screened_exp_s9` | 0.5 | 1.0940616204557174 | 1.0965157454762713 | 0.002238111974842571 |
| `m2_screened_exp_s9` | 0.75 | 1.2410012644155983 | 1.275870566881881 | 0.027329811793919183 |
| `m2_screened_exp_s9` | 1.0 | 1.4989492342293627 | 2.0 | 0.25052538288531867 |
| `m2_screened_exp_s9` | 1.25 | 1.9147098486567926 | 3.955504763460159 | 0.5159379236894507 |
| `m2_screened_exp_s9` | 1.5 | 2.5415612745312757 | 6.071629383062064 | 0.5814037527353971 |
| `m2_screened_exp_s9` | 2.0 | 4.651078182824661 | 11.361003741569327 | 0.5906102762904121 |
| `m2_screened_exp_s9` | 2.5 | 8.24535774367529 | 18.126245322846202 | 0.5451149646925006 |
| `m2_screened_exp_s9` | 3.0 | 13.649209934240382 | 26.383915780669252 | 0.48266928807282006 |
| `m2_ratio_convex` | 0.1 | 1.0033333339292256 | 1.0033512219086351 | 1.7828233044339803e-05 |
| `m2_ratio_convex` | 0.25 | 1.0208333348110104 | 1.021555826739129 | 0.0007072466420407869 |
| `m2_ratio_convex` | 0.5 | 1.083333340359535 | 1.0965157454762713 | 0.012022084654160941 |
| `m2_ratio_convex` | 0.75 | 1.1875000137971303 | 1.275870566881881 | 0.06926294514397396 |
| `m2_ratio_convex` | 1.0 | 1.3333333525096622 | 2.0 | 0.33333332374516883 |
| `m2_ratio_convex` | 1.25 | 1.5208333567171106 | 3.955504763460159 | 0.6155147199502471 |
| `m2_ratio_convex` | 1.5 | 1.7500000270698621 | 6.071629383062064 | 0.7117742344498477 |
| `m2_ratio_convex` | 2.0 | 2.3333333681369295 | 11.361003741569327 | 0.7946190828545031 |
| `m2_ratio_convex` | 2.5 | 3.0833333785592636 | 18.126245322846202 | 0.829896742340067 |
| `m2_ratio_convex` | 3.0 | 4.00000006055306 | 26.383915780669252 | 0.8483924791981126 |

## Exact discrete adjoint

Let $G^*$ be the standardized quadrature adjoint of gradient ($-{\rm div}$ in the continuum), $A=120(3\pi^2)^{2/3}\rho^{2/3}$, $q=|\nabla\ln\rho|^2$, $b=2$, and $Q={\tt helmholtz\_grad\_dot}(S_\ell j,y)$. For the first candidate set $\lambda=-(8/9)tf$. Then

$$j=G^*\!\left(\frac{\lambda\nabla y}{C_{\rm TF}y^{10/3}}\right)+\frac{10}{3}\frac{(8/9)tf\bar z}{y},$$

$$v_s=\frac{G^*\nabla\sqrt\rho+S_\ell j}{2\sqrt\rho}+f v_{\rm TF}+v_\ell,$$

$$v_\ell=\frac{(2/3)PA}{\rho}+\frac{G^*(2bP\nabla\ln\rho)}{\rho},\qquad P=\ell^4Q.$$

This is the corrected exact discrete log chain: $\delta q=2G(\ln\rho)G(\delta\rho/\rho)$, so $1/\rho$ stays outside $G^*$ and there is no continuum $-2bq/\rho$ term. The same correction is used in 3D. For the second candidate, the same $j$ uses the new $f$; the local-$z$ chain changes the first two terms to

$$v_s=\frac{G^*[(1-18fz)\nabla\sqrt\rho]+S_\ell j}{2\sqrt\rho}+f(1+18z^2)v_{\rm TF}+v_\ell.$$

For the ratio candidate put $h=tF'(\bar z)/B$, $H=S_\ell h$, $J=S_\ell(h\bar z)$, and $Q_0=Q(J,B)-Q(H,A)$. Then

$$C_w=1+H,\qquad C_t=F-J,\qquad v_s=\frac{G^*(C_w\nabla\sqrt\rho)}{2\sqrt\rho}+C_t v_{\rm TF}+v_\ell,$$

with $P=-\ell^4Q_0$ in the same corrected $v_\ell$ formula. The Ne high-frequency $(-1)^i\rho$ check gives relative residual $1.2987600044447377\times10^{-8}$ at $\varepsilon=10^{-5}$; this is an FD diagnostic near the $C^1$ cutoff, while the required periodic Gate-0 derivative is $6.797921221328348\times10^{-13}$. The raw check is in `.ultramath/smy1gca7u/m2/adjoint_check.json`.

All public interfaces return $v_P=v_s-v_{\rm vW}$ and $v_{\rm TF\_excess}=v_s-v_{\rm TF}$ using the schema potentials. Gate-0 centered FD relative errors are below $3\times10^{-12}$ (exact values below).

## Gate 0 — machine-report values

| candidate | scaling max rel. | size abs. | FD rel. | vP decomposition max rel. (3D/radial) | Lindhard $L^2$ | low-$q$ | crossover | high-$q$ | min $K_s/K_{\rm TF}$ | sampled inf $v_P$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `m2_screened_exp` | 3.3732438613704653e-16 | 0.0 | 2.131526148893147e-12 | 0.0/0.0 | 0.5145363029500714 | 0.0013609657156719137 | 0.5333219485820777 | 0.5140093717640779 | 1.0033507007372333 | -1767211.9519289178 |
| `m2_screened_exp_s9` | 5.060085902126727e-16 | 0.0 | 3.851538786956047e-13 | 0.0/0.0 | 0.5145379743901065 | 0.0013609891299034217 | 0.5333224469353609 | 0.5140111073516305 | 1.0033507006696067 | -1767211.9519126168 |
| `m2_ratio_convex` | 5.059835120273176e-16 | 4.440892098500626e-16 | 6.797921221328348e-13 | 0.0/0.0 | 0.8284008840969771 | 0.007320294736152699 | 0.6498055930459494 | 0.837284880913198 | 1.0033333339292256 | -1767211.9519148017 |

For comparison, `tf_vw9` has Lindhard errors $0.8284008860157325$, $0.00732029811254177$, $0.6498055971973419$, $0.8372848827468984$, and min ratio $1.0033333339067139$.

## Gate 1 — machine-report values

| candidate | atom | converged | iterations | static $T_s$ | static rel. err. | static $T_P$ | static `vP_total_variation` | SCF density $L^2$ | SCF `vP_total_variation` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `m2_screened_exp` | He | False | 1500 | 3.8933648104073724 | 0.4062353762513279 | 1.1247211953954261 | 6211.339372766175 | 0.333253942178375 | 298811.5309022982 |
| `m2_screened_exp` | Be | False | 1500 | 19.52312715914998 | 0.36429729589566656 | 6.1581538642817275 | 152.75902259170505 | 1.0563701213310923 | 99460.68462423669 |
| `m2_screened_exp` | Ne | False | 1500 | 152.9304793155267 | 0.19787097315636182 | 63.4370149189577 | 9609.283680920866 | 4.0373155417653 | 375176.5741706418 |
| `m2_screened_exp_s9` | He | False | 1500 | 2.8425960843790508 | 0.02671066517115621 | 0.07395246936710453 | 7088.465543535282 | 0.1946483544606721 | 1872649.4621852858 |
| `m2_screened_exp_s9` | Be | True | 1490 | 14.010595650031162 | 0.02092438350653362 | 0.6456223551629101 | 9206.684716979682 | 0.7223279552330503 | 1465528.8182445916 |
| `m2_screened_exp_s9` | Ne | False | 1500 | 101.53447690380823 | 0.20470266488376485 | 12.04101250723923 | 60629.22292143006 | 7.978080177122908 | 1510502.9149273455 |
| `m2_ratio_convex` | He | False | 1500 | 3.549969378594647 | 0.28220517929487354 | 0.7813257635827009 | 6446.584674508937 | 0.19103574318556035 | 1872242.2932086752 |
| `m2_ratio_convex` | Be | True | 1478 | 17.85876578130545 | 0.2479899180521398 | 4.493792486437199 | 2804.0719827678863 | 0.7907272258147688 | 584470.5715402473 |
| `m2_ratio_convex` | Ne | True | 1380 | 135.6123659287683 | 0.06222198134860307 | 46.1189015321993 | 25079.451965251097 | 3.6585812255991725 | 419299.94169397035 |

| candidate | train mean normalized density | min $T_P$ over systems | blind converged all | blind mean static rel. | blind mean SCF density rel. $L^2$ | blind baseline |
|---|---:|---:|---:|---:|---:|---:|
| `m2_screened_exp` | 1.1449376853763644 | 1.1247211953954261 | False | 0.15921741357082456 | 0.3132532232114319 | 0.2304095577398117 |
| `m2_screened_exp_s9` | 1.4116071402363701 | 0.07395246936710453 | False | 0.2520763135272942 | 0.6575813444859615 | 0.2304095577398117 |
| `m2_ratio_convex` | 0.8921883483262367 | 0.7813257635827009 | False | 0.03667289044776163 | 0.24008929707698695 | 0.2304095577398117 |

## Gate 2 — machine-report values

| candidate | train system | $T_s$ | rel. err. | $T_P$ | min $v_P$ | `vP_grad_L2` | system status |
|---|---|---:|---:|---:|---:|---:|---|
| `m2_screened_exp` | Al_fcc_4atom | 3.3560586541636663 | 0.05656582094843844 | 2.9928186060048945 | -0.4368835840153942 | 92.91310537735572 | `PASS` |
| `m2_screened_exp` | H2_box | 1.626858452297034 | 0.47781535672941455 | 0.5238352383701506 | -2.587359899025489 | 21.061616782860508 | `FAIL` |
| `m2_screened_exp_s9` | Al_fcc_4atom | 3.2501898524521766 | 0.08632699508820989 | 2.8869498042934048 | -4.148687262527428 | 207.61015892859578 | `PASS` |
| `m2_screened_exp_s9` | H2_box | 1.2955851658273347 | 0.17689135849962914 | 0.19256195190045133 | -7.1362749421311955 | 64.58385221856946 | `FAIL` |
| `m2_ratio_convex` | Al_fcc_4atom | 3.2589561223416754 | 0.08386267622826293 | 2.8957160741829036 | -14.182635246037862 | 2963.7909547080108 | `PASS` |
| `m2_ratio_convex` | H2_box | 1.5229144527291611 | 0.3833940881891865 | 0.41989123880227774 | -18.579709271783827 | 123.62848177324312 | `FAIL` |

| candidate | min $T_P$ over systems | blind aggregate | blind summary relative error | blind vW lower bound |
|---|---:|---|---:|---|
| `m2_screened_exp` | 0.5238352383701506 | `FAIL` | 0.4289230531087081 | True |
| `m2_screened_exp_s9` | 0.19256195190045133 | `FAIL` | 0.20769396948668858 | True |
| `m2_ratio_convex` | 0.41989123880227774 | `FAIL` | 0.32550561968406255 | True |

The train thresholds beaten in isolated cases are Al $0.10503871232400025$ and H2 $0.021598168299027273$; no candidate beats both. The blind baseline is $0.08067698881820337$.

## Be/Ne shell-structure check (train only)

Computed by `.ultramath/smy1gca7u/m2/shell_analysis.py` from the 300-point radial SCF solutions; machine data are in `.ultramath/smy1gca7u/m2/shell_analysis.json`. Peaks are local maxima of $4\pi r^2\rho(r)$ on `[8:-8]` with prominence at least $10^{-6}$ of the interior maximum. No additional shoulder was counted.

- Reference Be: 2 peaks at $(r,4\pi r^2\rho)$ = (0.2695091138021733, 3.922628434495), (2.0431027445635337, 0.8005145666421817).
- Reference Ne: 2 peaks at $(r,4\pi r^2\rho)$ = (0.10344448824745302, 10.827748795677072), (0.6523037219126191, 7.876086225059644).
- `m2_screened_exp` Be: converged=`False`, iterations=1500; 3 peaks, 0 shoulders; positions/Bohr: 0.3700666971094045, 0.3899497980058543, 0.4109011866038087. These multiple small maxima are numerical oscillations, not resolved K/L shells.
- `m2_screened_exp` Ne: converged=`False`, iterations=1500; 47 peaks, 0 shoulders; positions/Bohr: 0.16018464114624642, 0.16879110967435296, 0.17785999020398008, 0.18741612740381522, 0.19748570080747196, 0.20809629653368025, 0.21927698285988995, 0.2310583898563247, 0.24347279329864893, 0.2565542030891288, 0.27033845642852444, 0.2848633159939605, 0.30016857339173897, 0.3162961581685094, 0.33329025267943674, 0.3511974131280554, 0.3700666971094045, 0.3899497980058543, 0.4109011866038087, 0.4329782603192507, 0.4562415004409412, 0.48075463782204697, 0.5065848274741194, 0.533802832541732, 0.5624832181617874, 0.5927045557385763, 0.6245496381942169, 0.6581057067841599, 0.6934646900991337, 0.7307234559082875, 0.7699840765334709, 0.8113541084816542, 0.8549468871015591, 0.9008818370717275, 0.949284799570622, 1.0002883770250628, 1.0540322963814581, 1.1106637918950182, 1.1703380084856387, 1.2332184267654567, 1.2994773109024687, 1.3692961805471546, 1.4428663081149795, 1.5203892427870958, 1.6020773626647828, 1.6881544565902729, 1.7788563372278936. These multiple small maxima are numerical oscillations, not resolved K/L shells.
- `m2_screened_exp_s9` Be: converged=`True`, iterations=1490; 7 peaks, 0 shoulders; positions/Bohr: 0.3511974131280554, 0.3700666971094045, 0.3899497980058543, 3.70120052629649, 3.900060202341833, 4.109604295639334, 5.774794428370507. These multiple small maxima are numerical oscillations, not resolved K/L shells.
- `m2_screened_exp_s9` Ne: converged=`False`, iterations=1500; 7 peaks, 0 shoulders; positions/Bohr: 0.0456175729882334, 0.04806853335148938, 0.050651179955567546, 0.10266607503851786, 0.113994618772224, 0.12657319473983356, 0.14426583083539138. These multiple small maxima are numerical oscillations, not resolved K/L shells.
- `m2_ratio_convex` Be: converged=`True`, iterations=1478; 9 peaks, 0 shoulders; positions/Bohr: 0.19238504428090272, 0.20272158976387628, 0.21361350155882558, 0.22509061862316498, 0.23718438311450352, 0.2499279265280674, 0.26335616046214916, 0.2775058722602429, 6.4120060020126655. These multiple small maxima are numerical oscillations, not resolved K/L shells.
- `m2_ratio_convex` Ne: converged=`True`, iterations=1380; 4 peaks, 0 shoulders; positions/Bohr: 0.18741612740381522, 0.19748570080747196, 0.20809629653368025, 0.21927698285988995. These multiple small maxima are numerical oscillations, not resolved K/L shells.

## Failure analysis

1. Screening $z=\tau_{\rm vW}/\tau_{\rm TF}$ after the quadratic gradient cannot change quadratic UEG response because $\int S_\ell w=\int w$ for constant screening. The implementation therefore screens the amplitude before squaring; this was checked directly against the energy second derivative and the CLI response.
2. Pure exponential suppression leaves too much TF energy in atoms and H2. The $9z^2$ suppressor repairs He/Be static energies and improves H2/blind aggregates, but over-suppresses Ne and increases stiffness.
3. The second candidate has $1-18fz<0$ in part of the domain, so it is anti-diffusive and was rejected as a design, not proposed for rescue by parameter tuning.
4. The third ratio candidate removes that local anti-diffusive factor and converges on Be/Ne, but the Helmholtz ratio remains too small in cusp/one-orbital regions. Bounded-slope GEA2 ramps lie above $1-8z/9$; consequently the ramp cannot supply the missing suppression. He still reaches maxiter, and oscillatory maxima remain in the Be/Ne shell curves.
5. Density-gradient-dependent screening is not sufficiently non-oscillatory in any candidate. Thus the desired smooth $v_P$ property and Gate-1/2 accuracy are not achieved. Gate 3 remains `SKIPPED_DISABLED`; no coordinator ledger slot was requested or used.
