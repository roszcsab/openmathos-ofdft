# Worker 1 — clean multi-pole self-adjoint Helmholtz Lindhard KEDF

## 0. Outcome and compliance

**No Worker 1 candidate passes Gate 2, and Gate 3 was not run.** Four structurally distinct, zero-fit final candidates are retained. All four have `empirical_parameters=[]`, `operator_import_check.status == "OK"`, Gate 0 PASS, and Gate 1 PASS. None duplicates the tf_vw9, LKT, or WT structural SHA. Every number below is from the cited Verifier v3.0 `--suite solids_v3` machine report. Blind information is restricted to the aggregate objects in those reports.

The primary nearest miss is `w1_twopole_tf_half`: it converges all three periodic train solids monotonically and has train mean Euler residual 2.5144, but Al4 times out in Gate 2. `w1_twopole_singlet_tail` has the best frozen static means, but is too stiff for SCF. `w1_damped3_tf_half_sqrtvw` retains the exact three-pole crossover and gives an excellent bcc result, but fcc and Al4 fail. `w1_twopole_inversion_tail` tests the targeted inversion-only vacuum cap and also converges all periodic solids, but Al4 still times out.

Commands used for every final candidate (without `--allow-gate3`):

```bash
python3 verifier/evaluate_candidate.py round8_solids_v3/candidates/<stem>.py --round round8 --suite solids_v3
```

No verifier, control, reference, baseline, manifest, or prior-round file was modified. No KS solver or custom DFTpy driver was used. The non-final train-only diagnostic copy is `round8_solids_v3/worker1_multipole/w1_debug_trace.py`; its machine report is `runs/round8/w1_debug_trace_report.json`.

## 1. Analytical construction and exact constants

Let


$$

C_F=(3\pi^2)^{2/3},\qquad C_{\rm TF}=\frac{3}{10}C_F,\qquad k_F^2=C_F\rho^{2/3}.

$$


All retained modules use the same discrete sqrt-density vW energy as the verifier,


$$

T_{\rm vW}=\int \frac12|\nabla\sqrt\rho|^2\,d^3r,

$$


with its matching discrete adjoint. This matters: the inherited log-energy expression is continuum-equivalent but not discrete-equivalent, and caused negative reported $T_P$ on steep SCF trial states before correction.

### 1.1 Positive two-pole response

For $R_j=(1-\nabla\!\cdot\ell_j^2\nabla)^{-1}$, $u_j=R_j\rho$, and $\ell_j^{-2}=a_jk_F^2$, the bare Pauli energy is $2\Phi_1-\Phi_2$, $\Phi_j=C_{\rm TF}\int u_j^{5/3}$. The constants are


$$

\delta=\sqrt{\frac{116}{135}},\qquad
\alpha_1=\frac43+\delta,\qquad \alpha_2=\alpha_1+\delta,
\qquad a_j=\frac4{\alpha_j}.

$$


Thus


$$

\frac{K_s(\eta)}{K_{\rm TF}}=3\eta^2+
\frac{2}{(1+\alpha_1\eta^2)^2}-\frac1{(1+\alpha_2\eta^2)^2},

$$


which matches exact UEG, GEA2, and GEA4. These are inherited analytical constants, not fitted values.

### 1.2 Monotone singlet/TF lower envelope

The stabilized two-pole modules write the bare density as $C_{\rm TF}\rho^{5/3}z$,


$$

z=2(u_1/\rho)^{5/3}-(u_2/\rho)^{5/3},

$$


and replace it by $C_{\rm TF}\rho^{5/3}\Phi(z)$, where


$$

\Phi(z)=\begin{cases}
1/2,&z\le0,\\
1/2+z^3-z^4/2,&0<z<1,\\
z,&z\ge1.
\end{cases}

$$


The closed-shell singlet factor $1/2$ is the only new constant. In the interior,


$$

\Phi(z)-z=\frac12(1-z)^3(1+z)\ge0,\qquad
\Phi'(z)=z^2(3-2z)\ge0.

$$


The value, first derivative, and second derivative match at both joins. Consequently UEG energy and the full quadratic Lindhard response are unchanged, while $\Phi\ge\max(z,1/2)$. The adjoints use $\lambda_j=\partial F/\partial u_j$, including every resolvent and screening-length term.

### 1.3 Vacuum mechanisms kept for evaluation

- `w1_twopole_singlet_tail` multiplies the stabilized Pauli energy by $\chi(S)=1/(1+S^2)$, $S=|\nabla\ln\rho|^2/(4k_F^2)$. Since $\chi-1=O(s^4)$, quadratic response is unchanged. The independent $\chi$ log-chain adjoint is included. In exponential tails the Pauli energy decays faster than vW.
- `w1_twopole_inversion_tail` computes $q_0=1-\rho/(R_0\rho)$ with a pure-Fermi base screen and uses $\nu(q_0)=q_0^3/(1+q_0^3)$ for $q_0>0$, zero otherwise. The pole screening is $\ell_j^{-2}=a_j(k_F^2+\beta|\nabla\ln\rho|^2\nu)$, $\beta=1/9$. It caps only positive screening inversions, not ordinary bulk regions. Base-source and base-screen adjoints are included.

### 1.4 Exact three-pole crossover

For `w1_damped3_tf_half_sqrtvw`, $f=\rho^{5/6}$, $U=(C_1R+C_2R^2+C_3R^3)f$, and the Pauli density is $f^2\Phi(U/f)$ with the same $\Phi$. The screening is $\ell^{-2}=(4/\alpha)(k_F^2+|\nabla\ln\rho|^2/9)$. The unique positive root $\alpha$ of


$$

-\frac35\alpha^3-\frac{24}{5}\alpha^2+\frac85\alpha+\frac{88}{225}=0

$$


and


$$

(C_1,C_2,C_3)=(-9.814370156654915,\ 18.148163046005202,\ -7.333792889350287)

$$


impose exact UEG, GEA2, GEA4, and the $\eta=1$ crossover. Because $\Phi'$ is spatially varying, the implementation solves all independent fields $R\lambda,R^2\lambda,R^3\lambda$, $\lambda=f\Phi'(U/f)$. Simply multiplying the old sensitivity by a mask is not a valid adjoint.

## 2. Final candidate fingerprints and Gate 0

| Candidate | Structural SHA-256 | FD4 relative error | Lindhard rel. L2 | min $K_s/K_{\rm TF}$ | Machine report |
|---|---|---:|---:|---:|---|
| `w1_twopole_tf_half` | `073708f93a6b659b7cb22d64fe6b6f98e995c73d759e19a5a2570dcb43f8d773` | 1.8392e-12 | 0.0584413 | 1.003986 | `runs/round8/w1_twopole_tf_half_report.json` |
| `w1_twopole_inversion_tail` | `0539236b182ef4388cb6eb30a2cabf7868207db38a7d5b14b83c444ba384bce7` | 1.4832e-12 | 0.0584413 | 1.003986 | `runs/round8/w1_twopole_inversion_tail_report.json` |
| `w1_twopole_singlet_tail` | `e4501ccfeccad0d202af32645ae7fd1a1e90d0e4794ac130ddd400fe30a844ed` | 9.5332e-13 | 0.0584413 | 1.003986 | `runs/round8/w1_twopole_singlet_tail_report.json` |
| `w1_damped3_tf_half_sqrtvw` | `1daa0668910743d240cdd127805a039bdbb9bfd444f5430f44518c5aa185b5a6` | 2.1884e-12 | 0.0810447 | 1.003955 | `runs/round8/w1_damped3_tf_half_sqrtvw_report.json` |

All have exact UEG/TF, coordinate scaling, size consistency, Schema 2.0 decomposition, positive Lindhard response, and Gate 0 PASS. The three-pole value is 0.08104, just above the ideal 0.08 target but far below both baselines.

## 3. Gate 1 machine results

All four candidates have finite potentials, satisfy the vW lower bound on every evaluated system, and PASS Gate 1. Blind columns are aggregate scalars only.

| Candidate | Train mean static T error | Blind aggregate mean static T error | Train mean Euler L2 | Blind aggregate Euler L2 |
|---|---:|---:|---:|---:|
| `w1_twopole_tf_half` | 0.0577057 | 0.0460281 | 2.51441 | 6.57553 |
| `w1_twopole_inversion_tail` | 0.0593584 | 0.0491430 | 5.99967 | 131.741 |
| `w1_twopole_singlet_tail` | **0.0159596** | **0.0158828** | 71.9919 | 16626.7 |
| `w1_damped3_tf_half_sqrtvw` | 0.0389379 | 0.0472335 | **2.28120** | 68.5911 |

Train per-system static errors / Euler residual L2 / `vP_grad_L2`:

| Candidate | System | Static T relative error | Euler L2 | `vP_grad_L2` |
|---|---|---:|---:|---:|
| `tf_half` | Al_fcc | 0.0217779 | 1.34494 | 1.29888 |
|  | Al_bcc | 0.0247719 | 0.961503 | 0.951285 |
|  | Si_diamond | 0.113791 | 5.69850 | 5.38424 |
|  | Al4_cluster_box | 0.0704823 | 2.05269 | 2.82773 |
| `inversion_tail` | Al_fcc | 0.0217741 | 1.34376 | 1.29889 |
|  | Al_bcc | 0.0247682 | 0.960807 | 0.951253 |
|  | Si_diamond | 0.113944 | 5.73351 | 5.40461 |
|  | Al4_cluster_box | 0.0769477 | 15.9606 | 44.2797 |
| `singlet_tail` | Al_fcc | 0.00256394 | 3.51365 | 23.4543 |
|  | Al_bcc | 0.00549733 | 2.47101 | 19.9693 |
|  | Si_diamond | 0.0318055 | 10.2312 | 50.3236 |
|  | Al4_cluster_box | 0.0239715 | 271.752 | 2076.30 |
| `damped3_tf_half_sqrtvw` | Al_fcc | **0.000281212** | 0.851564 | 3.43122 |
|  | Al_bcc | 0.00252624 | 0.634675 | 2.44809 |
|  | Si_diamond | 0.0630341 | 4.43176 | 9.15328 |
|  | Al4_cluster_box | 0.0899101 | 3.20679 | 5.56173 |

The singlet-tail static accuracy is therefore not a success claim: its Euler and potential-gradient diagnostics expose severe stiffness.

## 4. Gate 2 machine results

Every final candidate has Gate 2 FAIL. Entries marked `timeout` have no finite final D0/dE in the machine report. `flag 1` and `flag 2` are DFTpy nonconvergence flags; all listed finite results were energy-monotone.

| Candidate | System | D0 (%) | signed dE (meV/atom) | Iterations | Result |
|---|---|---:|---:|---:|---|
| `tf_half` | Al_fcc | 3.20358 | +244.357 | 46 | converged, monotone |
|  | Al_bcc | 3.22553 | +290.121 | 33 | converged, monotone |
|  | Si_diamond | 7.01745 | +3312.45 | 34 | converged, monotone |
|  | Al4_cluster_box | — | — | — | 60 s timeout |
| `inversion_tail` | Al_fcc | 3.21286 | +244.346 | 47 | converged, monotone |
|  | Al_bcc | 3.22790 | +290.105 | 34 | converged, monotone |
|  | Si_diamond | 7.02201 | +3312.93 | 33 | converged, monotone |
|  | Al4_cluster_box | — | — | — | 60 s timeout |
| `singlet_tail` | Al_fcc | 3.00063 | −102.874 | 32 | converged, monotone |
|  | Al_bcc | — | — | — | 60 s timeout |
|  | Si_diamond | 8.68970 | −314.540 | 16 | flag 1, monotone |
|  | Al4_cluster_box | — | — | — | 60 s timeout |
| `damped3_tf_half_sqrtvw` | Al_fcc | 49.7048 | −6567.55 | 199 | flag 2, monotone |
|  | Al_bcc | **1.87143** | **−8.85860** | 35 | converged, monotone |
|  | Si_diamond | 15.7170 | −516.369 | 80 | converged, monotone |
|  | Al4_cluster_box | — | — | — | 60 s timeout |

For each candidate the blind Gate 2 aggregate is: `systems_evaluated=4`, `all_converged=False`, `all_monotone=False`, and mean D0 / mean $|dE|$ is `None`. Thus no train/blind aggregate is claimed, and no baseline threshold is asserted to be beaten.

### Train-Al4 timeout diagnosis

The guarded diagnostic trace `round8_solids_v3/worker1_multipole/al4_scf_trace.jsonl` contains only aggregate train-Al4 data (12-electron, 18-Bohr, $48^3$ grid guard). It records 21 Gate 2 evaluations before the 60 s timeout. Trial extrema span approximately $6.7\times10^{-15}$ to 5.24 for density, $-2.13\times10^5$ for the vW potential, and $1.29\times10^4$ for the nonlocal Pauli adjoint. This is a stiff vacuum line search plus expensive variable-$\ell$ solves, not simply an optimizer iteration ceiling. No pointwise or blind density was logged.

## 5. Explicit withdrawal list

These modules were moved to `round8_solids_v3/worker1_multipole/withdrawn/`; each machine report remains `runs/round8/<stem>_report.json` at its original evaluation path. They are not final candidates.

| Withdrawn stem | Reason |
|---|---|
| `w1_twopole_fermi` | Good Gate 0/1 response and frozen smoothness, but fcc/Si nonconvergence and Al4 timeout without the TF floor. |
| `w1_twopole_vacuum_pade` | Raw-S Padé cap did not repair fcc/Si/cluster SCF and increased Al4 stiffness. |
| `w1_twopole_tf_half_pade` | Gate 1 FAIL (train mean 0.0671356) and Al4 timeout. |
| `w1_twopole_inversion_identity` | Gate 1 FAIL (train mean 0.0651885) and Al4 timeout despite inversion-identity screening. |
| `w1_twopole_vw_compensated` | Gate 1 blind FAIL (0.0699615), severe gradient roughness, and early SCF termination. |
| `w1_damped3_fermi` | Excellent frozen means (0.0200916 / 0.0275062) but every Gate 2 system timed out; indefinite quadratic form superseded. |
| `w1_damped3_gea_reg` | Negative-$T_P$ catastrophic SCF collapse (down to about −163 Ha on fcc) despite Gate 0/1 PASS. |
| `w1_damped3_posfloor_gea` | Incorrectly commuted a spatial mask through repeated resolvents; early line-search exits. Not a valid final adjoint implementation. |
| `w1_damped3_hermite_floor` | Full lambda adjoints but inherited log/sqrt vW inconsistency and poor Gate 2; superseded by the sqrt-vW implementation. |
| `w1_damped3_tf_half_floor` | Same log/sqrt base inconsistency; superseded by `w1_damped3_tf_half_sqrtvw`. |

## 6. Recommendation to Stage 2

1. Use `w1_twopole_tf_half` as the primary bulk/stability mechanism: exact two-pole response, low frozen potential gradients, train Euler 2.5144, and monotone convergence of all periodic train solids. Do not treat it as Gate-3 eligible until vacuum SCF is repaired and Gate 2 is rerun.
2. Use `w1_damped3_tf_half_sqrtvw` only as a source of exact-crossover and bcc/static-Al mechanisms. Its fcc failure is disqualifying without further synthesis.
3. The singlet $\chi(S)$ factor is useful for static energy shaping but not in its current form for SCF; its Al4 `vP_grad_L2` of 2076.3 is a clear rejection signal.
4. Reuse the full $R^j\lambda$ adjoint derivation and the uniform sqrt-vW convention. These fixed real implementation defects and are prerequisites for any Stage 2 hybrid.
5. Gate 3 remains untested and was not requested by this worker.

A machine-generated condensed summary is `round8_solids_v3/worker1_multipole/machine_summary_w1.json`, produced by `round8_solids_v3/worker1_multipole/summarize_w1.py` from the four cited reports only.
