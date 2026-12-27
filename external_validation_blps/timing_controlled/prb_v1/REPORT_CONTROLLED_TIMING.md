# Controlled isolated BLPS wall-time record

**Controlled full-suite record; use only when `integration_ready` is true and the independent verifier is CLEAN.**

The archived `results_blps.json` and `REPORT_BLPS_EXTERNAL.md` retain their original one-shot concurrent scheduling diagnostics. They are superseded for publication wall-time statements only by this new record; their scientific values are not rewritten.

- Schema: `blps-controlled-timing-1.0`
- Started: `2026-12-27T00:39:53.860718+00:00`; finished: `2026-12-27T01:11:59.086992+00:00`
- DFTpy: `2.2.0`; runner SHA-256: `90ee0d779458e87e78038bd24d9709b9a884999a7dfdb07e89bc650c1eb8b965`
- Driver SHA-256: `1de23aecd0b60aeb890dd78c58b34fbfd61468b2bc9e0ce97bce0328f74507bb`
- Summary SHA-256: `b2f672a30111af6fd0ea57c4c3cc4be89a8e3c5ac846cd7f503ae9cc6bb96ffb`
- CPU: `AMD EPYC Processor`; nproc: `4`; affinity count: `4`
- Initial load (1/5/15 min): `[14.65283203125, 14.16845703125, 13.349609375]`
- Integration ready: `True`; protected inputs unchanged: `True`

## Protocol

One scientific worker at a time; no concurrent executor. Fixed task order, one warm-up of every task, then three measured rounds. Every worker has `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` (plus single-thread NumExpr/vecLib settings). Primary time is parent wall time around the complete fresh worker process. Internal worker time and parent-minus-internal overhead are retained in JSON. Timeouts (SCF 120 s, EOS 300 s) are right-censored, not completed-cost measurements. Group statistics are medians over three per-round unweighted arithmetic means.

All entries below are seconds in the form **median [minimum, maximum]**; MAD is the median absolute deviation from the median.

## SCF per-system times

| Functional | System | Outcome | Parent wall median [min,max] (s) | MAD (s) | Worker-internal median (s) |
|---|---|---|---:|---:|---:|
| `synth_nl_a` | `Al_fcc` | PASS | 2.768896 [2.723663, 3.477436] | 0.045233 | 2.452897 |
| `synth_nl_a` | `Al_bcc` | PASS | 3.676050 [3.420143, 3.926530] | 0.250479 | 3.337911 |
| `synth_nl_a` | `Li_bcc` | PASS | 3.726759 [3.621225, 3.925566] | 0.105534 | 3.427011 |
| `synth_nl_a` | `Mg_fcc` | PASS | 3.070320 [3.020101, 3.072268] | 0.001948 | 2.725699 |
| `synth_nl_a` | `Si_diamond` | PASS | 6.428929 [6.385131, 6.680339] | 0.043798 | 6.100655 |
| `synth_nl_a` | `Si_betaSn` | PASS | 10.335559 [10.237722, 10.991841] | 0.097837 | 9.975406 |
| `synth_nl_a` | `Al4_cluster_box` | PASS | 45.733875 [45.108608, 47.675609] | 0.625268 | 45.404081 |
| `synth_nl_a` | `Si2_dimer_box` | PASS | 58.875154 [54.975077, 61.772000] | 2.896846 | 58.453779 |
| `w2_windowed_vw_reg` | `Al_fcc` | PASS | 3.423358 [3.371031, 3.424165] | 0.000807 | 3.010426 |
| `w2_windowed_vw_reg` | `Al_bcc` | PASS | 2.970475 [2.921107, 3.174214] | 0.049368 | 2.623030 |
| `w2_windowed_vw_reg` | `Li_bcc` | PASS | 2.870436 [2.819353, 2.971491] | 0.051083 | 2.511608 |
| `w2_windowed_vw_reg` | `Mg_fcc` | PASS | 2.521998 [2.469102, 2.774629] | 0.052896 | 2.193062 |
| `w2_windowed_vw_reg` | `Si_diamond` | PASS | 5.580469 [5.474454, 5.729402] | 0.106015 | 5.241195 |
| `w2_windowed_vw_reg` | `Si_betaSn` | PASS | 7.080915 [6.977534, 7.086321] | 0.005406 | 6.779940 |
| `w2_windowed_vw_reg` | `Al4_cluster_box` | PASS | 39.004923 [38.165150, 40.062960] | 0.839773 | 38.632721 |
| `w2_windowed_vw_reg` | `Si2_dimer_box` | PASS | 58.658851 [53.693407, 58.764847] | 0.105996 | 58.204994 |
| `w1_coercive_q4_filteredconvex` | `Al_fcc` | PASS | 3.422627 [3.270588, 3.827054] | 0.152039 | 3.043504 |
| `w1_coercive_q4_filteredconvex` | `Al_bcc` | PASS | 4.323116 [4.273803, 4.624313] | 0.049313 | 3.997487 |
| `w1_coercive_q4_filteredconvex` | `Li_bcc` | PASS | 4.272402 [4.128668, 4.626760] | 0.143734 | 3.907449 |
| `w1_coercive_q4_filteredconvex` | `Mg_fcc` | PASS | 3.471288 [3.021079, 3.621210] | 0.149923 | 3.114546 |
| `w1_coercive_q4_filteredconvex` | `Si_diamond` | PASS | 7.530157 [6.426281, 7.781100] | 0.250943 | 7.140139 |
| `w1_coercive_q4_filteredconvex` | `Si_betaSn` | PASS | 14.648819 [13.643824, 15.297997] | 0.649179 | 14.330430 |
| `w1_coercive_q4_filteredconvex` | `Al4_cluster_box` | PASS | 68.545140 [60.369604, 75.741367] | 7.196227 | 68.156036 |
| `w1_coercive_q4_filteredconvex` | `Si2_dimer_box` | PASS | 76.046657 [75.943293, 84.220577] | 0.103365 | 75.755099 |
| `lkt` | `Al_fcc` | PASS | 1.417107 [1.216968, 1.417325] | 0.000218 | 0.987209 |
| `lkt` | `Al_bcc` | PASS | 1.517745 [1.166670, 1.517965] | 0.000220 | 1.090981 |
| `lkt` | `Li_bcc` | PASS | 1.519844 [1.266954, 1.567461] | 0.047617 | 1.133780 |
| `lkt` | `Mg_fcc` | PASS | 1.369558 [1.267561, 1.417925] | 0.048366 | 0.986873 |
| `lkt` | `Si_diamond` | PASS | 1.620500 [1.367219, 1.767238] | 0.146738 | 1.185369 |
| `lkt` | `Si_betaSn` | PASS | 1.669941 [1.366712, 1.767788] | 0.097847 | 1.271252 |
| `lkt` | `Al4_cluster_box` | PASS | 4.828121 [4.373400, 4.984589] | 0.156468 | 4.435773 |
| `lkt` | `Si2_dimer_box` | PASS | 4.222751 [4.073207, 4.878696] | 0.149544 | 3.878915 |
| `synth_a` | `Al_fcc` | PASS | 1.318413 [1.266791, 1.571887] | 0.051622 | 0.969741 |
| `synth_a` | `Al_bcc` | PASS | 1.419009 [1.317907, 1.575867] | 0.101102 | 1.043311 |
| `synth_a` | `Li_bcc` | PASS | 1.520039 [1.416487, 1.619393] | 0.099354 | 1.132641 |
| `synth_a` | `Mg_fcc` | PASS | 1.371258 [1.216003, 1.619390] | 0.155255 | 1.020629 |
| `synth_a` | `Si_diamond` | PASS | 1.617965 [1.467621, 2.123957] | 0.150344 | 1.297931 |
| `synth_a` | `Si_betaSn` | PASS | 1.817777 [1.766939, 2.320535] | 0.050838 | 1.537569 |
| `synth_a` | `Al4_cluster_box` | PASS | 5.780760 [5.625310, 7.030536] | 0.155450 | 5.471707 |
| `synth_a` | `Si2_dimer_box` | PASS | 5.428171 [5.177895, 6.482055] | 0.250276 | 5.100993 |

## EOS per-system times

| Functional | System | Outcome | Parent wall median [min,max] (s) | MAD (s) | Worker-internal median (s) |
|---|---|---|---:|---:|---:|

## Group aggregates

| Kind | Functional | Group | Complete-group median [min,max] (s) | Available/converged median [min,max] (s) |
|---|---|---|---:|---:|
| scf | `w2_windowed_vw_reg` | `bulk_6` | 4.067281 [4.013658, 4.192469] | 4.067281 [4.013658, 4.192469] |
| scf | `w2_windowed_vw_reg` | `periodic_array_2` | 48.412001 [46.349165, 49.413904] | 48.412001 [46.349165, 49.413904] |
| scf | `w2_windowed_vw_reg` | `all_8` | 15.113244 [14.637752, 15.497828] | 15.113244 [14.637752, 15.497828] |
| scf | `lkt` | `bulk_6` | 1.519153 [1.275347, 1.575914] | 1.519153 [1.275347, 1.575914] |
| scf | `lkt` | `periodic_array_2` | 4.450664 [4.298075, 4.931642] | 4.450664 [4.298075, 4.931642] |
| scf | `lkt` | `all_8` | 2.294601 [2.031029, 2.372275] | 2.294601 [2.031029, 2.372275] |
| scf | `w1_coercive_q4_filteredconvex` | `bulk_6` | 6.252728 [5.819380, 6.629739] | 6.252728 [5.819380, 6.629739] |
| scf | `w1_coercive_q4_filteredconvex` | `periodic_array_2` | 72.244216 [68.208131, 79.980972] | 72.244216 [68.208131, 79.980972] |
| scf | `w1_coercive_q4_filteredconvex` | `all_8` | 22.425589 [21.741579, 24.967547] | 22.425589 [21.741579, 24.967547] |
| scf | `synth_a` | `bulk_6` | 1.502140 [1.417228, 1.805172] | 1.502140 [1.417228, 1.805172] |
| scf | `synth_a` | `periodic_array_2` | 5.604465 [5.401602, 6.756295] | 5.604465 [5.401602, 6.756295] |
| scf | `synth_a` | `all_8` | 2.477005 [2.464038, 3.042953] | 2.477005 [2.464038, 3.042953] |
| scf | `synth_nl_a` | `bulk_6` | 5.001085 [4.901331, 5.345663] | 5.001085 [4.901331, 5.345663] |
| scf | `synth_nl_a` | `periodic_array_2` | 52.304515 [50.041842, 54.723805] | 52.304515 [50.041842, 54.723805] |
| scf | `synth_nl_a` | `all_8` | 16.752127 [16.261275, 17.690199] | 16.752127 [16.261275, 17.690199] |

Complete-group cells require the full group to pass in every measured round. Available cells use only passing/converged systems and are not complete-group means.
