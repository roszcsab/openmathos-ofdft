#!/usr/bin/env python3
"""Condense only permitted machine metrics; blind data stay aggregate."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT={}
for stem in ['w2_windowed_vw_reg','w2_smooth_vw_reg','w2_capped_convex']:
 d=json.loads((ROOT/f'runs/round9/{stem}_report.json').read_text())
 rec={'status':d['status'],'reason':d['reason'],'elapsed_seconds_total':d['elapsed_seconds_total'],
      'structural_sha256':d['symbolic']['structural_sha256'],'exact_sha256':d['symbolic']['exact_sha256'],
      'operator_import_check':d['operator_import_check']['status'],'metadata':d['metadata'],'gates':{}}
 checks={}
 for c in d['gates']['gate0']['checks']:
  if c.get('name')=='coordinate_scaling':checks['coordinate_scaling_max_relative_error']=c['max_relative_error']
  elif c.get('name')=='size_consistency':checks['size_consistency_absolute_error']=c['absolute_error']
  elif c.get('name')=='functional_derivative':checks['functional_derivative_relative_error']=c['relative_error']
  elif c.get('name')=='ueg_lindhard_response':
   keys=['status','lindhard_rel_L2_error','lindhard_pointwise_rms_rel_error','lindhard_max_rel_error_eta_le_1','lindhard_low_q_rel_error','lindhard_crossover_rel_error','lindhard_high_q_rel_error','min_Ks_over_TF','min_Ks_over_TF_highq_nyquist','highq_nyquist_probes']
   checks['lindhard']={k:c.get(k) for k in keys}
  elif c.get('name')=='adversarial_positivity':
   checks['adversarial']={k:c.get(k) for k in ['global_inf_vP_sampled','global_inf_vTF_excess_sampled']}
 rec['gates']['gate0']={'status':d['gates']['gate0']['status'],'checks':checks}
 for gn in ['gate1','gate2']:
  g=d['gates'][gn];gg={'status':g.get('status'),'reason':g.get('reason')}
  if gn=='gate1':gg['min_T_P_over_systems']=g.get('min_T_P_over_systems')
  for split in ['train','blind']:
   x=g.get(split,{})
   keys=['mean_static_T_rel_error','mean_euler_residual_L2','mean_D0_percent','mean_abs_dE_meV_per_atom','all_converged','all_monotone','total_elapsed_seconds','max_elapsed_seconds']
   gg[split]={k:x.get(k) for k in keys if k in x}
   if split=='train':
    if gn=='gate1':
     gg['train_systems']={n:{k:s.get(k) for k in ['T_relative_error','euler_residual_L2','vP_grad_L2','T_P','min_vP','max_vP']} for n,s in x.get('systems',{}).items()}
    else:
     gg['train_systems']={n:{k:s.get(k) for k in ['status','D0_percent','dE_total_meV_per_atom','iterations','converged','monotone','elapsed_seconds','process_elapsed_seconds']} for n,s in x.get('systems',{}).items()}
     for n,s in x.get('systems',{}).items():
      gg['train_systems'][n]['process_elapsed_seconds']=s.get('process',{}).get('elapsed_seconds')
     gg['Al_phase_ordering']=x.get('Al_phase_ordering')
  if gn=='gate2':gg['baseline_comparison']=g.get('baseline_comparison')
  rec['gates'][gn]=gg
 rec['gate3']=d['gates'].get('gate3')
 OUT[stem]=rec
path=ROOT/'round9_nonlocal_breakthrough/worker2_upgrade/machine_summary_w2.json'
path.write_text(json.dumps(OUT,indent=2)+'\n')
print(path)
print(json.dumps(OUT['w2_windowed_vw_reg'],indent=2))
