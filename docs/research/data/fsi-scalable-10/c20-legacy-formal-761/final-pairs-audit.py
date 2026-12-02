import json,math,statistics,sys
from pathlib import Path
from c20_inputs import ELF_SHA,FIXED,audit_corrections,digest,identity,read,require,save

root,out=map(Path,sys.argv[1:3])
def physics(path):
 p=read(path)
 f=p['full_field_differences']
 require(len(p['history_maximum_difference'])==49 and p['pressure_face_differences']
     and [v['step'] for v in f]==[4,8,12,16,20] and all(len(v)==12 for v in f)
     and all(0<=m['rms']<=m['maximum']<=m['limit'] for row in f for k,m in row.items() if k!='step')
     and all(0<=x<=1 and math.isfinite(x) for x in p['physical_gates'].values()),'Incomplete physical proof')
 return max(p['physical_gates'].values())

d=root/'legacy-c20-clean.CXTeUufN/job-761'
allocation=read(d/'allocation.json')
require(allocation['active']==['761|RUNNING|node01'] and allocation['affinity']==list(range(128))
        and 'OverSubscribe=NO' in allocation['slurm']['job'],'Unexpected formal allocation')
rounds=read(d/'run-status.json')['rounds']
require([x['order'] for x in rounds]==[['A','B'],['A','B'],['B','A'],['A','B']],
        'Formal order differs')
legacy=[]
for trial in ('warmup','round-1','round-2','round-3'):
 pair={}
 for arm,n,k in [('A',64,100),('B',128,180)]:
  p=d/f'{trial}-{arm}'
  r=read(p/'run.json');q=read(p/'qualification.json')
  t=r['thread_environment']
  require(q['eligible'] and r['ranks']==n and r['binary']==ELF_SHA and r['exit_code']==0
        and r['steps']==20 and r['policy']==FIXED and int(r['job'])==761
        and all(t[v]=='1' for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','GOTO_NUM_THREADS'))
        and t['OMP_NUM_THREADS']==('2' if arm=='A' else '1')
        and digest(p/'solve.log')==r['log_sha256'],'Bad run identity')
  cmd=r['command']
  require(cmd[cmd.index('-ksp_gmres_restart')+1]==str(k)
       and not {'-ksp_view','-log_view','-pc_plan_coarse_cost_profile','-restart'}&set(cmd), 'Timed options differ')
  if arm=='A':
   layout=read(p/'hybrid-bindings.json')
   by_rank=layout['worker_cpu_by_rank']
   cpus=[cpu for row in by_rank.values() for cpu in row.values()]
   require(layout['unique_physical_cores']==128 and len(by_rank)==64 and all(len(v)==2 for v in by_rank.values()),'Hybrid workers')
  else:
   by_rank=read(p/'worker-bindings.json')['cpu_by_rank']
   cpus=[row[0] for row in by_rank.values()]
   require(len(by_rank)==128 and all(len(v)==1 for v in by_rank.values()),'Pure MPI binding')
  require(sorted(cpus)==list(range(128)) and (arm=='A' or len(r['bindings'])==n) and r['lowest']['effective_headroom_bytes']>=32*(2**30),
    'Missing physical cores or memory reserve')
  a=audit_corrections(p,20,n,FIXED)
  require(a['dofs']==924953 and a['corrections']==40 and a['ksp_iterations']==q['iterations']
        and a['max_ratio']==q['maximum_original_fraction'] and a['max_ratio']<=1,'Original correction mismatch')
  require(q['T_job']==r['T_job'] and q['T_prepare']==r['T_prepare']
       and math.isclose(q['T_total'],q['T_job']+q['T_prepare'],rel_tol=1e-12), 'Timing identity')
  pair[arm]=dict(q,physical_max_fraction=physics(p/'reference-comparison.json'),
                    qualification=identity(p/'qualification.json'),
                    raw_solve_sha256=r['log_sha256'],minimum_headroom_bytes=r['lowest']['effective_headroom_bytes'])
 legacy.append(dict(trial=trial,arms=pair,paired_physical_max_fraction=physics(d/f'{trial}-comparison.json')))

a,b=[statistics.median(pair['arms'][k]['T_total'] for pair in legacy[1:]) for k in 'AB']
reduction=[100*(1-p['arms']['B']['T_total']/p['arms']['A']['T_total']) for p in legacy[1:]]
save(out/'legacy-761-independent-lightweight.json',dict(job=761,warmup_excluded=True,samples=legacy,
     median_total_seconds={'A':a,'B':b},paired_reductions_percent=reduction,
     median_paired_reduction_percent=statistics.median(reduction),reduction_vs_A_median_percent=100*(1-b/a),
     reached_fifteen_percent=b<=.85*a,cpu_count_per_window=128))

d=root/'c409-20step-753-retry-RELOEx/job-760-PofDmF'
ref=read(d/'pair-summary.json')
require(ref['eligible'] and ref['order']==[100,180] and not ref['errors'],'20-step pair incomplete')
c409={}
cmds=[]
for k in (100,180):
 p=d/f'gmres2-r{k}'
 q=read(p/'qualification.json'); r=read(p/'cold-start/run.json')
 a=audit_corrections(p/'cold-start',20,64,FIXED)
 require(q['eligible'] and a['corrections']==40 and a['ksp_iterations']==ref['arms'][str(k)]['outer_iterations']
       and a['max_ratio']<=1 and q['structure']['mode_counts']==[6] and q['solver_tree']['active_coupled_ranks']==2,
       '20-step original equation or physical solver mismatch')
 argv=r['command'][:]
 argv[argv.index('-checkpoint')+1]='<own checkpoint>'
 argv[argv.index('-ksp_gmres_restart')+1]='<sole changing parameter>'
 cmds.append((argv,r['binary'],r['inputs'],r['partition'],r['thread_environment']))
 c409[k]=dict(q_sha256=digest(p/'qualification.json'),physical_max_fraction=physics(p/'cold-start/physical-comparison.json'),
              iterations=a['ksp_iterations'],maximum_threshold_fraction=a['max_ratio'],T_job=q['solve_seconds'],
              peak_RSS_bytes=q['rss_peak'])
require(cmds[0]==cmds[1],'C409 commands differ beyond restart and local checkpoint')
save(out/'c409-760-independent.json',dict(job=760,control=c409[100],candidate=c409[180],
  iteration_reduction_percent=100*(1-c409[180]['iterations']/c409[100]['iterations']),
  solve_reduction_percent=100*(1-c409[180]['T_job']/c409[100]['T_job']),
  RSS_delta_bytes=c409[180]['peak_RSS_bytes']-c409[100]['peak_RSS_bytes']))
