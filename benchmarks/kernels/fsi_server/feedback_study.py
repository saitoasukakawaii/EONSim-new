"""PackSolo P0. No scheduling here. Independent solver starts and matched windows."""
from pathlib import Path
import os,sys,json,math
from matrix_batch import ROOT,load,save,run_one,sha,label
from p0_study import split_profile
from matrix_plan import require
from summarize import rows

# Opt is the original one-thread physical reference. All research arms use
# the PackSolo resource layout, including the explicit two-sweep REV control.
ARMS=('Opt PackSolo Vec Arnoldi Twin Poll Cache Write Stripe Fast Ritz EW Coarse Strict Combined '
      'Strong Trip2 Press2 Pod Residual Mixed Frozen Adaptive Joint Full').split()
POLICY={'Pod':1,'Residual':2,'Mixed':3,'Frozen':11,'Adaptive':7,'Joint':15,'Full':15}

def placement(name):
    return 'P64' if name=='Opt' else 'P64T2'

def profile(g,c,n,stage):
    a=c[4:]
    require(c.startswith('M0N4') and a in ARMS,'unknown P0 arm')
    src='Opt' if a=='Opt' else 'PackSoloVec' if a=='Vec' else 'PackSolo'
    o=split_profile(g,'M0N4'+src,n,stage,placement(a))
    fast=a in ('Fast','Combined','Full')
    strict=a in ('Strict','Combined','Full')
    if a=='Arnoldi' or fast:o['-eon_p0_arnoldi_threads']='2'
    if a in ('Twin','Poll') or fast:
        o.update({'-eon_p0_spmv_threads':'2','-eon_p0_halo_threads':'2'})
        if a!='Twin':o['-eon_p0_progress']='true'
    if a=='Cache' or fast:o['-eon_p0_icc_cache']='true'
    if a in ('Write','Stripe') or fast:o['-eon_p0_write_threads']='2' if a=='Stripe' else '1'
    if a=='Ritz' or strict:o['-eon_p0_ritz']='true'
    if a=='EW' or strict:o['-eon_p0_ew']='true'
    if a=='Coarse' or strict:o['-eon_p0_pressure']='true'
    if a=='Strong':
        o={('-rcr_bulk_'+k[1:]) if k.startswith('-fieldsplit_') else k:v
           for k,v in o.items() if not k.startswith(('-pc_trace_','-trace_response_'))}
        o.update({'-pc_rev_mode':'strong','-pc_plan_rcr_ports':'true'})
    if a in ('Press2','Trip2') or a in POLICY:
        o['-pc_trip_rank']='4' if a in POLICY else '2'
        if a!='Trip2':o['-pc_trip_condense']='true'
        if a in POLICY:o['-pc_trip_history']=str(POLICY[a])
    return o

def tasks(g,rep):
    order=ARMS[:]
    if rep==2:order.reverse()
    if rep==3:order=order[12:]+order[:12]
    for a in order:
        yield (g,'formal' if rep else 'smoke','M0N4'+a,200 if rep else 5,placement(a),rep)

def plan(split=True):
    items=[dict(trial=label(w),task=list(w),options=profile(*[w[i] for i in (0,2,3,1)]))
           for g in ('34','257') for r in range(4) for w in tasks(g,r)]
    require(len({r['trial'] for r in items})==len(items)==200,'plan cardinality')
    return items

def evidence(lines,name,formal):
    def items(key):return list(rows(lines,key))
    def need(tag,ok):
        require(ok,'missing or invalid '+tag+' for '+name)
    cfg=profile('34','M0N4'+name,5,'smoke')
    if name=='Strong':
        rev=items('rev_apply')
        need('strong sweep',rev and all(x['left']==x['right']=='3' and x['mode']=='strong' for x in rev))
    if '-eon_p0_spmv_threads' in cfg:
        teams=items('tangent_team')
        need('fixed halo',teams and all(x['owned']==x['halo']=='2' and x['fixed']=='1'
             and int(x['progress'])==int(name!='Twin') for x in teams))
    if '-eon_p0_arnoldi_threads' in cfg:
        need('Arnoldi team',any(x['arnoldi']=='2' for x in items('tangent_team')))
    if '-eon_p0_icc_cache' in cfg:
        need('ICC',any(x.get('interleave')=='1' for x in items('eon_icc')))
    ritz=items('strict_ritz')
    low=items('pressure_coarse')
    if '-eon_p0_pressure' in cfg: need('pressure mode',any(x['active']=='1' for x in low))
    if '-eon_p0_ritz' in cfg and formal:need('harmonic projection',ritz)
    built=items('trip_setup')
    applied=items('trip_apply')
    histories=items('trip_history')
    eig=items('feedback_eigen')
    if '-pc_trip_rank' in cfg:
        need('feedback',built and applied and all(float(x['inverse_error'])<1.e-9 for x in built)
             and all(float(x['higher'])>0 for x in applied))
        if '-pc_trip_condense' in cfg:
            need('condensation',items('trip_pressure') and len(items('trip_condense'))==len(built)
                 and all(float(x['delta'])>0 for x in items('trip_pressure')))
    if name in POLICY:
        need('spectral audit',eig and all(math.isfinite(float(x['real'])) and math.isfinite(float(x['imag'])) for x in eig))
        need('true samples',any(int(x['taken'])>0 for x in histories))
        if POLICY[name]&1:need('POD',items('load_pod'))
        if POLICY[name]&2:need('residual',any(x['residual']=='1' for x in histories))
    return dict(ritz_attempts=len(ritz),ritz_hits=sum(int(x['accepted']) for x in ritz),
        pressure_builds=len(low),trip_builds=len(built),trip_min_rank=min([int(x['rank']) for x in built] or [0]),
        trip_max_rank=max([int(x['rank']) for x in built] or [0]),trip_seconds=sum(float(x['seconds']) for x in built),
        trip_frozen=len(items('trip_reuse')),max_rho=max([float(x['rho']) for x in items('feedback_spectrum')] or [0.]),
        strict_count=sum(float(x['requested_rtol'])<=1.e-9 for x in items('linear_residual')),
        strict_its=sum(int(x['ksp_iterations']) for x in items('linear_residual') if float(x['requested_rtol'])<=1.e-9))

def compress_trace(path):
    import subprocess
    if path.is_file() and not path.is_symlink():
        subprocess.run(['gzip','-1','--',str(path)],check=True)

def execute(g,rep):
    require(os.environ['SLURM_NTASKS']=='128' and os.environ['EON_VERIFY_WORKERS']=='15','allocation')
    require(load(ROOT/'p0-plan.json')==plan(),'changed plan')
    ready=load(ROOT/'ready.json')
    require(ready['sha256']==sha(ROOT/'solver') and ready['partitions']==sha(ROOT/'partitions.json'),'changed build')
    checked=set()
    records=[]
    for w in tasks(g,rep):
        _,stage,code,n,place,_=w
        folder=ROOT/'trials'/label(w)
        smoke=ROOT/'trials'/label((g,'smoke',code,5,place,0))/'status.json'
        reason=None
        if rep and (not smoke.exists() or load(smoke)['status']!='passed'): reason='screen failed'
        if (code!='M0N4Opt' or rep>1) and not (ROOT/'refs'/('%s-%d.json'%(g,n))).exists():
            reason='missing validated reference'
        if reason:
            folder.mkdir()
            save(folder/'status.json',dict(trial=label(w),grid=g,code=code,stage=stage,placement=place,
                repeat=rep,steps=n,status='skipped',reason=reason))
        else:
            run_one(w,ready,records,checked,profile,n4=True,reference_pair=('M0N4Opt','P64'))
            rec=load(folder/'status.json')
            if rec['status']=='passed':
                try:
                    lines=(folder/'output'/'run.log').read_text(errors='replace').splitlines()
                    rec.update(evidence(lines,code[4:],rep>0))
                    rec['linear_per_it_ms']=1000*rec['linear_s']/max(1,rec['ksp'])
                except Exception as exc:
                    rec.update(status='failed',reason=repr(exc))
                save(folder/'status.json',rec)
        # Only this trial's rank traces. Never touch the reference solution.
        if rep:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=12) as pool:
                list(pool.map(compress_trace,(folder/'output').glob('rank.*.log')))
        records.append(load(folder/'status.json'))
        save(ROOT/('stage-%s-%d.json'%(g,rep)),records)
    require(all(r['status']=='passed' for r in records),'inspect failed cases')

if __name__=='__main__':
    if sys.argv[1]=='plan':save(ROOT/'p0-plan.json',plan())
    else:execute(sys.argv[1],int(sys.argv[2]))
