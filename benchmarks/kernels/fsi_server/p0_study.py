"""M0N4 P0. Same executable, independent starts, matched thread counts."""
import os,sys,json
from pathlib import Path
from matrix_plan import spec as base,PLACEMENT,require
from matrix_batch import ROOT,run_one,save,load,sha,label

P='-fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_'
M='-fieldsplit_mesh_pc_hypre_boomeramg_'
BITS={'Dots':2048,'Cells':4096,'Move':8192,'Tri':16384}
CORE=1283+sum(BITS.values())

def profile(grid,code,n,stage):
    name=code[4:]
    require(code.startswith('M0N4') and name in list(BITS)+['','Opt','Core','Pressure','ALE','All'],'unknown arm')
    x=base(grid,'M0N4',n,stage)
    # Identical instrumentation for controls and candidates.
    x['-eon_icc_report']='true'
    if stage in ('formal','short'):
        x.update({'-pc_outer_trace':'true','-eon_icc_timing':'true'})
    if name:
        mask=1283+BITS.get(name,0) if name in BITS or name=='Opt' else CORE
        x.update({'-eon_outer_fixed_halo':'true','-eon_fsi_accel':str(mask),'-eon_icc_balance':'true'})
    if name in ('Pressure','All'):
        # Leave the coarsener and the aggregation depth unchanged.
        x[P+'truncfactor']='0.08'
        x[P+'P_max']='3'
    if grid=='257' and name in ('ALE','All'):
        # Preserve the four-level cap. Reduce transfer fill and coarse work.
        x[M+'truncfactor']='0.08'
        x[M+'grid_sweeps_coarse']='1'
    return x

def split_pairs():
    # Separate assembly team size from triangular solve scheduling.
    one=['Opt','Pack','Vec','PackVec']
    two=['Opt','Pack','Pair','PackPair','PackPairVec','Solo','PackSolo','PackSoloVec','PackVec']
    return [('M0N4'+name,place) for place,names in [('P64',one),('P64T2',two)] for name in names]

def split_profile(grid,code,n,stage,place):
    require((code,place) in split_pairs(),'unknown split arm')
    opt=profile(grid,'M0N4Opt',n,stage)
    flags=int(opt['-eon_fsi_accel'])
    if 'Pack' in code: flags|=BITS['Cells']|BITS['Move']
    if 'Vec' in code: flags|=BITS['Dots']|32768
    opt['-eon_fsi_accel']=str(flags)
    if place=='P64T2':
        opt['-eon_icc_threads']='2'
        if 'Pair' in code: opt['-eon_icc_pair']='true'
        if 'Solo' in code: opt.update({'-fsi_threads':'2','-eon_icc_threads':'1'})
    return opt

def pairs(g):
    single=['','Opt','Core','All']
    hybrid=['','Core','All'] if g=='34' else ['','Opt','Core','Pressure','ALE','All']
    return [('M0N4'+c,'P64') for c in single]+[('M0N4'+c,'P64T2') for c in hybrid]

def tasks(g,split=False):
    require(g in ('34','257'),'grid')
    lineup=split_pairs() if split else pairs(g)
    for c,p in lineup:
        yield (g,'smoke',c,5,p,0)
    # Core ablations share one placement. Only formal windows are ranked.
    if not split:
        for suffix in ['','Opt']+list(BITS):
            yield (g,'short','M0N4'+suffix,40 if g=='34' else 20,'P64',0)
    for rep in (1,2,3):
        offset=(rep-1)*len(lineup)//3
        for c,p in lineup[offset:]+lineup[:offset]:
            yield (g,'formal',c,200,p,rep)

def plan(split=False):
    result=[]
    for g in ('34','257'):
        for w in tasks(g,split):
            grid,stage,c,n,p,rep=w
            if split:
                opts=split_profile(grid,c,n,stage,p)
            else:
                opts=profile(grid,c,n,stage)
                if p=='P64T2': opts['-eon_icc_threads']='2'
            result.append(dict(trial=label(w),task=list(w),options=opts))
    require(len({r['trial'] for r in result})==len(result),'duplicate trial')
    return result

def execute(g,split=False):
    require(os.environ['SLURM_NTASKS']=='128' and os.environ['EON_VERIFY_WORKERS']=='15','wrong allocation')
    require(load(ROOT/'p0-plan.json')==plan(split),'changed plan')
    reference='M0N4Opt' if split else 'M0N4'
    ready=load(ROOT/'ready.json')
    require(ready['sha256']==sha(ROOT/'solver') and ready['partitions']==sha(ROOT/'partitions.json'),'changed assets')
    checked=set()
    records=[]
    for w in tasks(g,split):
        _,stage,code,n,place,rep=w
        reason=None
        if stage=='formal' and not any(r['status']=='passed' and r['code']==code and
             r['stage']=='smoke' and r['placement']==place for r in records):
            reason='failed smoke'
        if (code!=reference or place!='P64' or rep>1) and not (ROOT/'refs'/('%s-%d.json'%(g,n))).exists():
            reason='missing matching Compact reference'
        folder=ROOT/'trials'/label(w)
        if reason:
            folder.mkdir()
            save(folder/'status.json',dict(trial=label(w),grid=g,code=code,stage=stage,placement=place,
                 repeat=rep,steps=n,status='skipped',reason=reason))
            print(label(w),reason,flush=True)
        else:
            def options(grid,c,steps,phase):
                return split_profile(grid,c,steps,phase,place) if split else profile(grid,c,steps,phase)
            run_one(w,ready,records,checked,options,n4=True,reference_pair=(reference,'P64'),trace_short=True)
        records.append(load(folder/'status.json'))
        save(ROOT/('p0-'+g+'.json'),records)
    require(all(r['status']=='passed' for r in records),'some trials did not pass')

if __name__=='__main__':
    require(sys.argv[2:] in ([],['--split']),'unknown study')
    split='--split' in sys.argv
    if sys.argv[1]=='plan':
        save(ROOT/'p0-plan.json',plan(split))
    else:
        execute(sys.argv[1],split)
