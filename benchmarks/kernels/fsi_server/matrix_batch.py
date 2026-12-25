"""One Slurm allocation executes one frozen stage. No scheduler calls here."""
import json
import os
import shutil
import sys
import traceback
import time
import subprocess
from pathlib import Path

from matrix_plan import CORE,GRID,HERE,JOBS,PLACEMENT,require,spec,fixed,unique,manifest
from matrix_verify import affinity,physics,verify
from newton_batch import atomic,save,sha,run_child,ranks_for,preflight
from summarize import read,rows

ROOT=Path.cwd()
GiB=1024**3


def load(path):
    return json.loads(path.read_text())


def partition(folder,nr,count):
    d=folder/('parts%d'%nr)
    m=dict(line.split(': ',1) for line in (d/'manifest.yaml').read_text().splitlines())
    require(int(m['global_cells'])==count and int(m['ranks'])==nr,'partition mismatch')
    files=[d/'manifest.yaml']+[d/('rank_%d.h5'%i) for i in range(nr)]
    require(len(list(d.glob('rank_*.h5')))==nr,'extra ranks in partition')
    return {str(f.relative_to(ROOT)):sha(f) for f in files}


def prepare():
    require(preflight(ROOT)==load(ROOT/'inputs.json'),'2534 input hash mismatch')
    hashes={}
    for g in GRID:
        folder=ROOT/'inputs'/g
        for nr in (64,128,32):
            d=folder/('parts%d'%nr)
            try:
                if not d.exists():
                    subprocess.check_call([str(ROOT/'solver'),'-case',str(folder/'metric.json'),'-prepare',
                                           str(d),'-parts',str(nr),'-skip_petscrc'],timeout=900)
                hashes.update(partition(folder,nr,GRID[g][0]))
            except Exception:
                atomic(ROOT/('partition-error-%s-%d.log'%(g,nr)),traceback.format_exc())
    save(ROOT/'partitions.json',hashes)
    save(ROOT/'ready.json',dict(sha256=sha(ROOT/'solver'),partitions=sha(ROOT/'partitions.json'),
                               diag=sha(ROOT/'profiler') if (ROOT/'profiler').is_file() else None))


def finalists(records,g,stage):
    valid=[r for r in records if r['grid']==g and r['status']=='passed']
    def best(phase,condition):
        values=[r for r in valid if r['stage']==phase and condition(r['code'])]
        return min(values,key=lambda r:r['wall_s'])['code'] if values else None
    def choose(phase):
        return (best(phase,lambda c:c in ('M0N7','M0N8','M0N9')),
                best(phase,lambda c:c.startswith('M5N4R')),
                best(phase,lambda c:c.startswith(('M5N7','M5N8','M5N9'))))
    if stage=='medium':
        a,b,_=choose('short')
        joint='M5'+a[2:]+(b[4:] if b else '') if a else None
        source=[r for r in valid if r['stage']=='short']
        extras=[best('short',lambda c:c.startswith('M0N') and c not in CORE and len(c)==4),
                best('short',lambda c:c.startswith('M0N4H')),
                best('short',lambda c:c.endswith(('Fast','Slow'))),
                best('short',lambda c:c.startswith('M5N4Im')),
                best('short',lambda c:c.startswith(('M2','M3','M4'))),
                best('short',lambda c:c.endswith(('Std','Twice')))]
        values=unique([c for c in [a,b,joint]+extras if c and c not in CORE])
        short_codes={r['code'] for r in source}
        chosen=[(c,'P128') for c in CORE if c in short_codes]+[(c,'P128') for c in values]
        parallel=[r for r in valid if r['stage']=='parallel' and r['placement']!='P64']
        if parallel:
            win=min(parallel,key=lambda r:r['wall_s'])
            chosen.extend([(c,win['placement']) for c in unique(['M0N0',win['code']])])
        return chosen[:18]
    medium=[r for r in valid if r['stage']=='medium']
    approved={r['code'] for r in medium if r['placement']=='P128'}
    core=[(c,'P128') for c in CORE if c in approved]
    if stage=='diagnostic':
        selected=core[:]
        return [p for p in selected if p[0] in ('M0N0','M0N4','M5N0','M5N4')]+[
            p for p in finalists(records,g,'formal') if p[0] not in CORE and p[1]=='P128'][:1]
    new,refresh,joint=choose('medium')
    extra=[(c,'P128') for c in (new,refresh,joint) if c and c in approved]
    available=[r for r in medium if (r['code'],r['placement']) not in core+extra]
    if available:
        win=min(available,key=lambda r:r['wall_s'])
        extra.append((win['code'],win['placement']))
    return core+extra


def schedule(job,records):
    work=[]
    for g in GRID:
        _,_,_,_,short,medium=GRID[g]
        for i,stage,c,n,p in fixed(g):
            if i==job:
                work.append((g,stage,c,n,p,0))
        if job==7:
            work.extend((g,'medium',c,medium,p,0) for c,p in finalists(records,g,'medium'))
        if job==8+(g=='257'):
            chosen=finalists(records,g,'formal')
            for rep in (1,2,3):
                j=(rep-1)*max(1,len(chosen)//3)
                work.extend((g,'formal',c,200,p,rep) for c,p in chosen[j:]+chosen[:j])
        if job==10:
            work.extend((g,'diagnostic',c,short,p,0) for c,p in finalists(records,g,'diagnostic'))
    return work


def label(w):
    return '%s-%s-%s-%d-%s-%d'%tuple(w)


def discard_fields(path):
    # Only generated solver files inside this trial. Keep tables, commands,
    # logs and all precision metrics. Never traverse into input directories.
    require(path.name=='output' and path.parent.parent==ROOT/'trials' and not path.is_symlink(),'bad output')
    for pattern in ('sol*.vtu','sol*.pvtu','sol_power_step*_rank*_terms.csv','sol*.h5'):
        for f in path.glob(pattern):
            if f.is_file() and not f.is_symlink():
                f.unlink()


def run_one(w,ready,records,checked,spec=spec,paired=False,n4=False,
            reference_pair=('M0N0','P128'),trace_short=False):
    g,phase,c,n,p,rep=w
    nr,nt=PLACEMENT[p]
    diag=phase=='diagnostic'
    folder=ROOT/'trials'/label(w)
    folder.mkdir()
    path=folder/'output'
    refid='%s-%d'%(g,n)
    refpath=ROOT/'refs'/(refid+'.json')
    isref=not refpath.exists() and (c,p)==reference_pair and not diag
    protocol='fixed' if int(c[3])<2 else 'ew2'
    data=dict(trial=label(w),grid=g,stage=phase,code=c,placement=p,ranks=nr,threads=nt,
              steps=n,repeat=rep,protocol=protocol,status='running',job=os.environ['SLURM_JOB_ID'])
    save(folder/'status.json',data)
    keep=False
    try:
        require(ready and 1<=n<=200,'build not ready or invalid length')
        if phase in ('short','parallel') and any(r['grid']==g and r['stage']=='smoke' and
              r['code']==c and r['status'] not in ('passed','exploratory') for r in records):
            raise ValueError('failed or exploratory smoke for this candidate')
        exe=ROOT/('profiler' if diag and ready['diag'] else 'solver')
        digest=ready['diag'] if exe.name=='profiler' else ready['sha256']
        require(not list(ranks_for(exe)),'other active rank of same batch')
        require(shutil.disk_usage(str(ROOT)).free>25*GiB,'free space guard')
        inputs=ROOT/'inputs'/g
        parts=inputs/('parts%d'%nr)
        if (g,nr) not in checked:
            disk=partition(inputs,nr,GRID[g][0])
            all_parts=load(ROOT/'partitions.json')
            require(all(all_parts.get(k)==v for k,v in disk.items()),'partition integrity')
            checked.add((g,nr))
        o=spec(g,c,n,phase)
        if nt>1:
            if '-fsi_threads' in o:
                require(int(o['-fsi_threads'])==nt and int(o['-eon_icc_threads']) in (1,nt),'invalid split team')
            else:
                o['-eon_icc_threads']=str(nt)
            o['-eon_icc_report']='true'
        data['icc_threads']=int(o.get('-eon_icc_threads',1))
        cfg=folder/'profile.opts'
        atomic(cfg,''.join('%s %s\n'%kv for kv in sorted(o.items())))
        data.update(profile_sha256=sha(cfg),binary=digest)
        limit=(240 if g=='34' else 540) if n<200 else (540 if g=='34' else 1800)
        cmd=[sys.executable,str(HERE/'run.py'),g,str(exe),str(inputs/'metric.json'),str(parts),
             str(path),'--matrix-study','--steps',str(n),'--ranks',str(nr),'--profile',str(cfg),
             '--reuse',o['-nonlinear_pc_max_reuse'],'--history',o.get('-nonlinear_krylov_history','0'),
             '--batch-timeout',str(limit)]
        if '-nonlinear_krylov_history' in o:
            cmd+=['--retain']
        if p=='local':
            cmd+=['--placement','local']
        measured=n4 and (phase=='formal' or (trace_short and phase=='short'))
        if measured:
            # Same production binary and instrumentation for every measured arm.
            cmd+=['--block-trace','--sample-pss']
        if diag:
            cmd+=['--block-trace','--sample-pss']
            data['mg_field']='pressure' if g=='34' or (not n4 and c[3]!='0') else 'ale'
            os.environ['EONSIM_MG_FIELD']=data['mg_field']
        save(folder/'command.json',cmd)
        run_child(cmd,folder/'launcher.log',limit+80)
        info=load(path/'run.json')
        require(info['exe_sha256']==digest and info['max_ranks']==nr and info['steps']==n,'binary or rank mismatch')
        actual=info['command']
        require(all(k in actual and actual[actual.index(k)+1]==v for k,v in o.items()),'overridden option')
        data.update(bound_cores=affinity(info,nr,nt),cpu_sampled_s=info['cpu_seconds_sampled'],
                    sampled_pss_kib=info['sampled_pss_kib'],peak_kib=info['sampled_peak_kib'],
                    cpu_fraction=info['cpu_seconds_sampled']/info['process_seconds']/128)
        lines=(path/'run.log').read_text(errors='replace').splitlines()
        data.update(verify(lines,g,c,n,o,nr,nt))
        if measured:
            require(info.get('sampled_pss_kib',0) and info['sampled_pss_kib']>0,'no complete PSS sample')
            pt,=rows(lines,'phase_total')
            data.update(jacobian_s=float(pt['jacobian_seconds']),pss_gib=info['sampled_pss_kib']/1048576.,
                        element_s=float(pt['kernel_seconds']) or float(pt['element_batch_seconds']))
        if data['relaxed_steps']:
            data.update(status='exploratory',reason='loose terminal correction')
        else:
            data.update(read(path,protocol))
            require(data['wall_s']>0,'invalid wall time')
            ref=dict(trial=data['trial'],ranks=nr) if isref else load(refpath)
            data['reference']=ref['trial']
            check_args=(path,ROOT/'trials'/ref['trial']/'output',parts,n,nr,ref['ranks'],save)
            workers=int(os.environ.get('EON_VERIFY_WORKERS','1'))
            require(1<=workers<=32,'bad EON_VERIFY_WORKERS')
            start=time.monotonic()
            if workers>1:
                from fast_validate import physics as parallel_physics
                detail={}
                data.update(parallel_physics(*check_args,workers=workers,timing=detail))
                save(path/'verification_time.json',detail)
            else:
                data.update(physics(*check_args))
            data.update(verification_s=time.monotonic()-start,verification_workers=workers)
            if isref:
                save(refpath,ref)
                keep=True
            if paired and phase=='formal' and c!='M0N0':
                if c.endswith('Base'):
                    keep=True
                else:
                    partner=label((g,phase,c+'Base',n,p,rep))
                    before=ROOT/'trials'/partner
                    if before.is_dir() and load(before/'status.json').get('status')=='passed':
                        def paired_save(dest,value):
                            if dest.name=='accuracy.json':
                                save(path/'paired-accuracy.json',value)
                        physics(path,before/'output',parts,n,nr,nr,paired_save)
                        data['paired_reference']=partner
                    else:
                        data['paired_reference']='unavailable'
            data['status']='passed'
    except Exception as error:
        data.update(status='failed',reason=str(error)[:600])
        atomic(folder/'exception.log',traceback.format_exc())
    finally:
        save(folder/'status.json',data)
        if not keep and path.is_dir() and not list(ranks_for(ROOT/'solver')) and not list(ranks_for(ROOT/'profiler')):
            discard_fields(path)
        print(data['trial'],data['status'],data.get('reason',''),flush=True)


def main(schedule=schedule,manifest=manifest,spec=spec,paired=False,n4=False):
    job=int(sys.argv[1])
    require(os.environ.get('SLURM_JOB_ID') and os.environ.get('SLURM_NTASKS')=='128','allocation')
    require(load(ROOT/'manifest.json')==json.loads(json.dumps(manifest())),
            'manifest changed')
    if not job:
        return prepare()
    records=[] if n4 else [load(f) for f in sorted((ROOT/'trials').glob('*/status.json'))]
    work=schedule(job,records)
    save(ROOT/('selected-%02d.json'%job),work)
    ready=load(ROOT/'ready.json') if (ROOT/'ready.json').exists() else None
    if ready:
        require(ready['partitions']==sha(ROOT/'partitions.json'),'corrupt partition map')
    checked=set()
    for w in work:
        if n4 and w[1]=='formal':
            smoke=(w[0],'smoke',w[2],5,w[4],0)
            if load(ROOT/'trials'/label(smoke)/'status.json')['status']!='passed':
                continue
        run_one(w,ready,records,checked,spec,paired,n4)
    save(ROOT/('done-%02d.json'%job),dict(job=os.environ['SLURM_JOB_ID'],trials=len(work)))


if __name__=='__main__':
    if sys.argv[2:]==['n4']:
        import n4_plan as plan
        main(plan.schedule,plan.manifest,plan.spec,n4=True)
    elif sys.argv[2:]==['packed']:
        import packed_plan as plan
        main(plan.schedule,plan.manifest,plan.spec,True)
    else:
        main()
