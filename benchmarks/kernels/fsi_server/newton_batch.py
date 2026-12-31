"""Run inside one exclusive allocation. No scheduler calls and no resumable trajectories."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import traceback
from types import SimpleNamespace

import numpy as np
from blocks import parse
from compare_fields import compare, metrics
from series import interface_load
from summarize import rows, read
from newton_report import finish

HERE = Path(__file__).resolve().parent
N = [(4, 0., 0.), (0, 0., 0.), (0, .001, .01), (4, .0001, .001),
     (4, .001, .01), (4, .01, .05), (4, .01, .01)]
GRIDS = {'34': (336428, 299930, .002, 12, 20, 60), '257': (2575978, 2371026, .000125, 480, 8, 30)}
BASE = 'M0N0'
MATRIX = ['M1N0', 'M2N0']
NEWTON = ['M0N%d' % n for n in range(1, 7)]
CODES = [BASE]+NEWTON+MATRIX+['M%dN%d' % (m,n) for m in (1,2) for n in range(2,7)]
GIB = 1024**3


def atomic(path, text):
    tmp = path.with_name(path.name+'.partial')
    tmp.write_text(text, encoding='utf8')
    tmp.replace(path)


def save(path, obj):
    atomic(path, json.dumps(obj, indent=2, allow_nan=False, sort_keys=True, ensure_ascii=False)+'\n')


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def protocol(code):
    return 'fixed' if int(code[-1]) < 2 else 'ew2'


def profile(grid, code, diag, steps):
    require(code in CODES and 1 <= steps <= 200, 'trial outside manifest')
    text = (HERE/(grid+'-pressure-retained.opts')).read_text()
    opts = dict(line.split() for line in text.splitlines() if line.strip())
    m, n = int(code[1]), int(code[-1])
    history, initial, maximum = N[n]
    if not history:
        opts = {k: v for k,v in opts.items() if not k.startswith('-nonlinear_krylov_')}
    if m == 2:
        for k in ('-eon_outer_spmv', '-eon_outer_reuse', '-eon_outer_stream', '-nonlinear_krylov_spmm'):
            opts.pop(k, None)
    if initial:
        opts.update({'-nonlinear_inexact_newton':'true', '-nonlinear_forcing_guard':'true',
                     '-nonlinear_forcing_initial':str(initial), '-nonlinear_forcing_max':str(maximum),
                     '-nonlinear_forcing_gamma':'0.9', '-nonlinear_forcing_alpha':'1.5',
                     '-nonlinear_forcing_staged':'true' if n == 6 else 'false'})
    opts.update({'-fsi_matnest':str(m), '-nonlinear_correction_report':'true',
                 '-eon_outer_report':'true', '-fsi_power_audit_step':str(steps)})
    if diag:
        opts.update({'-pc_outer_trace':'true','-fsi_matnest_check':'true'})
    return opts


def plan():
    return dict(grids=GRIDS, grid_columns='cells dofs dt reuse short medium', ranks=64, threads=1,
                profiles={g:{c:profile(g,c,False,200) for c in CODES} for g in GRIDS},
                diagnostic_overlay={'-pc_outer_trace':'true','-fsi_matnest_check':'true','block_trace':True,
                                    'sample_pss':True}, power_audit='last step only', max_steps=200,
                smoke=[BASE]+MATRIX, short=[BASE]+NEWTON+MATRIX+['M*N*'],
                medium=[BASE,'M0N*','M*N0','M*N*'], production=['ABC','BCA','CAB'],
                pair=['AB','BA','AB'], solo=['A'], diagnostic='one per finalist',
                eta_guard='EW-II, gamma=.9, alpha=1.5. Fixed on stagnation, ordinal >=3 or non-staged decrease to 2% of first.',
                exclusions='Failed, skipped and exploratory trials archived. No physical equivalence threshold beyond model and Newton contracts.',
                admission='strict true residual and fields, no dropped step, unused option or fallback; '
                'EW final request must be fixed. End fields and histories are sensitivity comparisons. '
                'Select lowest wall per protocol. Medium <= 1.05 times baseline. Never rank diagnostics.',
                max_runs_per_grid=29, max_runs=58, slurm_hours=6, free_disk_gib=20, available_ram_gib=20,
                baseline_binary_sha256='6e50acb9ab3dcebc769be6b53f868268707f03d5083b5fdd3034c4a83315799d',
                allowed_fallback='verified Gram to reorthogonalization for dependent H4 vectors',
                short_only={'M0N6':'local RCR terminal request exceeded fixed tolerance'},
                reserved_cores=128, max_accepted_steps={'34':2306,'257':2030},
                matrix={'M0':'AIJ packed', 'M1':'AIJ packed / Nest P trace + AIJ diagonal setup',
                        'M2':'converted Nest A / AIJ P, standard MatMult and H4 images, no packed A',
                        'M3':'merged with M1, no native assembly claim'})


def preflight(root):
    require(shutil.disk_usage(str(root)).free > 65*GIB, 'insufficient NVMe space')
    files = {}
    for g,(cells, dofs, dt, reuse, short, medium) in GRIDS.items():
        folder = root/'inputs'/g
        parts = folder/'parts64'
        conf = json.loads((folder/'metric.json').read_text())
        require(conf['solver']['absolute_tolerance']==1e-10 and conf['solver']['relative_tolerance']==1e-6
                and conf['solver']['maximum_iterations']==20, 'unexpected Newton configuration')
        require(conf['fsi']['dt'] == dt and 'time_control' not in conf and 'restart' not in conf,
                'unexpected time integration')
        names = [conf['mesh'], conf['fsi']['domains']['solid_mesh'], conf['fsi']['initial_field_file']]
        require(all(Path(s).name == s for s in names), 'nonlocal input')
        manifest = dict(line.split(': ',1) for line in (parts/'manifest.yaml').read_text().splitlines())
        require(int(manifest['ranks'])==64 and int(manifest['global_cells'])==cells and
                len(list(parts.glob('rank_*.h5')))==64, 'wrong partition')
        for path in [folder/name for name in names+['metric.json']]+[parts/'manifest.yaml']+[
                parts/('rank_%d.h5'%r) for r in range(64)]:
            require(path.stat().st_size > 0, str(path))
            if path.suffix == '.h5':
                with path.open('rb') as f:
                    require(f.read(8)==b'\x89HDF\r\n\x1a\n', 'HDF5 header')
            files[str(path.relative_to(root))]=sha(path)
    return files


def replay(lines, grid, code, count):
    """Recompute every bound from the unmodified right-hand side, independent of printed ratios."""
    m, n = int(code[1]), int(code[-1])
    history, initial, cap = N[n]
    _, dofs, dt, _, _, _ = GRIDS[grid]
    steps = list(rows(lines, 'phase_step'))
    gates = list(rows(lines,'linear_residual'))
    clocks = list(rows(lines,'correction_time'))
    packs = list(rows(lines,'outer_pack'))
    reports = list(rows(lines,'solver_report'))
    fields = list(rows(lines,'field_residual'))
    require(len(steps)==len(reports)==count and len(fields)==4*count, 'missing Newton or field evidence')
    require(len(packs)==len(gates)==len(clocks)==sum(int(s['snes']) for s in steps)>0,
            'incomplete correction, timing or packing log')
    require(not any((s.startswith('Option left:') and 'source: code' not in s) or
                    s.startswith(('pc_rebuild_retry','linear_residual_unavailable','linear_iteration_limit',
                                  'linear_correction_retry')) for s in lines), 'unused option or attempted recovery')
    for d in fields:
        require(d['accepted']=='1' and 0 <= float(d['rms']) <= float(d['limit']) and
                0 <= float(d['constraint_max']) <= float(d['constraint_limit']), 'failed Newton field')
    setups = list(rows(lines,'trace_setup'))
    require(any(r['refresh']=='1' and int(r['nest'])==int(m==1) for r in setups),
            'missing trace setup or incorrect coupling source')
    updates = list(rows(lines,'nest_update'))
    if m:
        require(len(list(rows(lines,'nest_block'))) >= 13 and updates and (m!=2 or len(updates)>=len(gates))
                and all(int(u['mode'])==m and float(u['check'])<=1e-11 for u in updates)
                and 0<=float(updates[0]['check'])<=1e-11, 'MatNest equivalence/refresh')
    else:
        require(not updates, 'unexpected nest')
    pos=0
    exploratory=False
    for step,(s, report) in enumerate(zip(steps,reports),1):
        require(int(s['step'])==step and int(s['attempts'])==1 and math.isclose(float(s['dt']),dt) and
                math.isclose(float(s['time']),dt*step,rel_tol=1e-11) and int(report['dofs'])==dofs and
                int(report.get('krylov_history',0))==history and
                int(report.get('krylov_retain_on_refresh',0))==int(bool(history)), 'time, layout or H4')
        require(report['ksp']=='eon_arnoldi' and report['domain_rejections']=='0'
                and int(report.get('krylov_spmm',0))==int(bool(history and m!=2))
                and int(report.get('krylov_spmm_fallbacks',0))==0, 'unexpected linear kernel or domain failure')
        require(int(report['snes_reason'])>0 and int(report['ksp_reason'])>0 and
                int(report['pc_rebuild_retries'])==0 and math.isfinite(float(s['initial_norm'])) and
                0<=float(s['residual'])<=max(1e-10,1e-6*float(s['initial_norm'])),
                'unverified original Newton residual or reused solve retry')
        require({f['name'] for f in fields[4*step-4:4*step]}=={'velocity','pressure','structure','mesh'},
                'field coverage')
        previous, first, its, strict = 0., 0., 0, False
        for k in range(1,int(s['snes'])+1):
            d,t,pack=gates[pos],clocks[pos],packs[pos]
            pos+=1
            rhs, norm=float(d['rhs_norm']),float(d['norm'])
            require(all(int(x['step'])==step and int(x['newton'])==k and int(x['pc_attempt'])==1
                        for x in (d,t)) and d['attempt']=='1' and int(d['ksp_reason'])>0 and
                    int(d['history'])==history and int(d['forcing'])==int(bool(initial))==int(d['guard'])
                    and int(d['staged'])==int(n==6) and int(pack['packed'])==int(m!=2)
                    and d['A']==('nest' if m==2 else 'mpiaij') and d['P']==('nest' if m==1 else 'mpiaij'),
                    'unexpected path, retry or fallback')
            if k==1:
                first=rhs
            eta=1e-9
            if initial:
                strict = strict or k>=3 or (previous>0 and rhs>=.9*previous) or (
                    n!=6 and k>1 and rhs<=.02*first)
                if not strict and rhs>0:
                    eta=max(1e-9,min(cap,.9*(rhs/previous)**1.5 if previous else initial))
                    if n==6 and k==2:
                        eta=min(1e-4,eta)
            previous=rhs
            dynamic, fixed = max(1e-12,eta*rhs),max(1e-12,1e-9*rhs)
            require(math.isfinite(rhs) and rhs>=0 and 0<=norm<=dynamic and
                    math.isclose(float(d['requested_rtol']),eta,rel_tol=1e-12)
                    and float(d['requested_atol'])==1e-12 and math.isclose(float(d['limit']),dynamic)
                    and math.isclose(float(d['fixed_ratio']),norm/fixed) and
                    math.isclose(float(d['ratio']),norm/dynamic), 'true residual or EW-II replay')
            its+=int(d['ksp_iterations'])
            if k==int(s['snes']) and eta>1e-9:
                exploratory=True
        require(its==int(s['ksp']), 'iteration mismatch')
    return dict(gram_qr_fallbacks=sum(int(r.get('krylov_gram_fallbacks',0)) for r in reports),
                h4_spmm_calls=sum(int(r.get('krylov_spmm_calls',0)) for r in reports),
                pack_update_s=sum(float(p['prepare_seconds']) for p in packs),
                compact_setup_s=sum(float(t['coupling_seconds']) for t in setups),
                split_setup_s=sum(float(t['split_seconds']) for t in setups),
                exploratory=exploratory, peak_fixed=max(float(d['fixed_ratio']) for d in gates),
                over_fixed=sum(float(d['fixed_ratio'])>1 for d in gates),
                worst_field={name:max(float(f['rms']) for f in fields if f['name']==name)
                             for name in ('velocity','pressure','mesh','structure')},
                nest_updates=len(updates), nest_graphs=sum(int(u['graph']) for u in updates),
                nest_extract_s=sum(float(u['extract_seconds']) for u in updates),
                nest_publish_s=sum(float(u['publish_seconds']) for u in updates))


def interleave(winners):
    if len(winners)==1:
        return [winners]
    if len(winners)==2:
        return [winners,winners[::-1],winners]
    return [winners[i:]+winners[:i] for i in range(3)]


def run_child(cmd, path, timeout):
    with path.open('xb') as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            if proc.wait(timeout=timeout):
                raise RuntimeError('launcher failed, see '+str(path))
        finally:
            if proc.poll() is None:
                proc.terminate()  # run.py owns the separate MPI process group
                try:
                    proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()


def ranks_for(exe):
    for pid in os.listdir('/proc'):
        if pid.isdigit():
            try:
                if os.readlink('/proc/'+pid+'/exe')==str(exe):
                    yield int(pid)
            except OSError:
                pass


def cleanup(exe):
    # The executable is unique to this one batch directory. Never target a user or a program name.
    for sig in (signal.SIGTERM,signal.SIGKILL):
        live=list(ranks_for(exe))
        if not live:
            return
        for pid in live:
            try:
                if os.readlink('/proc/%d/exe'%pid)==str(exe):
                    os.kill(pid,sig)
            except (FileNotFoundError,ProcessLookupError):
                pass
        time.sleep(2)
    if list(ranks_for(exe)):
        raise SystemExit('orphaned ranks, aborting allocation')


def audit(path, ref, parts, n):
    force=interface_load(path,n,64,parts)
    save(path/'force.json',force)
    require(force['constraint_status']=='ok' and force['free_status']=='ok','incomplete reaction evidence')
    result=compare(SimpleNamespace(reference=ref,candidate=path,steps=n,interval=n,interface=True,
                                   stem='sol',ranks=64,candidate_ranks=64))
    base=json.loads((ref/'force.json').read_text())
    result['force']={key:metrics(np.atleast_1d(base[key]),np.atleast_1d(force[key])) for key in
                     ('reaction','reaction_l2','free_net','free_net_l2','free_normalized')}
    save(path/'accuracy.json',result)
    for k in ('velocity','displacement','mesh_velocity'):
        require(k in result['interface'],'missing interface '+k)
    return dict(free_normalized=force['free_normalized'], reaction_l2=force['reaction_l2'])


class Batch:
    def __init__(self, root, binary, deadline):
        self.root=root
        self.binary=binary
        self.deadline=deadline
        self.log=[]
        self.exe=(root/'solver').resolve()
        self.folder=root/'trials'
        self.folder.mkdir()

    def trial(self,grid,stage,code,n,ref=None,repeat=0,skip=None):
        require(1<=n<=200 and code in CODES and len(self.log)<58,'batch limit')
        label='%s-%s-%d-%s'%(grid,stage,repeat,code)
        directory=self.folder/label
        directory.mkdir()
        path=directory/'output'
        data=dict(grid=grid,stage=stage,code=code,steps=n,repeat=repeat,protocol=protocol(code),
                  trial=label,status='running',reference=ref['trial'] if ref else label)
        self.log.append(data)
        def persist():
            save(directory/'status.json',data)
            save(self.root/'progress.json',self.log)
        persist()
        print('TRIAL',label,n,flush=True)
        try:
            if skip:
                data.update(status='skipped',reason=skip)
                return None
            reference=self.folder/ref['trial']/'output' if ref else path
            parts=self.root/'inputs'/grid/'parts64'
            diag=stage in ('smoke','diagnostic')
            opts=profile(grid,code,diag,n)
            config=directory/'profile.opts'
            atomic(config,''.join(k+' '+str(v)+'\n' for k,v in sorted(opts.items())))
            data['profile_sha256']=sha(config)
            limit=min(300+n*(3 if grid=='34' else 10),int(self.deadline-time.time())-240)
            require(limit>120 and shutil.disk_usage(str(directory)).free>25*GIB, 'time or disk budget')
            history=N[int(code[-1])][0]
            cmd=[sys.executable,str(HERE/'run.py'),grid,str(self.exe),str(parts.parent/'metric.json'),
                 str(parts),str(path),'--steps',str(n),'--profile',str(config),'--ranks','64',
                 '--reuse',str(GRIDS[grid][3]),'--history',str(history),'--batch-timeout',str(limit)]
            if history:
                cmd+=['--retain']
            if diag:
                cmd+=['--block-trace','--sample-pss']
            save(directory/'command.json',cmd)
            try:
                run_child(cmd,directory/'launcher.log',limit+55)
            finally:
                cleanup(self.exe)
            info=json.loads((path/'run.json').read_text())
            require(info['exe_sha256']==self.binary and info['steps']==n and info['max_ranks']==64,
                    'changed binary or ranks')
            command=info['command']
            require(all(k in command and command[command.index(k)+1]==v for k,v in opts.items()),
                    'overridden option')
            lines=(path/'run.log').read_text(errors='replace').splitlines()
            data.update(replay(lines,grid,code,n))
            data.update(audit(path,reference,parts,n))
            if data['exploratory']:
                data.update(status='exploratory',reason='terminal eta exceeded fixed tolerance')
                return None
            meta=read(path,protocol(code))
            require(meta['wall_s']>0,'invalid wall time')
            data.update(meta,protocol=protocol(code),sampled_pss_kib=info['sampled_pss_kib'],
                        rank_peak_kib=info['rank_peak_kib'])
            if diag:
                detail,trace=parse(path,protocol(code))
                save(path/'trace.json',dict(meta=detail,steps=trace))
            data['status']='passed'
            return data
        except Exception as error:
            data.update(status='failed',reason=str(error)[:600])
            atomic(directory/'exception.log',traceback.format_exc())
            return None
        finally:
            if data['status']=='running':
                data.update(status='interrupted',reason='allocation or process terminated')
            persist()
            print('RESULT',label,data['status'],data.get('reason',''),flush=True)

    def grid(self,g):
        short,medium=GRIDS[g][-2:]
        def run(*args,**kwargs):
            return self.trial(g,*args,**kwargs)
        def best(records):
            valid=[r for r in records if r]
            return min(valid,key=lambda r:r['wall_s']) if valid else None
        def stop(stage):
            run('dependency',BASE,1,skip='invalid '+stage+' reference, remaining comparisons disabled')
        smoke=run('smoke',BASE,2)
        if not smoke:
            return stop('smoke')
        eligible={c:run('smoke',c,2,smoke) for c in MATRIX}
        baseline=run('short',BASE,short)
        if not baseline:
            return stop('short')
        results={c:run('short',c,short,baseline,skip=None if eligible.get(c,True) else 'smoke failed')
                 for c in NEWTON+MATRIX}
        newton=best([results[c] for c in NEWTON[1:] if c!='M0N6'])
        if results['M0N6']:
            results['M0N6']['not_promoted']='local RCR relaxed terminal correction'
        matrix=best([results[c] for c in MATRIX])
        both=None
        if newton and matrix:
            code=matrix['code'][:2]+newton['code'][2:]
            both=run('short',code,short,baseline)
        baseline=run('medium',BASE,medium)
        if not baseline:
            return stop('medium')
        candidates=[]
        validated={}
        missing=[role for role,item in zip(('N*','M*','M*N*'),(newton,matrix,both)) if not item]
        if missing:
            save(self.root/('skipped-'+g+'.json'),dict(roles=missing,reason='no qualified short parent'))
        for role,record in zip(('N*','M*','M*N*'),(newton,matrix,both)):
            if not record:
                continue
            code=record['code']
            dep=role=='M*N*' and not all(validated.values())
            result=run('medium',code,medium,baseline,skip='parent failed medium' if dep else None)
            validated[code]=bool(result)
            if result and result['wall_s']<=1.05*baseline['wall_s']:
                candidates.append(result)
            elif result:
                result['not_promoted']='more than 5% slower'
        winners=[BASE]
        for p in ('fixed','ew2'):
            winner=best([r for r in candidates if r['protocol']==p])
            if winner:
                winners.append(winner['code'])
        save(self.root/('selection-'+g+'.json'),
             dict(newton=newton and newton['code'],matrix=matrix and matrix['code'],
                  interaction=both and both['code'],medium=validated,orders=interleave(winners)))
        reference=None
        invalid=set()
        for i,order in enumerate(interleave(winners),1):
            for code in order:
                result=run('formal',code,200,reference,i,skip='prior formal failure' if code in invalid else None)
                if not result:
                    if code==BASE:
                        return stop('formal')
                    invalid.add(code)
                if reference is None:
                    reference=result
        for code in winners:
            run('diagnostic',code,short,next(d for d in self.log if d['trial']==g+'-short-0-'+BASE),
                skip='failed formal' if code in invalid else None)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('plan','check','run','report'))
    parser.add_argument('root',type=Path)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.action=='plan':
        require(not (root/'submitted').exists() and not (root/'job-lock').exists(), 'locked manifest')
        save(root/'manifest.json',plan())
        save(root/'inputs.json',preflight(root))
        return
    if args.action=='report':
        finish(root,json.loads((root/'progress.json').read_text()),atomic,save)
        return
    require(json.loads((root/'manifest.json').read_text())==json.loads(json.dumps(plan())),'manifest drift')
    require(json.loads((root/'inputs.json').read_text())==preflight(root),'input drift')
    if args.action=='check':
        return
    require(os.environ.get('SLURM_JOB_ID') and os.environ.get('SLURM_NTASKS')=='128','requires exclusive 128-core allocation')
    require(not list(ranks_for((root/'solver').resolve())), 'unexpected active ranks')
    def interrupt(sig, frame):
        raise SystemExit(128+sig)
    for sig in (signal.SIGINT,signal.SIGTERM):
        signal.signal(sig,interrupt)
    batch=Batch(root,sha(root/'solver'),int(os.environ['BATCH_DEADLINE']))
    try:
        for grid in GRIDS:
            try:
                batch.grid(grid)
            except Exception:
                atomic(root/('failure-'+grid+'.log'),traceback.format_exc())
                batch.log.append(dict(grid=grid,trial=grid+'-driver',status='failed',reason='driver exception'))
    finally:
        cleanup(batch.exe)
        finish(root,batch.log,atomic,save)
    if any(d['status'] in ('failed','interrupted') for d in batch.log):
        raise SystemExit(2)


if __name__=='__main__':
    main()
