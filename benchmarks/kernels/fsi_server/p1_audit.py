"""Isolated Schur-action replays. No timing is read from these trajectories."""
import gzip
import hashlib
import math
import os
import sys
from statistics import median
from bipn_study import run_trial
from matrix_batch import ROOT, atomic, label, load, save, sha
from matrix_plan import GRID, require
from newton_report import table
from p1_study import BASE, LAYOUT, audit_plan, evidence, profile
from summarize import rows


def assess(lines, interval):
    gates=list(rows(lines,'linear_residual'))
    probes=list(rows(lines,'live_schur'))
    require(gates and [int(x['correction']) for x in probes]==list(range(1,len(gates)+1,interval)),
            'missing or duplicate Schur probe')
    valid=[]
    for x in probes:
        c=int(x['correction'])
        out=x['probe']=='output'
        require(x['probe'] in ('holdout','output') and (not out or c>1)
                and int(x['source'])==(c-1 if out else 0) and 0<=int(x['age'])<c
                and int(x['generation'])>0 and x['valid'] in ('0','1'),'bad direction or age')
        if out:
            source=gates[c-2]
            x.update(src_step=int(source['step']),src_newton=int(source['newton']),
                     src_rtol=float(source['requested_rtol']))
        if x['valid']=='0':
            continue
        require(x['status']=='ok' and int(x['reason'])>0 and 0<=float(x['true_rel'])<=1e-8
                and 0<float(x['reference'])<math.inf and all(0<=float(x[k])<math.inf
                for k in ('held_rel','refreshed_rel','seconds')),'reference residual or action')
        if out:
            valid.append(x)
    require(valid,'no qualified pressure directions')
    old=[float(x['held_rel']) for x in valid]
    fresh=[float(x['refreshed_rel']) for x in valid]
    delta=[a-b for a,b in zip(old,fresh)]
    return probes,dict(corrections=len(gates),samples=len(valid),
          invalid=sum(x['valid']=='0' for x in probes),holdout=sum(x['probe']=='holdout' for x in probes),
          held_median=median(old),held_max=max(old),fresh_median=median(fresh),median_gap=median(delta),
          improved=sum(d>1.e-12 for d in delta),worst_ref=max(float(x['true_rel']) for x in valid))


def early(lines):
    gates=list(rows(lines,'linear_residual'))
    data=list(rows(lines,'early_krylov'))
    require(gates and len(gates)==len(data),'missing early residual trace')
    totals={}
    for index,(gate,z) in enumerate(zip(gates,data),1):
        its=int(gate['ksp_iterations'])
        z.update(correction=index,step=int(gate['step']),newton=int(gate['newton']),
                 rtol=float(gate['requested_rtol']),its=its)
        require(all(math.isfinite(float(z[k])) and float(z[k])>=0 for k in
                    ('initial','post','local','wait','remote')),'nonfinite stage metric')
        require(not its or 0<=float(z['unit_defect'])<math.inf,'invalid first direction')
        for i in (1,5,10):
            r=float(z['r%d'%i])
            t=float(z['t%d'%i])
            if its<i:
                require(r==t==-1.,'unexpected marker after convergence')
                continue
            require(0<=r<math.inf and 0<t<math.inf,'missing true residual')
            if r>0:
                z['rate%d'%i]=-math.log(r)/t
    for k in ('post','local','wait','remote'):
        totals[k+'_s']=sum(float(z[k]) for z in data)
    for k in ('unit_defect','r1','r5','r10','rate5','rate10'):
        values=[float(z[k]) for z in data if k in z and (k.startswith('rate') or float(z[k])>=0)]
        totals[k+'_median']=median(values) if values else None
        totals[k+'_count']=len(values)
    return data,totals


def trace(path):
    if path.exists():
        return path.read_text(errors='replace').splitlines()
    with gzip.open(str(path)+'.gz','rt',errors='replace') as fp:
        return fp.read().splitlines()


def audit(item, ready, checked):
    w=tuple(item['task'])
    g,_,code,n,layout,_=w
    f=ROOT/'trials'/item['trial']
    control=label((g,'formal',BASE,n,layout,1))
    matched=label((g,'formal',code,n,layout,1))
    rec=dict(grid=g,code=code,trial=item['trial'],ok=False)
    dest=ROOT/'report'
    stem=g+'-'+code+'-audit'
    try:
        for name in {control,matched}:
            require(load(ROOT/'trials'/name/'status.json')['status']=='passed','missing formal control')
        require(load(ROOT/'refs'/(g+'-200.json'))['trial']==control,'changed reference')
        result=run_trial(w,ready,[],checked,profile,
                         lambda L,a,_:evidence(g,L,a,True),(BASE,LAYOUT))
        rec['trajectory']=result
        lines=trace(f/'output'/'run.log')
        with gzip.open(str(dest/(stem+'.txt.gz')),'wt',encoding='utf-8') as out:
            for line in lines:
                if line.startswith(('live_schur ','early_krylov ','selective_refresh ','linear_residual ',
                                    'phase_step ','field_residual ','ale_budget ','ale_compact ')):
                    out.write(line+'\n')
        table(dest/(stem+'.csv'),list(rows(lines,'live_schur')),atomic)
        require(result['status']=='passed' and result['reference']==control and
                result['binary']==ready['sha256'] and result['job']==os.environ['SLURM_JOB_ID'],
                'unsuccessful diagnostic run')
        require(sha(f/'profile.opts')==hashlib.sha256(''.join('%s %s\n'%v for v in
                 sorted(item['options'].items())).encode()).hexdigest(),'audit profile drift')
        probes,metrics=assess(lines,int(item['options']['-pc_trace_audit_interval']))
        table(dest/(stem+'.csv'),probes,atomic)
        trajectory,stages=early(lines)
        table(dest/(stem+'-early.csv'),trajectory,atomic)
        metrics.update(stages)
        def sequence(ls):
            return [(z['step'],z['newton'],z['ksp_iterations']) for z in rows(ls,'linear_residual')]
        ref=trace(ROOT/'trials'/matched/'output'/'run.log')
        metrics['same_iterations']=sequence(lines)==sequence(ref)
        ac=load(f/'output'/'accuracy.json')
        rec['fields']={r+'/'+k:v['relative_l2'] for r,b in ac['snapshots']['final'].items()
                       for k,v in b['fields'].items()}
        rec.update(ok=True,metrics=metrics)
    except Exception as exc:
        rec['error']=repr(exc)[:500]
    save(dest/(stem+'.json'),rec)
    print(item['trial'],rec['ok'],rec.get('metrics'),rec.get('error'),flush=True)
    return rec['ok']


def finish():
    target=ROOT/'report'
    scores=[]
    failed=[]
    for item in audit_plan():
        g,_,code,n,layout,_=item['task']
        f=target/(g+'-'+code+'-audit.json')
        if f.exists():
            rec=load(f)
            if rec.get('ok') and rec['trial']==item['trial']:
                scores.append(dict(grid=g,code=code,**rec['metrics']))
                continue
        failed.append(item['trial'])
    table(target/'schur.csv',scores,atomic)
    save(target/'schur.json',dict(scores=scores,failed=failed))
    p=target/'report.md'
    lines=['','## 独立诊断的压力 Schur 补作用误差','',
           '每个配置沿自身轨迹采样，跨配置的压力方向可能不同。每个样本内保留矩阵与仅更新速度及压力项的矩阵'
           '共用当前切线、界面项、历史压力方向和非压力块参考解。原方程参考残差超过 1e-8 或未收敛的样本不评分。'
           '表中误差为二范数比，保留值减更新值为正表示更新有利。仅输出历史参与评分，启动探针单列于明细。','',
           '|网格|配置|有效|失效|保留中位|保留最大|更新中位|差中位|改善个数|最大参考残差|与首轮迭代序列相同|',
           '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|']
    lines.extend(('|{grid}|{code}|{samples}|{invalid}|{held_median:.6g}|{held_max:.6g}|{fresh_median:.6g}|'
                  '{median_gap:.5g}|{improved}|{worst_ref:.3g}|{same_iterations}|').format(**v) for v in scores)
    lines.extend(['','### 早期 FGMRES 与切线乘法诊断','',
        '残差按本次初始残差归一化，仅统计实际到达该次迭代的校正。阶段秒数为逐次求解各秩最大值之和，'
        '包含诊断扰动，不参与正式计时与排名。明细和每秒对数残差降幅见各组 early.csv。','',
        '|网格|配置|单位方向缺陷|第 1 步|第 5 步|第 10 步|发起|本地|等待|远端|',
        '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|'])
    for v in scores:
        keys=['unit_defect_median','r1_median','r5_median','r10_median','post_s','local_s','wait_s','remote_s']
        lines.append('|'+v['grid']+'|'+v['code']+'|'+'|'.join(
            'NA' if v[k] is None else '%.5g'%v[k] for k in keys)+'|')
    if failed:
        lines.append('未通过诊断的任务为 '+', '.join(failed))
    atomic(p,(p.read_text(encoding='utf8') if p.is_file() else '')+'\n'.join(lines)+'\n')
    require(not failed,'see diagnostic failures')


if __name__=='__main__':
    require(os.environ.get('SLURM_NTASKS')=='128' and load(ROOT/'audit-plan.json')==audit_plan(),
            'allocation or audit plan')
    (ROOT/'report').mkdir(exist_ok=True)
    if sys.argv[1:] == ['finish']:
        finish()
    else:
        g=sys.argv[1]
        ready=load(ROOT/'ready.json')
        require(g in GRID and sha(ROOT/'solver')==ready['sha256'] and
                sha(ROOT/'partitions.json')==ready['partitions'],'invalid diagnostic input')
        checked=set()
        results=[audit(t,ready,checked) for t in audit_plan() if t['task'][0]==g]
        require(results and all(results),'inspect pressure diagnostics')
