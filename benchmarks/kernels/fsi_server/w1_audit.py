"""Validate matched, current-J pressure actions separately from performance trials."""
import gzip
import hashlib
import math
import os
import sys
from collections import defaultdict
from statistics import median
from bipn_study import run_trial
from w1_study import BASE, LAYOUT, METHODS, profile, settings, checker
from matrix_batch import ROOT, load, save, sha, atomic, label
from matrix_plan import GRID, require
from newton_report import table
from summarize import rows


def plan():
    out = []
    for g in GRID:
        w = (g,'audit','M0N4Audit',200,LAYOUT,0)
        out.append(dict(task=list(w),trial=label(w),options=profile(g,w[2],w[3],w[1])))
    return out


def assess(lines, interval, grid):
    refs = list(rows(lines,'joint_reference'))
    values = list(rows(lines,'joint_schur'))
    index, cases = {}, defaultdict(dict)
    for r in refs:
        i, probe = int(r['correction']), r['probe']
        require(i > 0 and i not in index and (i-1)%interval == 0 and probe in ('output','holdout'),
                'duplicate or mistimed sample')
        require(int(r['source_correction']) == (i-1 if probe=='output' else 0) and
                r['velocity'] == ('defect' if grid=='34' else 'lump') and int(r['scaled']) == 1,
                'wrong sample')
        index[i] = r
        if int(r['valid']):
            require(r['status']=='ok' and int(r['reason'])>0 and 0 <= float(r['true_rel']) <= 1.e-8
                    and 0 < float(r['reference']) < math.inf and 0 <= float(r['held_rel']) < math.inf,
                    'invalid reference')
    require(1 in index and index[1]['probe']=='holdout','missing startup probe')
    for x in values:
        i, a = int(x['correction']), x['method']
        require(i in index and x['probe']==index[i]['probe'] and x['valid']==index[i]['valid']=='1'
                and a in METHODS and a not in cases[i], 'unpaired action')
        lump, defect, steps, weight = settings(grid,a)[:4]
        require(int(x['wall_steps'])==steps and float(x['omega'])==.4 and float(x['wall_weight'])==weight
                and float(x['velocity_weight'])==lump+defect and 0 <= float(x['schur_rel']) < math.inf,
                'method drift')
        cases[i][a] = x
    require(set(cases)=={i for i in index if index[i]['valid']=='1'}, 'missing comparison')
    for group in cases.values():
        require(set(group)==set(METHODS), 'missing method')
        b = float(group['PackSolo']['schur_rel'])**2
        for x in group.values():
            e = float(x['schur_rel'])**2
            require(abs(b-e-float(x['gain'])) <= 2.e-12*max(b,e,1.e-30), 'gain mismatch')
    outputs = [i for i,r in index.items() if r['probe']=='output']
    valid = [i for i in outputs if i in cases]
    scores = []
    if valid:
        for method in METHODS:
            errors = [float(cases[i][method]['schur_rel']) for i in valid]
            gains = [float(cases[i][method]['gain']) for i in valid]
            scores.append(dict(grid=grid, method=method, count=len(valid), median_rel=median(errors),
                               max_rel=max(errors), median_gain=median(gains), improved=sum(x>0 for x in gains),
                               held_median=median(float(index[i]['held_rel']) for i in valid),
                               worst_reference=max(float(index[i]['true_rel']) for i in valid)))
    return refs, values, dict(outputs=len(outputs), valid_outputs=len(valid), scores=scores,
                              invalid=len(index)-len(cases), holdout=len(index)-len(outputs),
                              corrections=sorted(index))


def run(g):
    require(load(ROOT/'audit-plan.json')==plan() and os.environ['SLURM_NTASKS']=='128','audit plan')
    item=next(t for t in plan() if t['task'][0]==g)
    ready=load(ROOT/'ready.json')
    require(sha(ROOT/'solver')==ready['sha256'],'binary')
    w=tuple(item['task'])
    d=ROOT/'trials'/item['trial']
    rec=run_trial(w,ready,[],set(),profile,checker(g),(BASE,LAYOUT))
    dest=ROOT/'report'
    dest.mkdir(exist_ok=True)
    prefix=g+'-audit-'
    raw=d/'output'/'run.log'
    ok=False
    try:
        lines=raw.read_text(errors='replace').splitlines()
        with gzip.open(str(dest/(prefix+'events.txt.gz')),'wt',encoding='utf-8') as out:
            for x in lines:
                if x.startswith(('joint_','schur_lump ','phase_step ','linear_residual ','field_residual ')):out.write(x+'\n')
        # Save raw records even if some references are excluded.
        for key in ('joint_reference','joint_schur','joint_impedance'):
            table(dest/(prefix+key+'.csv'),list(rows(lines,key)),atomic)
        refs,comp,details=assess(lines,int(item['options']['-pc_trace_audit_interval']),g)
        rec.update(probes=details)
        require(rec['status']=='passed' and rec['reference']==label((g,'formal',BASE,200,LAYOUT,1)),
                'incomplete audit trajectory')
        require(sha(d/'profile.opts')==hashlib.sha256(''.join('%s %s\n'%k for k in
                sorted(item['options'].items())).encode()).hexdigest(),'audit profile drift')
        ac=load(d/'output'/'accuracy.json')
        rec['fields']={r+'/'+k:v['relative_l2'] for r,b in ac['snapshots']['final'].items()
                       for k,v in b['fields'].items()}
        gates=lambda L:[(v['step'],v['newton'],v['ksp_iterations']) for v in rows(L,'linear_residual')]
        trace = ROOT/'trials'/rec['reference']/'output'/'run.log'
        if trace.exists():
            base=trace.read_text(errors='replace').splitlines()
        else:
            with gzip.open(str(trace)+'.gz','rt',errors='replace') as handle:
                base=handle.read().splitlines()
        rec['same_iterations']=gates(lines)==gates(base)
        rec['corrections']=len(gates(lines))
        require(details['corrections']==list(range(1,rec['corrections']+1,
                int(item['options']['-pc_trace_audit_interval']))),'incomplete audit schedule')
        require(details['valid_outputs']>0,'no valid samples')
        ok=True
    except Exception as err:
        rec['audit_error']=repr(err)[:400]
    rec['audit_ok']=ok
    save(dest/(prefix+'summary.json'),rec)
    print(g,'audit',ok,rec.get('probes'),rec.get('audit_error'))
    require(ok,'inspect audit records')



def finish():
    dest = ROOT/'report'
    scores, status = [], {}
    text = ['## 压力 Schur 补同状态诊断', '',
            '两条独立轨迹均采用 PackSolo，不参与计时。每个样本共用当前切线、历史压力输出与阻抗。'
            '以完全耦合非压力块的参考作用为分母，误差取二范数比。仅计入参考求解原方程相对残差不超过 1e-8 '
            '的历史输出。启动探针、缺失输出的替代探针和失败样本单列。', '',
            'PackSolo 行为当前切线重建，保留矩阵列为线上已复用算子的误差。正收益表示相对重建基准的误差平方减小。'
            '结构粗空间只改变结构预条件器，表中按相同的压力算子归组。', '']
    for g in GRID:
        path = dest/(g+'-audit-summary.json')
        rec = load(path) if path.is_file() else {}
        ok = bool(rec.get('audit_ok'))
        status[g] = ok
        if not ok:
            text.append(g+' 万诊断未通过，详见诊断回执和原始日志。')
            continue
        detail = rec['probes']
        scores.extend(detail['scores'])
        text.append(('{} 万有效历史输出 {}/{}，替代探针 {}，无效参考 {}，'
                     '与首轮基线迭代序列{}。').format(g,detail['valid_outputs'],detail['outputs'],
                     detail['holdout'],detail['invalid'],'相同' if rec['same_iterations'] else '有差异'))
    table(dest/'schur.csv',scores,atomic)
    save(dest/'schur.json',dict(accepted=status, scores=scores))
    text.extend(['','|网格|压力算子|样本|中位误差|最大误差|保留矩阵中位误差|中位平方收益|改善次数|最大参考残差|',
                 '|---|---|---:|---:|---:|---:|---:|---:|---:|'])
    text.extend(('|{grid}|{method}|{count}|{median_rel:.6g}|{max_rel:.6g}|{held_median:.6g}|'
                 '{median_gain:.6g}|{improved}|{worst_reference:.3g}|').format(**v) for v in scores)
    main = dest/'report.md'
    prefix = main.read_text(encoding='utf8') if main.exists() else ''
    atomic(main,prefix+'\n'+'\n'.join(text)+'\n')
    require(all(status.values()),'missing audit')


if __name__ == '__main__':
    if sys.argv[1:]==['plan']:
        save(ROOT/'audit-plan.json',plan())
    elif sys.argv[1:]==['finish']:
        finish()
    else:
        run(sys.argv[1])
