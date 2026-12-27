"""Offline report even if a predecessor never created its trial directory."""
import csv
import gzip
import html
import json
import os
import statistics as st
import subprocess
import traceback
from collections import defaultdict
from pathlib import Path

from matrix_plan import CORE,GRID,JOBS,fixed
from newton_batch import atomic,save,sha
from newton_report import table,leaves,stats
from summarize import rows

ROOT=Path.cwd()


def readfile(f,default):
    try:
        return json.loads(f.read_text())
    except (OSError,ValueError):
        return default


def timing(detail,folder,record):
    label=record['trial']
    ranks=record['ranks']
    times=defaultdict(lambda:defaultdict(float))
    calls=defaultdict(lambda:defaultdict(int))
    for rank in range(ranks):
        path=folder/('rank.%d.log'%rank)
        archive=path.with_name(path.name+'.gz')
        if path.is_file():
            lines=path.read_text(errors='replace').splitlines()
        elif archive.is_file():
            with gzip.open(str(archive),'rt',errors='replace') as stream:
                lines=stream.read().splitlines()
        else:
            continue
        for d in rows(lines,'outer_trace'):
            for name in ('spmv','dot','update','norm','scale','reduce'):
                times['outer_'+name][rank]+=float(d[name])
                if name+'_calls' in d:
                    calls['outer_'+name][rank]+=int(d[name+'_calls'])
        for d in rows(lines,'block_trace'):
            key=d['prefix']+'.'+d['role']
            times[key][rank]+=float(d['inclusive'])
            times[key+'.self'][rank]+=float(d['self'])
            if 'calls' in d:
                calls[key][rank]+=int(d['calls'])
        for d in rows(lines,'icc_cost'):
            for key in ('factor_s','triangular_s'):
                times[d['prefix']+'.'+key][rank]+=float(d[key])
        for d in rows(lines,'ale_level'):
            for name in ('down','up','residual','restriction','interpolation','coarse','waitall','allgatherv'):
                key=record.get('mg_field','unknown')+'.level'+d['index']+'.'+name
                times[key][rank]+=float(d[name])
    for key,samples in sorted(times.items()):
        avg=st.mean(samples.values())
        counts=calls.get(key,{})
        detail['krylov' if key.startswith('outer_') else 'blocks'].append(
            dict(trial=label,scope=record['stage'],metric=key,sampled_ranks=len(samples),
                 min_calls=min(counts.values()) if len(counts)==ranks else None,
                 max_calls=max(counts.values()) if len(counts)==ranks else None,
                 max_s=max(samples.values()),mean_s=avg,imbalance=max(samples.values())/avg if avg else None))
    if record['stage']=='diagnostic' and not any('.level' in k for k in times):
        detail['coverage'].append(dict(trial=label,item=record.get('mg_field','AMG'),reason='no level profiler evidence'))


def report(packed=False,n4=False):
    if n4:
        from n4_plan import CORE,JOBS,fixed,schedule
        import n4_report
    elif packed:
        from packed_plan import CORE,JOBS,fixed,TARGET
    else:
        from matrix_plan import CORE,JOBS,fixed
    dest=ROOT/'report'
    dest.mkdir(exist_ok=True)
    files={name:[] for name in ('statistics','accuracy','forcing','refresh','krylov','blocks','memory',
           'failures','ranking','trials','coverage','ordinals','contrasts','phase_step','phase_total','solver_report',
           'fields','kernels','mass','jobs','history','cpu')}
    ids=readfile(ROOT/'job_ids.json',{})
    if ids:
        try:
            result=subprocess.check_output(['sacct','-nXP','-j',','.join(str(v) for v in ids.values()),
                '-o','JobID,State,ElapsedRaw,AllocCPUS,TotalCPU,ExitCode'],timeout=20).decode()
            atomic(dest/'accounting.txt',result)
            for line in result.splitlines():
                job,state,elapsed,cpus,cpu,exitcode=line.split('|')[:6]
                days,_,hms=cpu.rpartition('-')
                seconds=float(days or 0)*86400
                for j,v in enumerate(reversed(hms.split(':'))):
                    seconds+=float(v)*60**j
                files['jobs'].append(dict(job=job,state=state,elapsed=elapsed,alloc=cpus,total_cpu=cpu,exit=exitcode,
                    efficiency=seconds/(float(elapsed)*int(cpus)) if seconds and int(elapsed) else None))
        except Exception as e:
            files['coverage'].append(dict(item='sacct',reason=str(e)))
    from matrix_batch import label
    expected=set()
    for i in range(1,len(JOBS)-1):
        selected=readfile(ROOT/('selected-%02d.json'%i),[])
        expected.update(label(w) for w in selected)
        if not (ROOT/('done-%02d.json'%i)).is_file():
            files['failures'].append(dict(trial=JOBS[i],status='incomplete',reason='stage did not finish'))
    if not (ROOT/'ready.json').exists():
        files['failures'].append(dict(trial='build',status='incomplete',reason='missing build receipt'))
    for g in GRID:
        expected.update(label((g,s,c,n,p,0)) for _,s,c,n,p in fixed(g))
        expected.update(label((g,'formal',c,200,'P128',rep)) for c in CORE for rep in (1,2,3))
    if n4:
        expected.update(label(w) for j in range(1,len(JOBS)-1) for w in schedule(j))
    groups=defaultdict(list)
    for name in sorted(expected):
        trial=ROOT/'trials'/name
        folder=trial/'output'
        rec=readfile(trial/'status.json',dict(status='not_run',trial=name,reason='upstream admission or job failure'))
        files['trials'].append(rec)
        if rec['status']!='passed':
            files['failures'].append(rec)
        try:
            if not (folder/'run.log').is_file():
                continue
            lines=(folder/'run.log').read_text(errors='replace').splitlines()
            info=readfile(folder/'run.json',{})
            files['memory'].append(dict(trial=name,**{k:info.get(k) for k in
                ('sampled_peak_kib','rank_peak_kib','sampled_pss_kib','samples','max_ranks')}))
            files['cpu'].append(dict(trial=name,bindings=info.get('affinity'),cpu_s=rec.get('cpu_sampled_s'),
                                     fraction_of_128=rec.get('cpu_fraction'),placement=rec.get('placement')))
            for kind,target in [('phase_step','phase_step'),('phase_total','phase_total'),('field_residual','fields'),
                    ('solver_report','solver_report'),('linear_residual','forcing'),('correction_time','krylov'),('correction_cost','krylov'),
                    ('selective_refresh','refresh'),('nest_probe','refresh'),('nest_refresh','refresh'),('nest_coo','refresh'),('trace_setup','refresh'),
                    ('nest_kernels','kernels'),('nest_acceleration','kernels'),
                    ('nest_update','kernels'),('outer_pack','kernels'),('nest_cost','kernels'),('nest_apply','blocks'),
                    ('fsi_assembly_plan','kernels'),('fsi_team','kernels'),('eon_icc','kernels')]:
                for i,d in enumerate(rows(lines,kind)):
                    files[target].append(dict(trial=name,event=kind,index=i+1,**d))
                    if kind=='phase_total':
                        files['blocks'].extend(dict(trial=name,scope='max_rank',metric=k,max_s=v)
                                               for k,v in d.items() if k.endswith('_seconds'))
            gates=list(rows(lines,'linear_residual'))
            for ordinal in sorted(set(r['newton'] for r in gates)):
                group=[r for r in gates if r['newton']==ordinal]
                files['ordinals'].append(dict(trial=name,newton=ordinal,count=len(group),
                    ksp=st.mean(int(d['ksp_iterations']) for d in group),
                    eta=st.mean(float(d['requested_rtol']) for d in group),
                    hit_rate=st.mean(int(d['nonzero_guess']) for d in group)))
            if (folder/'sol.csv').exists():
                with (folder/'sol.csv').open() as src:
                    for row in csv.DictReader(src):
                        files['mass'].append(dict(trial=name,**{k:v for k,v in row.items() if k in ('step','time')
                           or 'mass_residual' in k or 'rcr' in k or 'flow' in k or 'balance' in k}))
            if rec['stage']=='diagnostic' or (n4 and rec['stage']=='formal' and rec['status']=='passed'):
                timing(files,folder,rec)
            result=readfile(folder/'accuracy.json',{})
            files['accuracy'].extend(dict(trial=name,baseline=rec.get('reference'),**d) for d in leaves(result))
            if packed and (folder/'paired-accuracy.json').exists():
                files['accuracy'].extend(dict(trial=name,baseline=rec['paired_reference'],**d)
                                         for d in leaves(readfile(folder/'paired-accuracy.json',{})))
            if rec['stage']=='formal' and rec['status']=='passed' and rec['steps']==200 and result:
                groups[(rec['grid'],rec['protocol'],rec['code'],rec['placement'])].append(rec)
        except Exception:
            files['failures'].append(dict(trial=name,status='partial_report',reason=traceback.format_exc()[-420:]))
    for (g,protocol,code,p),records in sorted(groups.items()):
        if len(records)!=3 or {d['repeat'] for d in records}!={1,2,3}:
            continue
        head=dict(grid=g,protocol=protocol,code=code,placement=p)
        for key in ('wall_s','linear_s','kernel_s','insert_s','assembly_s','ksp_solve_s','pc_setup_s',
                    'snes','ksp','peak_rss_gib','process_s','projection_hits','spmm_calls'):
            files['statistics'].append(dict(head,metric=key,**stats([r[key] for r in records])))
        files['ranking'].append(dict(head,**stats([r['wall_s'] for r in records])))
    files['ranking'].sort(key=lambda r:(r['grid'],r['protocol'],r['median']))
    if n4:
        n4_report.compare(groups,files)
    for g in GRID:
        current={d['code']:d['median'] for d in files['ranking'] if d['grid']==g and d['placement']=='P128'}
        if packed:
            for code in TARGET:
                for row in files['statistics']:
                    if row['grid']!=g or row['code']!=code or row['placement']!='P128':
                        continue
                    old=next((d for d in files['statistics'] if d['grid']==g and d['code']==code+'Base'
                              and d['metric']==row['metric'] and d['placement']=='P128'),None)
                    if old:
                        a,b=old['median'],row['median']
                        files['contrasts'].append(dict(grid=g,code=code,metric=row['metric'],base=a,
                            optimized=b,delta=b-a,ratio_base_over_new=a/b if b else None))
            continue
        for m in (1,5):
            keys=['M0N0','M0N4','M%dN0'%m,'M%dN4'%m]
            if all(k in current for k in keys):
                base,ew,nest,both=[current[k] for k in keys]
                files['contrasts'].append(dict(grid=g,mode=m,newton_saved_s=base-ew,matrix_saved_s=base-nest,
                   joint_saved_s=base-both,interaction_s=both-nest-ew+base))
    if (ROOT/'history.csv').exists():
        with (ROOT/'history.csv').open() as f:
            files['history']=list(csv.DictReader(f))
    for key,records in files.items():
        table(dest/(key+'.csv'),records,atomic)
    text=['# 单体 FSI 同批对照','', '正式榜按网格和协议分组，采用 3 次独立 200 步 MPI 最大秩墙钟中位数。短测、诊断、回退和宽松终步均不入榜。',
          '物理差异按敏感性报告，未设工程等价阈值。历史 2534 独列。各层计时有包含关系，禁止相加。CPU 抽样为下界，缺失项不作零处理。',
          '','|网格|协议|方案|并行|中位秒|最小秒|最大秒|','|---|---|---|---|---:|---:|---:|']
    for r in files['ranking']:
        text.append('|{grid}|{protocol}|{code}|{placement}|{median:.5f}|{minimum:.5f}|{maximum:.5f}|'.format(**r))
    if packed:
        text+=['','## 同配置内核对照','','比值为基线中位数除以优化后中位数。大于 1 表示该指标降低。物理场差异见 accuracy.csv 的 baseline 列。',
               '','|网格|配置|指标|基线|优化后|比值|','|---|---|---|---:|---:|---:|']
        for d in files['contrasts']:
            if d['metric'] in ('wall_s','linear_s','assembly_s','insert_s','kernel_s','ksp_solve_s','peak_rss_gib'):
                text.append('|{grid}|{code}|{metric}|{base:.6g}|{optimized:.6g}|{ratio_base_over_new}|'.format(**d))
    if n4:
        n4_report.append_tables(text,files)
    text+=['','## 未通过或未执行','']+['- '+r['trial']+' '+r.get('reason',r['status']) for r in files['failures']]
    atomic(dest/'report.md','\n'.join(text)+'\n')
    view='''<!doctype html><meta charset="utf-8"><title>FSI study</title>
<style>body{font:16px system-ui;margin:3%;color:#103047}td,th{padding:6px;border-bottom:1px solid #ccc;text-align:left}th{cursor:pointer;background:#e0eff1;position:sticky;top:0}input,select{padding:8px}section{overflow:auto;max-height:68vh}</style>
<h1>FSI · 单体求解对照</h1><p>正式榜按协议分开，单位秒。点击列名排序。物理差异仅为敏感性。详细数据见同目录 CSV。</p>
<select id="kind"></select> <input id="query" placeholder="搜索网格、候选或状态"><section><table id="grid"></table></section>
<script>const data=DATASET,select=document.querySelector('#kind'),q=document.querySelector('#query'),t=document.querySelector('#grid');
for(const k in data)select.add(new Option(k,k));
let dir=1;function draw(key){let a=data[select.value].filter(x=>JSON.stringify(x).toLowerCase().includes(q.value.toLowerCase()));
if(key)a.sort((x,y)=>dir*String(x[key]).localeCompare(String(y[key]),undefined,{numeric:true}));
t.replaceChildren();let h=t.insertRow(),ks=[...new Set(a.flatMap(Object.keys))];
ks.forEach(k=>{let c=document.createElement('th');h.append(c);c.textContent=k;c.onclick=()=>{dir*=-1;draw(k)}});
for(const x of a){let r=t.insertRow();for(const k of ks)r.insertCell().textContent=x[k]??''}}
q.oninput=()=>draw();select.onchange=()=>draw();draw()</script>'''
    data={k:files[k] for k in ('ranking','statistics','contrasts','trials','failures','coverage','jobs','history','ordinals','memory')}
    atomic(dest/'report.html',view.replace('DATASET',json.dumps(data).replace('<','\\u003c')))
    save(dest/'summary.json',dict(data,batch=ROOT.name,jobs=files['jobs'],job_ids=ids,
                                  counts={k:len(v) for k,v in files.items()}))
    save(ROOT/'completion.json',dict(report_written=True,failures=len(files['failures']),
         ranked=len(files['ranking']),batch=ROOT.name,job=os.environ.get('SLURM_JOB_ID'),
         status='partial' if files['failures'] else 'complete'))
    targets=[p for p in ROOT.rglob('*') if p.is_file() and not p.is_symlink() and
             p.relative_to(ROOT).parts[0] not in ('out','source') and p.name!='SHA256SUMS'
             and not p.name.startswith('slurm-')]
    atomic(ROOT/'SHA256SUMS',''.join(sha(p)+'  '+str(p.relative_to(ROOT))+'\n' for p in sorted(targets)))


if __name__=='__main__':
    import sys
    report(sys.argv[1:]==['packed'],sys.argv[1:]==['n4'])
