"""Offline reports. Only fully validated independent production windows enter a ranking."""
import csv
import html
import io
import json
import statistics as st
from collections import defaultdict

from summarize import rows

BASE='M0N0'


def table(path, records, atomic):
    keys=list(dict.fromkeys(k for r in records for k in r)) or ['trial']
    stream=io.StringIO()
    writer=csv.DictWriter(stream, fieldnames=keys)
    writer.writeheader()
    writer.writerows(records)
    atomic(path,stream.getvalue())


def leaves(data, prefix=''):
    if isinstance(data,dict):
        if 'max_abs' in data:
            yield dict(metric=prefix,**data)
        else:
            for key,val in data.items():
                yield from leaves(val,prefix+'/'+key)


def stats(v):
    return dict(count=len(v),mean=st.mean(v),median=st.median(v),
                stdev=st.stdev(v) if len(v)>1 else None,minimum=min(v),maximum=max(v))


def results(records):
    ranking={'fixed':[], 'ew2':[]}
    contrasts=[]
    distribution=[]
    for grid in ('34','257'):
        timed=[r for r in records if r.get('grid')==grid and r.get('stage')=='formal']
        required=3 if len(timed)>1 else 1
        grouped=defaultdict(list)
        for r in timed:
            if r['status']=='passed':
                grouped[r['code']].append(r)
        valid={c:rs for c,rs in grouped.items()
               if sorted(r['repeat'] for r in rs)==list(range(1,required+1))}
        if BASE in valid:
            baseline=stats([x['wall_s'] for x in valid[BASE]])
            for code,group in valid.items():
                for key in ('wall_s','linear_s','assembly_s','kernel_s','insert_s','pc_setup_s',
                            'ksp_solve_s','snes','ksp','peak_rss_gib','process_s'):
                    if key in group[0]:
                        distribution.append(dict(grid=grid,code=code,metric=key,**stats([d[key] for d in group])))
                value=stats([r['wall_s'] for r in group])
                delta=baseline['median']-value['median']
                close=abs(delta)<=max(value['stdev'] or 0.,baseline['stdev'] or 0.)
                ranking[group[0]['protocol']].append(dict(grid=grid,code=code,saving_pct=100*delta/baseline['median'],
                    near=close,over_fixed=sum(r['over_fixed'] for r in group),
                    peak_fixed=max(r['peak_fixed'] for r in group),**value))
        for stage in ('short','medium','formal'):
            times={d['code']:d['wall_s'] for d in records if d.get('grid')==grid
                   and d.get('stage')==stage and d['status']=='passed'}
            if stage=='formal':
                times={c:st.median([r['wall_s'] for r in rs]) for c,rs in valid.items()}
            if BASE not in times:
                continue
            for code,v in times.items():
                if code==BASE:
                    continue
                matrix,newton=code[:2]+'N0','M0'+code[-2:]
                item=dict(grid=grid,stage=stage,code=code,vs_N0_same_matrix_s=None,
                          vs_M0_same_newton_s=None,interaction_cost_s=None)
                if matrix in times:
                    item['vs_N0_same_matrix_s']=times[matrix]-v
                if newton in times:
                    item['vs_M0_same_newton_s']=times[newton]-v
                if BASE not in (matrix,newton) and matrix in times and newton in times:
                    item['interaction_cost_s']=v-times[matrix]-times[newton]+times[BASE]
                if code=='M0N4' and 'M0N2' in times:
                    item['h4_vs_n2_s']=times['M0N2']-v
                contrasts.append(item)
    for group in ranking.values():
        group.sort(key=lambda r:(int(r['grid']),r['median']))
    return ranking,contrasts,distribution


def finish(root, records, atomic, save):
    out=root/'report'
    out.mkdir(exist_ok=True)
    ranking,contrasts,distribution=results(records)
    files=defaultdict(list)
    gaps=[]
    for record in records:
        label=record['trial']
        path=root/'trials'/label/'output'
        try:
            if (path/'run.json').exists():
                info=json.loads((path/'run.json').read_text())
                files['memory'].append(dict(trial=label,**{k:info.get(k) for k in
                    ('sampled_peak_kib','rank_peak_kib','sampled_pss_kib','samples','max_ranks')}))
            if (path/'run.log').exists():
                lines=(path/'run.log').read_text(errors='replace').splitlines()
                clocks={(r['step'],r['newton'],r['pc_attempt']):r for r in rows(lines,'correction_time')}
                extras=[]
                setup=0.
                for line in lines:
                    if line.startswith('trace_setup '):
                        entry=next(rows([line],'trace_setup'))
                        setup+=float(entry['split_seconds'])+float(entry['coupling_seconds'])
                    if line.startswith('outer_pack '):
                        extras.append(dict(trace_setup_s=setup,pack_prepare_s=next(rows([line],'outer_pack')).get('prepare_seconds')))
                        setup=0.
                for i,r in enumerate(rows(lines,'linear_residual')):
                    if i<len(extras):
                        r.update(extras[i])
                    t=clocks.get((r.get('step'),r.get('newton'),r.get('pc_attempt')),{})
                    files['forcing'].append(dict({'trial':label, 'status':record['status']},**r,
                        **{'time_'+k:v for k,v in t.items() if k not in ('step','newton','pc_attempt')}))
                for kind in ('phase_step','phase_total','nest_update','nest_block','field_residual','solver_report','trace_setup','outer_pack'):
                    files[kind].extend(dict(trial=label,**d) for d in rows(lines,kind))
                for r in rows(lines,'phase_total'):
                    for key,value in r.items():
                        if key.endswith('_seconds'):
                            files['blocks'].append(dict(trial=label,scope='phase',metric=key,max_s=value))
            if (path/'trace.json').exists():
                detail=json.loads((path/'trace.json').read_text())
                data=detail['meta']
                for key,value in data.items():
                    if key.endswith('_mean_s'):
                        name=key[:-7]
                        calls=data.get(name+'_calls')
                        if name in ('fluid','solid','ale','velocity','pressure','pc'):
                            calls=data['outer_pc_calls']
                        if name=='outer':
                            calls=data['snes']
                        files['blocks'].append(dict(trial=label,scope='diagnostic',metric=name,
                            mean_s=value,max_s=data[name+'_max_s'],calls=calls,
                            per_call_s=value/calls if calls else None))
                files['block_steps'].extend(dict(trial=label,**r) for r in detail['steps'])
            if (path/'accuracy.json').exists():
                files['accuracy'].extend(dict(trial=label,**r) for r in leaves(json.loads(
                    (path/'accuracy.json').read_text())))
        except Exception as error:
            gaps.append(dict(trial=label,status='report_error',reason=str(error)))
    failures=[r for r in records if r['status']!='passed']+gaps
    ordinals=defaultdict(list)
    for item in files['forcing']:
        ordinals[item['trial'],item.get('newton')].append(item)
    for (label,index),group in ordinals.items():
        d=dict(trial=label,newton=index,count=len(group))
        for metric in ('time_jacobian','trace_setup_s','pack_prepare_s','time_linear_window','time_search_window',
                       'time_total','ksp_iterations'):
            if all(row.get(metric) is not None for row in group):
                values=[float(r[metric]) for r in group]
                d[metric+'_mean']=st.mean(values)
                d[metric+'_sum']=sum(values)
        files['ordinals'].append(d)
    files.update(trials=records,failures=failures,contrasts=contrasts,statistics=distribution)
    for key in ('blocks','memory','accuracy','forcing'):
        files.setdefault(key,[])
    for key,data in files.items():
        table(out/(key+'.csv'),data,atomic)
    summary=dict(ranking=ranking, contrasts=contrasts, distributions=distribution, trials=records,
                 incomplete=failures, validated_physical_equivalence=False)
    save(out/'summary.json',summary)
    notes="""# 单体 FSI 同窗对照

按网格分别按整体时间中位数排序。基线独自通过时只运行一次。正式对照必须有完整三轮。
固定组逐次严格，EW 组只允许中间修正放宽。EW 降幅包括算法变化，不能解释为每次线性修正等精度加速。
near 表示中位数差不超过两组较大的样本标准差。敏感性比较没有独立的物理容差，不作物理等精度认定。
短测 N0 与 N1 观察固定容差下的历史预测，N4 与 N2 观察相同 EW 下的历史预测，N3 至 N6 与 N0 比较联合方案。
contrasts 中单因素收益为正表示省时。交互代价为组合耗时减两个单因素耗时再加基线。

phase_total 是各项跨秩最大值，不可相加。分项诊断的 outer 包括 pc，pc 包括各子块，fluid 包括压力和速度。
每次调用均值取秩均值除以调用次数。forcing 使用零秩窗口，Jacobian 不含首次预装配，后者见总计。
pre_ksp_other 包含用户 Schur、子块提取等，linear_window 包括预测、KSP 建立及验证，search_window 包括回溯与验收。
未拆出的交换和内部拷贝计入各自父事件及其余项，详见 petsc.log。RSS 是进程采样和，PSS 仅诊断。
M1、M2 均保留 AIJ。M1 的压缩扫描借用 Nest 耦合块，分裂对角建立保留 AIJ。M2 的 H4 使用标准矩阵作用。
末场及逐步历程见 accuracy.csv，近零阈值为参考峰值乘 1e-12 与 1e-30 中较大值。每轮末步保留界面力证据。
检查批次根目录的 completion.json、failures.csv 及各轮 status.json。空排名表示未取得完整证据。
"""
    atomic(out/'README.md',notes)
    page=['<!doctype html><html lang="zh"><meta charset="utf-8"><title>单体 FSI 对照</title>',
          '<style>body{font:15px system-ui;color:#182e45;margin:3%}h2{color:#006e69}table{border-collapse:collapse}'
          'td,th{padding:7px 10px;border:1px solid #cbd8df;text-align:right}th{background:#ecf5f5}'
          'tr:nth-child(even){background:#f6f8fa}pre{white-space:pre-wrap}div{overflow:auto}</style><h1>单体 FSI 同窗对照</h1>']
    for title,items in [('固定精度',ranking['fixed']),('非精确 Newton',ranking['ew2']),
                        ('净收益与交互',contrasts),('各轮状态',records)]:
        page.append('<h2>'+title+'</h2>')
        if not items:
            page.append('<p>无可排名数据</p>')
            continue
        keys=list(dict.fromkeys(k for r in items for k in r))
        if items is records:
            keys=['trial','status','steps','snes','ksp','assembly_s','linear_s','wall_s','peak_rss_gib','reason']
        page.append('<div><table><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr>')
        for r in items:
            page.append('<tr>'+''.join('<td>'+html.escape(str(r.get(k,'')))+'</td>' for k in keys)+'</tr>')
        page.append('</table></div>')
    page.append('<pre>'+html.escape(notes)+'</pre>')
    for name in sorted(files):
        page.append('<a href="'+name+'.csv">'+name+'</a> ')
    atomic(out/'report.html','\n'.join(page)+'</html>')
    save(out/'counts.json',{status:sum(r['status']==status for r in records)
                             for status in ('passed','failed','skipped','exploratory','interrupted')})
    if gaps:
        raise RuntimeError('report incomplete')
