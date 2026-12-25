"""Matched comparisons only, including production block counters."""
from collections import defaultdict
from newton_report import stats

def compare(groups,files):
    # Each field uses the rank maximum of the sum on that rank. Timing
    # events may overlap. Missing events must never count as zero.
    counters=defaultdict(dict)
    for row in files['blocks']+files['krylov']:
        if row.get('scope')=='formal':
            counters[row['trial']][row['metric']]=row['max_s']
    errors=defaultdict(dict)
    for row in files['accuracy']:
        name=row['metric']
        if name.startswith(('/snapshots/final/','/interface/','/force/')) or 'rcr' in name or 'mass_residual' in name:
            for key in ('max_abs','relative_l2','relative_linf','near_zero_max_abs'):
                if row.get(key) is not None:
                    errors[row['trial']][name.lstrip('/')+'/'+key]=row[key]
    for (g,protocol,code,p),records in groups.items():
        if len(records)!=3 or {r['repeat'] for r in records}!={1,2,3}:
            continue
        head=dict(grid=g,protocol=protocol,code=code,placement=p)
        for key in ('jacobian_s','element_s','pss_gib','cpu_fraction','residual_reuses'):
            files['statistics'].append(dict(head,metric=key,**stats([r[key] for r in records])))
        for source,prefix in ((counters,'block/'),(errors,'error/')):
            views=[source[r['trial']] for r in records]
            for k in sorted(set.intersection(*(set(v) for v in views))):
                files['statistics'].append(dict(head,metric=prefix+k,**stats([float(v[k]) for v in views])))
    bykey={(r['grid'],r['placement'],r['code'],r['metric']):r for r in files['statistics']}
    for (g,p,c,key),item in sorted(bykey.items()):
        refs=['M0N4','M0N0']
        if c.startswith('M0N4') and c!='M0N4':refs.append('M0N4Opt')
        if c=='M5N4Fuse':refs.append('M5N4NoLower')
        if c=='M5N9R5':refs.append('M5N9R5NoLower')
        if c=='M5N4R6':refs.append('M5N4Fuse')
        for ref in refs:
            base=bykey.get((g,p,ref,key))
            if not base or ref==c or key.startswith('error/'):continue
            a,b=base['median'],item['median']
            files['contrasts'].append(dict(grid=g,placement=p,reference=ref,code=c,metric=key,
                base=a,optimized=b,saved=a-b,reduction=(a-b)/a if a else None,
                overlap=max(base['minimum'],item['minimum'])<=min(base['maximum'],item['maximum'])))

def append_tables(text,files):
    text+=['','## M0N4 同布局对照','',
          '各项均为三轮 200 步。表中计时使用中位秒数，内存为三轮采样峰值上界。相对相同网格布局的 M0N4，节省为正。正式计时均开启分块跟踪和内存采样，不与旧批次直接合并排名。',
          '','|万单元|并行|配置|总秒|节省秒|区间重叠|装配|单元内核|Jacobian|线性|PC建立|Newton|Krylov|RSS GiB|PSS GiB|',
          '|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    data={(d['grid'],d['placement'],d['code'],d['metric']):d for d in files['statistics']}
    for r in files['ranking']:
        g,p,c=r['grid'],r['placement'],r['code']
        base=data.get((g,p,'M0N4','wall_s'))
        row=[g,p,c,'%.3f'%r['median'],'%.3f'%(base['median']-r['median']) if base else '—',
             ('是' if max(base['minimum'],r['minimum'])<=min(base['maximum'],r['maximum']) else '否') if base else '—']
        for k in ('assembly_s','element_s','jacobian_s','linear_s','pc_setup_s','snes','ksp','peak_rss_gib','pss_gib'):
            row.append('%.4g'%data[g,p,c,k]['maximum' if k.endswith('gib') else 'median'])
        text.append('|'+'|'.join(row)+'|')
    text+=['','## 子块与精度','',
        'statistics.csv 的 block/ 为实际正式轮次的分块计时，error/ 为相对同批 M0N0 的误差。缺失计时不补零。各指标的 mean、median、stdev、minimum、maximum 分别为均值、中位、样本标准差、最小和最大值。contrasts.csv 含同布局的内核及融合开关对照。短窗只用于检查，diag 与正式结果独立。',
        '','|万单元|并行|配置|速度|压力|结构|ALE|三角求解|SpMV|归约|速度相对 L2 上界|压力相对 L2 上界|',
        '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in files['ranking']:
        g,p,c=r['grid'],r['placement'],r['code']
        row=[g,p,c]
        for k in ('fieldsplit_fluid_fieldsplit_velocity_.PCApply','fieldsplit_fluid_fieldsplit_pressure_.PCApply',
                  'fieldsplit_solid_.PCApply','fieldsplit_mesh_.PCApply','fieldsplit_solid_sub_.triangular_s',
                  'outer_spmv','outer_reduce'):
            d=data.get((g,p,c,'block/'+k))
            row.append('%.5g'%d['median'] if d else '—')
        for field in ('velocity','pressure'):
            d=data.get((g,p,c,'error/snapshots/final/fluid/fields/PointData/'+field+'/relative_l2'))
            row.append('%.4e'%d['maximum'] if d else '—')
        text.append('|'+'|'.join(row)+'|')
