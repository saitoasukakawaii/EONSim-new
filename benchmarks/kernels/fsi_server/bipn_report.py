"""Rank complete three-run windows only, retaining failures and measured accuracy."""
import hashlib
import json
import math
import os
import statistics as st
from collections import defaultdict
from multiprocessing import Pool

from bipn_study import BASE, REFERENCE, plan
from matrix_batch import ROOT, atomic, load, save, sha
from matrix_plan import require
from newton_report import stats, table
from p0_report import BLOCKS, KEYS, analyze as analyze_fields


CALLS = ('velocity', 'pressure', 'structure', 'ale', 'pc_apply', 'spmv', 'dot', 'reduce')
EXTRA = ('jacobian_s strict_count strict_its linear_per_it_ms projected_count prediction_ratio '
         'bipn_extensions bipn_columns bipn_steps bipn_triples bipn_fused bipn_dropped bipn_retained '
         'bipn_reductions bipn_fallback fused_updates icc_threads').split()
MEASURED = list(dict.fromkeys(KEYS + list(BLOCKS) + EXTRA + [k+'_calls' for k in CALLS]))
FIELDS = 'fluid_velocity_l2 fluid_pressure_l2 fluid_mesh_displacement_l2 solid_velocity_l2 solid_displacement_l2'.split()


def block_metrics(code):
    metric = dict(BLOCKS)
    if code.startswith('M5'):
        # The native sweep invokes the velocity sub-KSP directly, outside PETSc FieldSplit.
        metric['velocity_s'] = 'fieldsplit_fluid_fieldsplit_velocity_.KSPSolve'
    return metric


def analyze(item, measured=MEASURED):
    g, stage, code, n, place, rep = item['task']
    names = block_metrics(code)
    rec, blocks, errors = analyze_fields(item, names)
    if rec['status'] != 'passed':
        return rec, [], []
    try:
        require([rec[k] for k in ('grid', 'stage', 'code', 'steps', 'placement', 'repeat')] == item['task']
                and rec['trial'] == item['trial'], 'mismatched receipt')
        opts = ''.join('%s %s\n'%entry for entry in sorted(item['options'].items()))
        require(rec['profile_sha256'] == hashlib.sha256(opts.encode()).hexdigest() ==
                sha(ROOT/'trials'/item['trial']/'profile.opts'), 'changed profile')
        ref = load(ROOT/'refs'/('%s-%d.json'%(g, n)))
        require(rec['reference'] == ref['trial'] and ref['ranks'] == rec['ranks'] == 64,
                'inconsistent physical reference')
        require(0 <= rec['max_residual_ratio'] <= 1., 'true residual')
        if stage == 'formal':
            index = {row['metric']: row for row in blocks}
            for k in CALLS:
                rec[k+'_calls'] = index[names[k+'_s']]['max_calls']
            require(all(math.isfinite(rec[k]) and rec[k] >= 0 for k in measured), 'invalid counter or time')
            require(all(rec[k+'_calls'] > 0 for k in CALLS[:5]), 'absent field solver')
            require(all(rec[k] is None or math.isfinite(rec[k]) and rec[k] >= 0 for k in FIELDS),
                    'invalid primary field comparison')
        return rec, blocks, errors
    except Exception as exc:
        rec.update(status='incomplete', reason=repr(exc))
        return rec, [], []


def rank(files, measured=MEASURED, baseline=BASE, control=REFERENCE):
    # Compare wall medians and paired changes separately. The serial-ICC Opt
    # reference uses a different CPU allocation and is never a performance winner.
    groups = defaultdict(list)
    for r in files['trials']:
        if r['status'] == 'passed' and r['stage'] == 'formal':
            groups[r['grid'], r['code']].append(r)
    complete = {k: sorted(rs, key=lambda r: r['repeat']) for k, rs in groups.items()
                if sorted(r['repeat'] for r in rs) == [1, 2, 3]}
    for (g, code), rs in complete.items():
        ref = complete.get((g, baseline)) if code != control else None
        head = dict(grid=g, placement=rs[0]['placement'], code=code)
        row = dict(head)
        for key in measured:
            numbers = [r[key] for r in rs]
            summary = stats(numbers)
            row[key] = summary['median']
            if ref:
                before = [r[key] for r in ref]
                summary['base_median'] = st.median(before)
                if min(before) > 0:
                    saving = st.median(100*(1-y/x) for x, y in zip(before, numbers))
                    summary['median_paired_saving_pct'] = saving
            files['statistics'].append(dict(head, metric=key, **summary))
            if key in ('wall_s', 'linear_s'):
                row['paired_saving_pct' if key == 'wall_s' else 'linear_saving_pct'] = summary.get(
                    'median_paired_saving_pct')
                row[key+'_min'] = min(numbers)
                row[key+'_max'] = max(numbers)
        for key in FIELDS+['max_primary_l2']:
            row[key] = max(r[key] for r in rs) if all(r[key] is not None for r in rs) else None
        row['peak_max_gib'] = max(r['peak_rss_gib'] for r in rs)
        row['max_true_residual_ratio'] = max(r['max_residual_ratio'] for r in rs)
        files['ranking'].append(row)
    files['ranking'].sort(key=lambda r: (int(r['grid']), r['wall_s']))
    top = {}
    for row in files['ranking']:
        if row['paired_saving_pct'] is not None and row['code'] != control:
            top.setdefault(row['grid'], row)
    return top


def markdown(summary, ranked):
    lines = ['# BIPN 与 FGMRES 流固耦合试验', '',
             '计划 {planned} 组，验证通过 {passed} 组，未通过或缺失 {failures} 组。'.format(**summary),
             '各网格独立筛选 5 步，正式试验每轮从相同初态运行 200 步。仅统计完整通过三轮的配置。'
             '三轮中位时间以秒计，节时为相同轮次相对 M0N4PackSolo 的百分比中位数。'
             'M0N4Opt 为 64×1 精度参考，其他组均为 64×2 装配和单线程 ICC。', '',
             '主场误差取三轮末态流体速度、压力、网格位移、结构速度与位移的最大相对 L2。'
             '全场、时间历史、力和界面误差见 accuracy.csv。线性校正按原始右端重放 EW-II，末次严格验收。'
             '峰值为跨进程合计 RSS 的三轮采样最大值。子块计时为逐秩累计最大值，嵌套项不能相加。', '']
    sections = [
        ('整体性能与精度', '网格|配置|总耗时|节时 %|装配|线性|线性节时 %|Krylov 步数|最大主场相对 L2|峰值 GiB',
         'wall_s paired_saving_pct assembly_s linear_s linear_saving_pct ksp max_primary_l2 peak_max_gib'),
        ('预条件器与外层运算', '网格|配置|速度|压力|结构|ALE|三角|PC 次数|SpMV|点积|更新|归约',
         'velocity_s pressure_s structure_s ale_s triangular_s pc_apply_calls spmv_s dot_s update_s reduce_s'),
        ('初值与方向生成', '网格|配置|预测残差比均值|新增历史列|保留方向|剔除方向|三分次数|融合次数|回退次数',
         'prediction_ratio bipn_columns bipn_retained bipn_dropped bipn_triples bipn_fused bipn_fallback')]
    for title, headings, keys in sections:
        lines.extend(['## '+title, '', '|'+headings+'|', '|---|---|'+'---:|'*len(keys.split())])
        for r in ranked:
            values = [r[k] for k in ['grid', 'code']+keys.split()]
            lines.append('|'+'|'.join('NA' if x is None else ('%.6g'%x if isinstance(x, float) else str(x))
                                      for x in values)+'|')
        lines.append('')
    lines.append('预测残差比仅统计有预测基且右端非零的校正。方向计数仅指 BIPN 外层或内部修正。'
                 'PackSoloVec 的 SpMV 含首轮本地点积。分项统计见 statistics.csv，未入选明细见 failures.csv。')
    return '\n'.join(lines)+'\n'


def main(plan=plan, analyze=analyze, rank=rank, markdown=markdown):
    expected = plan()
    require(load(ROOT/'p0-plan.json') == expected, 'plan changed')
    target = ROOT/'report'
    target.mkdir(exist_ok=True)
    files = defaultdict(list)
    with Pool(12) as pool:
        for rec, blocks, errors in pool.imap(analyze, expected):
            files['trials'].append(rec)
            files['blocks'].extend(blocks)
            files['accuracy'].extend(errors)
            if rec['status'] != 'passed':
                files['failures'].append(rec)
    top = rank(files)
    for name in ('trials', 'blocks', 'accuracy', 'failures', 'statistics', 'ranking'):
        table(target/(name+'.csv'), files[name], atomic)
    for g, row in top.items():
        opts = next(x['options'] for x in expected if x['task'][:3] == [g, 'formal', row['code']])
        atomic(target/(g+'-best.opts'), ''.join('%s %s\n'%entry for entry in sorted(opts.items())))
    summary = dict(planned=len(expected), passed=len(expected)-len(files['failures']),
                   failures=len(files['failures']), job=os.environ.get('SLURM_JOB_ID'),
                   ranked=len(files['ranking']), fastest=top)
    atomic(target/'report.md', markdown(summary, files['ranking']))
    save(target/'summary.json', summary)
    print(json.dumps(summary, sort_keys=True))
    require(not files['failures'] and len(top) == 2, 'see failures.csv')


if __name__ == '__main__':
    main()
