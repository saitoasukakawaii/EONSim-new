"""Replay the PackSolo windows, including failures and direct field comparisons."""
import os

import bipn_report as windows
from matrix_batch import ROOT, load
from matrix_plan import require
from schur_study import BASE, CONTROL, plan

EXTRA = ('strict_count strict_its linear_per_it_ms projected_count prediction_ratio '
         'lump lump_active_pct defect folded_factors icc_probe_max parallel_products ale_setups ale_removed_pct '
         'schur_order sweeps mean_theta mean_omega history_cap strict_used_max strict_used_mean '
         'vms_cells initial_pairs fused_updates icc_threads').split()
MEASURED = list(dict.fromkeys(windows.KEYS + list(windows.BLOCKS) + EXTRA +
                              [k+'_calls' for k in windows.CALLS]))
FIELDS = windows.FIELDS


def rank(files):
    fastest = windows.rank(files, measured=MEASURED, baseline=BASE, control=CONTROL)
    elapsed = {(r['grid'], r['code'], r['repeat']): r['wall_s'] for r in files['trials']
               if r['status'] == 'passed' and r['stage'] == 'formal'}
    for row in files['ranking']:
        g, code = row['grid'], row['code']
        row['wins'] = 0
        for rep in (1, 2, 3):
            wall = elapsed[g, code, rep]
            row['round%d_s'%rep] = wall
            if (g, BASE, rep) in elapsed and wall < elapsed[g, BASE, rep]:
                row['wins'] += 1
    return fastest


def analyze(item):
    rec, blocks, errors = windows.analyze(item, MEASURED)
    if rec['status'] == 'passed':
        try:
            ref = load(ROOT/'refs'/('%s-%d.json'%(rec['grid'], rec['steps'])))
            first = 1 if rec['stage'] == 'formal' else 0
            expected = '%s-%s-%s-%d-P64T2-%d'%(rec['grid'], rec['stage'], BASE, rec['steps'], first)
            require(ref['trial'] == expected, 'changed PackSolo physical reference')
            require(not os.environ.get('SLURM_JOB_ID') or rec['job'] == os.environ['SLURM_JOB_ID'],
                    'different allocation')
            require(rec['max_primary_l2'] is not None, 'incomplete five-field accuracy')
        except Exception as exc:
            rec.update(status='incomplete', reason=repr(exc))
            return rec, [], []
    return rec, blocks, errors


def markdown(summary, ranked):
    lines = ['# PackSolo 单体流固耦合对照', '',
             '计划 {planned} 组，验收通过 {passed} 组，未通过或缺失 {failures} 组。'.format(**summary),
             '每个网格先独立筛选 5 步，合格组从相同初态独立运行 3 轮 200 步。'
             '时间取三轮中位数，单位为秒。配对节时取同轮 100 × (1 − 候选时间 / PackSolo 时间) 的中位数。'
             '仅完整三轮的 64×2 配置参与选优，按整体耗时中位数排序。', '',
             '五个主场取相对同网格首轮 PackSolo 末态的相对 L2，列出三轮最大值。'
             '时间历程、力与界面验收见 accuracy.csv。RSS 为跨进程求和后的采样峰值，PSS 见 ranking.csv。'
             '子块取各进程累计时间的最大值，计时可能嵌套。装配总时间包含单元计算和写入。', '']
    for grid in ('34', '257'):
        candidates = [r for r in ranked if r['grid'] == grid and r['paired_saving_pct'] is not None]
        if candidates:
            win = min(candidates, key=lambda r: r['wall_s'])
            lines.append('{} 万单元最快通过项为 {}，整体 {:.3f} 秒，配对节时 {:.3f}%，快于同轮基线 {} 次。'.format(
                grid, win['code'], win['wall_s'], win['paired_saving_pct'], win['wins']))
        else:
            lines.append(grid+' 万单元无可排名配置。')
    lines.append('')
    sections = [
        ('整体性能', '网格|配置|整体|节时 %|单元|写入|装配|线性|线性节时 %|PC 建立|Krylov 步数|峰值 GiB',
         'wall_s paired_saving_pct element_s insert_s assembly_s linear_s linear_saving_pct pc_setup_s ksp peak_max_gib'),
        ('逐轮对照', '网格|配置|第一轮|第二轮|第三轮|快于同轮基线次数|Newton 修正|五场最大相对 L2',
         'round1_s round2_s round3_s wins snes max_primary_l2'),
        ('预条件器与外层运算', '网格|配置|速度|压力|结构|ALE|结构三角|PC 次数|SpMV|点积|更新|归约',
         'velocity_s pressure_s structure_s ale_s triangular_s pc_apply_calls spmv_s dot_s update_s reduce_s'),
        ('精度', '网格|配置|流速|压力|ALE 位移|结构速度|结构位移|最大真实残差比',
         ' '.join(FIELDS+['max_true_residual_ratio'])),
        ('严格校正及稀疏修正', '网格|配置|严格次数|严格迭代|历史上限|最大使用|平均使用|阶数|总修正|平均集总权重|平均修正权重|正行和比例 %',
         'strict_count strict_its history_cap strict_used_max strict_used_mean schur_order sweeps mean_theta mean_omega lump_active_pct'),
        ('单元与矩阵', '网格|配置|直接 SIMD 单元|初始配对数|PC 建立|每迭代线性 ms|中位 PSS GiB',
         'vms_cells initial_pairs pc_setup_s linear_per_it_ms pss_gib')]
    for title, headings, keys in sections:
        lines.extend(['## '+title, '', '|'+headings+'|', '|---|---|'+'---:|'*len(keys.split())])
        for r in ranked:
            vals = [r[k] for k in ['grid', 'code']+keys.split()]
            lines.append('|'+'|'.join('NA' if x is None else ('%.6g'%x if isinstance(x, float) else str(x))
                                      for x in vals)+'|')
        lines.append('')
    lines.append('自适应权重按逆更新或修正调用取平均。逐轮统计见 trials.csv，分项配对节时见 statistics.csv，失败见 failures.csv。')
    return '\n'.join(lines)+'\n'


if __name__ == '__main__':
    windows.main(plan, analyze, rank, markdown)
