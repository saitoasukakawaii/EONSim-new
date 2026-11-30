"""Verify the eight raw windows of the pinned two-arm repeat and emit shareable measurements."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('campaign',type=Path)
    cli.add_argument('output',type=Path)
    args = cli.parse_args()
    source = args.campaign
    batch = json.loads(source.read_text())
    pin = Path(__file__).with_name('c20-repeat.json')
    a,b = 'recommended','optimized'
    order = [[a,b],[a,b],[b,a],[a,b]]
    if (batch['qualification']!='three_formal_rounds' or batch['order']!=order or
            batch['manifest']!=json.loads(pin.read_text()) or
            batch['manifest_sha256']!='c241e556dfc6dc408788a1f7b03726f1236ee70707b35403b627ab6fb1ef0eeb' or
            len(batch['runs'])!=8):
        raise ValueError('Unqualified campaign or changed design')
    results = {a:[],b:[]}
    rows = []
    for j,run in enumerate(batch['runs']):
        group = j//2
        name = order[group][j%2]
        if run['arm']!=name or run['group']!=group or run['exit_code']!=0:
            raise ValueError('Unexpected window order or exit')
        path = source.parent/f'{group}-{int(name==b)}'/'window.json'
        x = json.loads(path.read_text())
        spec = batch['manifest']['arms'][name]
        linear = x['linear']
        if (digest(path)!=run['window_sha256'] or digest(path.with_name('solve.log'))!=x['log_sha256'] or
                x['case']!='C' or x['exit_code']!=0 or x['job']!=batch['job'] or x['profile']!='fixed-1e-6' or
                x['qualification']!='independent_pair_passed' or x['binary']!=spec['binary']['sha256'] or
                x['reference_receipt']!=spec['reference']['sha256'] or x['source']!=spec['script_commit'] or
                x['compiled_source']!=spec['source'] or x['layout']!='128x1' or
                x['accepted_steps']!=list(range(1,21)) or not x['formal'] or 'checkpoint' in x or
                x['linear']['effective_options'].get('-pc_plan_coarse_child_lu','false')!=str(name==b).lower() or
                any(k in x['command'] for k in ('-checkpoint','-log_view','-ksp_monitor','-pc_plan_coarse_cost_profile')) or
                not 0<=linear['max_ratio']<=1 or len(x['rank_bindings'])!=128 or
                not all(0<=v<=1 for v in x['comparison']['physical_gates'].values())):
            raise ValueError('Raw window identity or physics differs')
        phases = x['comparison']['full_field_differences']
        gates = [v for phase in phases for k,v in phase.items() if k!='step']
        if ([phase['step'] for phase in phases]!=[4,8,12,16,20] or any(len(phase)!=12 for phase in phases) or
                any(not 0<=item['rms']<=item['limit'] or not 0<=item['maximum']<=item['limit'] for item in gates)):
            raise ValueError('Incomplete five-phase eleven-field comparison')
        keys = ('T_prepare','T_job','T_total','rss_peak','total_active_rank_hours','total_allocated_core_hours')
        prepare_rss=x['partition_preparation']['rss_peak']
        if (not math.isfinite(prepare_rss) or prepare_rss<=0 or prepare_rss!=run['prepare_rss_peak'] or
                any(x[k]!=run[k] or not math.isfinite(x[k]) or x[k]<=0 for k in keys) or
                x['T_total']!=x['T_job']+x['T_prepare'] or linear['corrections']!=run['newton'] or
                linear['ksp_iterations']!=run['ksp']):
            raise ValueError('Raw time, memory or iterations differ from summary')
        rows.append(dict(group=group,child_pc=spec['child_pc'],window_sha256=run['window_sha256'],
                         **{k:x[k] for k in keys},newton=run['newton'],ksp=run['ksp'],
                         max_original_ratio=linear['max_ratio'],prepare_rss_peak=prepare_rss,
                         max_field_budget_ratio=max(i['maximum']/i['limit'] for i in gates),
                         qualification=x['qualification']))
        if group:
            results[name].append(x['T_total'])
    stats = {k:dict(samples=v,median=median(v),minimum=min(v),maximum=max(v)) for k,v in results.items()}
    diffs = [y-x for x,y in zip(results[a],results[b])]
    reduction = 1-median(results[b])/median(results[a])
    if stats!=batch['results'] or batch['comparisons']!={a:dict(paired_seconds=diffs,reduction=reduction)}:
        raise ValueError('Formal campaign summaries do not reproduce')
    out = dict(job=batch['job'],campaign_sha256=digest(source),manifest_sha256=batch['manifest_sha256'],
               solver_source=spec['source'],solver_binary=spec['binary']['sha256'],runner_commit=spec['script_commit'],
               reference_sha256=spec['reference']['sha256'],windows=rows,stats=stats,
               paired_lu_minus_jacobi_seconds=diffs,paired_median=median(diffs),paired_range=[min(diffs),max(diffs)],
               difference_of_medians=median(results[b])-median(results[a]),reduction=reduction)
    with args.output.open('x') as stream:
        json.dump(out,stream,indent=2,allow_nan=False)
        stream.write('\n')


if __name__=='__main__':
    main()
