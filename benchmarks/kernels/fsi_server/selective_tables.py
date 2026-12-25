"""Export lossless trial, timing, error and replication tables from series.py files."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import statistics
from summarize import rows


def write(path, records):
    if not records:
        return
    keys = list(dict.fromkeys(k for r in records for k in r))
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(records)


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def errors(key, path):
    doc = read(path)
    def walk(section, data):
        if not isinstance(data, dict):
            return
        if 'difference_l2' in data:
            yield dict(trial=key, quantity=section, **data)
        else:
            for k, v in data.items():
                yield from walk(section+'/'+k, v)
    for section in ('snapshots','csv','interface'):
        yield from walk(section, doc.get(section))


def diagnostics(key, lines, tables):
    step = {}
    count = 0
    for s in rows(lines, 'phase_step'):
        for _ in range(int(s['snes'])):
            count += 1
            step[count] = s['step']
    events = Counter()
    for r in rows(lines, 'selective_refresh'):
        events[r['kind']] += 1
        events['fallback'] += int(r.get('fallback', 0))
        tables['refresh'].append(dict(trial=key, step=step.get(int(r['correction'])), **r))
    for event in ('solid_coarse','solid_coarse_cost','trace_adapt','trace_shared','solid_bddc'):
        for r in rows(lines, event):
            tables['coarse'].append(dict(trial=key, event=event, **r))
    for label in ('trace_drift','pressure_audit','full_schur_audit'):
        samples = defaultdict(list)
        for r in rows(lines, label):
            index = int(r.get('correction', 0))
            record = dict(trial=key, step=step.get(index), event=label, **r)
            tables['pressure'].append(record)
            if r.get('valid','1') != '1':
                continue
            for k, v in r.items():
                if not (k.endswith('_rel') or k in ('base_pc_res','velocity_true')):
                    continue
                x = float(v)
                if not math.isfinite(x) or x < 0:
                    raise ValueError(key+' invalid '+label+' '+k)
                samples[r['probe'], k].append((x, index, r.get('age')))
        for (q, k), series in samples.items():
            peak, i, age = max(series, key=lambda item:item[0])
            rms = math.sqrt(statistics.mean(x*x for x,_,_ in series))
            tables['pressure_summary'].append(dict(trial=key,event=label,probe=q,quantity=k,n=len(series),
                                                   rms=rms,maximum=peak,correction=i,step=step.get(i),age=age))
    return {'event_'+k: v for k,v in events.items()}


def block_costs(key, m):
    for name in (k[:-7] for k in m if k.endswith('_mean_s')):
        calls = m.get(name+'_calls')
        if calls is None:
            if name == 'outer':
                calls = m['snes']
            elif name in ('solid','ale','pressure','velocity','fluid','pc'):
                calls = m.get('outer_pc_calls')
        avg, peak = m[name+'_mean_s'], m[name+'_max_s']
        yield dict(trial=key, block=name, total_mean_s=avg, total_max_s=peak, calls=calls,
                   mean_call_us=avg*1e6/calls if calls else None, imbalance=peak/avg if avg else None)


GROUP = ('size','steps','ranks','profile','placement','reuse','mode','sha256','profile_sha256')
MEASURES = ('snes','ksp','wall_s','assembly_s','kernel_s','insert_s','linear_s','pc_setup_s',
            'ksp_solve_s','peak_rss_gib','rank_peak_kib','sampled_pss_kib','iteration_ms','process_s')


def summarize(trials):
    groups = defaultdict(list)
    for m in trials:
        if m['eligible']:
            groups[tuple(m.get(k) for k in GROUP)].append(m)
    for signature, members in groups.items():
        summary = dict(zip(GROUP, signature))
        summary.update(n=len(members), names=' '.join(m['name'] for m in members))
        for k in MEASURES:
            values = [float(m[k]) for m in members if m.get(k) is not None]
            if not values:
                continue
            for name, func in (('mean',statistics.mean), ('median',statistics.median), ('min',min), ('max',max)):
                summary[k+'_'+name] = func(values)
            if len(values)>1:
                summary[k+'_sd'] = statistics.stdev(values)
        yield summary

def export(root, out):
    out.mkdir(parents=True, exist_ok=True)
    tables = defaultdict(list)
    for path in sorted(root.glob('*.json')):
        if not path.name.endswith(('-prod.json','-data.json','-partial.json')):
            continue
        key, tag = path.stem.rsplit('-', 1)
        raw = read(path)
        m = raw['meta'].copy() if tag=='data' else raw.copy()
        m.pop('job', None)
        m.update(trial=key, mode=tag)
        if tag=='partial':
            tables['excluded'].append(dict(trial=key,reason=m.get('trace_error','incomplete')))
            continue
        m.setdefault('placement','default')
        log = root/(key+'-probes.log')
        lines = log.read_text(encoding='utf8').splitlines() if log.exists() else []
        phases = list(rows(lines, 'phase_total'))
        if len(phases)==1:
            tables['phase'].append(dict(trial=key, **phases[0]))
        m['eligible'] = int(0 <= m['max_residual_ratio'] <= 1 and not m.get('unused')
                            and m['wall_s']>0 and m['ksp']>0 and m['steps']>0
                            and (tag!='data' or len(raw['steps'])==m['steps'])
                            and (not phases or (len(phases)==1 and int(phases[0]['steps'])==m['steps']
                                                and int(phases[0]['rejected'])==0)))
        if not m['eligible']:
            tables['excluded'].append(dict(trial=key,reason='residual, options, duration or trajectory'))
        if m['ksp']:
            m['iteration_ms']=1000*m['ksp_solve_s']/m['ksp']
        m.update(diagnostics(key,lines,tables))
        tables['block_costs'].extend(block_costs(key,m))
        accuracy = root/(key+'.json')
        if accuracy.exists():
            tables['accuracy'].extend(errors(key,accuracy))
        force = root/(key+'-force.json')
        if force.exists():
            tables['force'].append(dict(trial=key,**read(force)))
        tables['trials'].append(m)
    tables['statistics'] = list(summarize(tables['trials']))
    for name,records in tables.items():
        write(out/(name+'.csv'),records)
    print(' '.join(f'{k}={len(v)}' for k,v in sorted(tables.items())))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('results', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    export(args.results, args.output)
