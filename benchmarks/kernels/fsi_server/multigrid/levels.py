"""Reduce complete eon_amg per-rank logs into one local CSV per run."""
from collections import defaultdict
from pathlib import Path
import argparse
import csv
import gzip
import math

PHASES = ['pre','post','coarse','residual','restrict','interpolate']


def parse(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(str(path), 'rt', errors='replace') as f:
        for line in f:
            rank = None
            if line.startswith('rank='):
                tag, _, line = line.partition(' ')
                rank = int(tag.split('=',1)[1])
            if line.startswith('eon_amg '):
                record = {}
                for item in line.split()[1:]:
                    k,v = item.split('=')
                    record[k] = float(v) if k.endswith('_s') else int(v)
                if rank is not None and rank != record['rank']:
                    raise ValueError('inconsistent log rank')
                yield record


def unique(rows, key):
    a = {r[key] for r in rows}
    if len(a) != 1:
        raise ValueError('inconsistent ' + key + ' across ranks')
    return a.pop()


def levels(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row['generation']].append(row)
    if not groups:
        raise ValueError('no eon_amg records found, check interposition and stderr capture')
    for gen, records in sorted(groups.items()):
        size = unique(records,'np')
        n = unique(records,'levels')
        calls = unique(records,'cycles')
        total_rows = unique(records,'global_rows')
        if len(records) != size*n or sorted(set(r['level'] for r in records)) != list(range(n)):
            raise ValueError('incomplete rank or level set for generation {}'.format(gen))
        if not calls:
            # A setup-only HMG builder never enters the native cycle.
            raise ValueError('no native cycles observed for generation {}'.format(gen))
        for i in range(n):
            data = [r for r in records if r['level'] == i]
            if sorted(r['rank'] for r in data) != list(range(size)):
                raise ValueError('missing or duplicate ranks')
            result = {'generation':gen,'np':size,'cycles':calls,'level':i,
                      'levels':n,'global_rows':total_rows}
            for k in ('functions','down','up','smoother'):
                result[k] = unique(data,k)
            for k in ('rows','nnz','matrix_bytes','p_nnz','p_bytes','r_nnz','r_bytes'):
                result[k] = sum(r[k] for r in data)
            if i == 0 and result['rows'] != total_rows:
                raise ValueError('incomplete row ownership')
            for phase in PHASES:
                count = phase+'_calls'
                expected = calls if (phase == 'coarse') == (i == n-1) else 0
                if unique(data,count) != expected:
                    raise ValueError('expected a standard V cycle, invalid '+count)
                result[count] = expected
            # Whole-hierarchy setup and cycle time are recorded once per generation.
            for k in ['setup','cycle'] + PHASES + ['waitall']:
                x = [r[k+'_s'] for r in data]
                if not all(math.isfinite(t) and t >= 0 for t in x):
                    raise ValueError('invalid timing for '+k)
                mean = sum(x)/size
                hide = k in ('setup','cycle') and i > 0
                result[k+'_mean_s'] = '' if hide else mean
                result[k+'_max_s'] = '' if hide else max(x)
                result[k+'_max_over_mean'] = '' if hide or not mean else max(x)/mean
                if k != 'setup':
                    result[k+'_per_cycle_s'] = '' if hide else mean/calls
            result['waitalls_mean'] = sum(r['waitalls'] for r in data)/size
            yield result


def collect(paths, output):
    records = list(levels(r for p in paths for r in parse(p)))
    with output.open('x', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)
    return records


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('logs',nargs='+',type=Path)
    args = p.parse_args()
    records = collect(args.logs,args.output)
    print('generations',sum(r['level']==0 for r in records),'levels',len(records))
