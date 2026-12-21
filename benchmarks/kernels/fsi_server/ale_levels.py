"""Collect rank-local ALE V-cycle timings. See README.md for the link-time profiler."""
import argparse
import csv
import math
from pathlib import Path
import sys

PHASES = ('down', 'up', 'residual', 'restriction', 'interpolation', 'coarse')
KEYS = PHASES + ('waitall', 'allgatherv')
COUNTS = tuple(k+'_calls' for k in PHASES) + ('wait_calls', 'gather_calls')


def summarize(logs, ranks, expected):
    """Reject missing workers, unresolved profile hooks and incorrect block selection."""
    if ranks <= 0 or expected <= 0:
        raise ValueError('expected positive rank and cycle counts')
    totals, items = {}, {}
    for rank, line in logs:
        words = line.split()
        if not words or words[0] not in ('ale_cycles', 'ale_level'):
            continue
        if not 0 <= rank < ranks:
            raise ValueError('unexpected rank')
        row = dict(pair.split('=', 1) for pair in words[1:])
        if words[0] == 'ale_cycles':
            if rank in totals or int(row['count']) != expected or int(row['levels']) < 2:
                raise ValueError('unexpected number of V cycles or levels')
            totals[rank] = (int(row['levels']), float(row['seconds']))
        else:
            key = rank, int(row['index'])
            if key in items:
                raise ValueError('duplicate level')
            items[key] = {k: float(row[k]) if k in KEYS else int(row[k])
                          for k in KEYS + COUNTS + ('min_rows', 'max_rows')}
    if len(totals) != ranks or len({v[0] for v in totals.values()}) != 1:
        raise ValueError('inconsistent rank set or hierarchy depth')
    levels = totals[0][0]
    if set(items) != {(r, i) for r in range(ranks) for i in range(levels)}:
        raise ValueError('incomplete V-cycle data')
    for r, (_, seconds) in totals.items():
        if not math.isfinite(seconds) or seconds <= 0:
            raise ValueError('invalid cycle time')
        inclusive = 0.
        for i in range(levels):
            entry = items[r, i]
            if any(not math.isfinite(v) or v < 0 for v in entry.values()):
                raise ValueError('invalid level sample')
            if not 0 < entry['min_rows'] <= entry['max_rows']:
                raise ValueError('invalid level size')
            duration = sum(entry[k] for k in PHASES)
            if entry['waitall'] + entry['allgatherv'] > duration + 1.e-8:
                raise ValueError('communication exceeds enclosing phase')
            inclusive += duration
        if inclusive > seconds + 1.e-8:
            raise ValueError('overlapping V-cycle timers')
        if any(items[r, 0][k+'_calls'] != expected for k in PHASES[:-1]):
            raise ValueError('requires one pre- and post-sweep and a standard V-cycle')
        if sum(items[r, i]['coarse_calls'] for i in range(levels)) < expected:
            raise ValueError('missing coarse solver times')
    result = []
    for i in range(levels):
        group = [items[r, i] for r in range(ranks)]
        bounds = {(x['min_rows'], x['max_rows']) for x in group}
        if len(bounds) != 1:
            raise ValueError('inconsistent global hierarchy sizes')
        low, high = bounds.pop()
        row = dict(level=i, ranks=ranks, cycles=expected, min_rows=low, max_rows=high)
        for k in KEYS:
            row[k+'_mean_s'] = sum(x[k] for x in group)/ranks
            row[k+'_max_s'] = max(x[k] for x in group)
        for k in COUNTS:
            row[k+'_mean'] = sum(x[k] for x in group)/ranks
        row['level_mean_s'] = sum(row[k+'_mean_s'] for k in PHASES)
        row['cycle_total_mean_s'] = sum(s for _, s in totals.values())/ranks
        result.append(row)
    return result


def read(directory, ranks):
    for rank in range(ranks):
        with (directory/('rank.%d.log'%rank)).open(errors='replace') as stream:
            for line in stream:
                if line.startswith(('ale_cycles ', 'ale_level ')):
                    yield rank, line


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('--ranks', type=int, required=True)
    p.add_argument('--cycles', type=int, required=True, help='verified ALE PC calls per rank from blocks.py')
    args = p.parse_args()
    summary = summarize(read(args.directory, args.ranks), args.ranks, args.cycles)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(summary[0]))
    writer.writeheader()
    writer.writerows(summary)
