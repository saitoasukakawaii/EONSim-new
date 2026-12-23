"""Check the nodal_trace/LOWER FSI tree, then average cumulative timings over MPI ranks."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import sys

from summarize import read, rows


SOLVES = {
    ('-', 'KSPSolve'): 'outer',
    ('fieldsplit_fluid_', 'KSPSolve'): 'fluid',
    ('fieldsplit_fluid_fieldsplit_velocity_', 'velocity_first'): 'velocity',
    ('fieldsplit_fluid_fieldsplit_pressure_', 'KSPSolve'): 'pressure',
    ('fieldsplit_solid_', 'KSPSolve'): 'solid',
    ('fieldsplit_mesh_', 'KSPSolve'): 'ale',
}
INNER = {'fieldsplit_solid_': 'solid', 'fieldsplit_mesh_': 'ale'}
TRAINERS = {prefix+'seed_': name for prefix, name in INNER.items()}
OUTER = ('spmv', 'dot', 'update', 'norm', 'scale', 'reduce')
COUNTS = ('outer_pc_calls',) + tuple(name + suffix for name in INNER.values()
                                    for suffix in ('_iterations', '_pc_calls', '_seed_solves', '_seed_iterations'))
COUNTS += tuple('outer_'+name+'_calls' for name in OUTER)


def correction(events, shells, pipeline=False, outer=None):
    cost = {}
    pc = []
    seen = set()
    own = 0.
    for row in events:
        key = row['prefix'], row['role']
        identity = key, int(row['object'])
        inc, local = float(row['inclusive']), float(row['self'])
        if identity in seen or not (0 <= local <= inc and math.isfinite(inc)):
            raise ValueError('duplicate event or invalid time')
        seen.add(identity)
        own += local
        calls = int(row['calls'])
        if calls <= 0 or int(row['its']) < 0:
            raise ValueError('invalid call or iteration count')
        if key in SOLVES:
            name = SOLVES[key]
            if name in cost or (name == 'outer' and calls != 1):
                raise ValueError('ambiguous block')
            cost[name] = inc
            if name == 'outer':
                cost['iterations'] = int(row['its'])
            elif calls != cost.get('outer_pc_calls'):
                raise ValueError('expected one child solve per outer PC application')
            if row['prefix'] in INNER:
                cost[name+'_iterations'] = int(row['its'])
        elif row['prefix'] in TRAINERS and row['role'] == 'KSPSolve':
            # Already timed inside the named child. Break out the training
            # work without adding its inclusive time twice.
            name = TRAINERS[row['prefix']]
            for suffix, count in [('_seed_solves', calls), ('_seed_iterations', int(row['its']))]:
                cost[name+suffix] = cost.get(name+suffix, 0) + count
        elif row['prefix'] in INNER and row['role'] == 'PCApply':
            # An optional shell encloses the physical PC. Count the latter
            # (last in first-entry order), including extra training actions.
            cost[INNER[row['prefix']]+'_pc_calls'] = calls
        elif key == ('-', 'PCApply'):
            # PIPEFGMRES primes its pipeline once per cycle and can restart
            # early. Compare all children with the actual outer PC count.
            if (pipeline and calls <= cost['iterations']) or (not pipeline and calls != cost['iterations']):
                raise ValueError('unexpected PCApply count')
            if calls != cost.setdefault('outer_pc_calls', calls):
                raise ValueError('inconsistent PCApply counts')
            pc.append(inc)
        elif row['role'].startswith('velocity_'):
            raise ValueError('expected only the LOWER velocity solve')
    if not set(SOLVES.values()).issubset(cost) or len(pc) != shells:
        raise ValueError('incomplete tree')
    for label in COUNTS:
        cost.setdefault(label, 0)
    # In the original path both the shell and its nested FieldSplit have prefix "-".
    # The shell encloses all other PC applications. Compact mode calls the children directly.
    cost['pc'] = max(pc)
    cost['fluid_other'] = cost['fluid'] - cost['velocity'] - cost['pressure']
    cost['pc_other'] = cost['pc'] - cost['fluid'] - cost['solid'] - cost['ale']
    cost['outer_other'] = cost['outer'] - cost['pc']
    # Legacy logs have no per-kernel samples. Keep their entire non-PC
    # time in rest and mark them outer_traced=0 in both CSVs.
    for name in OUTER:
        if outer is None:
            cost['outer_'+name] = 0.
            continue
        if name not in outer or name+'_calls' not in outer:
            raise ValueError('incomplete outer trace')
        value, calls = float(outer[name]), int(outer[name+'_calls'])
        if not math.isfinite(value) or value < 0 or calls < 0 or (calls == 0 and value):
            raise ValueError('invalid outer operation: ' + name)
        cost['outer_'+name] = value
        cost['outer_'+name+'_calls'] = calls
    cost['outer_rest'] = cost['outer_other'] - sum(cost['outer_'+name] for name in OUTER)
    if min(cost.values()) < -1e-8 or not math.isclose(own, cost['outer'], abs_tol=1e-8):
        raise ValueError('non-additive trace')
    return cost


def parse(folder, protocol='fixed'):
    meta = read(folder, protocol)
    command = json.loads((folder/'run.json').read_text())['command']
    pipeline = '-ksp_type' in command and command[command.index('-ksp_type')+1] == 'pipefgmres'
    detailed = False
    for pos, arg in enumerate(command):
        if arg == '-pc_outer_trace':
            detailed = pos+1 == len(command) or command[pos+1].lower() not in ('0', 'false', 'no', 'off')
    meta['outer_traced'] = int(detailed)
    with (folder/'run.log').open(errors='replace') as log:
        steps = list(rows(log, 'phase_step'))
    if any(int(s['attempts']) != 1 for s in steps):
        raise ValueError('requires a single attempt per accepted step')
    expected = [(int(s['step']), i+1) for s in steps for i in range(int(s['snes']))]
    samples = []
    shells = None
    for rank in range(meta['ranks']):
        traces = defaultdict(list)
        outer = {}
        with (folder/('rank.%d.log' % rank)).open(errors='replace') as log:
            for line in log:
                if 'block_trace' not in line and 'outer_trace' not in line:
                    continue
                if not line.startswith(('block_trace ', 'outer_trace ')):
                    raise ValueError('invalid or stationary trace')
                d = dict(token.split('=', 1) for token in line.split()[1:])
                if int(d['rank']) != rank:
                    raise ValueError('wrong rank')
                key = int(d['attempt']), int(d['correction'])
                if line.startswith('outer_trace '):
                    if key in outer:
                        raise ValueError('duplicate outer trace')
                    outer[key] = d
                else:
                    traces[key].append(d)
        if sorted(traces) != expected:
            raise ValueError('missing correction')
        if sorted(outer) != (expected if detailed else []):
            raise ValueError('missing or unexpected outer trace')
        sample = [Counter() for _ in steps]
        for (step, ordinal), events in traces.items():
            if shells is None:
                shells = sum((r['prefix'], r['role']) == ('-', 'PCApply') for r in events)
                if shells not in (1, 2):
                    raise ValueError('invalid shell nesting')
            sample[step-1].update(correction(events, shells, pipeline, outer.get((step, ordinal))))
        if any(p['iterations'] != int(s['ksp']) for p, s in zip(sample, steps)):
            raise ValueError('iteration mismatch')
        samples.append(sample)
    labels = sorted(set(samples[0][0]) - {'iterations'} - set(COUNTS))
    per_step = []
    for j, step in enumerate(steps):
        stats = dict(size=meta['size'], name=folder.name, step=j+1, ksp=int(step['ksp']),
                     outer_traced=int(detailed))
        for key in COUNTS:
            values = {rank[j][key] for rank in samples}
            if len(values) != 1:
                raise ValueError('inconsistent operation counts across ranks: ' + key)
            stats[key] = values.pop()
        for label in labels:
            stats[label+'_s'] = sum(rank[j][label] for rank in samples) / len(samples)
        per_step.append(stats)
    for label in labels:
        totals = [sum(step[label] for step in rank) for rank in samples]
        meta[label+'_mean_s'] = sum(totals) / len(totals)
        meta[label+'_max_s'] = max(totals)
    meta['pc_layers'] = shells
    for key in COUNTS:
        meta[key] = sum(step[key] for step in per_step)
    return meta, per_step


def table(stream, data):
    writer = csv.DictWriter(stream, fieldnames=list(data[0]))
    writer.writeheader()
    writer.writerows(data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path, nargs='+')
    parser.add_argument('--steps-csv', type=Path)
    args = parser.parse_args()
    results = [parse(folder) for folder in args.runs]
    table(sys.stdout, [r[0] for r in results])
    if args.steps_csv:
        with args.steps_csv.open('w', newline='') as f:
            table(f, [step for _, steps in results for step in steps])
