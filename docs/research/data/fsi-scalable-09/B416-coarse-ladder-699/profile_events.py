"""Summarize nonexclusive PETSc stage events and EONSim native timing records."""
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import statistics
import sys


def matches(name):
    return name in {
        'summary', 'SNESSolve', 'SNESJacobianEval', 'KSPSolve', 'PCApply', 'PCSetUp',
        'VecScatterBegin', 'VecScatterEnd', 'KSPGMRESOrthog', 'VecMDot', 'VecNorm',
        'MatMult', 'MatAssemblyBegin', 'MatAssemblyEnd',
    } or name.startswith(('FSI_', 'PCGAMG', 'PCSetUp_GAMG', 'FSIFluid', 'FSISolid', 'FSIInsert'))


def read_events(path):
    groups = defaultdict(list)
    with path.open(newline='') as source:
        for row in csv.DictReader(source):
            name = row['Event Name']
            if not name or not row['Rank'] or not row['Count'] or float(row['Count']) <= 0:
                continue
            if matches(name):
                groups[row['Stage Name'], name].append(row)
    result = {}
    for (stage, name), rows in sorted(groups.items()):
        label = stage + '/' + name
        result[label] = dict(
            active_ranks=len({int(row['Rank']) for row in rows}),
            max_count=int(max(float(row['Count']) for row in rows)),
            max_rank_seconds=max(float(row['Time']) for row in rows),
            median_rank_seconds=statistics.median(float(row['Time']) for row in rows),
            max_rank_messages=max(float(row['Num Messages']) for row in rows),
            max_rank_reductions=max(float(row['Num Reductions']) for row in rows),
        )
    return result


def native_timings(path):
    reports = []
    responses = []
    coarse = set()
    for line in path.read_text().splitlines():
        if not line.startswith(('solver_report ', 'rcr_port_stats rank=0 ', 'monolithic_mg_stats rank=0 ')):
            continue
        fields = dict(re.findall(r'(\w+)=([^\s]+)', line))
        if line.startswith('solver_report '):
            reports.append(fields)
        elif line.startswith('rcr_port_stats '):
            responses.append({k: int(fields[k]) for k in ('rebuilds','responses','setup_reductions','applications','apply_reductions')})
        else:
            coarse.add(int(fields['coarse_processes']))
    timing = ('solve_seconds', 'assembly_seconds', 'assembly_finalize_seconds', 'schur_setup_seconds',
              'linear_seconds', 'ghost_seconds', 'failure_sync_seconds', 'linear_diagnostic_seconds')
    return dict(accepted_steps=len(reports), per_step_timing_sum={
        key: sum(float(row[key]) for row in reports) for key in timing
    }, observed_coarse_processes=sorted(coarse), rcr_rank0_step_records=responses)


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    result = dict(events=read_events(arm/'petsc-profile.csv'), native=native_timings(arm/'solve.log'))
    print(json.dumps(result, indent=2, allow_nan=False))
