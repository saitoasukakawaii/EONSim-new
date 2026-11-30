"""Read all-rank PETSc times for the finest free structural block."""
import csv
import math
import statistics


def audit_events(path, ranks):
    phases = ('Extract','Update','Setup','Apply')
    names = {'FSI_L0_Solid'+phase:phase for phase in phases}
    data = {phase:{} for phase in phases}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            phase = names.get(row['Event Name'])
            if phase is None or int(row['Count'])==0:
                continue
            rank,count,seconds = int(row['Rank']),int(row['Count']),float(row['Time'])
            if not 0<=rank<ranks or count<=0 or not math.isfinite(seconds) or seconds<0:
                raise ValueError('Invalid PETSc structural event')
            old_count,old_time = data[phase].get(rank,(0,0.))
            data[phase][rank] = (count+old_count,seconds+old_time)
    result = {}
    for phase,by_rank in data.items():
        if not by_rank and phase=='Update':
            result[phase] = dict(count=0)
            continue
        if set(by_rank)!=set(range(ranks)) or len({v[0] for v in by_rank.values()})!=1:
            raise ValueError('Incomplete structural event '+phase)
        times = [v[1] for v in by_rank.values()]
        result[phase] = dict(count=by_rank[0][0],min_rank_seconds=min(times),
                             median_rank_seconds=statistics.median(times),max_rank_seconds=max(times))
    if result['Setup']['count']!=result['Extract']['count']+result['Update']['count']:
        raise ValueError('Structural matrix and KSP setup counts differ')
    return result
