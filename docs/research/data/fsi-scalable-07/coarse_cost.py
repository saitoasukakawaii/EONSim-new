"""Audit the measured coarse profile. Durations may overlap and are reported separately."""
import csv
import math
from collections import Counter, defaultdict
import statistics
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'fsi-scalable-05'))
from physics_telescope import COARSE_FIELDS


def audit_cost(folder,ranks,outer_iterations):
    from paired_tube import digest
    from tube_protocol import records
    log=(folder/'solve.log').read_text().splitlines()
    if any('coarse_profile_write_failed ' in line for line in log):
        raise ValueError('Rank-local coarse cost profile write failed')
    generations=Counter(row['prefix'] for row in records(log,'physics_coarse ')
                        if row.get('policy')=='measured_single_owner')
    keys=('checks','local_check','check_mpi','returns','return_mpi','parent_time','child_calls','child_time')
    data=defaultdict(dict)
    hashes={}
    for rank in range(ranks):
        path=folder/f'coarse-cost-rank{rank}.tsv'
        hashes[path.name]=digest(path)
        for words in csv.reader(path.read_text().splitlines(),delimiter='\t'):
            field,gen,owner,rows=words[:4]
            if field not in COARSE_FIELDS or int(owner)!=rank or int(rows)<0 or len(words)!=13 or words[-1] not in ('0','1'):
                raise ValueError('Unexpected coarse cost field/ownership')
            key=(field,int(gen))
            if rank in data[key]:
                raise ValueError('Duplicate rank/generation record')
            values=list(map(float,words[4:12]))
            if any(not math.isfinite(v) or v<0 for v in values):
                raise ValueError('Invalid coarse timer or call count')
            data[key][rank]=dict(zip(keys,values),rows=int(rows),wrapped=int(words[-1]))
    events=defaultdict(set)
    child_work=defaultdict(set)
    outer={}
    with (folder/'events.csv').open() as stream:
        for row in csv.DictReader(stream):
            name=row['Stage Name']
            if row['Event Name']=='EonOuterOrthog' and float(row['Count'])>0:
                rank=int(row['Rank'])
                count,seconds=outer.get(rank,(0,0.))
                outer[rank]=(count+int(row['Count']),seconds+float(row['Time']))
            if name.startswith('Measured-') and row['Event Name']=='summary':
                events[name].add(int(row['Rank']))
            if name.startswith('Measured-') and name.endswith('-child') and row['Event Name']!='summary' and float(row['Count'])>0:
                child_work[name].add(int(row['Rank']))
    if set(outer)!=set(range(ranks)) or any(count!=outer_iterations or seconds<0 or not math.isfinite(seconds)
            for count,seconds in outer.values()):
        raise ValueError('True outer FGMRES orthogonalization events differ from the correction history')
    results={}
    expected={(field,gen) for field,count in generations.items() for gen in range(1,count+1)}
    if set(generations)!=set(COARSE_FIELDS) or set(data)!=expected:
        raise ValueError('Coarse cost generations differ from the live decisions')
    for (field,gen),by_rank in data.items():
        base='Measured-'+field+str(gen)
        if set(by_rank)!=set(range(ranks)) or events[base+'-parent']!=set(range(ranks)):
            raise ValueError('Missing rank-wise coarse timers or parent PETSc stage')
        checks={r['checks'] for r in by_rank.values()}
        returns={r['returns'] for r in by_rank.values()}
        child=sum(r['child_calls'] for r in by_rank.values())
        if len(checks)!=1 or len(returns)!=1 or min(checks)<1 :
            raise ValueError('Inconsistent measured parent/child counts')
        wrapped={r['wrapped'] for r in by_rank.values()}
        owners={rank for rank,r in by_rank.items() if r['child_calls']}
        if len(wrapped)!=1 or child!=(next(iter(returns)) if wrapped=={1} else 0):
            raise ValueError('Coarse return counts disagree with retain/reduce decision')
        if child and (len(owners)!=1 or owners!=child_work[base+'-child']):
            raise ValueError('Missing active child PETSc stage')
        results[base]={key:dict(minimum=min(vals),maximum=max(vals),median=statistics.median(vals))
                       for key in keys for vals in [[r[key] for r in by_rank.values()]]}
        results[base]['decision']='reduce' if wrapped=={1} else 'retain'
        results[base]['owners']=[k for k,r in by_rank.items() if r['rows']]
        results[base]['active_children']=[k for k,r in by_rank.items() if r['child_calls']]
    return dict(raw_sha256=hashes,stages=results,outer_orthogonalization=outer,
                interpretation='MPI times include waiting. Parent/child PETSc events are not additive.')
