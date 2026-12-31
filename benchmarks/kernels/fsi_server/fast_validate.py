"""Parallel drop-in for matrix_verify.physics. Run after the solver has stopped.
Uses the original validation modules. Never parallelize a reduction over a field.
"""
import csv
import json
import multiprocessing as mp
import os
import time
from array import array
from types import SimpleNamespace

import numpy as np
import compare_fields as cf
import series
from matrix_plan import require


def _terms(file):
    # Transfer parsed terms, never rank-local sums. Integers stay integers.
    node,component,fluid,solid = array('q'),array('b'),array('d'),array('d')
    with file.open() as src:
        for row in csv.DictReader(src):
            k=int(row['component'])
            if k not in (0,1,2):
                raise ValueError('invalid interface component')
            node.append(int(row['node']))
            component.append(k)
            fluid.append(float(row['fluid_residual']))
            solid.append(float(row['solid_residual'] or 0.))
    return node,component,fluid,solid


def _force(pool,folder,n,nr,parts,timing):
    files=[folder/('sol_power_step%d_rank%d_terms.csv'%(n,r)) for r in range(nr)]
    if set(files)!=set(folder.glob('sol_power_step%d_rank*_terms.csv'%n)):
        raise ValueError('incomplete interface force replay')
    vectors={}
    t=time.monotonic()
    # Ordered imap preserves the serial rank, row and component sequence.
    for block in pool.imap(_terms,files,chunksize=1):
        for node,component,fluid,solid in zip(*block):
            entry=vectors.setdefault((node,component),[0.,0.])
            entry[0]+=fluid
            entry[1]+=solid
    timing['terms_s']=time.monotonic()-t
    t=time.monotonic()
    report=series._force_metrics(vectors)
    report.update(step=n,**series._split_loads(folder,nr,parts,vectors))
    timing['constraints_s']=time.monotonic()-t
    return report


def _timed(func,*args):
    start=time.monotonic()
    out=func(*args)
    return time.monotonic()-start,out


def _launch(pool,a):
    roots=(a.reference,a.candidate)
    history,times=cf.histories(roots,a.stem,a.steps)
    left,right=[cf.inventory(root,a.stem,n,times,a.interval)
                for root,n in zip(roots,(a.ranks,a.candidate_ranks))]
    require(left.keys()==right.keys(),'Different VTU snapshots or boundary output')
    gap=pool.apply_async(_timed,(cf.interface_gaps,right))
    # Process the largest regions first. Each worker runs the serial comparator.
    todo={}
    for key in sorted(left,key=lambda k:(k[2],k[1])):
        todo[key]=pool.apply_async(_timed,(cf.compare_pieces,left[key],right[key],key[1],key[2]))
    return left,history,times,gap,todo


def _finish(a,work,timing):
    left,history,times,gap,todo=work
    snapshots={}
    for key in left:
        step,solid,boundary=key
        name='step'+str(step) if step else 'final'
        region=('solid' if solid else 'fluid')+('_boundary' if boundary else '')
        elapsed,value=todo[key].get()
        timing[name+'_'+region+'_s']=elapsed
        snapshots.setdefault(name,{})[region]=value
    timing['interface_s'],gaps=gap.get()
    return dict(reference=str(a.reference),candidate=str(a.candidate),ranks=a.ranks,
                candidate_ranks=a.candidate_ranks,steps=len(times),snapshots=snapshots,
                csv=history,interface=gaps)


def physics(folder,reference,parts,n,nr,ref_ranks,save,workers=None,timing=None):
    if timing is None:
        timing={}
    start=time.monotonic()
    workers=int(workers or os.environ.get('EON_VERIFY_WORKERS','15'))
    require(1<=workers<=32,'invalid validation worker count')
    a=SimpleNamespace(reference=reference,candidate=folder,steps=n,interval=n,
                      interface=True,stem='sol',ranks=ref_ranks,candidate_ranks=nr)
    with mp.Pool(workers) as pool:
        work=_launch(pool,a)
        timing['start_inventory_s']=time.monotonic()-start
        force=_force(pool,folder,n,nr,parts,timing)
        save(folder/'force.json',force)
        require(force['constraint_status']=='ok' and force['free_status']=='ok',
                'interface forces or constraints')
        result=_finish(a,work,timing)
    base=json.loads((reference/'force.json').read_text())
    result['force']={key:cf.metrics(np.atleast_1d(base[key]),np.atleast_1d(force[key])) for key in
                     ('reaction','reaction_l2','free_net','free_net_l2','free_normalized')}
    for k in ('velocity','displacement','mesh_velocity'):
        require(k in result['interface'],'incomplete interface '+k)
    save(folder/'accuracy.json',result)
    timing['elapsed_s']=time.monotonic()-start
    return dict(free_normalized=force['free_normalized'],reaction_l2=force['reaction_l2'])
