"""Independent check of MS4 node 7591 ownership and its native copy trajectory in 527/564."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('capture',type=Path)
    cli.add_argument('replay',type=Path)
    cli.add_argument('output',type=Path)
    args=cli.parse_args()
    pre=args.capture/'ms-snapshot.json'
    past=args.replay/'replay.json'
    if sha(pre)!='0f4caae6a841c0df607cbef076111042029bfc3eed137da640c9f0fb4a0d8796' or sha(past)!='65f5edac74676e174c3d43279657e0ea7ba77548e16327ae0fdd61e06e13b4f4':
        raise ValueError('Changed historical equation or replay')
    index=json.loads(pre.read_text())['artifacts']
    identity={}; copies={}
    for rank in range(32):
        path=args.capture/f'ms-4-{rank:03}.raw'
        if sha(path)!=index[path.name]:
            raise ValueError('Changed MS4 unscaled local equation')
        identity[path.name]=index[path.name]
        with path.open('rb') as f:
            n,gn,nz,owned,dof=map(int,np.fromfile(f,'<i4',5))
            ids,perm=np.fromfile(f,'<i4',n),np.fromfile(f,'<i4',n)
        which=np.flatnonzero(ids==7591)
        if not len(which):
            continue
        if len(which)!=1 or dof!=3 or not 1<=perm[which[0]]<=n:
            raise ValueError('Invalid native node or permutation')
        local=int(which[0])
        returned=args.capture/f'ms-4-{rank:03}.returned'
        if sha(returned)!=index[returned.name]:
            raise ValueError('Changed MS4 saved native return')
        with returned.open('rb') as f:
            itr=int(np.fromfile(f,'<i4',1)[0])
            norms=np.fromfile(f,'<f8',2)
            x=np.fromfile(f,'<f8',n*3).reshape(n,3)
        copies[rank]=dict(local=local+1,permuted=int(perm[local]),owned=owned,is_owner=bool(perm[local]<=owned),
                          iterations=itr,native_initial=norms[0],native_final=norms[1],returned_z=x[local,2])
        identity[returned.name]=index[returned.name]
    if (set(copies)!={21,23,24} or {rank for rank,c in copies.items() if c['is_owner']}!={24}
            or [(copies[r]['local'],copies[r]['permuted'],copies[r]['owned']) for r in sorted(copies)]
               !=[(813,773,674),(96,688,603),(87,15,706)]):
        raise ValueError('Original ownership or replica changed')
    expected={21:'99f61a169e00607b2b68748867b4d30c2c99207b4eb1d0fa21403eafceedf202',
              24:'56930799d420e47204ada81fec09f617719f46ee7a893b148e144d24dd664926'}
    traces={}
    for rank in expected:
        copy=copies[rank]
        path=args.replay/f'trace-{rank:03}.dat'
        if sha(path)!=expected[rank]:
            raise ValueError('Changed native CG trace')
        wc,wr=np.loadtxt(path,max_rows=1)
        series=np.loadtxt(path,skiprows=1)
        if series.shape!=(2001,5) or not np.array_equal(series[:,0],np.arange(2001)) or min(wc,wr)<=0:
            raise ValueError('Inconsistent CG iteration record')
        unscaled=wc*series[:,1]
        if not np.isclose(unscaled[-1],copy['returned_z'],rtol=8*np.finfo(float).eps,atol=0):
            raise ValueError('Scaled CG trajectory does not return archived physical replica')
        traces[rank]=(unscaled,series[:,4])
        copy.update(wc=float(wc),wr=float(wr),is_owner=bool(copy['is_owner']))
        identity[path.name]=expected[rank]
    if not np.array_equal(traces[21][1],traces[24][1]):
        raise ValueError('Rank copies disagree about collective owner residual')
    gap=np.abs(traces[24][0]-traces[21][0])
    crossing={str(v):int(np.flatnonzero(gap>v)[0]) for v in (0.,1e-15,1e-12,1e-9,1e-6,1e-3)}
    data=dict(scope='MS4 mesh correction 527 and original-library CG replay 564 only',node=7591,
              capture_sha256=sha(pre),replay_sha256=sha(past),sources=identity,
              copies=copies,ranks_with_iteration_trace=sorted(expected),ranks_with_return_only=sorted(set(copies)-set(expected)),
              first_unscaled_gap_exceeding=crossing,
              first_gap=float(gap[crossing['0.0']]),final_gap=float(gap[-1]),
              minimum_owner_norm_iteration=int(np.argmin(traces[24][1])))
    with args.output.open('x') as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
