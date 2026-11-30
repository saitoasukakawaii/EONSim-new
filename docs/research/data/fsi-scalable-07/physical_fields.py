"""Read capture vectors in PETSc's archived FP64/int32 layout, grouped by physical fine-row identity."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import numpy as np


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()


def objects(path,formats):
    """Seek past AIJ payloads. Only the distributed vector data are memory mapped."""
    result=[]
    with path.open('rb') as stream:
        for kind in formats:
            if kind=='A':
                ident,m,n,nnz=struct.unpack('>4i',stream.read(16))
                if ident!=1211216 or min(m,n)<=0 or nnz<0:
                    raise ValueError('Unsupported assembled matrix header')
                stream.seek(4*m+12*nnz,1)
            else:
                ident,n=struct.unpack('>2i',stream.read(8))
                if ident!=1211214 or n<=0:
                    raise ValueError('Unsupported vector header')
                result.append(np.memmap(path,dtype='>f8',mode='r',offset=stream.tell(),shape=(n,)))
                stream.seek(8*n,1)
        if stream.tell()!=path.stat().st_size:
            raise ValueError('Unexpected PETSc capture extent')
    return result


def stage_norms(file,ranks):
    _,_,left,right=objects(file('initial.bin'),'AAVVVV')
    labels=('velocity','pressure','solid','mesh','body','boundary','other')
    stages=('presmoothed','corrected','postsmooth','returned')
    data={stage:objects(file(stage+'.bin'),'VV') for stage in stages}
    accum=np.zeros((len(stages),2,2,len(labels)),dtype=np.longdouble)
    solid_left_min,solid_left_max=np.inf,0.
    begin=0
    for rank in range(ranks):
        name=file('rank'+str(rank)+'.tsv')
        rows=np.loadtxt(name,dtype=np.int64,skiprows=1,usecols=(0,1,2,10),ndmin=2)
        end=begin+len(rows)
        if not len(rows):
            continue
        index,owners,active,fields=rows.T
        if (not np.array_equal(index,np.arange(begin,end)) or np.any(owners!=rank)
                or np.any((active<0)|(active>1)) or np.any((fields<0)|(fields>=len(labels)))):
            raise ValueError('Invalid physical row numbering or semantics')
        sl=slice(begin,end)
        if np.any(left[sl]<=0) or np.any(right[sl]<=0):
            raise ValueError('Invalid physical scaling')
        scales=left[sl][(active==1)&(fields==labels.index('solid'))]
        if len(scales):
            solid_left_min=min(solid_left_min,float(min(scales)))
            solid_left_max=max(solid_left_max,float(max(scales)))
        for i,stage in enumerate(stages):
            x,r=data[stage]
            physical=(x[sl].astype(np.longdouble)*right[sl], r[sl].astype(np.longdouble)/left[sl])
            for j,arr in enumerate(physical):
                if not np.isfinite(arr).all():
                    raise ValueError('Nonfinite physical field')
                for k in (0,1):
                    for f in range(len(labels)):
                        v=arr[(active==k)&(fields==f)]
                        accum[i,j,k,f]+=v@v
        begin=end
    if begin!=len(left) or any(len(v)!=begin for pair in data.values() for v in pair):
        raise ValueError('Incomplete fine row coverage')
    values={}
    for i,stage in enumerate(stages):
        values[stage]={key:{kind:dict(zip(labels,map(float,np.sqrt(accum[i,j,k]))))
                            for k,kind in enumerate(('constrained','free'))}
                       for j,key in enumerate(('physical_solution','physical_bulk_residual'))}
    return values,solid_left_min,solid_left_max


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('receipt',type=Path)
    cli.add_argument('sha256')
    cli.add_argument('output',type=Path)
    args=cli.parse_args()
    if digest(args.receipt)!=args.sha256:
        raise ValueError('Changed capture receipt')
    cap=json.loads(args.receipt.read_text())
    if cap['capture']!='complete' or 0 not in cap['levels']:
        raise ValueError('Complete fine-layer capture required')
    folder=args.receipt.parent
    def file(suffix):
        name='rcr_bulk_mg-app1-level0-'+suffix
        p=folder/name
        if digest(p)!=cap['outputs'][name]:
            raise ValueError('Changed physical fine layer '+name)
        return p
    values,solid_left_min,solid_left_max=stage_norms(file,cap['ranks'])
    result=dict(capture_sha256=args.sha256,alternative=cap.get('alternative','actual'),
                level=cap.get('alternative_level'),stage_norms=values,
                scope='bulk response to first outer direction after live prolongations; physical x=D_R*x_scaled, r=r_scaled/D_L')
    if solid_left_max>0:
        result['free_solid_left_range']=[solid_left_min,solid_left_max]
    with args.output.open('x') as target:
        json.dump(result,target,indent=2,allow_nan=False)
        target.write('\n')


if __name__=='__main__':
    main()
