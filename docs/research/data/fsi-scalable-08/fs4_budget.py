"""Reuse 640's original replay executable on 639's equation with exactly four more cycles."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'fsi-scalable-07'))
from native_fs4_capture import digest, native_paths, run, save


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('pair', type=Path, help='job 640 pair.json')
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    if not os.getenv('SLURM_JOB_ID') or sorted(os.sched_getaffinity(0))!=list(range(32)):
        cli.error('requires the 640 allocation layout and bindings')
    if digest(args.pair)!='1c9b25e1f95a9333cb2d76c1f4aa362c58de85f3ac1b7d53415a18516b5c1538':
        raise ValueError('Changed 640 original/observer receipt')
    pair = json.loads(args.pair.read_text())
    arm = pair['arms']['original']
    cmd = arm['command'].copy()
    origin = Path(cmd[-1])
    if digest(Path(cmd[-2]))!=arm['binary'] or digest(origin/'capture-fs4.json')!=pair['capture_sha256']:
        raise ValueError('Changed original native replay or equation receipt')
    native_paths()
    cap = json.loads((origin/'capture-fs4.json').read_text())
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    inputs = out/'equation'
    inputs.mkdir()
    cmd[-1] = str(inputs)
    os.environ.update(arm['threads'])
    receipt = dict(job=os.environ['SLURM_JOB_ID'], revision=pair['revision'], library=pair['library'],
                   script_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=HERE,text=True).strip(),
                   script_sha256=digest(Path(__file__)), capture_sha256=pair['capture_sha256'],
                   pair_sha256=digest(args.pair), binary=arm['binary'], threads=arm['threads'],
                   original_cycles=20, diagnostic_cycles=24, restart=850, modified_shards={},
                   qualification='open')
    try:
        for name, sha in cap['artifacts'].items():
            src, dst = origin/name, inputs/name
            if digest(src)!=sha:
                raise ValueError('Changed capture member '+name)
            if not name.endswith('.scaled'):
                dst.symlink_to(src)
                continue
            # 639 writes sh,nreq,prec,mItr,sD,relTol,absTol in native stream order.
            shutil.copyfile(src,dst)
            with dst.open('r+b') as f:
                head = f.read(36)
                _,_,_,cycles,restart,rel,absolute = struct.unpack('<5i2d',head)
                if (cycles,restart,rel,absolute)!=(20,850,1e-3,1e-23):
                    raise ValueError('Unexpected capture controls '+name)
                f.seek(12)
                f.write(struct.pack('<i',24))
            receipt['modified_shards'][name] = digest(dst)
        if len(receipt['modified_shards'])!=32:
            raise ValueError('Incomplete original partition')
        run(out,cmd,receipt,480,8*2**30)
        sums = np.zeros(2,dtype=np.longdouble)
        endpoint = None
        returns = {}
        for rank in range(32):
            stem = f'fs4-{rank:03}'
            with (inputs/(stem+'.raw')).open('rb') as f:
                n,_,_,owned,dof,_ = struct.unpack('<6i',f.read(24))
            path = out/(stem+'.paired')
            with path.open('rb') as f:
                count,success,initial,reported,db,true = struct.unpack('<2i4d',f.read(40))
                arrays = np.fromfile(f,'<f8').reshape(3,n,dof)
            if not np.isfinite(arrays).all() or not all(map(math.isfinite,(initial,reported,db,true))):
                raise ValueError('Nonfinite native return')
            state = (count,success,initial,reported,true)
            if endpoint is not None and state!=endpoint:
                raise ValueError('Rank-local native endpoint mismatch')
            endpoint = state
            owned_fields = arrays[1:,:owned,:].astype(np.longdouble)
            sums += np.sum(owned_fields**2,axis=(1,2))
            returns[path.name] = digest(path)
        port, residual = map(float,np.sqrt(sums))
        lines = (out/'solve.log').read_text().splitlines()
        rcr, = [line.split()[1:] for line in lines if line.split()[:1]==['fs4_rcr']]
        if (not 1<=count<=24*851 or int(rcr[0])!=4 or not port>0 or
                not math.isclose(residual,true,rel_tol=1e-12) or not math.isclose(port,float(rcr[1]),rel_tol=1e-12)):
            raise ValueError('Independent returned owner residual or RCR action disagrees')
        limit = max(absolute,rel*initial)
        receipt.update(endpoint_iterations=count,native_success=bool(success),initial=initial,reported=reported,
                       true_owner_residual=residual,limit=limit,active_face_rank_pairs=int(rcr[0]),
                       rcr_owner_norm=port,returns=returns,
                       qualification='fs4_linear_passed' if success and residual<=limit else 'fs4_linear_rejected')
    except Exception as error:
        receipt.update(qualification='failed',reason=str(error))
        raise
    finally:
        save(out/'budget.json',receipt)


if __name__=='__main__':
    main()
