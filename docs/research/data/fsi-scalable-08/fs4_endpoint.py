"""Audit the single FS4 extended-budget run after it exits; never launch a solver."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import struct
import numpy as np


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def classify(count, success, initial, reported, true, limit, original_count, original_initial):
    if initial!=original_initial or not all(math.isfinite(v) and v>=0 for v in (reported,true)):
        raise ValueError('Changed initial owner norm or invalid terminal norms')
    if not 0<count<=20424 or (not success and count!=20424):
        raise ValueError('Native failure did not exhaust the declared cycle budget')
    if success and reported>=limit:
        raise ValueError('Native success contradicts its strict reported-norm threshold')
    if count<=original_count:
        return 'earlier_than_historical_endpoint'
    if not success:
        return 'exhausted_24_cycles'
    return 'fs4_linear_passed' if true<=limit else 'native_success_true_owner_rejected'


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('budget',type=Path)
    cli.add_argument('pair',type=Path,help='640 pair.json')
    cli.add_argument('output',type=Path)
    args = cli.parse_args()
    run = json.loads(args.budget.read_text())
    pair = json.loads(args.pair.read_text())
    if (sha(args.pair)!='1c9b25e1f95a9333cb2d76c1f4aa362c58de85f3ac1b7d53415a18516b5c1538' or
            run['pair_sha256']!=sha(args.pair) or run['binary']!=pair['arms']['original']['binary'] or
            run['capture_sha256']!=pair['capture_sha256'] or run['library']!=pair['library'] or
            run['qualification'] not in ('fs4_linear_passed','fs4_linear_rejected') or
            (run['original_cycles'],run['diagnostic_cycles'],run['restart'])!=(20,24,850) or run['exit_code']!=0):
        raise ValueError('Unqualified FS4 run or changed one-variable design')
    old = pair['arms']['observer']['samples'][-1]
    old_count,old_initial = int(old[1]),float(old[2])
    limit = max(float(old[6]),float(old[5])*old_initial)
    if (old_count!=17020 or old_initial!=5.9653020814159437e-14 or run['limit']!=limit or
            run['initial']!=old_initial or pair['bitwise_equal_count']!=32):
        raise ValueError('Historical same-equation original/observer endpoint differs')
    root = args.budget.resolve().parent
    rcr_squared = np.longdouble(0)
    r_squared = np.longdouble(0)
    for rank in range(32):
        stem = f'fs4-{rank:03}'
        path = root/(stem+'.paired')
        if sha(path)!=run['returns'][path.name]:
            raise ValueError('Changed returned native shard '+path.name)
        with (root/'equation'/(stem+'.raw')).open('rb') as f:
            n,_,_,owned,dof,_ = struct.unpack('<6i',f.read(24))
        if dof!=4 or not 0<=owned<=n:
            raise ValueError('Invalid original native owner layout')
        with path.open('rb') as f:
            count,success,initial,reported,_,true = struct.unpack('<2i4d',f.read(40))
            fields=np.fromfile(f,'<f8').reshape(3,n,dof)
        if (count!=run['endpoint_iterations'] or success!=int(run['native_success']) or
                initial!=old_initial or reported!=run['reported'] or not np.isfinite(fields).all()):
            raise ValueError('Returned per-rank endpoint disagrees with recorded native result')
        if not math.isclose(true,run['true_owner_residual'],rel_tol=1e-12):
            raise ValueError('Native return-to-owner residual mismatch')
        rcr_squared += np.sum(fields[1,:owned].astype(np.longdouble)**2)
        r_squared += np.sum(fields[2,:owned].astype(np.longdouble)**2)
    rcr,residual = float(np.sqrt(rcr_squared)),float(np.sqrt(r_squared))
    if (run['active_face_rank_pairs']!=4 or not rcr>0 or
            not math.isclose(rcr,run['rcr_owner_norm'],rel_tol=1e-12) or
            not math.isclose(residual,run['true_owner_residual'],rel_tol=1e-12)):
        raise ValueError('Incomplete coupled operator or independent owner check')
    decision = classify(count,success,initial,reported,residual,limit,old_count,old_initial)
    receipt = dict(job=run['job'],budget_sha256=sha(args.budget),pair_sha256=sha(args.pair),
                   original_binary=run['binary'],library=run['library'],capture_sha256=run['capture_sha256'],
                   script_sha256=sha(Path(__file__)),old_count=old_count,old_true_residual=float(old[4]),
                   new_count=count,budget=20424,initial=initial,reported=reported,limit=limit,
                   true_owner_residual=residual,rcr_owner_norm=rcr,native_success=bool(success),
                   true_owner_passed=residual<=limit,assessment=decision)
    with args.output.open('x') as f:
        json.dump(receipt,f,indent=2,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
