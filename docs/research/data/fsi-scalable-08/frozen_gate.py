"""Gate the returned full iterate on the archived, unscaled FP64 and wide CSR equation."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np

DATA = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DATA/'fsi-scalable-04'))
from refine_system import WIDE, audit, matrix, norm, read_layout, sha, vector


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('capture', type=Path)
    args = cli.parse_args()
    capfile = args.capture.resolve(strict=True)
    folder = capfile.parent
    cap = json.loads(capfile.read_text())
    case = cap['case']
    ranks = {'B416':32,'C409':64}[case]
    if cap['ranks']!=ranks or cap['capture']!='complete' or not cap.get('solid_defect'):
        raise ValueError('Incomplete structure capture')
    history = Path.home()/'workspace/fsi-scalable-03-runs'
    original = history/('B-system/lu-refined' if case=='B416' else 'C-first-64')
    partition = Path(cap['command'][9])
    if ({p.name:sha(p) for p in partition.iterdir() if p.is_file()}!=cap['partition'] or
        {n:sha(original/n) for n in ('operator.petsc','rhs.petsc','case.json')}!=cap['inputs'] or
        any(sha(folder/n)!=cap['outputs'][n] for n in ('iterate.petsc','solve.log'))):
        raise ValueError('Frozen equation, partition or returned iterate changed')
    fields = folder/'physical-fields.json'
    subprocess.run([sys.executable,str(DATA/'fsi-scalable-07/physical_fields.py'),str(capfile),
                    sha(capfile),str(fields)],check=True)
    if np.finfo(WIDE).nmant<=52:
        raise ValueError('Wide accumulation unavailable')
    a = matrix(original/'operator.petsc')
    b,x = vector(original/'rhs.petsc'),vector(folder/'iterate.petsc')
    layout = history/(case[0]+'-layout')
    result = audit(a,a.astype(WIDE),b,x,read_layout(layout,len(b)))
    outer = cap['event']
    rhs = norm(b)
    limit = max(1e-23,1e-6*rhs)
    if (float(outer['atol'])!=1e-23 or float(outer['rtol'])!=1e-6 or
            not math.isclose(rhs,float(outer['rhs']),rel_tol=1e-12)):
        raise ValueError('Changed CALIBRATED-v2 frozen gate')
    errors = [float(outer['norm']),result['fp64_csr_norm'],result['wide_norm']]
    eligible = int(outer['reason'])>0 and all(math.isfinite(v) and 0<=v<=limit for v in errors)
    norms = json.loads(fields.read_text())['stage_norms']
    receipt = dict(case=case,job=cap['job'],source=cap['compiled_source'],driver_commit=cap['source'],
                   capture_sha256=sha(capfile),binary=cap['binary'],build_receipt=cap['build_receipt'],
                   input_hashes=cap['inputs'],protocol=cap['policy'],outer=outer,original=result,
                   rhs_norm=rhs,limit=limit,physical_fields_sha256=sha(fields),scaled_subblock=cap['solid_defect'],
                   physical_solid_before=norms['postsmooth']['physical_bulk_residual']['free']['solid'],
                   physical_solid_after=norms['returned']['physical_bulk_residual']['free']['solid'],
                   layout_hashes={p.name:sha(p) for p in sorted(layout.glob('*.csv'))},eligible=eligible)
    with (folder/'frozen-gate.json').open('x') as f:
        json.dump(receipt,f,indent=2,allow_nan=False)
        f.write('\n')
    return 0 if eligible else 1


if __name__=='__main__':
    sys.exit(main())
