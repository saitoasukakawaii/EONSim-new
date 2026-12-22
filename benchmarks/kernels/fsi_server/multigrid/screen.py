"""Exercise PETSc profiles on the distributed stencil, without changing FSI inputs."""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import sys

from profiles import VARIANTS, block


def cases(fields):
    for field in fields:
        for choice in VARIANTS:
            if choice == 'base' or (field=='pressure' and choice in ('node','icc0','icc1')):
                continue
            for overlap in ((0,1,2) if choice=='restrict' else (1,)):
                yield field,choice,overlap


def run(binary, out, field, variant, overlap, np, n, reps, timeout):
    opts = block(field,variant,overlap)
    nc = 1 if field=='pressure' else 3
    cmd = ['mpiexec','-n',str(np),str(binary),'-skip_petscrc','-side',str(n),
           '-components',str(nc),'-repeats',str(reps),'-view_probe','-options_left']
    for k,v in sorted(opts.items()):
        cmd += ['-'+k,v]
    mark = '{}-{}-{}-{}'.format(np,field,variant,overlap)
    log = out/(mark+'.log')
    env = dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    with log.open('x') as f:
        try:
            rc = subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            rc = 124
    text = log.read_text(errors='replace')
    result = [dict(t.split('=',1) for t in line.split()[1:])
              for line in text.splitlines() if line.startswith('amg_probe ')]
    ok = (rc==0 and len(result)==2 and 'Option left:' not in text and 'PETSC ERROR' not in text
          and ('type: '+opts['pc_type']) in text)
    if variant.startswith('schwarz'):
        ok = ok and 'Smooth type          Schwarz-smoothers' in text
    if variant in ('icc0','icc1','restrict','multiplicative','hmg-fine','basic'):
        ok = ok and 'type: asm' in text
    if variant=='multiplicative':
        ok = ok and 'local solve composition type - MULTIPLICATIVE' in text
    if variant=='restrict':
        ok = ok and 'restriction/interpolation type - RESTRICT' in text
    if variant in ('icc0','icc1'):
        ok = ok and 'type: icc' in text
    row = dict(mark=mark,field=field,variant=variant,np=np,components=nc,rows=n**3*nc,
               overlap=overlap if 'asm' in opts.values() else '',repeats=reps,returncode=rc)
    for i in range(2):
        rec = result[i] if i<len(result) else {}
        ok = ok and rec.get('generation')==str(i) and rec.get('rows')==str(n**3*nc)
        for key in ('setup_s','apply_s','residual_ratio'):
            val = rec.get(key,'')
            row[key+str(i)] = val
            ok = ok and math.isfinite(float(val)) and float(val)>=0
    row['passed'] = int(ok)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--ranks',nargs='+',type=int,default=[2])
    p.add_argument('--field',nargs='+',choices=['pressure','ale','solid'],default=['ale','pressure'])
    p.add_argument('--side',type=int,default=12)
    p.add_argument('--repeats',type=int,default=5)
    p.add_argument('--timeout',type=int,default=60)
    args = p.parse_args()
    if not args.binary.is_file() or min(args.ranks)<1 or not 4<=args.side<=100 or args.repeats<1:
        p.error('invalid probe, ranks, side or repeats')
    args.out.mkdir()
    failures = total = 0
    with (args.out/'probe.csv').open('x',newline='') as stream:
        for np in args.ranks:
            for item in cases(args.field):
                row = run(args.binary.resolve(),args.out,*item,np,args.side,args.repeats,args.timeout)
                if total==0:
                    w = csv.DictWriter(stream,fieldnames=sorted(row))
                    w.writeheader()
                w.writerow(row)
                stream.flush()
                total += 1
                if not row['passed']:
                    failures += 1
                    print('failed',row['mark'])
    print('completed',total,'failures',failures)
    return failures != 0


if __name__ == '__main__':
    sys.exit(main())
