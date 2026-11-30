"""Replay one captured parent/child pair with distributed LSQR."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

from capture import HERE, ROOT, digest, records, require, run


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('capture',type=Path)
    cli.add_argument('capture_sha256')
    cli.add_argument('level',type=int)
    cli.add_argument('output',type=Path)
    cli.add_argument('--iterations',type=int,default=3000)
    balancing=cli.add_mutually_exclusive_group()
    balancing.add_argument('--column-balance',action='store_true')
    balancing.add_argument('--aggregate-balance',action='store_true')
    args=cli.parse_args()
    folder=args.capture.resolve(strict=True)
    src=HERE/'space_lsqr.cpp'
    receipt=folder/'capture.json'
    require(digest(receipt)==args.capture_sha256,'Capture identity mismatch')
    cap=json.loads(receipt.read_text())
    require(cap['capture']=='complete' and {args.level,args.level+1}<=set(cap['levels'])
            and args.iterations>0 and cap['ranks']==len(os.sched_getaffinity(0))
            and os.environ.get('SLURM_JOB_ID') and not os.getenv('PETSC_OPTIONS')
            and not os.getenv('PETSC_OPTIONS_YAML'), 'Incomplete capture or incompatible job')
    for name,sha in cap['outputs'].items():
        if any(name.startswith('rcr_bulk_mg-app1-level'+str(i)+'-') for i in (args.level,args.level+1)):
            require(digest(folder/name)==sha, 'Changed capture '+name)
    output=args.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    compile_cmd,link=[list(x) for x in cap['compile']]
    compile_cmd[compile_cmd.index('-c')+1]=str(src)
    compile_cmd[compile_cmd.index('-o')+1]='space_lsqr.o'
    link[link.index('replay_c.o')]='space_lsqr.o'
    link[link.index('-o')+1]='space_lsqr'
    library,=[Path(x) for x in link if x.endswith('/libeonsim_core.a')]
    require(digest(library)==cap['library'],'Changed production library')
    for cmd in (compile_cmd,link):
        subprocess.run(cmd,cwd=output,check=True)
    binary=output/'space_lsqr'
    solution=output/'least-squares.bin'
    cmd=[*cap['command'][:7],str(binary),str(folder),str(args.level),str(solution),str(args.iterations)]
    if args.column_balance:
        cmd.append('column-balance')
    elif args.aggregate_balance:
        cmd.append('aggregate-balance')
    os.environ.update(cap['threads'])
    row=dict(job=os.environ['SLURM_JOB_ID'],capture_sha256=args.capture_sha256,
             source=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
             solver_sha256=digest(src),script_sha256=digest(Path(__file__)),parent=args.level,
             library_sha256=cap['library'],compile=[compile_cmd,link],binary_sha256=digest(binary),
             ranks=cap['ranks'],affinity=sorted(os.sched_getaffinity(0)),threads=cap['threads'],
             block_solver_sha256=digest(HERE/'space_block_balance.hpp'),aggregate_balanced=args.aggregate_balance,
             column_balanced=args.column_balance or args.aggregate_balance,qualification='undetermined')
    try:
        run(output,cmd,row,1200,140*2**30,trace_rss=True)
        event,=records((output/'solve.log').read_text().splitlines(),'space_lsqr ')
        rhs,q,g,lower,defect=[float(event[k]) for k in ('rhs','q','gradient','operator_lower','defect')]
        require(all(math.isfinite(x) and x>=0 for x in (rhs,q,g,lower,defect)) and lower>0 and rhs>0,
                'Invalid least squares scales')
        expected=g/(lower*q) if q else g
        require(math.isclose(defect,expected,rel_tol=1e-12),'Inconsistent orthogonality receipt')
        if args.aggregate_balance:
            lines=(output/'solve.log').read_text().splitlines()
            shape,=records(lines,'space_aggregate_balance ')
            adjoint,=records(lines,'space_aggregate_adjoint ')
            require(int(shape['blocks'])>0 and 0<int(shape['max_width'])<=32 and int(shape['max_support'])>0
                    and 0<=float(shape['min_ratio'])<=float(shape['max_ratio'])<=1
                    and 0<=float(adjoint['error'])<=1e-12,'Incomplete block SVD validation')
            row.update(aggregate_spectrum=shape,transformed_adjoint=adjoint)
        qualified=int(event['reason'])>0 and defect<=1e-8
        require(int(event['qualified'])==int(qualified),'Inconsistent least squares status')
        row.update(event=event,solution_sha256=digest(solution),relative_remainder=q/rhs)
        if qualified:
            row['qualification']='converged_and_stationary'
    finally:
        (output/'least-squares.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
