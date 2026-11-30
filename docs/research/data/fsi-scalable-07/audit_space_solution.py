"""Independently read back a frozen finest-level LSQR vector and Galerkin iterate."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

from capture import HERE, ROOT, digest, records, require, run


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('capture',type=Path,help='original capture.json')
    cli.add_argument('capture_sha256')
    cli.add_argument('fit',type=Path,help='original least-squares.json')
    cli.add_argument('fit_sha256')
    cli.add_argument('output',type=Path)
    args=cli.parse_args()
    require(digest(args.capture)==args.capture_sha256 and digest(args.fit)==args.fit_sha256,
            'Input receipt identity mismatch')
    cap=json.loads(args.capture.read_text())
    fit=json.loads(args.fit.read_text())
    folder=args.capture.resolve().parent
    y=args.fit.resolve().parent/'least-squares.bin'
    require(cap['capture']=='complete' and cap.get('alternative','actual')=='actual'
            and {0,1}<=set(cap['levels']) and fit['parent']==0 and fit['ranks']==cap['ranks']
            and fit['capture_sha256']==args.capture_sha256 and fit['solution_sha256']==digest(y)
            and os.environ.get('SLURM_JOB_ID') and cap['ranks']==len(os.sched_getaffinity(0))
            and not (os.getenv('PETSC_OPTIONS') or os.getenv('PETSC_OPTIONS_YAML')),'Ineligible readback inputs')
    for name,sha in cap['outputs'].items():
        if name.startswith(('rcr_bulk_mg-app1-level0-','rcr_bulk_mg-app1-level1-')):
            require(digest(folder/name)==sha,'Changed original capture '+name)
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    source=HERE/'audit_space.cpp'
    compile_cmd,link=[list(x) for x in cap['compile']]
    compile_cmd[compile_cmd.index('-c')+1]=str(source)
    compile_cmd[compile_cmd.index('-o')+1]='audit_space.o'
    link[link.index('replay_c.o')]='audit_space.o'
    link[link.index('-o')+1]='audit_space'
    library,=[Path(x) for x in link if x.endswith('/libeonsim_core.a')]
    require(digest(library)==cap['library']==fit['library_sha256'],'Changed production library')
    row=dict(job=os.environ['SLURM_JOB_ID'],capture_sha256=args.capture_sha256,fit_sha256=args.fit_sha256,
             solution_sha256=fit['solution_sha256'],source=subprocess.check_output(
                 ['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),reader_sha256=digest(source),
             script_sha256=digest(Path(__file__)),compile=[compile_cmd,link],library_sha256=cap['library'],
             ranks=cap['ranks'],affinity=sorted(os.sched_getaffinity(0)),threads=cap['threads'],
             original_status=fit['qualification'],status='incomplete')
    try:
        for cmd in (compile_cmd,link):
            subprocess.run(cmd,cwd=out,check=True)
        exe=out/'audit_space'
        row['binary_sha256']=digest(exe)
        os.environ.update(cap['threads'])
        run(out,[*cap['command'][:7],str(exe),str(folder),str(y)],row,1200,140*2**30,trace_rss=True)
        lines=(out/'solve.log').read_text().splitlines()
        e,=records(lines,'space_audit ')
        vals={k:float(v) for k,v in e.items()}
        row['event']=vals
        rhs,q,g,lower=[vals[k] for k in ('rhs','q','gradient','operator_lower')]
        require(all(math.isfinite(v) for v in vals.values()) and min(rhs,q,lower,vals['dot_scale'])>0,
                'Nonfinite or degenerate readback')
        row['orthogonality_defect']=g/(lower*q)
        row['relative_q_error']=vals['q_error']/rhs
        row['adjoint_error']=abs(vals['dot_left']-vals['dot_right'])/vals['dot_scale']
        names=('velocity','pressure','solid','mesh','body','boundary','other')
        groups={}
        for field in records(lines,'space_field '):
            stage=groups.setdefault(field['stage'],{})
            index=int(field['field'])
            require(0<=index<len(names) and names[index] not in stage,'Duplicate or invalid fine field')
            stage[names[index]]={k:float(field[k]) for k in ('scaled','physical')}
        row['fields']=groups
        require(set(groups)=={'presmoothed','galerkin','lsqr'} and all(set(s)==set(names) for s in groups.values())
                and all(math.isfinite(v) and v>=0 for s in groups.values() for f in s.values() for v in f.values()),
                'Missing or nonfinite field norms')
        for stage,key in [('presmoothed','rhs'),('galerkin','galerkin'),('lsqr','q')]:
            norm=math.sqrt(sum(f['scaled']**2 for f in groups[stage].values()))
            require(math.isclose(norm,vals[key],rel_tol=1e-10),'Inconsistent free field norm sum')
        # These bounds test the two floating-point graph evaluations. The frozen equation's
        # independent original residual gate and the original LSQR stop reason remain separate.
        require(vals['pre_error']<=1e-8*rhs and vals['gal_error']<=1e-8*max(rhs,vals['galerkin'])
                and row['relative_q_error']<=1e-8 and row['adjoint_error']<=1e-12
                and abs(q-float(fit['event']['q']))<=1e-8*rhs,'Sparse operator readback disagreement')
        converged=int(fit['event']['reason'])>0 and row['orthogonality_defect']<=1e-8
        require(converged==(fit['qualification']=='converged_and_stationary'),'Stationarity qualification changed')
        row.update(status='sparse_readback_passed',space_status=fit['qualification'])
    finally:
        (out/'audit.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
