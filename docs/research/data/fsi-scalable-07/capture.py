"""Capture one frozen outer bulk direction on the original B416/C409 layout."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0,str(HERE.parent/'fsi-scalable-05'))
from replay_c import build_replay, digest, run
from tube_protocol import records, select


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def recipe(case):
    workspace = Path.home()/'workspace'
    if case=='B416':
        path = workspace/'fsi-scalable-05-runs/B1-scaled-mg/window.json'
        require(digest(path)=='e1b27aea67b346c6f20f73bdf4a3932534a04f8507105900b228a649545889fe',
                'Changed B416 historical recipe')
        past = json.loads(path.read_text())
        system = workspace/'fsi-scalable-03-runs/B-system'
        snap, part = system/'lu-refined',system/'partition'
        hashes = {'operator.petsc':'55fdd9624f2bda091c5335be0a86fe87a8faa72e6ae851b0671942208c6f2867',
                  'rhs.petsc':'15ed3c6c35f779f0909aafdcf03fd3b9be282743518649c7aab3c9dfa762277c',
                  'case.json':'285a334707ca0068bd2fe5d518067e702efc7748fca61e84f3b5fe567774f4b6'}
        cmd = past['command']
        flags = cmd[12:cmd.index('-linear_protocol_hash')]+['-ksp_type','fgmres','-ksp_norm_type',
                'unpreconditioned','-ksp_pc_side','right','-ksp_rtol','1e-6','-ksp_atol','1e-23','-snapshot_b416','true']
    else:
        path = workspace/'fsi-scalable-05-runs/C-replay-mg-unscaled-511/replay.json'
        require(digest(path)=='1ebc3411276341428e77064b5ba26cf4174dacc7fa19f6dbccd90041508f3318',
                'Changed C409 historical recipe')
        past = json.loads(path.read_text())
        cmd = past['command']
        snap, part = Path(cmd[8]),Path(cmd[9])
        hashes = {k:past['artifacts'][k] for k in ('operator.petsc','rhs.petsc')}
        hashes['case.json'] = past['case_sha256']
        flags = cmd[12:]
        for flag,value in (('-ksp_max_it','500'),('-ksp_rtol','1e-6'),('-ksp_atol','1e-23')):
            flags[flags.index(flag)+1]=value
    require({n:digest(snap/n) for n in hashes}==hashes, 'Changed frozen equation')
    pieces={p.name:digest(p) for p in part.iterdir() if p.is_file()}
    require(pieces==past['partition'], 'Changed frozen partition')
    return cmd[:7],flags,snap,part,dict(inputs=hashes,partition=pieces,history_sha256=digest(path))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',choices=['B416','C409'])
    cli.add_argument('build_receipt',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--levels',type=int,nargs='+',required=True)
    args=cli.parse_args()
    out=args.output.resolve()
    ranks=32 if args.case=='B416' else 64
    require(os.environ.get('SLURM_JOB_ID') and len(os.sched_getaffinity(0))==ranks
            and not os.getenv('PETSC_OPTIONS') and not os.getenv('PETSC_OPTIONS_YAML'), 'Invalid job environment')
    require(all(0<=i<20 for i in args.levels) and len(set(args.levels))==len(args.levels), 'Invalid capture levels')
    bpath=args.build_receipt.resolve(strict=True)
    build=json.loads(bpath.read_text())
    lib=bpath.parent/'libeonsim_core.a'
    require(digest(lib)==build['archive'], 'Changed production library')
    subprocess.run(['git','diff','--exit-code',build['source'],'--','src','include','cmake','CMakeLists.txt'],
                   cwd=ROOT,check=True)
    launcher,flags,snap,part,row=recipe(args.case)
    require(int(launcher[-1])==ranks,'Incorrect replay layout')
    out.mkdir(parents=True,exist_ok=False)
    compiled=build_replay(out,lib)
    exe=out/'replay_c'
    cmd=[*launcher,str(exe),str(snap),str(part),'monolithic_mg',str(out/'iterate.petsc'),*flags,
         '-rcr_trace_first_bulk','true','-rcr_bulk_monolithic_mg_probe_first_cycle','true',
         '-rcr_bulk_monolithic_mg_probe_application','1','-rcr_bulk_monolithic_mg_export_level_mask',
         str(sum(1<<i for i in args.levels))]
    threads=dict(OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    os.environ.update(threads)
    row.update(compiled_source=build['source'],source=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
               library=build['archive'],build_receipt=digest(bpath),build_job=build['job'],binary=digest(exe),
               compile=compiled,driver_sha256=digest(Path(__file__)),job=os.environ['SLURM_JOB_ID'],case=args.case,
               affinity=sorted(os.sched_getaffinity(0)),ranks=ranks,threads=threads,levels=args.levels,
               policy=select('CALIBRATED-v2','fixed-1e-6'),scope='frozen first correction',capture='open')
    try:
        run(out,cmd,row,420,140*2**30,trace_rss=True)
        lines=(out/'solve.log').read_text().splitlines()
        marks=[(i,s) for i,s in enumerate(lines) if s.startswith('rcr_bulk_begin ')]
        first,=[i for i,s in marks if 'role=first_outer prior_responses=1' in s]
        end,=[i for i,s in enumerate(lines) if s=='rcr_bulk_end role=first_outer']
        require(any('role=setup' in s for i,s in marks if i<first) and
                all(first<i<end for i,s in enumerate(lines) if s.startswith('mg_cycle_probe ')),
                'MG application is not the first real outer bulk direction')
        levels={int(s.split(' level=')[1].split()[0]) for s in lines if s.startswith('mg_cycle_probe ')}
        require(set(args.levels)<=levels, 'Requested absent hierarchy level')
        for i in args.levels:
            stem='rcr_bulk_mg-app1-level'+str(i)+'-'
            expected=['initial','coarse_return'] if i==max(levels) else ['initial','presmoothed','corrected','postsmooth','returned']
            require(all((out/(stem+x+'.bin')).stat().st_size>0 for x in expected) and
                    all((out/(stem+'rank'+str(r)+'.tsv')).stat().st_size>0 for r in range(ranks)),
                    'Incomplete distributed capture')
        event,=records(lines,'snapshot_correction ')
        norm,rhs,rtol,atol=map(float,[event[k] for k in ('norm','rhs','rtol','atol')])
        require(all(math.isfinite(v) for v in (norm,rhs)) and rhs>0 and rtol==1e-6 and atol==1e-23,
                'Invalid frozen residual or tolerances')
        row.update(capture='complete',event=event,limit=max(atol,rtol*rhs),
                   original_passed=int(event['reason'])>0 and norm<=max(atol,rtol*rhs),
                   outputs={f.name:digest(f) for f in out.iterdir() if f.is_file() and
                            (f.name.startswith('rcr_bulk_mg-app') or f.name in ('iterate.petsc','solve.log'))})
    finally:
        (out/'capture.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
