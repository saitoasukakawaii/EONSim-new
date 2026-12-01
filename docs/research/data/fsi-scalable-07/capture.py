"""Capture one frozen outer bulk direction on the original B416/C409 layout."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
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


def stage_replay(out, library, build):
    executable = out/'replay_c'
    pinned = build.get('frozen_replay')
    if pinned is None:
        compiled = build_replay(out, library)
    else:
        shutil.copy2(library.with_name('replay_c'), executable)
        compiled = pinned['compile']
    binary = digest(executable)
    require(pinned is None or binary == pinned['sha256'], 'Changed pinned replay executable')
    return compiled, binary


def capture_outputs(out):
    return {f.name:digest(f) for f in out.iterdir() if f.is_file() and
            (f.name.startswith('rcr_bulk_mg-app') or f.name in ('iterate.petsc','solve.log','solid-events.csv'))}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',choices=['B416','C409'])
    cli.add_argument('build_receipt',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--levels',type=int,nargs='+',required=True)
    cli.add_argument('--compare-to',type=Path,help='baseline capture.json (required for diagnostic substitution)')
    cli.add_argument('--baseline-sha256')
    cli.add_argument('--alternative-level',type=int)
    cli.add_argument('--solid-rtol',type=float,help='predeclared GMRES relative tolerance on the structure subproblem')
    cli.add_argument('--solid-iterative',action='store_true')
    cli.add_argument('--solid-near-nullspace',action='store_true',help='attach semantic rigid-body near modes to structural GAMG')
    cli.add_argument('--solid-events',action='store_true',help='collect extraction, numeric update, setup and apply PETSc events')
    cli.add_argument('--solid-block-return',action='store_true')
    choice=cli.add_mutually_exclusive_group()
    choice.add_argument('--lsqr-receipt',type=Path)
    choice.add_argument('--direct-child',action='store_true')
    args=cli.parse_args()
    alternative=bool(args.lsqr_receipt or args.direct_child)
    require(not (args.solid_iterative or args.solid_events or args.solid_near_nullspace) or args.solid_block_return,'Solid block required')
    require(not args.solid_near_nullspace or args.solid_iterative,'Structural near-nullspace requires iterative GAMG')
    require(not args.solid_block_return or (not alternative and 0 in args.levels),'Solid repair needs a separate fine-level run')
    require(alternative==(args.compare_to is not None)==(args.baseline_sha256 is not None)
            and alternative==(args.alternative_level is not None),'Incomplete diagnostic substitution declaration')
    require(args.solid_rtol is None or (args.solid_iterative and 0<args.solid_rtol<1),'Invalid structural tolerance')
    out=args.output.resolve()
    ranks=32 if args.case=='B416' else 64
    require(os.environ.get('SLURM_JOB_ID') and len(os.sched_getaffinity(0))==ranks
            and not os.getenv('PETSC_OPTIONS') and not os.getenv('PETSC_OPTIONS_YAML'), 'Invalid job environment')
    require(all(0<=i<20 for i in args.levels) and len(set(args.levels))==len(args.levels), 'Invalid capture levels')
    bpath=args.build_receipt.resolve(strict=True)
    build=json.loads(bpath.read_text())
    lib=bpath.parent/'libeonsim_core.a'
    require(digest(lib)==build['archive'], 'Changed production library')
    source_paths = [] if 'frozen_replay' in build else ['src','include','cmake','CMakeLists.txt']
    subprocess.run(['git','diff','--exit-code',build['source'],'--',*source_paths],cwd=ROOT,check=True)
    source = build['source'] if 'frozen_replay' in build else subprocess.check_output(
        ['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    launcher,flags,snap,part,row=recipe(args.case)
    require(int(launcher[-1])==ranks,'Incorrect replay layout')
    if args.solid_block_return:
        from resource_accounting import direct_memory_budget
        if not args.solid_iterative:
            row['solid_memory_preflight']=direct_memory_budget(140*2**30)
        row['repair']='solid_block_return'
    if alternative:
        require(digest(args.compare_to)==args.baseline_sha256,'Changed baseline capture')
        baseline=json.loads(args.compare_to.read_text())
        require(baseline['capture']=='complete' and not baseline.get('alternative') and baseline['case']==args.case
                and baseline['partition']==row['partition'] and baseline['inputs']==row['inputs']
                and set(range(args.alternative_level+2))<=set(args.levels)<=set(baseline['levels']),
                'Incompatible baseline, layer or physical prolongation chain')
        row.update(alternative='lsqr' if args.lsqr_receipt else 'direct_child',alternative_level=args.alternative_level,
                   baseline_sha256=args.baseline_sha256)
        if args.lsqr_receipt:
            prior=json.loads(args.lsqr_receipt.read_text())
            candidate=args.lsqr_receipt.parent/'least-squares.bin'
            require(prior['qualification']=='converged_and_stationary' and prior['capture_sha256']==args.baseline_sha256
                    and prior['parent']==args.alternative_level and digest(candidate)==prior['solution_sha256'],
                    'Ineligible least-squares substitution')
            row.update(lsqr_receipt_sha256=digest(args.lsqr_receipt),candidate_sha256=digest(candidate))
        else:
            from resource_accounting import direct_memory_budget
            row['direct_memory_preflight']=direct_memory_budget(140*2**30)
    out.mkdir(parents=True,exist_ok=False)
    if args.lsqr_receipt:
        shutil.copyfile(candidate,out/'candidate.petsc')
        require(digest(out/'candidate.petsc')==row['candidate_sha256'],'Changed staged correction')
    compiled,binary=stage_replay(out,lib,build)
    exe=out/'replay_c'
    cmd=[*launcher,str(exe),str(snap),str(part),'monolithic_mg',str(out/'iterate.petsc'),*flags,
         '-rcr_trace_first_bulk','true','-rcr_bulk_monolithic_mg_probe_first_cycle','true',
         '-rcr_bulk_monolithic_mg_probe_application','1','-rcr_bulk_monolithic_mg_export_level_mask',
         str(sum(1<<i for i in args.levels))]
    if args.solid_block_return:
        cmd.extend(['-rcr_bulk_monolithic_mg_solid_block_return','true'])
        if args.solid_iterative:
            cmd.extend(['-rcr_bulk_monolithic_mg_solid_iterative','true'])
            if args.solid_rtol is not None:
                cmd.extend(['-rcr_bulk_monolithic_mg_solid_rtol',str(args.solid_rtol)])
            if args.solid_near_nullspace:
                cmd.extend(['-rcr_bulk_monolithic_mg_solid_near_nullspace','true'])
        if args.solid_events:
            cmd.extend(['-rcr_bulk_monolithic_mg_profile_levels','true','-log_view',':'+str(out/'solid-events.csv')+':ascii_csv'])
    if alternative:
        cmd.extend(['-rcr_bulk_monolithic_mg_alternative_level',str(args.alternative_level),
                    '-rcr_bulk_monolithic_mg_alternative_kind','1' if args.lsqr_receipt else '2'])
    threads=dict(OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    os.environ.update(threads)
    row.update(compiled_source=build['source'],source=source,
               library=build['archive'],build_receipt=digest(bpath),build_job=build['job'],binary=binary,
               compile=compiled,driver_sha256=digest(Path(__file__)),job=os.environ['SLURM_JOB_ID'],case=args.case,
               affinity=sorted(os.sched_getaffinity(0)),ranks=ranks,threads=threads,levels=args.levels,
               solid_near_nullspace=args.solid_near_nullspace,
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
        if args.solid_block_return:
            factors=records(lines,'mg_solid_block ')
            if not factors or not all(int(f['rows'])>0 and int(f['nnz'])>0 for f in factors):
                raise ValueError('Missing structural principal block setup evidence')
            probes=records(lines[first+1:end],'mg_cycle_probe ')
            require(any(p['level']=='0' and p['stage']=='solid_block_return' for p in probes),
                    'Missing selected first outer structural return')
            if args.solid_iterative or args.solid_events:
                solver='gmres_gamg' if args.solid_iterative else 'mumps'
                require(all(v.get('solver')==solver for v in factors),'Unexpected structural block solver')
                if args.solid_rtol is not None:
                    require(all(float(v['rtol'])==args.solid_rtol for v in factors),'Unexpected actual structural tolerance')
                if args.solid_iterative:
                    near_modes=[int(v.get('near_null_modes','0')) for v in factors]
                    require(all(n>0 for n in near_modes) if args.solid_near_nullspace else all(n==0 for n in near_modes),
                            'Requested and measured structural near-nullspace mode counts differ')
                    row['solid_near_null_modes']=near_modes
                defect,=records(lines[first+1:end],'mg_solid_defect ')
                require(all(math.isfinite(float(defect[k])) and float(defect[k])>=0 for k in ('rhs','residual')),
                        'Invalid measured block equation')
                row['solid_defect']=defect
                if args.solid_events:
                    sys.path.insert(0,str(HERE.parent/'fsi-scalable-08'))
                    from solid_events import audit_events
                    row['solid_events_sha256']=digest(out/'solid-events.csv')
                    row['solid_events']=audit_events(out/'solid-events.csv',ranks)
            row['solid_blocks']=factors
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
                   outputs=capture_outputs(out))
        if alternative:
            marker,=records(lines[first+1:end],'mg_alternative_applied ')
            require(int(marker['level'])==args.alternative_level and int(marker['application'])==1
                    and int(marker['kind'])==(1 if args.lsqr_receipt else 2),'Incorrect alternative application')
            row['substitution_marker']=marker
            if args.direct_child:
                direct,=records(lines[first+1:end],'mg_direct_child ')
                residual,rhs=map(float,[direct['residual'],direct['rhs']])
                require(int(direct['level'])==args.alternative_level and int(direct['reason'])>0 and
                        all(math.isfinite(x) and x>=0 for x in (residual,rhs)) and residual<=1e-9*rhs,
                        'Direct child did not reproduce its equation')
                row['direct_child']=direct
            # The input, presmoothing, restriction and all row/scale maps must reproduce
            # before comparing alternative prolongation and actual subsequent smoothing.
            for name,sha in row['outputs'].items():
                if name.endswith(('-initial.bin','-presmoothed.bin','.tsv')):
                    require(sha==baseline['outputs'][name],'Changed hierarchy or prestate '+name)
            row['substitution_comparable']=True
            row['experimental_frozen_residual_passed']=row.pop('original_passed')
    except Exception as error:
        row.update(capture='failed',failure=str(error))
        raise
    finally:
        if 'outputs' not in row:
            row['outputs']=capture_outputs(out)
        (out/'capture.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
