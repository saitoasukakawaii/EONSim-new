"""Run one declared frozen arm or observe the failed RCR setup with its pinned replay ELF."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

DATA = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DATA/'fsi-scalable-07'))
from capture import digest, recipe, records, run


def diagnose(args):
    capfile = args.setup_from.resolve(strict=True)
    if digest(capfile) != 'f772cff1b333302b8593fdfc18bedacd06d1cb876c49643bcae95bcf1841083d':
        raise ValueError('Expected the original job 684 capture')
    cap = json.loads(capfile.read_text())
    cmd = cap['command'].copy()
    launcher,_,snapshot,partition,pins = recipe(args.case)
    if (cap['case']!=args.case or cap['capture']!='failed' or cap['exit_code']==0 or
            cap['build_receipt']!=digest(args.build_receipt) or
            cap['compiled_source']!=json.loads(args.build_receipt.read_text())['source'] or
            cmd[:7]!=launcher or Path(cmd[8])!=snapshot or Path(cmd[9])!=partition or
            any(cap[k]!=v for k,v in pins.items()) or
            digest(Path(cmd[7]))!=cap['binary'] or digest(capfile.parent/'solve.log')!=cap['log_sha256']):
        raise ValueError('Changed original failed capture, binary, inputs or partition')
    if (sorted(os.sched_getaffinity(0))!=cap['affinity'] or not os.getenv('SLURM_JOB_ID') or
            any(os.getenv(k) for k in ('PETSC_OPTIONS','PETSC_OPTIONS_YAML'))):
        raise ValueError('Diagnostic job or original binding differs')
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    idx = cmd.index('-rcr_bulk_monolithic_mg_probe_application')+1
    if cmd[idx]!='1' or cmd[cmd.index('-rcr_bulk_monolithic_mg_solid_iterative')+1]!='true':
        raise ValueError('Expected the first-outer iterative candidate capture')
    cmd[idx]='0'
    cmd[11]=str(out/'iterate.petsc')
    cmd[cmd.index('-log_view')+1]=':'+str(out/'solid-events.csv')+':ascii_csv'
    os.environ.update(cap['threads'])
    row=dict(case=args.case,job=os.environ['SLURM_JOB_ID'],scope='RCR setup diagnosis',
             source_capture_sha256=digest(capfile),binary=cap['binary'],compiled_source=cap['compiled_source'],
             build_receipt=cap['build_receipt'],driver_sha256=digest(Path(__file__)),status='open')
    try:
        run(out,cmd,row,420,140*2**30,trace_rss=True)
    except (RuntimeError,MemoryError,TimeoutError) as exc:
        row['solver_error']=str(exc)
    finally:
        lines=(out/'solve.log').read_text(errors='replace').splitlines()
        row['bulk_begin']=records(lines,'rcr_bulk_begin ')
        row['solid_defects']=records(lines,'mg_solid_defect ')
        row['probes']=records(lines,'mg_cycle_probe ')
        row['files']={p.name:digest(p) for p in out.iterdir() if p.is_file() and
                      (p.suffix in ('.bin','.tsv') or p.name=='solve.log')}
        (out/'setup-diagnosis.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')
    if (not row['bulk_begin'] or row['bulk_begin'][0].get('role')!='setup' or not row['solid_defects']):
        raise ValueError('Diagnostic did not observe the structural solve during RCR setup')


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',choices=('B416','C409'))
    cli.add_argument('build_receipt',type=Path)
    cli.add_argument('output',type=Path)
    mode=cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--solver',choices=('mumps','gmres_gamg'))
    mode.add_argument('--setup-from',type=Path,help='failed capture.json from the same build and frozen layout')
    cli.add_argument('--solid-rtol',type=float,help='predeclared GMRES relative tolerance on the structure subproblem')
    cli.add_argument('--solid-near-nullspace',action='store_true',help='enable the semantic structural near-nullspace arm')
    cli.add_argument('--capture-script',type=Path)
    cli.add_argument('--gate-script',type=Path)
    args=cli.parse_args()
    if args.solid_rtol is not None and (args.solver!='gmres_gamg' or not 0<args.solid_rtol<1):
        cli.error('a structural tolerance requires the iterative arm and a value between zero and one')
    if args.solid_near_nullspace and args.solver!='gmres_gamg':
        cli.error('the structural near-nullspace requires the iterative GAMG arm')
    if args.setup_from:
        diagnose(args)
        return
    if not args.capture_script or not args.gate_script:
        cli.error('the frozen arm requires both exact capture and analysis scripts')
    opts=['--levels','0','--solid-block-return','--solid-events']
    tolerance=[] if args.solid_rtol is None else ['--solid-rtol',str(args.solid_rtol)]
    if args.solver=='gmres_gamg':
        opts.append('--solid-iterative')
        if args.solid_near_nullspace:
            opts.append('--solid-near-nullspace')
    capture = subprocess.run([sys.executable,'-B',str(args.capture_script),args.case,str(args.build_receipt),
                              str(args.output),*opts,*tolerance])
    receipt = args.output/'capture.json'
    if receipt.is_file():
        gate = subprocess.run([sys.executable,'-B',str(args.gate_script),str(receipt),
                               '--solver',args.solver,'--build-receipt',str(args.build_receipt),*tolerance,
                               *( ['--solid-near-nullspace'] if args.solid_near_nullspace else [] )])
        capture.check_returncode()
        gate.check_returncode()
    else:
        capture.check_returncode()
        raise ValueError('Frozen replay did not write a capture receipt')


if __name__=='__main__':
    main()
