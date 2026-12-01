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
    cli.add_argument('--solid-rtol',type=float,help='predeclared GMRES relative tolerance on the structure subproblem')
    cli.add_argument('--solid-near-nullspace',action='store_true',help='require the semantic structural near-nullspace arm')
    cli.add_argument('--solver', choices=('mumps','gmres_gamg'), required=True)
    cli.add_argument('--build-receipt', type=Path, required=True)
    args = cli.parse_args()
    capfile = args.capture.resolve(strict=True)
    folder = capfile.parent
    cap = json.loads(capfile.read_text())
    case = cap['case']
    ranks = {'B416':32,'C409':64}[case]
    if cap['ranks']!=ranks or cap['capture']!='complete' or not cap.get('solid_defect'):
        raise ValueError('Incomplete structure capture')
    sys.path.insert(0,str(DATA/'fsi-scalable-07'))
    from capture import recipe
    from tube_protocol import select
    launcher,_,snapshot,original_partition,pins = recipe(case)
    build_file = args.build_receipt.resolve(strict=True)
    build = json.loads(build_file.read_text())
    command = cap['command']
    solver_flag = '-rcr_bulk_monolithic_mg_solid_iterative'
    solver_enabled = solver_flag in command and command[command.index(solver_flag)+1]=='true'
    near_flag = '-rcr_bulk_monolithic_mg_solid_near_nullspace'
    near_enabled = near_flag in command and command[command.index(near_flag)+1]=='true'
    if (args.solid_near_nullspace and args.solver!='gmres_gamg') or near_enabled!=args.solid_near_nullspace or \
            command.count(near_flag)!=int(near_enabled) or cap.get('solid_near_nullspace',False)!=args.solid_near_nullspace:
        raise ValueError('Requested and captured structural near-nullspace settings differ')
    if args.solver=='gmres_gamg':
        blocks=cap.get('solid_blocks',[])
        modes=[int(b.get('near_null_modes','0')) for b in blocks]
        if (any(n<=0 for n in modes) if args.solid_near_nullspace else any(n!=0 for n in modes)):
            raise ValueError('Measured structural near-nullspace mode count differs from the declared arm')
        if cap.get('solid_near_null_modes',[])!=modes:
            raise ValueError('Structural near-nullspace mode count differs between capture summary and block logs')
    if (not cap['solid_blocks'] or any(b['solver']!=args.solver for b in cap['solid_blocks']) or
            solver_enabled!=(args.solver=='gmres_gamg') or command.count(solver_flag)!=int(solver_enabled) or
            command[:len(launcher)]!=launcher or Path(command[8])!=snapshot or Path(command[9])!=original_partition or
            command[command.index('-rcr_bulk_monolithic_mg_solid_block_return')+1]!='true' or
            sha(build_file)!=cap['build_receipt'] or build['source']!=cap['compiled_source'] or
            build['archive']!=cap['library'] or sha(build_file.parent/'libeonsim_core.a')!=build['archive'] or
            sha(Path(command[7]))!=cap['binary'] or any(cap[k]!=v for k,v in pins.items()) or
            cap['policy']!=select('CALIBRATED-v2','fixed-1e-6')):
        raise ValueError('Frozen solver, build, policy or partition identity mismatch')
    inner_rtol = 1e-12 if args.solid_rtol is None else args.solid_rtol
    inner_target_met = None
    tolerance_flag = '-rcr_bulk_monolithic_mg_solid_rtol'
    if args.solid_rtol is not None:
        if (args.solver!='gmres_gamg' or not 0<inner_rtol<1 or command.count(tolerance_flag)!=1 or
                float(command[command.index(tolerance_flag)+1])!=inner_rtol or
                any(float(block['rtol'])!=inner_rtol for block in cap['solid_blocks'])):
            raise ValueError('Requested, launched and measured inner tolerances differ')
    elif tolerance_flag in command or any(float(b.get('rtol',1e-12))!=1e-12 for b in cap['solid_blocks']):
        raise ValueError('Undeclared structural tolerance')
    defect = cap['solid_defect']
    bnorm,rnorm = float(defect['rhs']),float(defect['residual'])
    if not all(math.isfinite(v) and v>=0 for v in (rnorm,bnorm)):
        raise ValueError('Invalid structure return norms')
    inner_valid = int(defect['reason'])>0 and (args.solver=='mumps' or
                              0<=int(defect['its'])<=200 and (bnorm==0 or int(defect['its'])>0))
    if args.solver=='gmres_gamg':
        inner_target_met = rnorm<=inner_rtol*bnorm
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
    eligible = inner_valid and (args.solver!='gmres_gamg' or inner_target_met) and int(outer['reason'])>0 and all(math.isfinite(v) and 0<=v<=limit for v in errors)
    physical = json.loads(fields.read_text())
    norms = physical['stage_norms']
    left_min,left_max = physical['free_solid_left_range']
    # Current equilibration is uniform per physical field on active rows.
    if not 0<left_min==left_max or not math.isfinite(left_min):
        raise ValueError('Physical solve-entry norm requires actual uniform structure row scaling')
    receipt = dict(case=case,solver=args.solver,job=cap['job'],source=cap['compiled_source'],driver_commit=cap['source'],
                   capture_sha256=sha(capfile),binary=cap['binary'],build_receipt=cap['build_receipt'],
                   solid_near_nullspace=args.solid_near_nullspace,
                   solid_near_null_modes=cap.get('solid_near_null_modes',[]),
                   input_hashes=cap['inputs'],protocol=cap['policy'],outer=outer,original=result,
                   rhs_norm=rhs,limit=limit,physical_fields_sha256=sha(fields),scaled_subblock=cap['solid_defect'],
                   inner_valid=inner_valid,measured_inner_relative=rnorm/bnorm if bnorm else None,
                   inner_rtol=inner_rtol if args.solver=='gmres_gamg' else None,
                   inner_target_met=inner_target_met,
                   physical_solid_solve_entry=bnorm/left_min,solid_left_scale=left_min,
                   physical_solid_postsmooth_before_constraint_restore=norms['postsmooth']['physical_bulk_residual']['free']['solid'],
                   physical_solid_after=norms['returned']['physical_bulk_residual']['free']['solid'],
                   layout_hashes={p.name:sha(p) for p in sorted(layout.glob('*.csv'))},eligible=eligible)
    with (folder/'frozen-gate.json').open('x') as f:
        json.dump(receipt,f,indent=2,allow_nan=False)
        f.write('\n')
    return 0 if eligible else 1


if __name__=='__main__':
    sys.exit(main())
