"""Gate frozen replay on the archived unscaled FP64 structure and outer equations."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

DATA = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DATA/'fsi-scalable-04'))
sys.path.insert(0,str(DATA/'fsi-scalable-07'))
from refine_system import WIDE, audit, matrix, norm, read_layout, sha, vector
from solid_equation import failed_return, first_return, verified
from capture import recipe
from tube_protocol import records, select


def outer_equation(snapshot, folder, outputs, a, layout, event):
    b = vector(snapshot/'rhs.petsc')
    rhs = norm(b)
    limit = max(1e-23,1e-6*rhs)
    if (float(event['atol'])!=1e-23 or float(event['rtol'])!=1e-6 or
            not math.isclose(rhs,float(event['rhs']),rel_tol=1e-12)):
        raise ValueError('Changed CALIBRATED-v2 frozen gate')
    x = vector(verified(folder, outputs, 'iterate.petsc'))
    if np.isfinite(x).all():
        result = audit(a,a.astype(WIDE),b,x,layout)
        errors = [float(event['norm']),result['fp64_csr_norm'],result['wide_norm']]
        passed = int(event['reason'])>0 and all(math.isfinite(v) and 0<=v<=limit for v in errors)
    else:
        with np.errstate(invalid='ignore', over='ignore'):
            residual = b - a @ x
        result = dict(fp64_csr_norm=None, wide_norm=None,
                      iterate_nonfinite=int(np.count_nonzero(~np.isfinite(x))),
                      fp64_residual_nonfinite=int(np.count_nonzero(~np.isfinite(residual))))
        passed = False
    return result, rhs, limit, passed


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
    complete = cap['capture']=='complete'
    if cap['ranks']!=ranks or cap['capture'] not in ('complete','failed'):
        raise ValueError('Invalid structure capture')
    launcher,_,snapshot,original_partition,pins = recipe(case)
    build_file = args.build_receipt.resolve(strict=True)
    build = json.loads(build_file.read_text())
    command = cap['command']
    solver_flag = '-rcr_bulk_monolithic_mg_solid_iterative'
    solver_enabled = solver_flag in command and command[command.index(solver_flag)+1]=='true'
    near_flag = '-rcr_bulk_monolithic_mg_solid_near_nullspace'
    near_enabled = near_flag in command and command[command.index(near_flag)+1]=='true'
    if ((args.solid_near_nullspace and args.solver!='gmres_gamg') or near_enabled!=args.solid_near_nullspace
            or command.count(near_flag)!=int(near_enabled) or cap.get('solid_near_nullspace',False)!=args.solid_near_nullspace):
        raise ValueError('Requested and captured structural near-nullspace settings differ')
    outputs = cap['outputs']
    lines = verified(folder, outputs, 'solve.log').read_text().splitlines()
    blocks = records(lines,'mg_solid_block ')
    modes = [int(b.get('near_null_modes','0')) for b in blocks] if solver_enabled else []
    if args.solver=='gmres_gamg':
        if (any(n<=0 for n in modes) if args.solid_near_nullspace else any(n!=0 for n in modes)):
            raise ValueError('Measured structural near-nullspace mode count differs from the declared arm')
        if complete and cap.get('solid_near_null_modes',[])!=modes:
            raise ValueError('Structural near-nullspace mode count differs between capture summary and block logs')
    pinned = build.get('frozen_replay')
    if (not blocks or (complete and cap['solid_blocks']!=blocks)
            or any(b['solver']!=args.solver for b in blocks)
            or solver_enabled!=(args.solver=='gmres_gamg') or command.count(solver_flag)!=int(solver_enabled)
            or command[:len(launcher)]!=launcher or Path(command[8])!=snapshot or Path(command[9])!=original_partition
            or command[command.index('-rcr_bulk_monolithic_mg_solid_block_return')+1]!='true'
            or sha(build_file)!=cap['build_receipt'] or build['source']!=cap['compiled_source']
            or build['archive']!=cap['library'] or sha(build_file.parent/'libeonsim_core.a')!=build['archive']
            or sha(Path(command[7]))!=cap['binary'] or (pinned is not None and cap['binary']!=pinned['sha256'])
            or any(cap[k]!=v for k,v in pins.items()) or cap['policy']!=select('CALIBRATED-v2','fixed-1e-6')):
        raise ValueError('Frozen solver, build, policy or partition identity mismatch')
    inner_rtol = 1e-12 if args.solid_rtol is None else args.solid_rtol
    tolerance_flag = '-rcr_bulk_monolithic_mg_solid_rtol'
    if args.solid_rtol is not None:
        if (args.solver!='gmres_gamg' or not 0<inner_rtol<1 or command.count(tolerance_flag)!=1 or
                float(command[command.index(tolerance_flag)+1])!=inner_rtol or
                any(float(block['rtol'])!=inner_rtol for block in blocks)):
            raise ValueError('Requested, launched and measured inner tolerances differ')
    elif tolerance_flag in command or any(float(b.get('rtol',1e-12))!=1e-12 for b in blocks):
        raise ValueError('Undeclared structural tolerance')

    if np.finfo(WIDE).nmant<=52:
        raise ValueError('Wide accumulation unavailable')
    a = matrix(snapshot/'operator.petsc')
    layout_folder = Path.home()/'workspace/fsi-scalable-03-runs'/(case[0]+'-layout')
    layout = read_layout(layout_folder,a.shape[0])
    defects = records(lines,'mg_solid_defect ')
    failures = records(lines,'mg_solid_failure ')
    if len(defects)>1 or (complete and defects!=[cap['solid_defect']]):
        raise ValueError('Unexpected captured structural defect records')
    defect = defects[0] if defects else None
    first = None
    inner_valid = False
    inner_target_met = None
    if defect is not None:
        accepted = int(defect['reason'])>0 and int(defect['pc_failure'])==0
        if accepted:
            first = first_return(folder,outputs,ranks,a,layout,defect)
        else:
            first = failed_return(folder,outputs,a,layout,defect)
        bnorm,rnorm = first['rhs_norm'],first['residual_norm']
        inner_valid = accepted and (args.solver=='mumps' or
            0<=first['iterations']<=200 and (bnorm==0 or first['iterations']>0))
        if args.solver=='gmres_gamg':
            inner_target_met = rnorm<=inner_rtol*bnorm
    rejected = [dict(application=int(event['application']),**failed_return(folder,outputs,a,layout,event))
                for event in failures]

    outer_records = records(lines,'snapshot_correction ')
    if len(outer_records)>1 or (complete and outer_records!=[cap['event']]):
        raise ValueError('Unexpected frozen outer correction records')
    outer = outer_records[0] if outer_records else None
    original,rhs,limit,outer_passed = None,None,None,False
    if outer is not None and 'iterate.petsc' in outputs:
        original,rhs,limit,outer_passed = outer_equation(snapshot,folder,outputs,a,layout,outer)

    eligible = complete and not rejected and inner_valid and (
        args.solver!='gmres_gamg' or inner_target_met) and outer_passed
    receipt = dict(case=case,solver=args.solver,job=cap['job'],source=cap['compiled_source'],driver_commit=cap['source'],
                   capture_sha256=sha(capfile),binary=cap['binary'],build_receipt=cap['build_receipt'],
                   capture=cap['capture'],capture_failure=cap.get('failure'),
                   solid_near_nullspace=args.solid_near_nullspace,solid_near_null_modes=modes,
                   input_hashes=cap['inputs'],protocol=cap['policy'],outer=outer,original=original,
                   rhs_norm=rhs,limit=limit,outer_passed=outer_passed,scaled_subblock=defect,
                   original_solid=first,rejected_original_solid=rejected,
                   inner_valid=inner_valid,measured_inner_relative=first['relative_residual'] if first else None,
                   inner_rtol=inner_rtol if args.solver=='gmres_gamg' else None,inner_target_met=inner_target_met,
                   physical_solid_solve_entry=first['rhs_norm'] if first else None,
                   layout_hashes={p.name:sha(p) for p in sorted(layout_folder.glob('*.csv'))},eligible=eligible)
    if complete:
        fields = folder/'physical-fields.json'
        subprocess.run([sys.executable,str(DATA/'fsi-scalable-07/physical_fields.py'),str(capfile),
                        sha(capfile),str(fields)],check=True)
        physical = json.loads(fields.read_text())
        norms = physical['stage_norms']
        left_min,left_max = physical['free_solid_left_range']
        receipt.update(physical_fields_sha256=sha(fields),solid_left_scale=left_min if left_min==left_max else None,
                       physical_solid_postsmooth_before_constraint_restore=norms['postsmooth']['physical_bulk_residual']['free']['solid'],
                       physical_solid_after=norms['returned']['physical_bulk_residual']['free']['solid'])
    with (folder/'frozen-gate.json').open('x') as f:
        json.dump(receipt,f,indent=2,allow_nan=False)
        f.write('\n')
    return 0 if eligible else 1


if __name__=='__main__':
    sys.exit(main())
