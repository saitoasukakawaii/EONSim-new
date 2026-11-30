"""Read the saved job 687 iterate and first-outer probes after capture rejected the nonfinite full residual."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

DATA = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DATA / 'fsi-scalable-04'))
from refine_system import FIELDS, WIDE, matrix, read_layout, sha, vector
sys.path.insert(0, str(DATA / 'fsi-scalable-07'))
from capture import recipe, records
from physical_fields import stage_norms
from solid_events import audit_events

PINS = {
    'capture.json': '7a52bd5717fade8a6cfdc7e186a51deaff174683dbbf9364bcc551097f1dd6ba',
    'iterate.petsc': '75a9bcf301ea769ebcbb0780b1d1a785d21ee31749a86e57acc92a4e2ec2ba8d',
    'solid-events.csv': '6c8f8ea5fa84a6c1c4a3c67fc83c1eb5cba95c43159fafdda86203032019bce5',
    'solve.log': '8beeb5d3fd60e56983892ad4e6ff50d780ed4c78caa1273d08c585ef01b3ab44',
}


def summarize(values):
    valid = np.isfinite(values)
    norm = float(np.linalg.norm(values)) if valid.all() else None
    return dict(rows=len(values), finite=int(valid.sum()), nan=int(np.isnan(values).sum()),
                positive_inf=int(np.isposinf(values).sum()), negative_inf=int(np.isneginf(values).sum()),
                norm=norm)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    folder = args.folder.resolve(strict=True)
    if {name:sha(folder/name) for name in PINS} != PINS:
        raise ValueError('Changed rejected capture, final iterate, event log or PETSc log')
    cap = json.loads((folder/'capture.json').read_text())
    launcher,_,snapshot,partition,pins = recipe('B416')
    cmd = cap['command']
    if (cap['job']!='687' or cap['capture']!='failed' or cap['failure']!='Invalid frozen residual or tolerances' or
            cmd[:7]!=launcher or Path(cmd[8])!=snapshot or Path(cmd[9])!=partition or
            any(cap[k]!=v for k,v in pins.items()) or cap['ranks']!=32 or np.finfo(WIDE).nmant<=52):
        raise ValueError('Rejected B416 frozen identity changed')
    A = matrix(snapshot/'operator.petsc')
    b,x = vector(snapshot/'rhs.petsc'),vector(folder/'iterate.petsc')
    if A.shape!=(len(b),len(x)) or not np.isfinite(b).all():
        raise ValueError('Mismatched full frozen equation')
    fields,_,_ = read_layout(Path.home()/'workspace/fsi-scalable-03-runs/B-layout',len(b))
    with np.errstate(invalid='ignore',over='ignore'):
        r64 = b-A@x
        wide = b.astype(WIDE)-A.astype(WIDE)@x.astype(WIDE)
    detailed = {label:dict(iterate=summarize(x[fields==i]),fp64=summarize(r64[fields==i]),
                           wide=summarize(wide[fields==i])) for i,label in enumerate(FIELDS)}
    files = {}
    def fine(suffix):
        path = folder/('rcr_bulk_mg-app1-level0-'+suffix)
        files[path.name] = sha(path)
        return path
    stages,left_min,left_max = stage_norms(fine,32)
    lines = (folder/'solve.log').read_text().splitlines()
    setup,outer = records(lines,'rcr_bulk_begin ')
    defect, = records(lines,'mg_solid_defect ')
    failure, = records(lines,'mg_solid_failure ')
    correction, = records(lines,'snapshot_correction ')
    if (setup['role']!='setup' or outer['role']!='first_outer' or outer['prior_responses']!='1' or
            int(correction['reason'])>=0 or not 0<left_min==left_max):
        raise ValueError('Unexpected outer application, termination or scaling')
    result = dict(job='687',eligible=False,driver_sha256=sha(Path(__file__)),compiled_source=cap['compiled_source'],
                  binary=cap['binary'],library=cap['library'],build_receipt=cap['build_receipt'],inputs=PINS,
                  operator_inputs=pins['inputs'],outer=correction,outer_limit=max(1e-23,1e-6*float(np.linalg.norm(b))),
                  written_iterate=summarize(x),original_fp64=summarize(r64),original_wide=summarize(wide),
                  fields=detailed,first_outer_defect=defect,later_failure=failure,solid_left_scale=left_min,
                  physical_solid_solve_entry=float(defect['rhs'])/left_min,stages=stages,
                  solid_events=audit_events(folder/'solid-events.csv',32),rss_peak=cap['rss_peak'],
                  T_job=cap['T_job'],fine_files=files)
    with args.output.open('x') as target:
        json.dump(result,target,indent=2,allow_nan=False)
        target.write('\n')


if __name__=='__main__':
    main()
