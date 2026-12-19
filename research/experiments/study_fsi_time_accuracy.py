"""Three-scheme temporal order on a complete driven cycle, fixed spatial operator.

This transient order experiment does not certify periodic steady state. The
steady spatial study separately requires a temporal-contamination estimate.
"""

# Support direct execution and the historical scripts/ import entrypoints.
import sys as _sys
from pathlib import Path as _Path
_REPOSITORY_ROOT = _Path(__file__).resolve().parents[2]
if str(_REPOSITORY_ROOT / 'scripts') not in _sys.path:
    _sys.path.insert(0, str(_REPOSITORY_ROOT / 'scripts'))

import argparse
import hashlib
import csv
import json
import math
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tests'))
from verify_fsi_inlet import Runner,generate
from fsi_field_cycles import read_snapshot,difference,series
from fsi_cycle_metrics import volume_budget


def main():
    p=argparse.ArgumentParser();p.add_argument('--executable',required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--work',type=Path,required=True);p.add_argument('--coarse',action='store_true')
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True)
    definition=dict(executable_sha256=hashlib.sha256(Path(a.executable).read_bytes()).hexdigest(),coarse=a.coarse,
                    ranks=2,n=2,tau=.05,relative_tolerance=1e-11,absolute_tolerance=1e-13)
    root=Path(__file__).resolve().parents[2]
    inputs=('research/experiments/study_fsi_time_accuracy.py','scripts/fsi_field_cycles.py','scripts/fsi_cycle_metrics.py',
            'cases/fsi/generate_wall.py','cases/poisson/generate_mesh.py','tests/verify_fsi_inlet.py')
    definition['source_sha256']={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in inputs}
    provenance=a.work/'study-definition.json'
    if provenance.exists():
        if json.loads(provenance.read_text())!=definition:raise ValueError('Temporal study definition changed')
    elif any(a.work.iterdir()):raise ValueError('Existing temporal outputs lack executable provenance; preserve and use a fresh directory')
    else:provenance.write_text(json.dumps(definition,indent=2)+'\n')
    def solve(label,scheme,steps_per_cycle):
        run=Runner(a.executable,a.mpiexec,a.work/label,timeout=7200)
        cfg=json.loads(generate(run.work,n=2,periodic_flow=True).read_text())
        cfg['fsi'].update(dt=.1/steps_per_cycle,steps=2*steps_per_cycle,output_interval=steps_per_cycle//20,stabilization_tau=.05)
        cfg['time']=dict(scheme=scheme)
        cfg['solver'].update(relative_tolerance=1e-11,absolute_tolerance=1e-13)
        expected={**cfg,'output':str(run.work/'flow.vtu')}
        if (run.work/'flow.json').exists() and json.loads((run.work/'flow.json').read_text())==expected and (run.work/'flow.log').exists() and 'status=success' in (run.work/'flow.log').read_text():
            print('reuse identical completed case',label,flush=True)
        else:run.solve('flow',cfg,2)
        return run.work
    reference_steps=1280 if a.coarse else 10240
    reference=solve('reference' if a.coarse else 'reference-10240','bdf2',reference_steps)
    summary=[];mass_summary=[]
    for scheme in ('be','bdf2','generalized_alpha'):
        previous={}
        for steps in ((40,80,160) if a.coarse else ((1280,2560,5120) if scheme=='be' else (160,320,640))):
            work=solve(f'{scheme}-{steps}',scheme,steps)
            result=dict(scheme=scheme,dt=.1/steps,errors={},orders={})
            for solid in (False,True):
                suffix='_solid' if solid else ''
                fields={'velocity':1.,'displacement':1.} if solid else {'velocity':1.,'pressure':1.,'mesh_displacement':1.}
                ref=series(reference/('flow'+suffix+'.pvd'));current=series(work/('flow'+suffix+'.pvd'))
                actual=[t for t,_ in current if t>.1+1e-12]
                if len(actual)!=20 or any(abs(t-(.1+j*.005))>1e-12 for j,t in enumerate(actual,1)):raise ValueError('Incomplete physical phase grid')
                errors=[]
                for t,path in current:
                    if t<=.1+1e-12:continue
                    matches=[rp for rt,rp in ref if abs(rt-t)<1e-12]
                    if len(matches)!=1:raise ValueError('Reference phase missing')
                    errors.append(difference(read_snapshot(path,solid),read_snapshot(matches[0],solid),fields))
                if len(errors)!=20:raise ValueError('Complete 20-phase cycle required')
                for name in fields:
                    key=('solid_' if solid else 'fluid_')+name
                    error=math.sqrt(sum(e[name]**2 for e in errors)/len(errors))
                    result['errors'][key]=error
                    if key in previous:
                        order=math.log(previous[key]/error,2);result['orders'][key]=order
                    previous[key]=error
            with (work/'flow.csv').open() as stream:
                rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
            if len(rows)!=2*steps or abs(rows[-1]['time']-.2)>1e-12:raise ValueError('Accepted mass history does not cover the complete run')
            mass_summary.append(dict(scheme=scheme,dt=.1/steps,**volume_budget(rows)))
            (a.work/'mass-convergence.json').write_text(json.dumps(mass_summary,indent=2)+'\n')
            summary.append(result)
            (a.work/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
            print(json.dumps(result),flush=True)
    if not a.coarse:
        previous_reference=solve('reference-5120','bdf2',5120)
        ratios={}
        for solid in (False,True):
            suffix='_solid' if solid else ''
            fields={'velocity':1.,'displacement':1.} if solid else {'velocity':1.,'pressure':1.,'mesh_displacement':1.}
            coarse_ref=series(previous_reference/('flow'+suffix+'.pvd'));fine_ref=series(reference/('flow'+suffix+'.pvd'))
            values=[]
            for t,path in coarse_ref:
                if t<=.1+1e-12:continue
                match=[p for rt,p in fine_ref if abs(rt-t)<1e-12]
                if len(match)!=1:raise ValueError('Reference phase missing')
                values.append(difference(read_snapshot(path,solid),read_snapshot(match[0],solid),fields))
            for name in fields:
                key=('solid_' if solid else 'fluid_')+name
                delta=math.sqrt(sum(v[name]**2 for v in values)/len(values))
                ratios[key]=delta/min(r['errors'][key] for r in summary)
        (a.work/'reference-contamination.json').write_text(json.dumps(ratios,indent=2)+'\n')
        if max(ratios.values())>.1:raise RuntimeError('Reference refinement difference exceeds 10% of candidate error')
    for scheme in ('be','bdf2','generalized_alpha'):
        budgets=[r['max_absolute_defect'] for r in mass_summary if r['scheme']==scheme]
        if any(math.log(a/b,2)<(.85 if scheme=='be' else 1.7) for a,b in zip(budgets,budgets[1:])):
            raise RuntimeError('Cumulative mass-budget refinement criterion failed')
    failures=[r for r in summary if any(order<(.85 if r['scheme']=='be' else 1.7) for field,order in r['orders'].items() if field!='fluid_pressure')]
    if failures:raise RuntimeError('Temporal order criterion failed; retain raw evidence')


if __name__=='__main__':main()
