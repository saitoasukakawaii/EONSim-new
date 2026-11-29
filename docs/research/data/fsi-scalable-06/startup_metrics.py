"""Compare eight common phases of the B startup period after independent same-dt solves."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

DATA=Path(__file__).resolve().parent.parent
ROOT=DATA.parents[2]
for path in (DATA/'fsi-scalable-05',DATA/'fsi-scalable-02',ROOT/'scripts',ROOT/'tests',ROOT/'cases'/'fsi',
             DATA/'fsi-pressure-faces-2026-11-24',DATA/'fsi-smooth-load-2026-11-24'):
    sys.path.insert(0,str(path))
from paired_tube import MATERIAL, PEAK, digest, read_mesh
from tube_protocol import output_manifest
from study_hydrostatic_fsi import recovered_state


def fields(folder,window,state,mesh,nodes):
    with (folder/'tube.csv').open() as f:
        history={int(row['step']):row for row in csv.DictReader(f)}
    steps=window['steps']
    values={name:[] for name in ('inlet_flow','outlet_flow','pressure_drop','area_strain','displacement')}
    if len(state['trace'])!=8 or set(history)!=set(range(1,steps+1)):
        raise ValueError('Missing B startup history or phases')
    for phase,obs in enumerate(state['trace'],1):
        step=phase*(steps//8)
        if obs['step']!=step or float(history[step]['time'])!=phase/8:
            raise ValueError('Mismatched physical phase')
        values['inlet_flow'].append(4*float(history[step]['endpoint_inlet_flow']))
        values['outlet_flow'].append(PEAK*obs['outlet'])
        values['pressure_drop'].append(obs['dp'])
        values['area_strain'].append(obs['area'])
        field=recovered_state(folder,f'tube_step{step}_solid',mesh,True,32)
        values['displacement'].append([field[n].displacement for n in nodes])
    return {k:np.array(v,dtype=float) for k,v in values.items()}


def errors(a,b,scales):
    result={}
    for key,scale in scales.items():
        diff=a[key]-b[key]
        if key=='displacement':
            diff=np.linalg.norm(diff,axis=-1)
        if not np.isfinite(diff).all():
            raise ValueError('Nonfinite difference in '+key)
        maximum=float(np.max(np.abs(diff)))
        rms=float(np.sqrt(np.mean(diff**2)))
        result[key]=dict(maximum=maximum,rms=rms,normalized_maximum=maximum/scale,normalized_rms=rms/scale)
    return result


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('windows',type=Path,nargs=3,help='qualified fixed windows in 32/64/128 step order')
    cli.add_argument('output',type=Path)
    args=cli.parse_args()
    strain=MATERIAL.lame_area_strain(20.)
    scales=dict(inlet_flow=PEAK,outlet_flow=PEAK,pressure_drop=20.,area_strain=strain,
                displacement=.01*(math.sqrt(1+strain)-1))
    fixed=[];direct=[];identity=None;receipts=[]
    for steps,folder in zip((32,64,128),args.windows):
        window=json.loads((folder/'window.json').read_text())
        ref=Path(window['reference_directory'])
        lu=json.loads((ref/'window.json').read_text())
        if (window.get('study')!='startup_0_to_1s' or window['steps']!=steps or window['case']!='B'
                or window['ranks']!=32 or window['profile']!='fixed-1e-6' or window['start_step']!=0
                or window['qualification']!='independent_pair_passed' or window['reference_receipt']!=digest(ref/'window.json')
                or lu['profile']!='lu' or lu.get('study')!='startup_0_to_1s'
                or window['log_sha256']!=digest(folder/'solve.log') or lu['log_sha256']!=digest(ref/'solve.log')):
            raise ValueError('Unqualified B startup pair')
        for path,w in ((folder,window),(ref,lu)):
            manifest=output_manifest(path,steps,32,dt=1/steps,interval=steps//8)
            if manifest!=w['outputs'] or (path==ref and manifest!=window['reference_outputs']):
                raise ValueError('Certified B startup fields or history changed')
        case=json.loads((folder/'case.json').read_text())
        if case['fsi']['dt']!=1/steps or case['fsi']['output_interval']!=steps//8:
            raise ValueError('Unexpected temporal discretization')
        for key in ('dt','steps','output_interval','checkpoint_interval'):
            del case['fsi'][key]
        signature=(case,window['partition'],window['compiled_source'],window['binary'],window['policy'],
                   digest(folder/'solid.msh'),digest(folder/'fluid.msh'))
        if identity is not None and signature!=identity:
            raise ValueError('Startup windows differ in physics, partition or solver identity')
        identity=signature
        mesh=read_mesh(folder/'solid.msh')
        nodes=sorted({n for tag,tri in mesh[2] if tag==13 for n in tri})
        if not nodes:
            raise ValueError('Missing frozen B solid interface')
        for target,path,w,state in zip((fixed,direct),(folder,ref),(window,lu),window['comparison']['physical']):
            target.append(fields(path,w,state,mesh,nodes))
        receipts.append(dict(fixed=digest(folder/'window.json'),lu=digest(ref/'window.json')))
    algebraic=[errors(x,y,scales) for x,y in zip(fixed,direct)]
    differences=[errors(direct[i],direct[i+1],scales) for i in (0,1)]
    rates={}
    for key in scales:
        rms=[v[key]['rms'] for v in differences]
        floors=[max(64*np.finfo(float).eps*scales[key],
                    algebraic[i][key]['rms']+algebraic[i+1][key]['rms']) for i in (0,1)]
        rates[key]=math.log2(rms[0]/rms[1]) if all(r>f and r>0 for r,f in zip(rms,floors)) else None
    result=dict(window='first second from common initial state',phase_times=[k/8 for k in range(1,9)],
                samples=receipts,scales=scales,interface_nodes=len(nodes),same_dt_solver_differences=algebraic,
                adjacent_dt_direct_differences=differences,adjacent_dt_fixed_differences=[
                    errors(fixed[i],fixed[i+1],scales) for i in (0,1)],observed_rms_order=rates)
    with args.output.open('x') as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
