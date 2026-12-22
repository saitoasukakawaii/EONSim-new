"""Same-mesh unloaded vibration: temporal order, energy, MPI and restart."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'cases/poisson'))
from generate_mesh import write_mesh


def overwrite_checkpoint_field(path, name, value):
    """Corrupt a disposable generation using the available HDF5 tools."""
    if not shutil.which('h5dump'):
        import h5py
        with h5py.File(path, 'r+') as f:
            f[name][:] = value
        return
    header = subprocess.check_output(['h5dump', '-pH', '-d', name, path], text=True)
    assert 'H5T_IEEE_F64LE' in header and 'CONTIGUOUS' in header
    size = int(re.search(r'\bSIZE\s+(\d+)', header)[1])
    offset = int(re.search(r'\bOFFSET\s+(\d+)', header)[1])
    assert size > 0 and size % 8 == 0 and 0 < offset <= path.stat().st_size-size
    with path.open('r+b') as out:
        out.seek(offset)
        out.write(struct.pack('<d', value)*(size//8))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--executable', required=True)
    p.add_argument('--mpiexec', required=True)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--alpha',action='store_true')
    a = p.parse_args(); a.work.mkdir(parents=True, exist_ok=True)
    mesh = a.work/'cube.msh'; write_mesh(mesh, 2)
    def run(command,log=None):
        result = subprocess.run(list(map(str, command)), text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=180)
        if log:log.write_text(result.stdout)
        if result.returncode: raise RuntimeError(result.stdout[-6000:])
        return result.stdout
    def solve(scheme, h, label, ranks=1, extra=(), schedule=None,rho=.5,events=None,nonlinear=False,retries=0,
              matrix_free=False,steps=None,boundaries=None):
        case=a.work/f'{label}.json'; out=a.work/f'{label}.vtu'
        config=dict(mesh=str(mesh.resolve()), output=str(out.resolve()),
                    solid=dict(mode='unload', young=100, poisson=.3, density=1, traction=1,
                               dt=h, steps=steps if steps is not None else round(.1/h)), time=dict(scheme=scheme),
                    solver=dict(relative_tolerance=1e-11,absolute_tolerance=1e-13))
        if boundaries:
            del config['solid']['traction']
            config['solid']['boundaries']=boundaries
        if scheme=='generalized_alpha':config['time']['rho_infinity']=rho
        if nonlinear:config['solid']['material']='neo_hookean'
        if matrix_free:
            config['solid'].update(matrix_free=True, load_control=dict(initial_increment=.5))
            extra=[*extra,'-solver_report','-nonlinear_matrix_free_pc_interval',2]
        config['time_control']={}
        if schedule:config['time_control']['step_sizes']=schedule
        if events:config['time_control']['events']=events
        if retries:config['time_control'].update(max_retries=retries,minimum_dt=1e-10,reduction=.5)
        case.write_text(json.dumps(config))
        part=a.work/f'parts{ranks}'
        if not part.exists(): run([a.executable,'-case',case,'-prepare',part,'-parts',ranks])
        text=run([a.mpiexec,'-n',ranks,a.executable,'-case',case,'-partition',part,*extra],a.work/f'{label}.log')
        result={}
        for rank in range(ranks):
            path=out if ranks==1 else out.with_name(out.stem+f'_rank{rank}.vtu')
            fields={x.attrib['Name']:list(map(float,x.text.split())) for x in ET.parse(path).findall('.//PointData/DataArray')}
            for i,node in enumerate(fields['mesh_node_id']):
                if int(fields['owner'][i])==rank:
                    names=('displacement','velocity','acceleration')+(('algorithmic_acceleration',) if scheme=='generalized_alpha' else ())
                    result[int(node)]={name:fields[name][3*i:3*i+3] for name in names}
        energies=list(map(float,re.findall(r'\btotal_energy=(\S+)',text)))
        assert energies and all(math.isfinite(v) and v>=0 for v in energies)
        return result, energies
    def error(first,second,name):
        assert first.keys()==second.keys()
        return math.sqrt(sum((x-y)**2 for node in first for x,y in zip(first[node][name],second[node][name]))/len(first))
    reference,_=solve('bdf2',.0000390625,'reference')
    evidence=[]
    methods=[('generalized_alpha',rho) for rho in (0.,.5,1.)] if a.alpha else [('be',.5),('bdf2',.5)]
    for scheme,rho in methods:
        previous={}
        for h in (.00125,.000625,.0003125):
            actual,energies=solve(scheme,h,f'{scheme}-{rho}-{h}',rho=rho)
            row=dict(scheme=scheme,rho=rho,h=h,initial_energy=energies[0],final_energy=energies[-1])
            for name in ('displacement','velocity','acceleration'):
                value=error(actual,reference,name); assert math.isfinite(value) and value>0
                row[name]=value
                if name in previous:
                    order=math.log(previous[name]/value,2); row[name+'_order']=order
                    assert order>(.8 if scheme=='be' else 1.7), row
                previous[name]=value
            assert energies[-1]<=energies[0]*(1+1e-8)
            if scheme=='generalized_alpha' and rho==1:
                assert max(abs(value-energies[1]) for value in energies[1:])<1e-11
            evidence.append(row); print(row,flush=True)
    if a.alpha:
        damped=[]
        for rho in (0.,.5,1.):
            _,energies=solve('generalized_alpha',.01,f'damping-{rho}',rho=rho)
            damped.append(energies[-1])
        assert damped[0]<damped[1]<damped[2],damped
        evidence.append(dict(high_frequency_energy=damped,rho=[0,.5,1],h=.01))
    scheme='generalized_alpha' if a.alpha else 'bdf2'
    # A near-coincident event on a nonzero support used to be classified
    # differently after extending the horizon (or cause a 1e-14 extra step).
    supports=[dict(tag=1+2*i,type='displacement',components=[i],value=[.01,0,0]) for i in range(3)]
    supports.extend(dict(tag=t,type='traction',value=[int(t==2),0,0]) for t in (2,4,6))
    event=dict(ranks=2,events=[.01000000000001],boundaries=supports)
    checkpoint=a.work/'near-checkpoint'
    solve(scheme,.01,'near-partial',steps=4,extra=['-checkpoint',checkpoint,'-stop_after',1],**event)
    fresh,_=solve(scheme,.01,'near-direct',steps=1000,extra=['-stop_after',2],**event)
    resumed,_=solve(scheme,.01,'near-resumed',steps=1000,extra=['-restart',checkpoint,'-stop_after',2],**event)
    for name in next(iter(fresh.values())): assert error(fresh,resumed,name)<2e-9
    for label in ('near-direct','near-resumed'):
        log=(a.work/f'{label}.log').read_text()
        assert re.search(r'solid_step=2 time=0\.02 .*time_order=1',log)

    # Metadata corruption must be detected even when all ranks agree. A
    # single bad rank's support displacement must fail collectively.
    if shutil.which('h5dump') or importlib.util.find_spec('h5py'):
        generation=checkpoint/(checkpoint/'current').read_text().split()[1]
        faults=['time_metadata','displacement','velocity']+([] if a.alpha else ['previous_displacement','previous_velocity'])
        for name in faults:
            copy=a.work/f'bad-{name}'
            shutil.copytree(generation,copy,dirs_exist_ok=True)
            if name=='time_metadata':
                for rank in range(2):
                    overwrite_checkpoint_field(copy/f'state_rank{rank}.h5',name,1. if a.alpha else .01)
                reason='Invalid alpha solid checkpoint history' if a.alpha else 'Invalid BDF2 solid checkpoint history'
            else:
                overwrite_checkpoint_field(copy/'state_rank1.h5',name,.125)
                reason=f'Standalone restart failed on rank 1: Invalid solid checkpoint support {name}'
            command=[a.mpiexec,'-n',2,a.executable,'-case',a.work/'near-direct.json','-partition',a.work/'parts2',
                     '-restart',copy,'-stop_after',2,'-output',a.work/f'bad-{name}.vtu']
            failed=subprocess.run(list(map(str,command)),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=30)
            assert failed.returncode and reason in failed.stdout, failed.stdout
        evidence.append(dict(rejected_checkpoint_fields=faults))
    else:
        print('Skipping checkpoint corruption probes: neither h5dump nor h5py is available')
    baseline,_=solve(scheme,.005,'variable',schedule=[.004,.006]*10)
    for ranks in (1,2,4):
        full,_=solve(scheme,.005,f'variable-r{ranks}',ranks,schedule=[.004,.006]*10)
        checkpoint=a.work/f'checkpoint{ranks}'
        solve(scheme,.005,f'partial-r{ranks}',ranks,extra=['-checkpoint',checkpoint,'-stop_after',5],schedule=[.004,.006]*10)
        resumed,_=solve(scheme,.005,f'resumed-r{ranks}',ranks,extra=['-restart',checkpoint],schedule=[.004,.006]*10)
        for name in next(iter(full.values())):
            assert error(full,resumed,name)<2e-9
            assert error(full,baseline,name)<2e-9
    # Two static increments must produce just one t=0 state. Restart after
    # two physical steps, when both second-order schemes already have history.
    assembled,_=solve(scheme,.025,'assembled-unload',2,nonlinear=True)
    checkpoint=a.work/'mf-checkpoint'
    solve(scheme,.025,'mf-partial',2,nonlinear=True,matrix_free=True,
          extra=['-checkpoint',checkpoint,'-stop_after',2])
    resumed,_=solve(scheme,.025,'mf-resumed',2,nonlinear=True,matrix_free=True,
                    extra=['-restart',checkpoint])
    partial_log=(a.work/'mf-partial.log').read_text()
    resumed_log=(a.work/'mf-resumed.log').read_text()
    assert list(map(float,re.findall(r'\bload_factor=(\S+)',partial_log)))==[.5,1.]
    assert re.findall(r'\bsolid_step=(\d+)',partial_log)==['0','1','2']
    assert 'solid_load_' not in resumed_log and re.findall(r'\bsolid_step=(\d+)',resumed_log)==['3','4']
    assert re.search(r'\bassembled_pc_reuses=[1-9]\d*',partial_log)
    for log in (partial_log,resumed_log):
        assert re.search(r'\bmatrix_free_actions=[1-9]\d*',log)
    errors={name:error(assembled,resumed,name) for name in next(iter(assembled.values()))}
    assert all(value<2e-9 for value in errors.values()), (scheme,errors)
    evidence.append(dict(scheme=scheme,matrix_free_restart_errors=errors))
    if a.alpha:
        full,_=solve(scheme,.005,'event',events=[.025])
        checkpoint=a.work/'event-checkpoint'
        solve(scheme,.005,'event-partial',events=[.025],extra=['-checkpoint',checkpoint,'-stop_after',5])
        resumed,_=solve(scheme,.005,'event-resumed',events=[.025],extra=['-restart',checkpoint])
        text=(a.work/'event-resumed.log').read_text()
        assert re.findall(r'time_order=(\d+)',text)[0]=='1'
        for name in next(iter(full.values())):assert error(full,resumed,name)<2e-9
        checkpoint=a.work/'retry-checkpoint'
        solve(scheme,.005,'retry-start',nonlinear=True,extra=['-checkpoint',checkpoint,'-stop_after',2])
        retried,_=solve(scheme,.005,'retried',nonlinear=True,retries=16,extra=['-restart',checkpoint,'-snes_max_it',1,'-stop_after',3])
        text=(a.work/'retried.log').read_text()
        rejected_times=list(map(float,re.findall(r'step_retry=\d+ time=(\S+)',text)))
        assert rejected_times and min(rejected_times)>=.01
        time=float(re.findall(r'solid_step=3 time=(\S+)',text)[0])
        direct,_=solve(scheme,.005,'retry-reference',nonlinear=True,schedule=[.005,.005,time-.01],extra=['-stop_after',3])
        for name in next(iter(direct.values())):assert error(retried,direct,name)<2e-9
    (a.work/'results.json').write_text(json.dumps(evidence,indent=2)+'\n')


if __name__=='__main__': main()
