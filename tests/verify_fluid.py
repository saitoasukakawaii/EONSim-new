"""Channel refinement, pressure coupling, accepted history and MPI consistency."""
import argparse
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
import xml.etree.ElementTree as ET
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'cases/poisson'))
from generate_mesh import write_mesh
p=argparse.ArgumentParser()
p.add_argument('--executable',type=Path,required=True)
p.add_argument('--mpiexec',required=True)
p.add_argument('--work',type=Path,required=True)
a=p.parse_args(); a.work.mkdir(parents=True,exist_ok=True)
def run(args,success=True):
    r=subprocess.run([str(x) for x in args],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=80)
    if (r.returncode==0)!=success: raise RuntimeError(r.stdout)
    return r.stdout
def fields(path):
    root=ET.parse(path).getroot()
    return {x.attrib['Name']:list(map(float,x.text.split())) for x in root.findall('.//PointData/DataArray')}
def values(path,ranks):
    owned={}; ghosts=[]
    for rank in range(ranks):
        f=fields(path if ranks==1 else path.with_name(f'{path.stem}_rank{rank}.vtu'))
        for i,node in enumerate(f['mesh_node_id']):
            v=f['velocity'][3*i:3*i+3]+[f['pressure'][i]]
            if int(f['owner'][i])==rank:
                assert node not in owned
                owned[node]=v
            else: ghosts.append((node,v))
    for node,v in ghosts: assert max(abs(x-y) for x,y in zip(v,owned[node]))<1e-10
    return owned
def metric(text,name):
    return float(re.search(r'\b'+name+r'=([^\s]+)',text)[1])


def verify_coupling():
    # The final step is still accelerating. Reusing the old pressure and
    # discarding it give different predictions after the first BE step.
    root=Path(tempfile.mkdtemp(prefix='coupling-',dir=a.work)).resolve()
    n=3; mesh=root/'cube.msh'; write_mesh(mesh,n)
    partition=root/'partition2'

    def solve(label,method,mode='transient',scheme='be',ranks=1,extra=(),steps=(1,2,3),
              iterations=200,reject=None,**options):
        case=root/f'{label}.json'; out=root/f'{label}.vtu'
        fluid=dict(mode=mode,coupling=method,dt=.005,ramp_time=.015,steps=3,**options)
        case.write_text(json.dumps(dict(mesh=str(mesh),output=str(out),fluid=fluid,time=dict(scheme=scheme),
                                        solver=dict(maximum_iterations=iterations)),indent=2))
        command=[a.executable,'-case',case]
        if ranks==2:
            if not partition.exists():
                run(command+['-prepare',partition,'-parts',2])
            command=[a.mpiexec,'-n',2,*command,'-partition',partition]
        text=run([*command,*extra],reject is None)
        (root/f'{label}.log').write_text(text)
        if reject:
            assert reject in text and 'status=success' not in text,text
            assert not out.exists() and not out.with_suffix('.pvtu').exists()
            return
        assert 'status=success' in text,text
        if mode!='transient': steps=(1,)
        history=re.findall(r'fluid_step=(\d+) .*time_order=(\d+)',text)
        assert history==[(str(i),'2' if scheme=='bdf2' and i>1 else '1') for i in steps],text
        if method!='monolithic':
            rows=[line for line in text.splitlines() if line.startswith('fluid_coupling ')]
            assert len(rows)==len(steps),text
            for step,line in zip(steps,rows):
                assert f'method={method} ' in line and metric(line,'step')==step,line
                momentum=metric(line,'momentum_solves'); pressure=metric(line,'pressure_solves')
                stage=metric(line,'stage_residual'); unsplit=metric(line,'unsplit_residual')
                assert momentum>0 and 0<=stage<1e-9,line
                if method in ('piso','simple'):
                    passes=options.get('piso_correctors',2) if method=='piso' else 1
                    assert pressure==passes*momentum and unsplit==stage,line
                    if '-fluid_anderson_depth' in extra:
                        assert metric(line,'anderson_depth')==0,line
                else:
                    assert pressure==1 and 1e-6<unsplit<1.,line
        state=values(out,ranks)
        assert len(state)==(n+1)**3 and all(math.isfinite(x) for row in state.values() for x in row)
        # Integrate the piecewise linear interpolant of y(1-y)/2 on each end.
        scale=steps[-1]/3 if mode=='transient' else 1.
        flux=scale*(1-1/n**2)/12
        assert max(abs(metric(text,k)-flux) for k in ('inlet_flow','outlet_flow'))<1e-12,text
        assert abs(state[101][3]-scale)<1e-12 and metric(text,'divergence_l2')<.06,text
        # write_mesh numbers nodes 101+7*i, with x the fastest coordinate.
        for node,(u,v,w,_) in state.items():
            i=(int(node)-101)//7
            x,y=i%(n+1),(i//(n+1))%(n+1)
            if x in (0,n) or y in (0,n):
                assert max(abs(u-scale*y*(n-y)/(2*n*n)),abs(v),abs(w))<1e-12,(label,node)
        return state

    def difference(field,reference):
        assert field.keys()==reference.keys()
        return tuple(max(abs(field[i][c]-reference[i][c]) for i in field for c in components)
                     for components in ((0,1,2),(3,)))

    def converged(label,field,reference):
        du,dp=difference(field,reference)
        print(label,'velocity_max_error',du,'pressure_max_error',dp)
        assert du<2e-9 and dp<2e-8,(label,du,dp)

    stokes=solve('stokes','monolithic',mode='stokes',viscosity=dict(model='constant',value=1.))
    converged('simple-stokes',solve('simple-stokes','simple',mode='stokes'),stokes)
    be=solve('be','monolithic')
    converged('simple-be',solve('simple-be','simple',pressure_relaxation=.65),be)
    converged('piso-be',solve('piso-be','piso',ranks=2),be)
    for method in ('simple','piso'):
        label=method+'-no-mixing'
        converged(label,solve(label,method,extra=('-fluid_anderson_depth',0)),be)
    projections={}; startup={}
    for method in ('chorin','ipcs','ripcs'):
        startup[method]=solve(method+'-first',method,steps=(1,),extra=('-stop_after',1))
        field=solve(method,method)
        du,dp=difference(field,be)
        print(method,'velocity_splitting_error',du,'pressure_splitting_error',dp)
        assert 1e-8<du<.025 and 1e-8<dp<.25*max(abs(row[3]) for row in be.values()),(method,du,dp)
        for other,previous in projections.items():
            assert max(difference(field,previous))>1e-8,(method,other)
        projections[method]=field
    # From rest Chorin and IPCS share the same predictor and projection.
    # RIPCS adds the rotational pressure term without changing this velocity.
    assert max(difference(startup['chorin'],startup['ipcs']))<1e-10
    du,dp=difference(startup['ripcs'],startup['ipcs'])
    assert du<1e-10 and dp>1e-6,(du,dp)
    table=run([a.executable,'-case',root/'ipcs.json','-output',root/'table.vtu','-stop_after',1,
               '-log_format','table','-log_phases','-log_convergence'])
    assert re.search(r'Step\s+Time\s+dt\s+Block\s+KSP\s+Residual\s+Unsplit\s+Wall',table),table
    assert 'Block final/initial' in table and 'SNES' not in table,table

    bdf=solve('bdf2','monolithic',scheme='bdf2')
    converged('piso-bdf2',solve('piso-bdf2','piso',scheme='bdf2',piso_correctors=3),bdf)
    full=solve('ripcs-bdf2','ripcs',scheme='bdf2')
    assert max(difference(full,projections['ripcs']))>1e-8
    checkpoint=root/'checkpoint'
    solve('partial','ripcs',scheme='bdf2',ranks=2,steps=(1,2),extra=('-checkpoint',checkpoint,'-stop_after',2))
    restart=('-restart',checkpoint)
    resumed=solve('resumed','ripcs',scheme='bdf2',ranks=2,steps=(3,),extra=restart)
    converged('ripcs-bdf2-restart',resumed,full)
    solve('changed','ipcs',scheme='bdf2',ranks=2,extra=restart,reject='Checkpoint mesh/partition/physics mismatch')
    solve('failed','piso',iterations=1,reject='Block iteration limit reached before field convergence')
    # PREONLY with the identity PC can report a successful pressure solve
    # even though the returned correction violates its equation.
    solve('bad-pressure','ipcs',extra=('-fluid_pressure_ksp_type','preonly','-fluid_pressure_pc_type','none'),
          reject='fluid_pressure_ subsolve failed true residual check')
    solve('bad-schur','simple',extra=('-schur_pc',),reject='-schur_pc requires monolithic fluid')
    cy={'model':'carreau_yasuda','mu0':.056,'mu_inf':.0035,'lambda':3.313,'a':2.,'n':.3568}
    casson=dict(model='casson',asymptotic_viscosity=.06,yield_stress=.07)
    solve('missing-n','monolithic',viscosity={k:v for k,v in cy.items() if k!='n'},
          reject='fluid.viscosity.n requires a number')
    solve('invalid-cy','monolithic',viscosity=dict(cy,mu0=.001),reject='Carreau-Yasuda requires')
    solve('invalid-threshold','monolithic',viscosity=dict(casson,shear_threshold=0.),reject='Casson requires')
    solve('unused-key','monolithic',viscosity=dict(casson,n=.5),reject='Unknown key: fluid.viscosity.n')
    solve('nonlinear-channel','monolithic',viscosity=cy,reject='requires tagged fluid.boundaries')
    solve('nonlinear-piso','piso',regions=[dict(tag=1,density=1.,viscosity=casson)],
          reject='requires fluid.coupling=monolithic')


coarse=None
for n in (4,8):
    mesh=a.work/f'cube{n}.msh'; write_mesh(mesh,n)
    for mode in (('stokes','steady','transient') if n==4 else ('stokes',)):
        case=a.work/f'{mode}{n}.yaml'; out=a.work/f'{mode}{n}.vtu'
        case.write_text(f'mesh: {mesh.resolve()}\noutput: {out.resolve()}\nfluid:\n  mode: {mode}\n  dt: 0.05\n  steps: 10\n  ramp_time: 0.1\nsolver:\n  maximum_iterations: 30\n')
        serial=run([a.executable,'-case',case])
        assert abs(metric(serial,'inlet_flow')-metric(serial,'outlet_flow'))<1e-12
        assert metric(serial,'divergence_l2')<.04
        if mode=='stokes':
            err=metric(serial,'velocity_l2_error'); dp=metric(serial,'pressure_drop')
            if n==4: coarse=err; coarse_dp=dp
            else:
                assert err<coarse/2.5
                assert abs(dp-1)<abs(coarse_dp-1)*.6
        if n==4:
            partition=a.work/'partition2'
            if mode=='stokes': run([a.executable,'-case',case,'-prepare',partition,'-parts',2])
            out2=a.work/f'{mode}2.vtu'
            parallel=run([a.mpiexec,'-n',2,a.executable,'-case',case,'-partition',partition,'-output',out2])
            x,y=values(out,1),values(out2,2)
            assert x.keys()==y.keys()
            assert max(abs(v-w) for node in x for v,w in zip(x[node],y[node]))<2e-10
            if mode=='stokes':
                # Explicit and regional descriptions of the same uniform
                # material must impose exactly the same inlet and reference.
                for i,material in enumerate((dict(viscosity=2),dict(regions=[dict(tag=10,density=1,viscosity=2)]))):
                    uniform=a.work/f'uniform{i}.json'
                    uniform.write_text(json.dumps(dict(mesh=str(mesh.resolve()),output=str(out.resolve()),
                                                      fluid=dict(mode='stokes',**material))))
                    text=run([a.executable,'-case',uniform])
                    observed=[metric(text,k) for k in ('inlet_flow','pressure_drop','velocity_l2_error')]
                    if i==0: reference=observed
                    else: assert max(abs(u-v) for u,v in zip(reference,observed))<1e-12
            if mode=='transient':
                assert serial.count('fluid_step=')==10
                # BE stabilization contains dt: compare its own equilibrium, not the
                # steady discretization with a different tau.
                case.write_text(case.read_text().replace('steps: 10','steps: 20'))
                out20=a.work/'transient20.vtu'
                run([a.executable,'-case',case,'-output',out20])
                settled=values(out20,1)
                assert max(abs(v-w) for node in x for v,w in zip(x[node],settled[node]))<2e-6
            if mode=='steady':
                run([a.executable,'-case',case,'-snes_max_it',0],False)
                # PETSc independently differences the assembled constrained Jacobian.
                run([a.executable,'-case',case,'-snes_test_jacobian'])
        print(mode,n,serial.strip().splitlines()[-2])
verify_coupling()
print('fluid verification passed')
