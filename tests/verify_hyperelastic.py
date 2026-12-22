"""Finite-strain independent solid and same monolithic FSI route."""
import argparse, json, math, re, subprocess, sys
from pathlib import Path
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cases/poisson'))
from generate_mesh import write_mesh
p=argparse.ArgumentParser(); p.add_argument('--executable',type=Path,required=True); p.add_argument('--mpiexec',required=True)
p.add_argument('--root',type=Path,required=True); p.add_argument('--work',type=Path,required=True)
a=p.parse_args(); a.work.mkdir(parents=True,exist_ok=True)
def run(args):
    r=subprocess.run([str(x) for x in args],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=150)
    if r.returncode: raise RuntimeError(r.stdout)
    return r.stdout
def histories(text): return [{k:float(v) for k,v in re.findall(r'(\w+)=([^\s]+)',l)} for l in text.splitlines() if l.startswith('fsi_step=')]
def field(path,name):
    x=ET.parse(path).find(f'.//PointData/DataArray[@Name="{name}"]'); return list(map(float,x.text.split()))
solid=a.root/'cases/solid/hyperelastic.yaml'; out=a.work/'solid.vtu'
text=run([a.executable,'-case',solid,'-output',out])
assert abs(float(re.search(r'reaction_x=([^\s]+)',text)[1])+20)<1e-8
# Homogeneous uniaxial Piola traction, free transverse faces.
mu=100/2.6; lam=100*.3/(1.3*.4); axial=1.2; lateral=.95
for _ in range(12):
    c=lam*math.log(axial*lateral*lateral)-mu
    r0=mu*axial+c/axial-20; r1=mu*lateral+c/lateral
    A=mu+(lam-c)/(axial*axial); B=2*lam/(axial*lateral)
    C=lam/(axial*lateral); D=mu+(2*lam-c)/(lateral*lateral); det=A*D-B*C
    axial-=(D*r0-B*r1)/det; lateral-=(-C*r0+A*r1)/det
xyz=list(map(float,ET.parse(out).find('.//Points/DataArray').text.split()))
d=field(out,'displacement')
assert max(abs(v-xyz[i]*((axial if i%3==0 else lateral)-1)) for i,v in enumerate(d))<1e-9
unload=a.work/'unload.yaml'
unload.write_text(solid.read_text().replace('../poisson/cube.msh',str((a.root/'cases/poisson/cube.msh').resolve())).replace('mode: static','mode: unload'))
unloaded=run([a.executable,'-case',unload,'-output',a.work/'unload.vtu'])
energies=list(map(float,re.findall(r'\btotal_energy=([^\s]+)',unloaded)))
assert len(energies)==21 and all(b<a for a,b in zip(energies,energies[1:]))
case=a.root/'cases/fsi/hyperelastic.yaml' ; out=a.work/'fsi.vtu'
hs=histories(run([a.executable,'-case',case,'-output',out]))
partition=a.work/'partition2'; run([a.executable,'-case',case,'-prepare',partition,'-parts',2])
hp=histories(run([a.mpiexec,'-n',2,a.executable,'-case',case,'-partition',partition,'-output',a.work/'fsi2.vtu']))
for s,p in zip(hs,hp):
    assert abs(s['body_balance'])<2e-8
    assert abs(s['position']-p['position'])<2e-9
assert .015<max(s['position'] for s in hs)<.1
base=case.read_text().replace('mesh: cube.msh',f'mesh: {(case.parent/"cube.msh").resolve()}')
linear=a.work/'linear.yaml'; linear.write_text(base.replace('material: neo_hookean','material: linear'))
hl=histories(run([a.executable,'-case',linear,'-output',a.work/'linear.vtu']))
assert abs(hs[-1]['position']-hl[-1]['position'])>.001
fine=a.work/'dt.yaml'; fine.write_text(base.replace('dt: 0.02','dt: 0.01').replace('steps: 10','steps: 20'))
ht=histories(run([a.executable,'-case',fine,'-output',a.work/'dt.vtu']))
# BE numerical damping changes transient peaks; require bounded response, report difference.
assert abs(ht[-1]['position']-hs[-1]['position'])<.4*max(s['position'] for s in hs)
mesh=a.work/'cube4.msh'; write_mesh(mesh,4)
hm=histories(run([a.executable,'-case',case,'-mesh',mesh,'-output',a.work/'mesh.vtu']))
assert abs(hm[-1]['position']-hs[-1]['position'])<.03*max(s['position'] for s in hs)
checked=run([a.executable,'-case',case,'-output',a.work/'jacobian.vtu','-snes_test_jacobian'])
ratios=list(map(float,re.findall(r'\|\|J - Jfd\|\|_F/\|\|J\|\|_F = ([\deE+.-]+)',checked)))
assert ratios and max(ratios)<2e-6

# Exercise the native YAML reader, not only calls to the constitutive kernel.
def reject(case, message, *extra):
    result = subprocess.run([a.executable, '-case', case, '-output', a.work/'invalid.vtu', *extra],
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
    assert result.returncode and message in result.stdout, result.stdout

def check_passive_solid():
    sample = a.root/'cases/solid/hgo.yaml'
    path = a.work/'hgo.vtu'
    report = run([a.executable, '-case', sample, '-output', path])
    assert 'displacement_max_error=' not in report
    assert abs(float(re.search(r'reaction_x=(\S+)', report)[1])+120) < 1e-8
    # The built-in cube has one volume tag. A region with identical
    # coefficients must reproduce the global response at every node.
    params = dict(volume='st91', fiber=[.8,.6,0], sheet=[.8,-.6,0], a4=60, b4=3, a6=60, b6=3, kappa=.15)
    region = dict(tag=10, young=1200, poisson=.25, density=1000, material='hgo', material_parameters=params)
    config = dict(mesh=str((a.root/'cases/poisson/cube.msh').resolve()), output=str(a.work/'regional.vtu'),
                  solid=dict(mode='unload', traction=120, regions=[region], dt=.01, steps=3))
    case = a.work/'regional.json'
    checkpoint = a.work/'regional-cp'
    case.write_text(json.dumps(config))
    run([a.executable, '-case', case, '-checkpoint', checkpoint, '-stop_after', 1])
    run([a.executable, '-case', case, '-restart', checkpoint, '-output', a.work/'resumed.vtu'])
    run([a.executable, '-case', case])
    def compare(left, right):
        x,y = field(left,'displacement'),field(right,'displacement')
        assert len(x)==len(y) and max(abs(i-j) for i,j in zip(x,y)) < 1.e-11
    compare(a.work/'regional.vtu',a.work/'resumed.vtu')
    params['a4'] = 61
    case.write_text(json.dumps(config))
    reject(case, 'physics mismatch', '-restart', checkpoint)
    params['a4'] = 60
    config['solid']['mode'] = 'static'
    case.write_text(json.dumps(config))
    run([a.executable, '-case', case])
    compare(path, a.work/'regional.vtu')
    params['sheet'] = [0,0,0]
    case.write_text(json.dumps(config))
    reject(case, 'unit directions')
    region.update(material='mooney_rivlin', material_parameters=dict(c1=180))
    case.write_text(json.dumps(config))
    reject(case, 'material_parameters.c2')

def check_passive_fsi():
    # Compare a two-rank frozen action with the assembled one-rank wall.
    # An isotropic run distinguishes a silently dropped fiber term.
    case = a.work/'wall.yaml'
    wall = base.replace('steps: 10','steps: 2')
    case.write_text(wall.replace('material: neo_hookean','material: nhk_st91'))
    isotropic = histories(run([a.executable,'-case',case,'-output',a.work/'matrix.vtu']))
    params = dict(fiber=[.8,.6,0], sheet=[.8,-.6,0], a4=60, b4=3, a6=60, b6=3, kappa=.05)
    case.write_text(wall.replace('material: neo_hookean',
                               'material: hgo_ma\n  material_parameters: '+json.dumps(params)))
    assembled = histories(run([a.executable,'-case',case,'-output',a.work/'wall.vtu']))
    log = run([a.mpiexec,'-n',2,a.executable,'-case',case,'-partition',partition,
               '-output',a.work/'wall2.vtu','-ksp_type','fgmres','-ksp_rtol','1e-10','-ksp_atol','1e-14',
               '-pc_recipe','physics','-pc_plan_schur_approx','nodal','-fsi_matrix_free',
               '-fsi_partial_assembly','-fsi_matrix_free_simd','-solver_report'])
    action = histories(log)
    assert re.search(r'\bmatrix_free_actions=[1-9]\d*',log)
    assert len(isotropic)==len(assembled)==len(action)==2
    assert abs(isotropic[-1]['position']-assembled[-1]['position']) > 1e-8
    for r,s in zip(assembled,action):
        assert abs(r['position']-s['position']) < 2e-9 and abs(s['body_balance']) < 2e-8
    print('HGO-ma FSI final displacement assembled/action', assembled[-1]['position'], action[-1]['position'])

check_passive_solid()
check_passive_fsi()
print('uniaxial stretches',axial,lateral)
print('FSI final displacements baseline/dt-half/mesh-fine/linear',hs[-1]['position'],ht[-1]['position'],hm[-1]['position'],hl[-1]['position'])
print('hyperelastic verification passed')
