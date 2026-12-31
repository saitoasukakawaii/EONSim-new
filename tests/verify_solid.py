"""Analytic traction patch, reaction, unloaded BE energy and MPI consistency."""
import argparse
import csv
import json
import math
import re
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET
from verify_poisson import read_piece

p=argparse.ArgumentParser()
p.add_argument('--executable',type=Path,required=True); p.add_argument('--mpiexec',required=True)
p.add_argument('--case',type=Path,required=True); p.add_argument('--work',type=Path,required=True)
a=p.parse_args(); a.work.mkdir(parents=True,exist_ok=True)
def run(args):
    r=subprocess.run([str(x) for x in args],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=80)
    if r.returncode: raise RuntimeError(r.stdout)
    return r.stdout
def metric(text,name): return float(re.search(r'\b'+name+r'=([^\s]+)',text)[1])
def values(path,ranks):
    owned={}; ghosts=[]
    for rank in range(ranks):
        tree=ET.parse(path if ranks==1 else path.with_name(f'{path.stem}_rank{rank}.vtu'))
        f={x.attrib['Name']:list(map(float,x.text.split())) for x in tree.findall('.//PointData/DataArray')}
        for i,node in enumerate(f['mesh_node_id']):
            v=f['displacement'][3*i:3*i+3]+f['velocity'][3*i:3*i+3]
            if int(f['owner'][i])==rank:
                assert node not in owned; owned[node]=v
            else: ghosts.append((node,v))
    for node,v in ghosts: assert max(abs(x-y) for x,y in zip(v,owned[node]))<1e-10
    return owned
partition=a.work/'partition2'
run([a.executable,'-case',a.case/'static.yaml','-prepare',partition,'-parts',2])
for mode in ('static','unload'):
    out=a.work/f'{mode}.vtu'; out2=a.work/f'{mode}2.vtu'; case=a.case/f'{mode}.yaml'
    serial=run([a.executable,'-case',case,'-output',out])
    parallel=run([a.mpiexec,'-n',2,a.executable,'-case',case,'-partition',partition,'-output',out2])
    x,y=values(out,1),values(out2,2)
    assert x.keys()==y.keys()
    assert max(abs(v-w) for node in x for v,w in zip(x[node],y[node]))<2e-10
    if mode=='static':
        assert metric(serial,'displacement_max_error')<1e-11
        assert abs(metric(serial,'reaction_x')+1)<1e-10
        assert abs(metric(serial,'strain_energy')-.005)<1e-11
        blocked=a.work/'static-bsr.vtu'
        text=run([a.mpiexec,'-n',2,a.executable,'-case',case,'-partition',partition,'-output',blocked,
                  '-eon_matrix_format','bsr','-eon_matrix_report','-solver_report',
                  '-ksp_type','fgmres','-ksp_rtol','1e-11','-ksp_atol','1e-14','-nonlinear_true_residual'])
        assert 'eon_matrix format=bsr block_size=3 ' in text and metric(text,'linear_iterations')>0
        assert metric(text,'displacement_max_error')<1e-11
        assert abs(metric(text,'reaction_x')+1)<1e-10
        assert abs(metric(text,'strain_energy')-.005)<1e-11
        z=values(blocked,2)
        assert y.keys()==z.keys()
        assert max(abs(v-w) for node in y for v,w in zip(y[node],z[node]))<2e-10
    else:
        energies=list(map(float,re.findall(r'\btotal_energy=([^\s]+)',serial)))
        assert len(energies)==21
        assert all(b<a for a,b in zip(energies,energies[1:]))
        assert energies[-1]<energies[0]*.8
        assert abs(metric(serial,'tip_displacement')-.01)>.001
    print(mode,serial.strip().splitlines()[-2])

def same_solution(x, y):
    assert x.keys() == y.keys()
    assert max(abs(v-w) for node in x for v,w in zip(x[node],y[node])) < 2e-10

mesh = (a.case.parent/'poisson/cube.msh').resolve()
def write_case(name, mode='static', **options):
    path = a.work/(name+'.json')
    path.write_text(json.dumps(dict(mesh=str(mesh), output=str((a.work/(name+'.vtu')).resolve()),
                                    solid=dict(mode=mode, **options))))
    return path

def rejected(case, message, *args):
    r = subprocess.run([a.executable, '-case', case, *args], text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=60)
    assert r.returncode and message in r.stdout, r.stdout
    return r.stdout

def continuation():
    # Force actual SNES rejection both at zero and after accepting some increments.
    base = a.case/'hyperelastic.yaml'
    ref = a.work/'reference.vtu'
    run([a.executable, '-case', base, '-output', ref])
    limit = ['-snes_max_it', '3']
    rejected(base, 'DIVERGED_MAX_IT', *limit, '-output', a.work/'one-shot.vtu')
    material = dict(material='neo_hookean', traction=20)
    control = {}
    case = write_case('path', **material, load_control=control)
    log = run([a.executable, '-case', case, *limit])
    accepted = 0.
    cutbacks = []
    for line in log.splitlines():
        if line.startswith('solid_load_retry='):
            assert metric(line, 'accepted_factor') == accepted
            assert 0 < metric(line, 'next_increment') < metric(line, 'attempted_factor')-accepted
            cutbacks.append(accepted)
        elif line.startswith('solid_load_step='):
            target = metric(line, 'load_factor')
            assert accepted < target <= 1 and metric(line, 'iterations') <= 3
            accepted = target
    assert 0 in cutbacks and max(cutbacks)>0 and accepted == 1
    assert log.count('solid_step=') == 1 and abs(metric(log,'reaction_x')+20) < 1e-8
    same_solution(values(ref,1), values(case.with_suffix('.vtu'),1))
    # No physical state or checkpoint may be published at a partial equilibrium.
    for params, message in ((dict(max_retries=0), 'Solid load retries exhausted'),
                            (dict(minimum_increment=.5), 'Solid load retries exhausted'),
                            (dict(initial_increment=.125,max_increments=1), 'exhausted max_increments'),
                            (dict(initial_increment=.25,maximum_increment=.1), 'minimum_increment <='),
                            (dict(reduction=1), 'Invalid solid.load_control')):
        case = write_case('exhausted', mode='unload', **material, load_control=params)
        checkpoint = a.work/'partial-checkpoint'
        error = rejected(case, message, *limit, '-checkpoint', checkpoint)
        assert 'solid_step=' not in error and not checkpoint.exists() and not case.with_suffix('.vtu').exists()
        if 'max_increments' in params:
            assert 'solid_load_step=1 ' in error

def arc_length():
    # Homogeneous StVK compression, F=diag(stretch,1,1). The five equally
    # populated x planes in cube.msh give mean(x^2)=3/8 over physical nodes.
    rms_x = math.sqrt(3/8)
    def check_path(log):
        steps = [line for line in log.splitlines() if line.startswith('solid_arc_step=')]
        assert len(steps) == 10, log
        previous_tip = previous_factor = 0.
        path = []
        for index, line in enumerate(steps, 1):
            assert metric(line, 'solid_arc_step') == index, line
            tip = metric(line, 'tip_displacement')
            factor = metric(line, 'load_factor')
            radius = metric(line, 'radius')
            stretch = 1+tip
            force = 50*(stretch-stretch**3)
            assert -1 < tip < previous_tip, line
            assert abs(40*factor-force) < 1e-8, line
            assert abs(metric(line, 'reaction_x')-force) < 1e-8, line
            assert abs(metric(line, 'strain_energy')-12.5*(stretch**2-1)**2) < 1e-9, line
            assert abs(metric(line, 'displacement_rms')+tip*rms_x) < 1e-9, line
            assert abs(radius-min(.075, .05*1.2**(index-1))) < 1e-12, line
            # Reconstruct the sphere directly, independent of the reported error.
            chord = math.hypot(rms_x*(tip-previous_tip), factor-previous_factor)
            assert abs(chord-radius) < 1e-9 and abs(metric(line, 'arc_error')) < 1e-9, line
            assert 0 <= metric(line, 'residual') < 1e-8, line
            path.append((tip, factor))
            previous_tip, previous_factor = tip, factor
        # Both branches are represented, with at least two decreasing loads.
        peak = max(range(len(path)), key=lambda i: path[i][1])
        assert 0 < peak < len(path)-2, path
        assert 1+path[peak][0] > 1/math.sqrt(3) > 1+path[peak+1][0], path
        assert 0 <= 2.5/(3*math.sqrt(3))-path[peak][1] < .002, path
        for i in range(1, len(path)):
            assert (path[i][1]-path[i-1][1])*(1 if i <= peak else -1) > 0, path
        summary, = [line for line in log.splitlines() if line.startswith('tip_displacement=')]
        assert abs(metric(summary, 'tip_displacement')-tip) < 1e-10
        assert abs(metric(summary, 'reaction_x')-force) < 1e-8
        return path

    case = a.case/'arc_length.yaml'
    output = a.work/'arc.vtu'
    path = check_path(run([a.executable, '-case', case, '-output', output]))
    # At the limit point the homogeneous branch can compete with localized
    # solutions. Check every node, including the interior x planes.
    arrays = read_piece(output)['arrays']
    xyz = arrays['Points','']['values']
    d = arrays['PointData','displacement']['values']
    assert max(abs(v-(path[-1][0]*xyz[i] if i%3 == 0 else 0.)) for i,v in enumerate(d)) < 1e-9
    volume_ratio = arrays['CellData','min_jacobian']['values']
    stress = arrays['CellData','cauchy_stress']['values']
    assert min(volume_ratio)>0 and max(abs(v-(1+path[-1][0])) for v in volume_ratio)<1.e-9
    assert max(abs(v+(40*path[-1][1] if i%9==0 else 0.)) for i,v in enumerate(stress))<1.e-8
    mf = a.work/'arc-mf.yaml'
    mf.write_text(case.read_text().replace('../poisson/cube.msh', str(mesh))
                  .replace('matrix_free: false', 'matrix_free: true'))
    parallel = a.work/'arc-mf.vtu'
    log = run([a.mpiexec, '-n', 2, a.executable, '-case', mf, '-partition', partition,
               '-output', parallel, '-solver_report'])
    assert re.search(r'\bmatrix_free_actions=[1-9]\d*', log), log
    other = check_path(log)
    assert max(math.dist(x,y) for x,y in zip(path,other)) < 1e-9
    same_solution(values(output,1), values(parallel,2))
    print('StVK arc peak and final factor', max(f for _,f in path), path[-1][1])



def arc_curve(output):
    with output.with_name(output.stem+'_arc.csv').open(newline='') as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def arc_recovery():
    # A cap of three Newton corrections triggers real cutbacks from nonzero
    # equilibria. Only accepted states belong to the published curve.
    base = a.case/'arc_length.yaml'
    output = a.work/'arc-cut.vtu'
    log = run([a.executable,'-case',base,'-snes_max_it',3,'-output',output])
    rows = arc_curve(output)
    assert len(rows)==10 and sum(row['retries'] for row in rows)==log.count('solid_arc_retry=')>0
    last_tip = last_factor = 0.
    for i, row in enumerate(rows,1):
        assert row['step']==i and row['iterations']<=3
        tip, factor = row['tip_displacement'],row['load_factor']
        chord = math.hypot(math.sqrt(3/8)*(tip-last_tip),factor-last_factor)
        assert abs(chord-row['radius'])<1.e-9
        assert abs(40*factor-50*((1+tip)-(1+tip)**3))<1.e-8
        last_tip,last_factor = tip,factor
    uniaxial = dict(material='stvk',young=100,poisson=0,traction=-40)
    opts = dict(steps=10,maximum_radius=.075,max_retries=0)
    failed = write_case('arc-failure', **uniaxial, arc_length=opts)
    rejected(failed,'Solid arc retries exhausted','-snes_max_it','3')
    assert not failed.with_suffix('.vtu').exists() and not (a.work/'arc-failure_arc.csv').exists()
    rejected(write_case('arc-zero',traction=0,arc_length={}), 'effective load')
    # Scaling stresses must preserve the path. The starting tangent needs a
    # relative reference residual even if the reference displacement is zero.
    uniaxial.update(young=1.e8,traction=-4.e7)
    scaled = write_case('arc-scaled', **uniaxial, arc_length=opts)
    run([a.executable,'-case',scaled,'-snes_max_it',15])
    same_solution(values(a.work/'arc.vtu',1),values(scaled.with_suffix('.vtu'),1))
    # With a loose force tolerance the dimensionless arc field still needs
    # a well-resolved radius. It must continue Newton at the original radius.
    short = write_case('arc-loose', material='stvk',poisson=0,traction=-40,
                       arc_length=dict(steps=1,max_retries=0))
    params = json.loads(short.read_text())
    params.update(solver=dict(absolute_tolerance=1.e-4))
    short.write_text(json.dumps(params))
    assert metric(run([a.executable,'-case',short]),'arc_error') < 1.e-9


def force_units():
    # A linear predictor can have machine-level imbalance from the outset.
    # Scaling E and the traction together must not shrink the path.
    for law in ('linear', 'neo_hookean'):
        baseline = None
        for young, mf in ((100.,False), (2.1e11,False), (2.1e11,True)):
            case = write_case(f'units-{law}-{young:g}-{mf}', material=law, young=young,
                              poisson=.3, traction=-.01*young, matrix_free=mf,
                              arc_length=dict(radius=.05, growth=1, steps=6, max_retries=0))
            log = run([a.executable,'-case',case])
            rows = arc_curve(case)
            assert len(rows)==6 and 'solid_arc_retry=' not in log, log
            for row in rows:
                assert abs(row['reaction_x']/young-.01*row['load_factor']) < 1.e-11
                assert row['arc_error'] < 1.e-9
                if law=='linear':
                    assert abs(row['tip_displacement']+.01*row['load_factor']) < 1.e-12
            path = [(row['load_factor'],row['tip_displacement']) for row in rows]
            if baseline is None:
                baseline = path
            assert max(math.dist(x,y) for x,y in zip(path,baseline)) < 1.e-9
    case = write_case('tiny-load', material='neo_hookean', young=2.e11, poisson=.3, traction=1)
    text = run([a.executable,'-case',case])
    assert abs(metric(text,'tip_displacement')/5.e-12-1) < 1.e-8
    assert abs(metric(text,'reaction_x')+1.) < 1.e-8


def arc_fibers():
    # Compare the two-fiber HGO equilibrium to a direct static solve at the
    # actual endpoint load. Arc length does not prescribe a terminal factor.
    source = (a.case/'hgo.yaml').read_text().replace('../poisson/cube.msh',str(mesh))
    case = a.work/'fiber-path.yaml'
    case.write_text(source+'  arc_length: {steps: 6, radius: 0.1, load_scale: 0.5}\n')
    out = a.work/'fiber-path.vtu'
    run([a.executable,'-case',case,'-output',out])
    rows = arc_curve(out)
    assert len(rows)==6 and rows[-1]['load_factor']>1
    load = 120*rows[-1]['load_factor']
    assert abs(rows[-1]['reaction_x']+load)<1.e-8
    direct = a.work/'fiber-direct.yaml'
    direct.write_text(source.replace('traction: 120',f'traction: {load}'))
    reference = a.work/'fiber-direct.vtu'
    run([a.executable,'-case',direct,'-output',reference])
    same_solution(values(out,1),values(reference,1))


def arc_lifting():
    # The prescribed x displacement and the z traction both change the
    # current area under the y pressure. Check K*lift and the direct load
    # derivative in the same augmented system, including ghost nodes.
    boundaries = [dict(type='displacement',tag=2*i+1,components=[i],value=[0,0,0]) for i in range(3)]
    boundaries += [dict(type='displacement',tag=2,components=[0],value=[.1,0,0]),
                   dict(type='follower_pressure',tag=4,value=10),dict(type='traction',tag=6,value=[0,0,3])]
    settings = dict(poisson=0,boundaries=boundaries,
                    arc_length=dict(radius=.04,maximum_radius=.04,load_scale=.2,steps=4))
    case = write_case('arc-lift',**settings)
    serial = run([a.executable,'-case',case,'-snes_test_jacobian'])
    ratios = list(map(float,re.findall(r'\|\|J - Jfd\|\|_F/\|\|J\|\|_F = ([\deE+.-]+)',serial)))
    assert ratios and max(ratios)<2.e-6
    mf = write_case('arc-lift-mf',matrix_free=True,**settings)
    parallel = run([a.mpiexec,'-n',2,a.executable,'-case',mf,'-partition',partition,
                    '-nonlinear_matrix_free_pc_interval',2])
    same_solution(values(case.with_suffix('.vtu'),1),values(mf.with_suffix('.vtu'),2))
    for path, text in ((case,serial),(mf,parallel)):
        rows = arc_curve(path)
        assert len(rows)==4 and 'tip_displacement' not in rows[0]
        previous = [0.]*4
        for row in rows:
            f = row['load_factor']
            ex,ez = .1*f,.03*f
            ey = -.1*f*(1+ex)*(1+ez)
            xi = [math.sqrt(3/8)*e for e in (ex,ey,ez)] + [.2*f]
            assert abs(math.dist(previous,xi)-.04)<1.e-10
            assert abs(row['strain_energy']-50*(ex*ex+ey*ey+ez*ez))<1.e-9
            previous = xi
        assert abs(metric(text,'support_reaction_y')+100*ey)<1.e-9
        assert abs(metric(text,'support_reaction_z')+100*ez)<1.e-9
    print('augmented follower tangent max relative discrepancy',max(ratios))


def load_types():
    # Orthogonal displacement, reference pressure and traction produce an
    # exactly affine solution at nu=0. Stored energy scales as factor squared.
    boundaries = [dict(type='displacement', tag=2*i+1, components=[i], value=[0,0,0]) for i in range(3)]
    boundaries += [dict(type='displacement', tag=2, components=[0], value=[.02,0,0]),
                   dict(type='pressure', tag=4, value=3), dict(type='traction', tag=6, value=[0,0,1])]
    case = write_case('mixed', poisson=0, boundaries=boundaries,
                      load_control=dict(initial_increment=.5, growth=1))
    log = run([a.executable, '-case', case])
    energies = [metric(l,'load_energy') for l in log.splitlines() if l.startswith('solid_load_step=')]
    assert math.dist(energies, [.07/4,.07]) < 1e-11
    # The x face translates without changing its area. A pressure p > E
    # would invert the volume even though the current face stays regular.
    boundaries[3] = dict(type='follower_pressure', tag=2, value=200)
    boundaries[4]['value'] = 0
    boundaries[5]['value'] = [0,0,0]
    case = write_case('inverted', poisson=0, boundaries=boundaries, load_control=dict(max_retries=0))
    rejected(case, 'Solid load retries exhausted')
    boundaries[3]['components'] = [0]
    rejected(write_case('component', boundaries=boundaries), 'solid.boundaries.follower_pressure.components')

def hydrostatic():
    case = a.case/'follower_pressure.yaml'
    output = a.work/'pressure.vtu'
    serial = run([a.executable, '-case', case, '-solver_report', '-pc_type', 'jacobi', '-output', output])
    assert re.search(r'\bmatrix_free_actions=[1-9]', serial)
    # The assembled path includes a nonsymmetric geometric tangent for each open face.
    assembled = a.work/'assembled.yaml'
    assembled.write_text(case.read_text().replace('../poisson/cube.msh',str(mesh))
                          .replace('matrix_free: true','matrix_free: false'))
    ref = a.work/'assembled.vtu'
    log = run([a.executable, '-case', assembled, '-output', ref, '-snes_test_jacobian'])
    ratios = list(map(float,re.findall(r'\|\|J - Jfd\|\|_F/\|\|J\|\|_F = ([\deE+.-]+)', log)))
    assert ratios and max(ratios)<2e-6
    same_solution(values(ref,1),values(output,1))
    parallel = run([a.mpiexec, '-n', 2, a.executable, '-case', case, '-partition', partition,
                    '-output', a.work/'parallel.vtu', '-vtu_format', 'binary', '-solver_report',
                    '-nonlinear_matrix_free_pc_interval', '2'])
    assert re.search(r'\bmatrix_free_actions=[1-9]', parallel)
    p = 10.
    bulk = 100/(3*(1-2*.3))
    jac = bulk/(bulk+p)
    stretch = jac**(1/3)
    energy = bulk*(jac-1-math.log(jac))
    for text in (serial, log, parallel):
        assert text.count('solid_step=') == 1
        assert abs(metric(text,'strain_energy')-energy) < 1e-10
        for axis in 'xyz':
            assert abs(metric(text,'support_reaction_'+axis)-p*stretch**2) < 1e-9
    def diagonal(v):
        return [v,0,0,0,v,0,0,0,v]
    expected = dict(cauchy_stress=diagonal(-p), strain=diagonal(.5*(stretch**2-1)), von_mises=[0],
                    jacobian=[jac], min_jacobian=[jac], strain_energy_density=[energy])
    index = ET.parse(a.work/'parallel.pvtu')
    meta = {f.get('Name'):int(f.get('NumberOfComponents','1')) for f in index.findall('.//PCellData/PDataArray')}
    assert all(meta[name] == len(vals) for name,vals in expected.items())
    assert len(index.findall('.//Piece')) == 2
    boundary = ET.parse(a.work/'parallel_boundary.pvtu')
    assert not set(expected).intersection(f.get('Name') for f in boundary.findall('.//PCellData/PDataArray'))
    def check(piece):
        cells = piece['number_of_cells']
        arrays = piece['arrays']
        for name, vals in expected.items():
            field = arrays['CellData', name]
            assert field['components'] == len(vals)
            assert max(abs(x-y) for x,y in zip(field['values'],vals*cells)) < 1e-9, name
        xyz = arrays['Points','']['values']
        u = arrays['PointData','displacement']['values']
        assert max(abs(d-(stretch-1)*x) for x,d in zip(xyz,u)) < 1e-10
        return set(arrays['CellData','mesh_element_id']['values'])
    ids = check(read_piece(output))
    seen = set()
    for link in index.findall('.//Piece'):
        piece = read_piece(a.work/link.get('Source'))
        assert piece['binary']
        owned = check(piece)
        assert not seen.intersection(owned)
        seen.update(owned)
    assert ids == seen
    rejected(case, 'solid.cell_fields requires', '-vtu_format', 'hdf5', '-output', a.work/'unsupported.vtu')
    # After preload remove all three pressures. The cube must rebound.
    unload = a.work/'pressure-release.yaml'
    unload.write_text(assembled.read_text().replace('mode: static', 'mode: unload\n  steps: 2')
                      .replace('matrix_free: false', 'matrix_free: true'))
    released = run([a.executable, '-case', unload, '-output', a.work/'released.vtu'])
    steps = [line for line in released.splitlines() if line.startswith('solid_step=')]
    assert len(steps) == 3 and abs(metric(steps[0],'strain_energy')-energy) < 1e-10
    assert metric(steps[-1],'kinetic_energy')>0 and metric(steps[-1],'total_energy')<energy
    print('hydrostatic pressure, support, max Jacobian discrepancy', p, p*stretch**2, max(ratios))

continuation()
arc_length()
arc_recovery()
force_units()
arc_fibers()
arc_lifting()
load_types()
hydrostatic()
print('solid verification passed')
