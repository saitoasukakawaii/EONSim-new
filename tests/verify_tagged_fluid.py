"""Rotated/scaled channel: analytic affine flow, arbitrary tags, loads, MPI and restart."""
import argparse
from collections import Counter
from itertools import combinations
import copy
import json
import math
import re
import subprocess
import sys
from pathlib import Path
import xml.etree.ElementTree as ET
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'cases/fluid'))
from generate_rotated_channel import rotated_mesh, ORIGIN, EX, EY, LENGTHS, TAGS
from generate_mesh import write_mesh
p = argparse.ArgumentParser()
p.add_argument('--executable', type=Path, required=True)
p.add_argument('--mpiexec', required=True)
p.add_argument('--work', type=Path, required=True)
a = p.parse_args(); a.work.mkdir(parents=True, exist_ok=True)
mesh = a.work / 'rotated.msh'
# Preserve IDs above the exact double integer range through gauge parsing/checkpoint signatures.
first_node = 2**53 + 1
rotated_mesh(mesh, id_offset=first_node)
speed, pressure = .2, 2.
gradient = [[speed / LENGTHS[1] * EX[i] * EY[j] for j in range(3)] for i in range(3)]
velocity = dict(type='velocity', value=[0., 0., 0.], origin=ORIGIN, gradient=gradient)
base = dict(mesh=str(mesh.resolve()), output=str((a.work/'solution.vtu').resolve()),
            fluid=dict(mode='stokes', boundaries=[dict(copy.deepcopy(velocity), tag=t) for t in TAGS]),
            solver=dict(relative_tolerance=1e-10, absolute_tolerance=1e-12, maximum_iterations=30))
base['fluid']['boundaries'][1] = dict(tag=TAGS[1], type='traction',
    value=[speed/LENGTHS[1]*EY[i]-pressure*EX[i] for i in range(3)])

def run(args, error=None):
    r = subprocess.run([str(x) for x in args], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=50)
    if error is None:
        status = 'status=validated' if '-inspect' in args else 'status=success'
        if r.returncode or status not in r.stdout: raise RuntimeError(r.stdout)
        if '-fluid_domain_report' not in args:
            assert 'fluid_domain_min_node=' not in r.stdout and 'fluid_domain_step=' not in r.stdout
    elif r.returncode == 0 or error not in r.stdout:
        raise RuntimeError(f'Expected {error}:\n{r.stdout}')
    return r.stdout

def case_file(name, config):
    path = a.work/f'{name}.yaml'; path.write_text(json.dumps(config, indent=2).replace('Infinity', '.inf')); return path

def values(path, ranks, reactions=False):
    owned = {}; ghosts = []
    for rank in range(ranks):
        target = path if ranks == 1 else path.with_name(f'{path.stem}_rank{rank}.vtu')
        root = ET.parse(target)
        data = {x.attrib['Name']: x.text.split() for x in root.findall('.//PointData/DataArray')}
        coordinates = list(map(float, root.find('.//Points/DataArray').text.split()))
        for i, node in enumerate(data['mesh_node_id']):
            state = [float(v) for v in data['velocity'][3*i:3*i+3]] + [float(data['pressure'][i])]
            if reactions:
                state.extend(map(float, data['momentum_residual'][3*i:3*i+3]))
            item = (state, coordinates[3*i:3*i+3])
            if int(data['owner'][i]) == rank:
                assert int(node) not in owned; owned[int(node)] = item
            else: ghosts.append((int(node), item))
    for node, (v, _) in ghosts: assert max(abs(x-y) for x,y in zip(v, owned[node][0])) < 2e-10
    return owned

def compare(x, y):
    assert x.keys() == y.keys()
    assert max(abs(v-w) for node in x for v,w in zip(x[node][0], y[node][0])) < 2e-9

def analytic(state, uniform=False):
    error = 0.
    for v, x in state.values():
        eta = sum(EY[d]*(x[d]-ORIGIN[d]) for d in range(3))
        exact = [speed*(1 if uniform else eta/LENGTHS[1])*d for d in EX] + [pressure]
        error = max(error, max(abs(u-w) for u,w in zip(v, exact)))
    assert error < 2e-9, error
    return error

def summary(text):
    rows = re.findall(r'boundary_tag=(\d+) area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)', text)
    return {int(tag): tuple(map(float, values)) for tag, *values in rows}

case = case_file('traction', base)
partition = a.work/'partition2'
# Preprocessing prints its own success marker.
run([a.executable, '-case', case, '-prepare', partition, '-parts', 2])
for variant in ('traction', 'velocity_gauge', 'pressure', 'split_traction', 'split_pressure'):
    config = copy.deepcopy(base)
    if variant == 'velocity_gauge':
        config['fluid']['boundaries'][1] = dict(velocity, tag=TAGS[1])
        config['fluid']['pressure_gauge'] = dict(node=first_node, value=pressure)
    elif variant in ('pressure', 'split_pressure'):
        config['fluid']['boundaries'] = [dict(tag=t, type='velocity', value=[speed*d for d in EX]) for t in TAGS]
        config['fluid']['boundaries'][1] = dict(tag=TAGS[1], type='pressure', value=pressure)
    if variant.startswith('split_'):
        config['fluid']['boundaries'][1]['components'] = [0]
        prescribed = (dict(type='velocity', value=[speed*d for d in EX])
                      if variant == 'split_pressure' else copy.deepcopy(velocity))
        config['fluid']['boundaries'].append(dict(prescribed, tag=TAGS[1], components=[1,2]))
    case = case_file(variant, config)
    outputs = []
    for ranks in (1, 2):
        path = a.work/f'{variant}{ranks}.vtu'
        prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', case]
        if ranks > 1: prefix += ['-partition', partition]
        text = run(prefix + ['-output', path]); state = values(path, ranks)
        uniform = variant in ('pressure', 'split_pressure')
        err = analytic(state, uniform); outputs.append(state)
        assert text.count('boundary_tag=') == len(TAGS), 'Boundary diagnostics must count each physical tag once'
        rows = summary(text); flow = speed*LENGTHS[1]*LENGTHS[2]*(1 if uniform else .5)
        for tag, (area, flux, mean) in rows.items():
            expected_area = (LENGTHS[1]*LENGTHS[2], LENGTHS[0]*LENGTHS[2], LENGTHS[0]*LENGTHS[1])[TAGS.index(tag)//2]
            assert abs(area-expected_area) < 1e-12
            assert abs(flux-(-flow if tag == TAGS[0] else flow if tag == TAGS[1] else 0)) < 2e-10
            assert abs(mean-pressure) < 2e-9
        assert abs(float(re.search(r'net_outward_flow=(\S+)', text)[1])) < 2e-10
        assert float(re.search(r'divergence_l2=(\S+)', text)[1]) < 2e-9
        print(variant, ranks, 'analytic max error', err)
    compare(*outputs)

def check_shear_viscosity():
    # u = gamma y' e_x' in rotated coordinates. The natural face at x'=L
    # needs a tangential stress mu(gamma) gamma as well as the normal load.
    gamma = speed/LENGTHS[1]
    cy = {'model': 'carreau_yasuda', 'mu0': 1.4, 'mu_inf': .6, 'lambda': 10., 'a': 2., 'n': .5}
    casson = dict(model='casson', asymptotic_viscosity=.8, yield_stress=.06, shear_threshold=.05)
    cy_mu = .6 + .8*(1 + (10*gamma)**2)**(-.25)
    casson_mu = (.8 + .06/math.sqrt(gamma))**2
    def shear_data(mu, **material):
        data = copy.deepcopy(base)
        data['fluid'].update(material)
        data['fluid']['boundaries'][1]['value'] = [mu*gamma*EY[i]-pressure*EX[i] for i in range(3)]
        return data

    regional = shear_data(casson_mu, regions=[dict(tag=10, density=1., viscosity=casson)])
    for name, data in (('cy', shear_data(cy_mu, viscosity=cy)), ('casson', regional)):
        case = case_file(name, data)
        for ranks in (1, 2):
            out = a.work/f'{name}{ranks}.vtu'
            command = [a.executable] if ranks == 1 else [a.mpiexec, '-n', 2, a.executable, '-partition', partition]
            run(command + ['-case', case, '-output', out])
            print(name, ranks, 'analytic max error', analytic(values(out, ranks)))

    # Change only the regional yield coefficient. The reference viscosity
    # A², boundary loads, mesh and time integration all stay identical.
    data = copy.deepcopy(regional)
    data['fluid'].update(mode='transient', dt=.03, steps=2)
    for wall in data['fluid']['boundaries']:
        wall['ramp_time'] = .06
    case = case_file('casson_transient', data)
    saved = a.work/'casson_checkpoint'
    full, resumed = a.work/'casson_full.vtu', a.work/'casson_resumed.vtu'
    command = [a.executable, '-case', case]
    run(command + ['-output', full])
    run(command + ['-checkpoint', saved, '-stop_after', 1, '-output', a.work/'casson_partial.vtu'])
    run(command + ['-restart', saved, '-output', resumed])
    compare(values(full, 1), values(resumed, 1))
    data['fluid']['regions'][0]['viscosity']['yield_stress'] += .01
    run([a.executable, '-case', case_file('casson_changed', data), '-restart', saved],
        'Checkpoint mesh/partition/physics mismatch')

check_shear_viscosity()

# A nonuniform traction exercises spatial load evaluation on the new surface path.
config = copy.deepcopy(base)
config['fluid']['boundaries'][1]['gradient'] = [[.03, 0, 0], [0, -.02, 0], [0, 0, .01]]
case = case_file('affine_traction', config)
outputs = []
for ranks in (1, 2):
    path = a.work/f'affine{ranks}.vtu'
    prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', case]
    if ranks > 1: prefix += ['-partition', partition]
    run(prefix + ['-output', path]); outputs.append(values(path, ranks))
compare(*outputs)

def check_tagged_coupling():
    # This affine mesh has equal-volume tetrahedra. Sorted node IDs on
    # each Tet4 follow three orthogonal edges, one along each channel axis.
    rows = mesh.read_text().splitlines()
    cells = [row.split() for row in rows[rows.index('$Elements')+2:rows.index('$EndElements')]]
    tets = [sorted(map(int, c[-4:])) for c in cells if c[1] == '4']
    weights = Counter(n for tet in tets for n in tet)
    interior = weights.keys() - {int(n) for c in cells if c[1] == '2' for n in c[-3:]}
    assert len(interior) == 8
    pin = min(interior)

    def solve(name, method, ranks, steps=2, **gauge):
        data = copy.deepcopy(base)
        fluid = data['fluid']
        fluid.update(mode='transient', coupling=method, dt=.005, steps=steps, **gauge)
        if gauge:
            fluid['boundaries'][1] = dict(velocity, tag=TAGS[1])
        for b in fluid['boundaries']:
            b['ramp_time'] = .015
        out = a.work / f'{name}.vtu'
        cmd = [a.executable] if ranks == 1 else [a.mpiexec, '-n', ranks, a.executable, '-partition', partition]
        log = run(cmd + ['-case', case_file(name, data), '-output', out])
        if method != 'monolithic':
            assert log.count(f'fluid_coupling method={method} ') == steps
        state = values(out, ranks)
        assert state.keys() == weights.keys()
        assert max(abs(state[n][0][i]) for n in interior for i in range(3)) > .01
        pressures = [state[n][0][3] for n in interior]
        assert max(pressures)-min(pressures) > 1.
        return state

    def velocity_error(x, y):
        return max(abs(x[n][0][i]-y[n][0][i]) for n in x for i in range(3))

    # Step two reuses the nonuniform pressure from the preceding predictor.
    for step in (1, 2):
        point = solve(f'ripcs_point{step}', 'ripcs', 2, step, pressure_gauge=dict(node=pin, value=3.25))
        mean = solve(f'ripcs_mean{step}', 'ripcs', 1, step, pressure_normalization='mean')
        average = sum(w*mean[n][0][3] for n, w in weights.items()) / sum(weights.values())
        assert abs(point[pin][0][3]-3.25) < 1e-12 and abs(average) < 1e-12
        dp = {n: point[n][0][3]-mean[n][0][3] for n in point}
        dg = max(math.sqrt(sum(((dp[i]-dp[j])/math.dist(point[i][1], point[j][1]))**2
                               for i, j in zip(tet, tet[1:]))) for tet in tets)
        du = velocity_error(point, mean)
        print('RIPCS gauge step', step, 'velocity max error', du, 'pressure gradient max error', dg)
        assert du < 2e-10 and dg < 2e-9

    # The natural traction fixes absolute pressure, so compare it without a shift.
    reference = solve('open_monolithic', 'monolithic', 1)
    piso = solve('open_piso', 'piso', 2)
    du = velocity_error(piso, reference)
    dp = max(abs(piso[n][0][3]-reference[n][0][3]) for n in piso)
    print('PISO open outlet velocity max error', du, 'pressure max error', dp)
    assert du < 2e-9 and dp < 2e-8

check_tagged_coupling()

# Changing a boundary parameter must invalidate a checkpoint. Test time ramps and accepted-state continuation.
config = copy.deepcopy(base); config['fluid'].update(mode='transient', dt=.03, steps=4)
config['fluid']['boundaries'][1]['components'] = [0]
config['fluid']['boundaries'].append(dict(copy.deepcopy(velocity), tag=TAGS[1], components=[1,2]))
for b in config['fluid']['boundaries']: b['ramp_time'] = .09
config['fluid']['grad_div_viscosity'] = 1.75
case = case_file('transient', config)
for ranks in (1, 2):
    prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', case]
    if ranks > 1: prefix += ['-partition', partition]
    full, resumed, checkpoint = a.work/f'full{ranks}.vtu', a.work/f'resumed{ranks}.vtu', a.work/f'checkpoint{ranks}'
    run(prefix + ['-output', full])
    run(prefix + ['-checkpoint', checkpoint, '-stop_after', 2, '-output', a.work/'partial.vtu'])
    reordered = copy.deepcopy(config); reordered['fluid']['boundaries'].reverse()
    reordered_case = case_file('reordered', reordered)
    restart_prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', reordered_case]
    if ranks > 1: restart_prefix += ['-partition', partition]
    run(restart_prefix + ['-restart', checkpoint, '-output', resumed])
    compare(values(full, ranks), values(resumed, ranks))
    changed = copy.deepcopy(config); changed['fluid']['boundaries'][1]['value'][0] += .1
    bad_case = case_file('changed', changed)
    bad_prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', bad_case]
    if ranks > 1: bad_prefix += ['-partition', partition]
    run(bad_prefix + ['-restart', checkpoint], 'Checkpoint mesh/partition/physics mismatch')
    changed = copy.deepcopy(config)
    changed['fluid']['boundaries'][1]['components'] = [0,1]
    changed['fluid']['boundaries'][-1]['components'] = [2]
    changed_case = case_file('changed_components', changed)
    bad_prefix = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-case', changed_case]
    if ranks > 1: bad_prefix += ['-partition', partition]
    run(bad_prefix + ['-restart', checkpoint], 'Checkpoint mesh/partition/physics mismatch')

bad = []
c = copy.deepcopy(base); c['fluid']['boundaries'].pop(); bad.append((c, 'Missing condition'))
c = copy.deepcopy(base); c['fluid']['boundaries'].append(dict(velocity, tag=999)); bad.append((c, 'Configured boundary tag not found'))
c = copy.deepcopy(base); c['fluid']['boundaries'][2]['value'][0] = 1; bad.append((c, 'Conflicting velocity'))
c = copy.deepcopy(base); c['fluid']['pressure_gauge'] = dict(node=first_node, value=pressure); bad.append((c, 'Pressure gauge conflicts with free normal boundary'))
c = copy.deepcopy(base); c['fluid']['boundaries'][1] = dict(velocity, tag=TAGS[1]); bad.append((c, 'All-velocity boundaries require'))
c = copy.deepcopy(base); c['fluid']['boundaries'][0]['gradient'] = [[0,0,0]]; bad.append((c, 'Boundary gradient requires'))
c = copy.deepcopy(base); c['fluid']['boundaries'][0]['value'] = [0,0,float('inf')]; bad.append((c, 'must be finite'))
c = copy.deepcopy(base); c['fluid']['boundaries'][1] = dict(copy.deepcopy(velocity), tag=TAGS[1]); c['fluid']['pressure_gauge'] = dict(node=first_node+1, value=pressure); bad.append((c, 'Pressure gauge must name'))
c = copy.deepcopy(base); c['fluid']['boundaries'] = [dict(tag=t, type='velocity', value=[0,0,0], gradient=[[1,0,0],[0,0,0],[0,0,0]]) for t in TAGS]; c['fluid']['pressure_gauge'] = dict(node=first_node, value=pressure); bad.append((c, 'Incompatible prescribed net boundary flux'))
c = copy.deepcopy(base); c['fluid'].update(mode='transient'); c['fluid']['boundaries'][0]['ramp_time'] = .1; bad.append((c, 'Conflicting velocity'))
c = copy.deepcopy(base); c['fluid']['boundaries'].append(dict(velocity, tag=TAGS[1], components=[1])); bad.append((c, 'Overlapping components'))
c = copy.deepcopy(base); c['fluid']['boundaries'][1] = dict(tag=TAGS[1], type='pressure', value=pressure, components=[]); bad.append((c, 'components cannot be empty'))
c = copy.deepcopy(base); c['fluid']['boundaries'][1] = dict(tag=TAGS[1], type='pressure', value=pressure, components=[0,0]); bad.append((c, 'Invalid or repeated boundary component'))
for coefficient in (-1.,float('inf')):
    invalid=copy.deepcopy(base)
    invalid['fluid']['grad_div_viscosity']=coefficient
    bad.append((invalid,'fluid.grad_div_viscosity must be finite and nonnegative'))
for i, (config, error) in enumerate(bad):
    case = case_file(f'invalid{i}', config)
    run([a.executable, '-case', case], error)
    # Cross-rank failures must terminate, including a conflict found only by its owner.
    if i < 3: run([a.mpiexec, '-n', 2, a.executable, '-case', case, '-partition', partition], error)
# On the eight-vertex cube, intersections supply the normal component of other faces.
# Unselected placeholders must not change compatibility, while a selected divergent
# field must be rejected even when its component is tangential on the supplying tag.
corner_mesh = a.work/'corner.msh'; write_mesh(corner_mesh, 1)
corner = dict(mesh=str(corner_mesh.resolve()), output=str((a.work/'corner.vtu').resolve()),
    fluid=dict(mode='stokes', pressure_normalization='mean', boundaries=[
        dict(tag=t, type='velocity', components=[c], value=[.2 if c==0 else 0, .1 if c==1 else 0, .3 if c==2 else 0])
        for t,c in ((1,1),(2,1),(3,0),(4,0),(5,2),(6,2))]))
corner_case = case_file('corner', corner); corner_parts = a.work/'corner_parts'
run([a.executable, '-case', corner_case, '-prepare', corner_parts, '-parts', 2])
for transient in (False, True):
    config = copy.deepcopy(corner)
    if transient:
        config['fluid'].update(mode='transient', dt=.02, steps=2)
        for b in config['fluid']['boundaries']: b['ramp_time'] = (.1,.2,.3)[b['components'][0]]
    solutions = []
    for ranks in (1,2):
        pair = []
        for unused in (False,True):
            variant = copy.deepcopy(config)
            if unused: variant['fluid']['boundaries'][0]['value'][0] = 9
            case = case_file(f'corner_{transient}_{unused}', variant)
            out = a.work/f'corner_{transient}_{unused}_{ranks}.vtu'
            prefix = ([a.mpiexec, '-n', ranks] if ranks>1 else []) + [a.executable, '-case', case]
            if ranks>1: prefix += ['-partition', corner_parts]
            log = run(prefix+['-output', out]); state = values(out,ranks); pair.append(state)
            exact = [.08,.02,.04] if transient else [.2,.1,.3]
            assert max(abs(v[c]-exact[c]) for v,_ in state.values() for c in range(3)) < 2e-10
            assert abs(float(re.search(r'net_outward_flow=(\S+)',log)[1])) < 2e-10
        compare(*pair); solutions.append(pair[0])
    compare(*solutions)
    print('merged component flux', 'transient' if transient else 'static', '1/2 ranks passed')
divergent = copy.deepcopy(corner)
for b in divergent['fluid']['boundaries'][2:4]: b['gradient'] = [[.5,0,0],[0,0,0],[0,0,0]]
case = case_file('corner_divergent', divergent)
for ranks in (1,2):
    prefix = ([a.mpiexec, '-n', ranks] if ranks>1 else []) + [a.executable, '-case', case]
    if ranks>1: prefix += ['-partition', corner_parts]
    run(prefix, 'Incompatible prescribed net boundary flux')

# These fluxes are below the former absolute floor. A missing outlet and two
# different startup ramps are both incompatible, even with a loose SNES atol.
tiny = copy.deepcopy(corner)
tiny['fluid']['boundaries'] = [
    dict(tag=t, type='velocity', components=[(t-1)//2], value=[1e-12 if t <= 2 else 0., 0., 0.])
    for t in range(1, 7)]
leak = copy.deepcopy(tiny)
leak['fluid']['boundaries'][1]['value'][0] = 0.
ramps = copy.deepcopy(tiny)
ramps['fluid'].update(mode='transient', dt=.02, steps=2)
ramps['fluid']['boundaries'][0]['ramp_time'] = .1
ramps['fluid']['boundaries'][1]['ramp_time'] = .2
conflict = copy.deepcopy(leak)
for b in conflict['fluid']['boundaries']: del b['components']
sealed = dict(tiny, fluid=dict(mode='stokes', outlet='traction'))
for ranks in (1, 2):
    command = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable]
    if ranks > 1: command += ['-partition', corner_parts]
    rows = summary(run(command + ['-case', case_file('tiny', tiny), '-output', a.work/f'tiny{ranks}.vtu']))
    assert abs(rows[1][1]+1e-12) < 1e-25 and abs(rows[2][1]-1e-12) < 1e-25
    run(command + ['-case', case_file('leak', leak)], 'Incompatible prescribed net boundary flux')
    run(command + ['-case', case_file('conflict', conflict)], 'Conflicting velocity')
    run(command + ['-case', case_file('sealed', sealed), '-inspect'], 'requires a free normal velocity node')
    text = run(command + ['-case', case_file('ramps', ramps), '-inspect'], 'Incompatible prescribed net boundary flux')
    assert 'ramp_time=0.1' in text and 'status=validated' not in text

# At x=1 the outlet profile is 0.3 - 0.1*3. Its evaluation error is
# bounded by the affine data, independently of any absolute flux floor.
cancel = copy.deepcopy(leak)
cancel['fluid']['boundaries'][0]['value'][0] = 0.
cancel['fluid']['boundaries'][1].update(value=[.3, 0, 0], origin=[-2, 0, 0],
                                      gradient=[[-.1, 0, 0], [0, 0, 0], [0, 0, 0]])
run([a.executable, '-case', case_file('cancel', cancel)])
cancel['fluid']['boundaries'][1]['value'][0] += 1e-12
run([a.executable, '-case', case_file('affine_leak', cancel)], 'Incompatible prescribed net boundary flux')

# All forms prescribe exactly -x. A remote origin must neither relax the
# compatibility threshold nor lose x when x+offset rounds back to offset.
for exponent in (50, 60):
    offset = 2.**exponent
    remote = copy.deepcopy(corner)
    remote['fluid']['boundaries'] = [
        dict(tag=t, type='velocity', origin=[-offset, 0, 0], value=[offset, 0, 0],
             gradient=[[-1,0,0],[0,0,0],[0,0,0]]) for t in range(1,7)]
    for ranks in (1,2):
        cmd = ([a.mpiexec, '-n', ranks] if ranks > 1 else []) + [a.executable, '-inspect']
        if ranks > 1: cmd += ['-partition', corner_parts]
        run(cmd+['-case',case_file(f'remote_{exponent}',remote)],'Incompatible prescribed net boundary flux')
        mixed = copy.deepcopy(remote)
        mixed['fluid']['boundaries'][1] = dict(tag=2,type='velocity',value=[0,0,0])
        run(cmd+['-case',case_file(f'remote_corner_{exponent}',mixed)],'Conflicting velocity')

# On x=xmax this affine traction vanishes identically, even far from zero.
translated = a.work/'translated_traction.msh'
write_mesh(translated, 2)
lines = translated.read_text().splitlines()
offset = 10**12
for i in range(lines.index('$Nodes')+2,lines.index('$EndNodes')):
    node,x,y,z = lines[i].split()
    lines[i] = f'{node} {float(x)+offset} {y} {z}'
translated.write_text('\n'.join(lines)+'\n')
wall = [dict(tag=t,type='velocity',value=[0,0,0]) for t in range(1,7)]
wall[1] = dict(tag=2,type='traction',origin=[offset+1,0,0],value=[0,0,0],
               gradient=[[1,0,0],[0,0,0],[0,0,0]])
translated_case = case_file('translated_traction',dict(mesh=str(translated.resolve()),output='translated.vtu',
                                                      fluid=dict(mode='stokes',boundaries=wall)))
assert abs(summary(run([a.executable,'-case',translated_case]))[2][2]) < 1.e-12

# Keep one normal component free. Shrinking the mesh must not make a
# pressure gauge legal on this open boundary.
small_mesh = a.work/'small.msh'
lines = corner_mesh.read_text().splitlines()
for i in range(lines.index('$Nodes')+2, lines.index('$EndNodes')):
    node, *xyz = lines[i].split()
    lines[i] = ' '.join([node, *(str(float(x)*1e-12) for x in xyz)])
small_mesh.write_text('\n'.join(lines)+'\n')
open_face = copy.deepcopy(tiny)
open_face['fluid']['boundaries'][1] = dict(tag=2, type='pressure', value=0.)
run([a.executable, '-case', case_file('small_open', open_face), '-mesh', small_mesh, '-inspect'],
    'Pressure gauge conflicts with free normal boundary')

# Tangential natural data do not fix the pressure nullspace. A gauge is valid
# when normal velocity is closed, even if a tag also has traction components.
closed = copy.deepcopy(corner)
closed['fluid']['boundaries'] = [dict(tag=t,type='velocity',value=[.2,0,0]) for t in range(1,7)]
closed['fluid']['boundaries'][0]['components'] = [0]
closed['fluid']['boundaries'].append(dict(tag=1,type='traction',components=[1,2],value=[0,0,0]))
closed_case = case_file('closed_mixed',closed)
for ranks in (1,2):
    out = a.work/f'closed_mixed{ranks}.vtu'
    prefix = ([a.mpiexec,'-n',ranks] if ranks>1 else [])+[a.executable,'-case',closed_case]
    if ranks>1: prefix += ['-partition',corner_parts]
    run(prefix+['-output',out])
    assert max(abs(v[c]-([.2,0,0,0][c])) for v,_ in values(out,ranks).values() for c in range(4))<2e-9

# The boxes share all physical tags, but no nodes. Different cell counts put
# the larger box on both ranks. Different lengths expose a global mean shift.
def write_chambers(path, separate_tags=False):
    nodes, elements = [], []
    for n, start, width in ((1, 0, 1), (2, 2, 2)):
        write_mesh(path, n, id_offset=101*n)
        rows = path.read_text().splitlines()
        for row in rows[rows.index('$Nodes')+2:rows.index('$EndNodes')]:
            node, x, y, z = row.split()
            nodes.append(f'{node} {start+width*float(x)} {y} {z}')
        for row in rows[rows.index('$Elements')+2:rows.index('$EndElements')]:
            if separate_tags and n == 2:
                fields = row.split()
                if fields[1] == '2':
                    fields[3] = fields[4] = str(10+int(fields[3]))
                    row = ' '.join(fields)
            elements.append(f'{len(elements)+1} {row.split(maxsplit=1)[1]}')
    path.write_text('\n'.join([*rows[:rows.index('$Nodes')+1], str(len(nodes)), *nodes, '$EndNodes',
                               '$Elements', str(len(elements)), *elements, '$EndElements', '']))

def check_chamber_report(text, last, history=()):
    # Step 0 denotes the unprefixed final report. Tag 0 denotes the domain total.
    widths = {101: 1., 202: 2.}
    expected = {(step, node, tag) for step in (0, *history) for node in widths for tag in range(7)}
    for line in text.splitlines():
        if not line.startswith(('fluid_domain_min_node=', 'fluid_domain_step=')):
            continue
        row = dict(item.split('=') for item in line.split())
        step, node, tag = (int(row.get(key, 0)) for key in ('fluid_domain_step', 'fluid_domain_min_node', 'tag'))
        expected.remove((step, node, tag))  # Also reject duplicate rows from non-root ranks.
        if step:
            assert abs(float(row['time'])-.05*step) < 1e-14
        width = widths[node]
        if tag:
            sign = {1: -1, 2: 1}.get(tag, 0)
            assert abs(float(row['area'])-(1 if sign else width)) < 1e-12
            assert abs(float(row['outward_flow'])-sign*.1*(step or last)) < 2e-10
            assert abs(float(row['mean_pressure'])+sign*width) < 2e-9
        else:
            assert row['closed'] == '1' and abs(float(row['volume'])-width) < 1e-12
            assert abs(float(row['net_outward_flow'])) < 2e-10 and 0 <= float(row['divergence_l2']) < 2e-9
    assert not expected, expected
    tags = summary(text)
    assert len(tags) == 6 and abs(tags[1][2]-1.5) < 2e-9
    assert abs(float(re.search(r'^net_outward_flow=(\S+)', text, re.M)[1])) < 2e-10

chambers = a.work/'chambers.msh'
write_chambers(chambers)
flow = dict(mode='transient', dt=.05, steps=2, pressure_normalization='mean', boundaries=[
    dict(tag=t, type='velocity', value=[.2, 0, 0], ramp_time=.1) for t in range(1, 7)])
boxes = dict(mesh=str(chambers.resolve()), output=str((a.work/'chambers.vtu').resolve()), fluid=flow)
balanced = case_file('chambers', boxes)
# Normal velocity 5-2x on the two right faces gives incompatible +3 and -3.
leaks = copy.deepcopy(boxes)
leaks['fluid']['boundaries'] = [
    dict(tag=t, type='velocity', components=[(t-1)//2], value=[0, 0, 0]) for t in range(1, 7)]
leaks['fluid']['boundaries'][1].update(value=[5, 0, 0], gradient=[[-2, 0, 0], [0, 0, 0], [0, 0, 0]])
unbalanced = case_file('chambers_leaks', leaks)
point = copy.deepcopy(boxes)
del point['fluid']['pressure_normalization']
point['fluid']['pressure_gauge'] = dict(node=101, value=0)
one_gauge = case_file('chambers_point', point)
parts = a.work/'chambers_parts'
run([a.executable, '-case', balanced, '-prepare', parts, '-parts', 2])
for ranks in (1, 2):
    command = [a.executable] if ranks == 1 else [a.mpiexec, '-n', 2, a.executable, '-partition', parts]
    failure = run(command + ['-case', unbalanced, '-inspect'], 'Incompatible prescribed net boundary flux')
    assert 'domain_min_node=101' in failure and 'net_flux=3 ' in failure
    run(command + ['-case', one_gauge, '-inspect'], 'pressure_normalization')
    report = run(command + ['-case', balanced, '-inspect'])
    plan = json.loads(next(line.split('=', 1)[1] for line in report.splitlines() if line.startswith('problem_plan=')))
    assert plan['fluid_domains'] == plan['closed_fluid_domains'] == 2
    assert plan['constraints'] == 3 * 34 + 2 and plan['gauge'] == 'mean'
    out = a.work/f'chambers{ranks}.vtu'
    solve = command + ['-case', balanced, '-fluid_domain_report']
    text = run(solve + ['-fluid_boundary_history', '-output', out])
    check_chamber_report(text, 2, (1, 2))
    state = values(out, ranks, reactions=True)
    assert len(state) == 35
    # Uniform acceleration gives dp/dx = -2. Each box has its own zero mean.
    for v, (x, _, _) in state.values():
        center = .5 if x < 2 else 3.
        assert max(abs(u-w) for u, w in zip(v, [.2, 0, 0, 2*(center-x)])) < 2e-9, (ranks, x, v)
    # For the test field (0,y,0) the reaction work equals -integral p in each box.
    for left in (True, False):
        work = sum(y*v[5] for v, (x, y, _) in state.values() if (x < 2) == left)
        assert abs(work) < 2e-9, (ranks, left, work)
    saved = a.work/f'chambers-checkpoint{ranks}'
    text = run(solve + ['-checkpoint', saved, '-stop_after', 1, '-output', a.work/'partial.vtu'])
    check_chamber_report(text, 1)
    resumed = a.work/f'chambers-resumed{ranks}.vtu'
    text = run(solve + ['-fluid_boundary_history', '-restart', saved, '-output', resumed])
    check_chamber_report(text, 2, (2,))
    compare(state, values(resumed, ranks, reactions=True))

# Distinct ramp inventories on the two boxes. In the second box alone,
# delaying the right face breaks compatibility even though the final flux is zero.
separate = a.work/'separate.msh'
write_chambers(separate, separate_tags=True)
schedule = copy.deepcopy(boxes)
schedule['mesh'] = str(separate.resolve())
conditions = schedule['fluid']['boundaries'] = [
    dict(tag=offset+t, type='velocity', components=[(t-1)//2], value=[1, 0, 0], ramp_time=ramp)
    for offset, ramp in ((0, .1), (10, .2)) for t in range(1, 7)]
steady_ramps = case_file('separate_ramps', schedule)
conditions[7]['ramp_time'] = .3
delayed = case_file('separate_delayed', schedule)
parts = a.work/'separate_parts'
run([a.executable, '-case', steady_ramps, '-prepare', parts, '-parts', 2])
for command in ([a.executable], [a.mpiexec, '-n', 2, a.executable, '-partition', parts]):
    run(command + ['-case', steady_ramps, '-inspect'])
    error = run(command + ['-case', delayed, '-inspect'], 'Incompatible prescribed net boundary flux')
    assert 'domain_min_node=202' in error and 'ramp_time=0.2 ' in error and 'net_flux=-1 ' in error

# Only the apex x velocity is free. Its shape function is z. The side
# moments of z*n_x cancel (-1/6 against 16 times +1/96). Subdivide the edge
# opposite the vertical axis so both ranks contribute to the same row.
apex_mesh = a.work/'apex.msh'
pieces = 16
nodes = ['1 0 0 0', '2 0 0 1'] + [f'{3+i} {1-i/pieces} {i/pieces} 0' for i in range(pieces+1)]
cells = ['2 2 2 2 1 3 2', f'2 2 2 2 {3+pieces} 1 2']
for i in range(3, 3+pieces):
    cells.extend([f'2 2 1 1 1 {i+1} {i}', f'2 2 2 2 {i} {i+1} 2', f'4 2 10 1 1 {i} {i+1} 2'])
apex_mesh.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(nodes)),
                                *nodes, '$EndNodes', '$Elements', str(len(cells)),
                                *(f'{k} {row}' for k, row in enumerate(cells, 1)), '$EndElements', '']))
apex_out = a.work/'apex.vtu'
apex = dict(mesh=str(apex_mesh.resolve()), output=str(apex_out.resolve()),
            fluid=dict(mode='stokes', boundaries=[
                dict(tag=1, type='velocity', value=[.2, 0, 0]),
                dict(tag=2, type='velocity', components=[1, 2], value=[0, 0, 0])]))
missing = case_file('apex_missing_gauge', apex)
apex['fluid']['pressure_normalization'] = 'mean'
normalized = case_file('apex_mean', apex)
parts = a.work/'apex-parts'
run([a.executable, '-case', normalized, '-prepare', parts, '-parts', 2])
for ranks in (1, 2):
    command = [a.executable] if ranks == 1 else [a.mpiexec, '-n', 2, a.executable, '-partition', parts]
    run(command + ['-case', missing, '-inspect'], 'Closed normal-velocity boundary requires')
    run(command + ['-case', normalized])
    if ranks == 2:
        for rank in range(ranks):
            piece = ET.parse(a.work/f'apex_rank{rank}.vtu').find('.//Piece')
            assert int(piece.get('NumberOfCells')) > 0
    for state, _ in values(apex_out, ranks).values():
        assert max(abs(v-w) for v, w in zip(state, [.2, 0, 0, 0])) < 2e-9, state

def check_fluid_rigid_modes(a, run, case_file):
    mesh = a.work / 'rigid_modes.msh'
    # The first box is clamped. The second has separate z-min and y-min tags.
    # The large common translation must not change the rank of the six modes.
    offset = 2**40
    nodes, cells = [], []
    for box in (0, 1):
        for x, y, z in ((0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)):
            nodes.append(f'{len(nodes)+1} {offset+2*box+x} {offset+y} {offset+z}')
        for t, face in enumerate(((1,4,3,2), (1,2,6,5), (5,6,7,8), (2,3,7,6), (3,4,8,7), (4,1,5,8))):
            tag = min(2+t, 4) if box else 1
            cells.append(f'3 2 {tag} {tag} ' + ' '.join(str(i+8*box) for i in face))
        cells.append('5 2 10 10 ' + ' '.join(str(i+8*box) for i in range(1, 9)))
    mesh.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(nodes)), *nodes,
                               '$EndNodes', '$Elements', str(len(cells)),
                               *(f'{i} {c}' for i, c in enumerate(cells, 1)), '$EndElements', '']))

    def case(name, mode, boundaries):
        wall = dict(tag=1, type='velocity', value=[0, 0, 0])
        return case_file(name, dict(mesh=str(mesh.resolve()), output='rigid_modes.vtu',
                                    fluid=dict(mode=mode, pressure_normalization='mean', boundaries=[wall, *boundaries])))

    free = [dict(tag=t, type='pressure', value=1) for t in (2, 3, 4)]
    # All translations are fixed but (0, -z, y) in local coordinates is still free.
    partial = [dict(tag=t, type='velocity', components=c, value=[0, 0, 0])
               for t, c in ((2, [0, 1]), (3, [0, 2]), (4, [0]))]
    natural = case('free_stokes', 'stokes', free)
    rotation = case('free_rotation', 'steady', partial)
    anchored = case('fixed_rotation', 'stokes', [dict(partial[0], components=[0, 1, 2]), *partial[1:]])
    inertial = case('free_transient', 'transient', free)
    parts = a.work / 'rigid_parts'
    run([a.executable, '-case', anchored, '-prepare', parts, '-parts', 2])
    for prefix in ([a.executable], [a.mpiexec, '-n', 2, a.executable, '-partition', parts]):
        for path, rank in ((natural, 0), (rotation, 5)):
            run(prefix + ['-case', path, '-inspect'], f'domain_min_node=9 rigid_mode_rank={rank}/6')
        for path in (anchored, inertial):
            run(prefix + ['-case', path, '-inspect'])

    # Only one partition sees the changed face IDs. The transient plan
    # must distinguish both partitions, including the non-root one.
    def signature(parts):
        log = run([a.mpiexec,'-n',2,a.executable,'-partition',parts,'-case',inertial,'-inspect'])
        plan = json.loads(next(line.split('=',1)[1] for line in log.splitlines() if line.startswith('problem_plan=')))
        values = plan['restart_signature'].split(',')
        assert len(values) == 2 and all(v.isdecimal() for v in values)
        return values
    original = signature(parts)
    changed = a.work/'renumbered.msh'
    lines = mesh.read_text().splitlines()
    for i in range(lines.index('$Elements')+2,lines.index('$EndElements')):
        row = lines[i].split()
        if row[1]=='3' and row[3]!='1':
            row[0] = str(int(row[0])+500)
            lines[i] = ' '.join(row)
    changed.write_text('\n'.join(lines)+'\n')
    alternate = a.work/'renumbered_parts'
    run([a.executable,'-case',inertial,'-mesh',changed,'-prepare',alternate,'-parts',2])
    assert sum(x!=y for x,y in zip(original,signature(alternate))) == 1

check_fluid_rigid_modes(a, run, case_file)

def check_fluid_tet_topology(a, run, case_file):
    xyz = {1: (0, 0, 0), 2: (1, 0, 0), 3: (0, 1, 0), 4: (0, 0, 1),
           5: (-1, 0, 0), 6: (0, -1, 0), 7: (0, 0, -1), 8: (0, 0, .5)}
    wall = dict(tag=1, type='velocity', value=[0, 0, 0])
    fluid = dict(mode='stokes', pressure_normalization='mean', boundaries=[wall])
    contact = 'Disjoint volume domains must not share vertices'
    overlap = 'Overlapping or inconsistently oriented Tet4 cells'
    # Every cell has positive Jacobian. In the overlap case the second cell
    # is inside the first, on the same side of their common triangle.
    for name, other, error in [('point', (1, 6, 5, 7), contact),
                               ('edge', (1, 2, 6, 7), contact),
                               ('overlap', (1, 2, 3, 8), overlap),
                               ('opposite', (3, 2, 1, 7), None)]:
        cells = [(1, 2, 3, 4), other]
        incident = Counter(f for c in cells for f in combinations(sorted(c), 3))
        elements = [(2, 1, f) for f, count in incident.items() if count == 1]
        elements.extend((4, 10, c) for c in cells)
        nodes = sorted(set().union(*cells))
        mesh = a.work / f'tet_{name}.msh'
        mesh.write_text('\n'.join([
            '$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(nodes)),
            *(' '.join(map(str, (i, *xyz[i]))) for i in nodes),
            '$EndNodes', '$Elements', str(len(elements)),
            *(' '.join(map(str, (i, kind, 2, tag, tag, *conn)))
              for i, (kind, tag, conn) in enumerate(elements, 1)), '$EndElements', '']))
        base = dict(mesh=str(mesh.resolve()), output='tet_topology.vtu')
        case = case_file(f'tet_{name}', dict(base, fluid=fluid))
        run([a.executable, '-case', case, '-inspect'], error)
        parts = a.work / f'tet_parts_{name}'
        if name == 'point':
            channel = case_file('tet_channel', dict(base, fluid=dict(mode='stokes')))
            for path in (case, channel):
                run([a.executable, '-case', path, '-prepare', parts, '-parts', 2], error)
        if name == 'edge':
            continue
        # Poisson retains its original import rules. A nonconforming mesh
        # gets no validation stamp and exercises the old partition path.
        poisson = dict(diffusivity=1, exact_solution='affine', dirichlet_tags=[1])
        source = case_file(f'prepare_{name}', dict(base, poisson=poisson))
        run([a.executable, '-case', source, '-prepare', parts, '-parts', 2])
        run([a.mpiexec, '-n', 2, a.executable, '-case', case, '-partition', parts, '-inspect'], error)

check_fluid_tet_topology(a, run, case_file)
print('tagged fluid verification passed')
