"""Independent physical-XY affine diffusion, conormal and div(K) checks.

Five-point FE quadrature and dense endpoint time equations are independent of
production assembly. An explicit polynomial problem is paired with MMS to
expose a missing div(K). Distorted Q1 is checked by an exact affine patch,
not by assuming different quadrature rules agree on rational stiffness terms.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import shutil
import traceback

from verify_scalar_affine_capacity import (affine, capacity_at, exterior_traces,
                                          region_value, trajectory_difference)
from verify_scalar_capacity import (TIMESTEPS, basis, function, manufactured_value,
                                    matvec, quadrature, solve_dense)
from verify_scalar_materials import (GAUSS, Runner, SPACES, accepted_snapshots,
    field_difference, generate, norms, polynomial, prepare_fixture_mesh, require)


UNIFORM = dict(constant=[[3., .25], [.25, 2.]],
               gradient=[[[.5, .25], [.25, -.25]], [[-.25, .125], [.125, .75]]])
TRANSLATED = dict(constant=[[-2., .25], [.25, -2.]],
                  gradient=[[[1., .125], [.125, .5]], [[.5, -.125], [-.125, 2.]]])
MIXED = ('mixed_p1_q1', 'mixed', 1)


def tensor(value):
    return [[float(value), 0.], [0., float(value)]] if isinstance(value, (int, float)) else value


def diffusion_at(law, x, y):
    if not isinstance(law, dict):
        return tensor(law)
    k, gx, gy = tensor(law['constant']), tensor(law['gradient'][0]), tensor(law['gradient'][1])
    return [[k[i][j]+x*gx[i][j]+y*gy[i][j] for j in range(2)] for i in range(2)]


def divergence(law):
    if not isinstance(law, dict):
        return (0., 0.)
    gx, gy = map(tensor, law['gradient'])
    return (gx[0][0]+gy[0][1], gx[0][1]+gy[1][1])


def bilinear(left, material, right):
    return sum(left[i]*material[i][j]*right[j] for i in range(2) for j in range(2))


def cell_diffusion(problem, cell):
    return region_value(problem, cell, 'regions', 'diffusivity')


def element_stiffness(cell, law, model='exact'):
    require(model in ('exact', 'center', 'constant'), 'Unknown diffusion reference model')
    count = len(cell['points']); matrix = [[0.]*count for _ in range(count)]
    vertices = cell['points'][:4 if cell['kind'] == 9 else 3]
    cx, cy = (sum(p[a] for p in vertices)/len(vertices) for a in range(2))
    for x, y, _, gradients, weight in quadrature(cell):
        material = (diffusion_at(law, x, y) if model == 'exact' else diffusion_at(law, cx, cy)
                    if model == 'center' else tensor(law['constant'] if isinstance(law, dict) else law))
        for i in range(count):
            for j in range(count):
                matrix[i][j] += weight*bilinear(gradients[i], material, gradients[j])
    return matrix


def make_problem(runner, label, space, scalar, ranks=2, scheme=None,
                 offset=(0., 0.), n=2, layered=False, distorted=False):
    name, topology, degree = space; folder = runner.work/label
    if folder.exists():
        shutil.rmtree(folder)
    path = generate(folder, n, topology, '2.2', distorted, ranks == 2)
    mesh = folder/'mesh.msh'; ids, _ = prepare_fixture_mesh(mesh, layered)
    if offset != (0., 0.):
        lines = mesh.read_text().splitlines(); first = lines.index('$Nodes')
        for i in range(first+2, first+2+int(lines[first+1])):
            key, x, y, z = lines[i].split()
            lines[i] = f'{key} {float(x)+offset[0]:.17g} {float(y)+offset[1]:.17g} {z}'
        mesh.write_text('\n'.join(lines)+'\n')
    cfg = json.loads(path.read_text()); cfg['mesh'] = str(mesh.resolve()); cfg['scalar2d'] = scalar
    if scheme:
        cfg['time'] = dict(scheme=scheme, rho_infinity=.5) if scheme == 'generalized_alpha' else dict(scheme=scheme)
        cfg['time_control'] = dict(step_sizes=list(TIMESTEPS))
    path.write_text(json.dumps(cfg, indent=2)+'\n'); partition = folder/'part'
    runner.command([runner.args.executable, '-case', path, '-prepare', partition, '-parts', ranks], folder/'prepare.log')
    cell_count = (2*n*n if topology == 'tri' else n*n if topology == 'quad'
                  else n*(2*((n+1)//2)+n//2))
    return dict(label=label, space=name, degree=degree, folder=folder, cfg=cfg, ranks=ranks,
                partition=partition, ids=ids, dofs=(2*n+1)**2 if degree == 2 else (n+1)**2,
                cells=cell_count, offset=offset)


def transient_scalar(degree, manufactured=False):
    # For u=(1+x+2y+x²+2y²) exp(-t), c-r=5/4 and this K,
    # -div(K grad u)=-133/8-5x/4-13y/2. Independent explicit
    # coefficients below exercise both spatial K derivatives, including Gxy.
    scalar = dict(degree=degree, mode='diffusion', diffusivity=copy.deepcopy(UNIFORM),
                  capacity=affine(2., .2, .3), reaction=affine(.75, .2, .3), dt=.035, steps=4,
                  source=polynomial([-17.875, -2.5, -9., -1.25, 0., -2.5], -1),
                  initial=polynomial([1, 1, 2, 1, 0, 2]), boundaries=[
                      dict(region='left', type='dirichlet', value=polynomial([1, 1, 2, 1, 0, 2], -1)),
                      dict(region='bottom', type='dirichlet', value=polynomial([1, 1, 2, 1, 0, 2], -1)),
                      dict(region='right', type='robin', coefficient=2., value=polynomial([17.5, 0, 5.5, 0, 0, 4.5], -1)),
                      dict(region='top', type='neumann', value=polynomial([16.875, -.5, 0, .5, 0, 0], -1))])
    if manufactured:
        scalar.pop('source'); scalar.pop('initial')
        scalar.update(manufactured='quadratic', manufactured_rate=-1)
        for bc in scalar['boundaries']:
            bc.pop('value')
    return scalar


def dense_system(problem, dataset, model='exact', omit_divergence=False):
    scalar = problem['cfg']['scalar2d']; keys = sorted(dataset['fields']); count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == count, 'Fixture nodal coordinates must be unique')
    mass = [[0.]*count for _ in keys]; operator = [[0.]*count for _ in keys]
    reaction = [[0.]*count for _ in keys]; unit = [0.]*count
    volume = []; boundaries = []; minimum_xx = minimum_det = math.inf
    boundary_cfg = {bc['region']: bc for bc in scalar['boundaries']}
    for cell in dataset['cells']:
        ids = [positions[tuple(p)] for p in cell['points']]
        law = cell_diffusion(problem, cell)
        c_law = region_value(problem, cell, 'capacity_regions', 'capacity')
        r_law = region_value(problem, cell, 'reaction_regions', 'reaction')
        local = element_stiffness(cell, law, model)
        for i, row in enumerate(ids):
            for j, col in enumerate(ids):
                operator[row][col] += local[i][j]
        for p in cell['points'][:4 if cell['kind'] == 9 else 3]:
            k = diffusion_at(law, *p[:2]); determinant = k[0][0]*k[1][1]-k[0][1]*k[1][0]
            require(k[0][0] > 0 and determinant > 0, 'Fixture lacks SPD diffusion on closed cell support')
            minimum_xx = min(minimum_xx, k[0][0]); minimum_det = min(minimum_det, determinant)
        for x, y, shape, _, weight in quadrature(cell):
            c, r = capacity_at(c_law, x, y), capacity_at(r_law, x, y)
            k = diffusion_at(law, x, y); div = divergence(law)
            volume.append((ids, x, y, shape, weight, c, r, k, div))
            for i, row in enumerate(ids):
                unit[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    mass[row][col] += weight*c*shape[i]*shape[j]
                    contribution = weight*r*shape[i]*shape[j]
                    reaction[row][col] += contribution; operator[row][col] += contribution
        for side, normal, x, y, shape, gradients, weight in exterior_traces(problem, cell):
            bc = boundary_cfg[side]; k = diffusion_at(law, x, y)
            boundaries.append((ids, x, y, shape, gradients, weight, normal, bc, k))
            if bc['type'] == 'robin':
                for i, row in enumerate(ids):
                    for j, col in enumerate(ids):
                        operator[row][col] += weight*bc['coefficient']*shape[i]*shape[j]
    require(abs(sum(unit)-1) < 2e-12, 'Fixture area changed')

    def load(time):
        rhs = [0.]*count; source_total = 0.
        for ids, x, y, shape, weight, c, r, k, div in volume:
            if scalar.get('manufactured'):
                u, gradient = manufactured_value(x, y, time)
                source = (-c+r)*u-(2*k[0][0]+4*k[1][1])*math.exp(-time)
                if not omit_divergence:
                    source -= sum(a*b for a, b in zip(div, gradient))
            else:
                source = function(scalar['source'], x, y, time)
            source_total += weight*source
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]*source
        for ids, x, y, shape, _, weight, normal, bc, k in boundaries:
            if bc['type'] == 'dirichlet':
                continue
            if scalar.get('manufactured'):
                u, gradient = manufactured_value(x, y, time); value = bilinear(normal, k, gradient)
                if bc['type'] == 'robin':
                    value += bc['coefficient']*u
            else:
                value = function(bc['value'], x, y, time)
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]*value
        return rhs, source_total

    def essential(time):
        prescribed = {}; ox, oy = problem['offset']
        for i, key in enumerate(keys):
            x, y = dataset['points'][key][:2]
            for side, distance in (('left', x-ox), ('right', x-ox-1), ('bottom', y-oy), ('top', y-oy-1)):
                bc = boundary_cfg[side]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    prescribed[i] = (manufactured_value(x, y, time)[0] if scalar.get('manufactured')
                                     else function(bc['value'], x, y, time))
        return prescribed

    def flux(values):
        total = 0.
        for ids, _, _, _, gradients, weight, normal, _, k in boundaries:
            gradient = [sum(g[a]*values[node] for g, node in zip(gradients, ids)) for a in range(2)]
            total += weight*bilinear(normal, k, gradient)
        return total

    initial = [(manufactured_value(*dataset['points'][key][:2], 0)[0] if scalar.get('manufactured')
                else function(scalar['initial'], *dataset['points'][key][:2], 0)) for key in keys]
    return dict(keys=keys, mass=mass, operator=operator, reaction=reaction, unit=unit,
                initial=initial, load=load, essential=essential, flux=flux,
                minimum_corner_kxx=minimum_xx, minimum_corner_determinant=minimum_det)


def reference_trajectory(problem, dataset, model='exact', omit_divergence=False):
    system = dense_system(problem, dataset, model, omit_divergence)
    mass = system['mass']; operator = system['operator']; keys = system['keys']
    previous = system['initial']; older = None; velocity = [0.]*len(keys)
    scheme = problem['cfg']['time']['scheme']; time = 0.; previous_h = None; steps = []
    for step, h in enumerate(TIMESTEPS, 1):
        alpha = scheme == 'generalized_alpha' and step > 1
        if alpha:
            rho = problem['cfg']['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho); gamma = .5+am-af
            leading = am/(gamma*h); load, source = system['load'](time+af*h)
            matrix = [[leading*m+af*k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f+leading*mu-(1-af)*ku+(am/gamma-1)*mv for f, mu, ku, mv in
                   zip(load, matvec(mass, previous), matvec(operator, previous), matvec(mass, velocity))]
        else:
            af = 1.
            if scheme == 'bdf2' and step > 1:
                ratio = h/previous_h
                a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h; a2 = ratio*ratio/(h*(1+ratio))
            else:
                a0, a1, a2 = 1/h, -1/h, 0.
            load, source = system['load'](time+h)
            matrix = [[a0*m+k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f-a1*mu-a2*mo for f, mu, mo in
                   zip(load, matvec(mass, previous), matvec(mass, older) if older is not None else [0.]*len(keys))]
        current = solve_dense(matrix, rhs, system['essential'](time+h))
        if alpha:
            next_velocity = [(u-v)/(gamma*h)-(1-gamma)/gamma*d for u, v, d in zip(current, previous, velocity)]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
        else:
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        rate = sum(matvec(mass, derivative)); sink = sum(matvec(system['reaction'], stage)); time += h
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        steps.append(dict(time=time, evaluation_time=time-h+af*h,
                          time_order=1 if step == 1 or scheme == 'be' else 2,
                          fields=fields, integral=sum(w*u for w, u in zip(system['unit'], current)),
                          stage_rate_integral=rate, stage_source_integral=source,
                          stage_reaction_integral=sink,
                          stage_flux_balance=rate-source-system['flux'](stage)+sink))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
    return steps, system


def diagnostic_fields(history, degree):
    names = ('integral', 'stage_rate_integral', 'stage_source_integral',
             'stage_reaction_integral', 'stage_flux_balance')
    required = names if degree == 1 else names[:1]
    missing = [name for name in required if name not in history]
    require(not missing, f'Missing scalar diagnostics: {missing}')
    return [name for name in names if name in history]


def run_transient(runner):
    cases = [('p1-explicit-mpi1', SPACES[0], 1, 'bdf2', False, (0., 0.)),
             ('p1-explicit-mpi2', SPACES[0], 2, 'bdf2', False, (0., 0.)),
             ('q1-mms-alpha', SPACES[1], 2, 'generalized_alpha', True, (0., 0.)),
             ('q1-explicit-alpha', SPACES[1], 2, 'generalized_alpha', False, (0., 0.)),
             ('p2-mms-bdf2', SPACES[2], 2, 'bdf2', True, (0., 0.)),
             ('p2-explicit-bdf2', SPACES[2], 2, 'bdf2', False, (0., 0.)),
             ('p2-translated-bdf2', SPACES[2], 2, 'bdf2', False, (2., 1.)),
             ('p1-isotropic-mms-be', SPACES[0], 2, 'be', True, (0., 0.))]
    previous_runs = {}
    for label, space, ranks, scheme, manufactured, offset in cases:
        scalar = transient_scalar(space[2], manufactured)
        if offset != (0., 0.):
            scalar['diffusivity'] = copy.deepcopy(TRANSLATED)
        if label == 'p1-isotropic-mms-be':
            scalar['diffusivity'] = dict(constant=1., gradient=[.5, .25])
        problem = make_problem(runner, label, space, scalar, ranks, scheme, offset)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(solved['history']) == len(expected) == 4, 'Expected four accepted steps')
        comparisons = []; diagnostics = []
        for actual, target, history in zip(snapshots, expected, solved['history']):
            require(abs(history['time']-target['time']) < 1e-14 and
                    abs(history['evaluation_time']-target['evaluation_time']) < 1e-14, 'Accepted/stage time changed')
            require(history['time_order'] == target['time_order'], 'Incorrect time order/startup')
            comparisons.append(dict(time=history['time'], **field_difference(target['fields'], actual['fields'], tolerance)))
            errors = {}
            for name in diagnostic_fields(history, space[2]):
                errors[name] = abs(history[name]-target[name])
                require(errors[name] < 2e-9, f'{label}: {name} differs from physical-coordinate integral')
            diagnostics.append(dict(time=history['time'], absolute_errors=errors))
        sensitivity = {}
        for model in ('center', 'constant'):
            if model == 'constant' and offset != (0., 0.):
                continue  # The negative-definite intercept alone is not an admissible material.
            wrong, _ = reference_trajectory(problem, solved['dataset'], model)
            sensitivity[model] = trajectory_difference(expected, wrong)
            # P1 grad(N) is constant and a cell-mean affine K is exact for its
            # local stiffness. Only higher-order spaces distinguish center K.
            if model != 'center' or space[2] == 2 or space[1] == 'quad':
                require(sensitivity[model] > 100*tolerance, f'{label}: {model} K is not distinguishable')
        if manufactured:
            wrong, _ = reference_trajectory(problem, solved['dataset'], omit_divergence=True)
            sensitivity['omitted_divK'] = trajectory_difference(expected, wrong)
            require(sensitivity['omitted_divK'] > 100*tolerance, 'Fixture cannot detect missing div(K) source term')
        peers = {}
        other = {'p1-explicit-mpi2': 'p1-explicit-mpi1', 'q1-explicit-alpha': 'q1-mms-alpha',
                 'p2-explicit-bdf2': 'p2-mms-bdf2'}.get(label)
        if other:
            peers[other] = [field_difference(a['fields'], b['fields'], tolerance)
                            for a, b in zip(previous_runs[other], snapshots)]
        previous_runs[label] = snapshots
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured,
                      physical_offset=offset, diffusivity=scalar['diffusivity'],
                      minimum_corner_kxx=system['minimum_corner_kxx'],
                      minimum_corner_determinant=system['minimum_corner_determinant'],
                      comparisons=comparisons, diagnostics=diagnostics, peer_comparisons=peers,
                      reference_only_fault_sensitivity=sensitivity)


def patch_scalar(degree, layered=False):
    if layered:
        left = dict(constant=[[1., 0.], [0., 4.]], gradient=[[[0., 0.], [0., 1.]], [[1., 0.], [0., 0.]]])
        right = dict(constant=[[2., 0.], [0., 3.]], gradient=[[[0., 0.], [0., .5]], [[2., 0.], [0., 0.]]])
        return dict(degree=degree, mode='poisson', diffusivity=left, regions={'right_material': right},
                    capacity=1., reaction=0., initial=0., source=0., boundaries=[
                        dict(region='left', type='dirichlet', value=0.),
                        dict(region='right', type='robin', coefficient=2., value=polynomial([2.5, 0, 1, 0, 0, 0])),
                        dict(region='bottom', type='neumann', value=0.),
                        dict(region='top', type='neumann', value=0.)])
    return dict(degree=degree, mode='poisson', diffusivity=copy.deepcopy(UNIFORM),
                capacity=1., reaction=0., initial=0., source=-2.625, boundaries=[
                    dict(region='left', type='dirichlet', value=polynomial([1, 1, 2, 0, 0, 0])),
                    dict(region='bottom', type='dirichlet', value=polynomial([1, 1, 2, 0, 0, 0])),
                    dict(region='right', type='robin', coefficient=2., value=polynomial([8.5, 0, 4, 0, 0, 0])),
                    dict(region='top', type='neumann', value=polynomial([5.875, -.25, 0, 0, 0, 0]))])


def interface_flux(problem, dataset):
    samples = []; integrals = {10: 0., 20: 0.}; lengths = {10: 0., 20: 0.}
    for cell in dataset['cells']:
        refs = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] if cell['kind'] == 9 else [(0., 0.), (1., 0.), (0., 1.)]
        corners = cell['points'][:len(refs)]
        tag = 10 if sum(p[0] for p in corners)/len(corners) < .5 else 20
        for i, first in enumerate(corners):
            j = (i+1) % len(corners); second = corners[j]
            if abs(first[0]-.5) > 1e-13 or abs(second[0]-.5) > 1e-13:
                continue
            length = math.hypot(second[0]-first[0], second[1]-first[1])
            for t, weight in GAUSS:
                r, s = ((1-t)*refs[i][axis]+t*refs[j][axis] for axis in range(2))
                x, y, _, gradients, _ = basis(cell, r, s)
                gradient = [sum(g[a]*u for g, u in zip(gradients, cell['values'])) for a in range(2)]
                conormal = bilinear((1., 0.), diffusion_at(cell_diffusion(problem, cell), x, y), gradient)
                samples.append(dict(region=tag, y=y, conormal=conormal, expected=1+y,
                                    absolute_error=abs(conormal-(1+y))))
                integrals[tag] += weight*length*conormal; lengths[tag] += weight*length
    require({x['region'] for x in samples} == {10, 20}, 'Interface check is missing one material side')
    require(all(abs(length-1.) < 2e-12 for length in lengths.values()), 'Interface trace coverage changed')
    require(max(x['absolute_error'] for x in samples) < 2e-8, 'Both interface traces must give the same nonconstant conormal')
    require(all(abs(value-1.5) < 2e-9 for value in integrals.values()), 'Interface conormal integral must be 3/2 on both sides')
    return dict(samples=len(samples), max_abs=max(x['absolute_error'] for x in samples),
                side_integrals=integrals, expected_integral=1.5)


def run_patches(runner):
    for space in (*SPACES, MIXED):
        scalar = patch_scalar(space[2], True)
        problem = make_problem(runner, 'layered-'+space[0], space, scalar, layered=True)
        solved = runner.solve(problem); dataset = solved['dataset']
        exact = lambda x, y: (x if x <= .5 else .5*x+.25, 1. if x < .5 else .5, 0.)
        expected = {key: (exact(*point[:2])[0],) for key, point in dataset['points'].items()}
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        comparison = field_difference(expected, dataset['fields'], tolerance)
        error = norms(dataset, exact)
        require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-8, 'Layered affine diffusion patch is not exact')
        system = dense_system(problem, dataset)
        dense = solve_dense(system['operator'], system['load'](0)[0], system['essential'](0))
        dense_comparison = field_difference({key: (u,) for key, u in zip(system['keys'], dense)}, dataset['fields'], tolerance)
        flux = system['flux']([dataset['fields'][key][0] for key in system['keys']])
        require(abs(flux) < 2e-9, 'Layered outward conormal does not balance zero source')
        kinds = sorted({cell['kind'] for cell in dataset['cells']})
        require(space != MIXED or kinds == [5, 9], 'Mixed fixture lacks one topology')
        runner.record(problem['label'], ranks=2, cell_types=kinds, comparison=comparison,
                      dense_comparison=dense_comparison, independent_norms=error,
                      interface_conormal=interface_flux(problem, dataset), outward_flux=flux)
    problem = make_problem(runner, 'distorted-q1-affine-patch', SPACES[1], patch_scalar(1), n=4, distorted=True)
    solved = runner.solve(problem); dataset = solved['dataset']
    distortion = max(math.hypot(cell['points'][0][0]-cell['points'][1][0]+cell['points'][2][0]-cell['points'][3][0],
                               cell['points'][0][1]-cell['points'][1][1]+cell['points'][2][1]-cell['points'][3][1])
                     for cell in dataset['cells'])
    require(distortion > .01, 'Q1 fixture must have non-affine geometry')
    comparison = field_difference({key: (1+p[0]+2*p[1],) for key, p in dataset['points'].items()}, dataset['fields'], 2e-9)
    error = norms(dataset, lambda x, y: (1+x+2*y, 1., 2.))
    require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-8, 'Distorted Q1 affine patch is not exact')
    system = dense_system(problem, dataset)
    flux = system['flux']([dataset['fields'][key][0] for key in system['keys']])
    require(abs(flux-2.625) < 2e-9, 'Physical conormal must integrate div(K) grad(u) = 21/8')
    runner.record(problem['label'], ranks=2, geometry_cross_term_max=distortion,
                  comparison=comparison, independent_norms=error, outward_flux=flux,
                  expected_flux=2.625, flux_abs_error=abs(flux-2.625))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'affine-diffusion'; runner = Runner(args)
    try:
        run_transient(runner); run_patches(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
