"""Affine physical-XY capacity checked by independent FE evolution and storage.

Five-point physical integration constructs M(c(x)), K and R independently.
Temporal references use endpoint generalized-alpha and variable-step BDF2.
Explicit forcing prevents a matching manufactured-source error from hiding an
incorrect mass matrix. Counterfactual references change only the mass model;
they do not inject faults into the production executable.
"""
import argparse
import json
import math
from pathlib import Path
import shutil
import traceback

from verify_scalar_capacity import (TIMESTEPS, basis, function, manufactured_value,
                                    matvec, quadrature, solve_dense)
from verify_scalar_materials import (GAUSS, Runner, SPACES, accepted_snapshots,
                                     explicit_patch, field_difference, generate,
                                     prepare_fixture_mesh, require)


def affine(constant, gx, gy):
    return dict(constant=constant, gradient=[gx, gy])


def capacity_at(specification, x, y):
    if isinstance(specification, (float, int)):
        return float(specification)
    gx, gy = specification['gradient']
    return specification['constant']+gx*x+gy*y


def region_value(problem, cell, field, fallback):
    corners = cell['points'][:4 if cell['kind'] == 9 else 3]
    tag = 10 if sum(p[0] for p in corners)/len(corners) < problem['offset'][0]+.5 else 20
    scalar = problem['cfg']['scalar2d']
    aliases = {'domain': 10, 'right_material': 20}
    overrides = {aliases[key] if key in aliases else int(key): value
                 for key, value in scalar.get(field, {}).items()}
    return overrides.get(tag, scalar[fallback])


def make_problem(runner, label, space, ranks, scheme, manufactured=False,
                 insulated=False, offset=(0., 0.)):
    scalar = explicit_patch(space[2], quadratic=True, transient=True)
    scalar.update(capacity=affine(2., .8, .4), capacity_regions={'20': 5.},
                  reaction=.75, reaction_regions={'domain': 2.25},
                  regions={'domain': [[1., .25], [.25, 4.]], '20': [[2., -.25], [-.25, 3.]]})
    if offset != (0., 0.):
        # On [2,3] x [1,2], both negative intercepts give positive capacity.
        require(offset == (2., 1.) and not manufactured and not insulated,
                'Translated fixture is the explicit P2 problem')
        scalar.update(capacity=affine(-2., 1., .5),
                      capacity_regions={'20': affine(-1., .5, 1.)})
    if manufactured:
        scalar.pop('source'); scalar.pop('initial'); scalar.pop('regions')
        scalar.update(manufactured='quadratic', manufactured_rate=-1)
        if space[2] == 2:
            # Exercise the complementary scalar-default/affine-region path.
            scalar.update(capacity=2., capacity_regions={'20': affine(4., -.5, .75)})
        for boundary in scalar['boundaries']:
            boundary.pop('value', None)
    if insulated:
        scalar.update(capacity=affine(1., 1., 2.), capacity_regions={},
                      reaction=0., reaction_regions={}, source=1., initial=2.)
        scalar.pop('regions')
        scalar['boundaries'] = [dict(region=name, type='neumann', value=0.)
                                for name in ('left', 'right', 'bottom', 'top')]

    # Translate the generated physical nodes before preparing the partition.
    # Imported IDs remain integer strings, including IDs greater than 2**53.
    name, topology, degree = space; n = 2; folder = runner.work/label
    if folder.exists():
        shutil.rmtree(folder)
    path = generate(folder, n, topology, '2.2', False, ranks == 2)
    mesh = folder/'mesh.msh'
    ids, _ = prepare_fixture_mesh(mesh, layered=True)
    if offset != (0., 0.):
        lines = mesh.read_text().splitlines(); start = lines.index('$Nodes')
        for i in range(start+2, start+2+int(lines[start+1])):
            key, x, y, z = lines[i].split()
            lines[i] = f'{key} {float(x)+offset[0]:.17g} {float(y)+offset[1]:.17g} {z}'
        mesh.write_text('\n'.join(lines)+'\n')
    cfg = json.loads(path.read_text()); cfg['mesh'] = str(mesh.resolve()); cfg['scalar2d'] = scalar
    cfg['time'] = dict(scheme=scheme, rho_infinity=.5) if scheme == 'generalized_alpha' else dict(scheme=scheme)
    cfg['time_control'] = dict(step_sizes=list(TIMESTEPS))
    path.write_text(json.dumps(cfg, indent=2)+'\n')
    partition = folder/'part'
    runner.command([runner.args.executable, '-case', path, '-prepare', partition, '-parts', ranks],
                   folder/'prepare.log')
    return dict(label=label, space=name, degree=degree, folder=folder, cfg=cfg, ranks=ranks,
                partition=partition, ids=ids, dofs=(2*n+1)**2 if degree == 2 else (n+1)**2,
                cells=(2 if topology == 'tri' else 1)*n*n, offset=offset)


def exterior_traces(problem, cell):
    refs = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] if cell['kind'] == 9 else [(0., 0.), (1., 0.), (0., 1.)]
    vertices = cell['points'][:len(refs)]; ox, oy = problem['offset']
    sides = (('left', 0, ox, (-1., 0.)), ('right', 0, ox+1, (1., 0.)),
             ('bottom', 1, oy, (0., -1.)), ('top', 1, oy+1, (0., 1.)))
    for i, first in enumerate(vertices):
        j = (i+1) % len(vertices); second = vertices[j]
        side = next(((name, normal) for name, axis, limit, normal in sides
                     if abs(first[axis]-limit) < 1e-13 and abs(second[axis]-limit) < 1e-13), None)
        if side is None:
            continue
        length = math.hypot(second[0]-first[0], second[1]-first[1])
        for t, weight in GAUSS:
            r, s = ((1-t)*refs[i][axis]+t*refs[j][axis] for axis in range(2))
            x, y, shape, gradients, _ = basis(cell, r, s)
            yield side[0], side[1], x, y, shape, gradients, weight*length


def dense_system(problem, dataset, mass_model='exact'):
    scalar = problem['cfg']['scalar2d']; keys = sorted(dataset['fields'])
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == len(keys), 'Fixture nodal coordinates must be unique')
    count = len(keys); mass = [[0.]*count for _ in keys]; operator = [[0.]*count for _ in keys]
    reaction_matrix = [[0.]*count for _ in keys]; unit = [0.]*count
    volume = []; boundary = []; corner_values = []; constants = []
    boundaries = {bc['region']: bc for bc in scalar['boundaries']}
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        specification = region_value(problem, cell, 'capacity_regions', 'capacity')
        k = region_value(problem, cell, 'regions', 'diffusivity')
        if isinstance(k, (int, float)):
            k = [[k, 0.], [0., k]]
        reaction = region_value(problem, cell, 'reaction_regions', 'reaction')
        corners = cell['points'][:4 if cell['kind'] == 9 else 3]
        corner_values.extend(capacity_at(specification, *p[:2]) for p in corners)
        constant = specification['constant'] if isinstance(specification, dict) else specification
        constants.append(constant)
        cx, cy = (sum(p[axis] for p in corners)/len(corners) for axis in range(2))
        center_capacity = capacity_at(specification, cx, cy)
        for x, y, shape, gradients, weight in quadrature(cell):
            true_capacity = capacity_at(specification, x, y)
            c = true_capacity if mass_model == 'exact' else center_capacity if mass_model == 'center' else constant
            volume.append((ids, x, y, shape, weight, true_capacity, reaction, k))
            for i, row in enumerate(ids):
                unit[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    mass[row][col] += weight*c*shape[i]*shape[j]
                    r = weight*reaction*shape[i]*shape[j]
                    reaction_matrix[row][col] += r
                    operator[row][col] += r+weight*sum(gradients[i][a]*k[a][b]*gradients[j][b]
                                                      for a in range(2) for b in range(2))
        for name, normal, x, y, shape, gradients, weight in exterior_traces(problem, cell):
            bc = boundaries[name]
            boundary.append((ids, x, y, shape, gradients, weight, normal, bc, k))
            if bc['type'] == 'robin':
                for i, row in enumerate(ids):
                    for j, col in enumerate(ids):
                        operator[row][col] += weight*bc['coefficient']*shape[i]*shape[j]
    require(all(math.isfinite(c) and c > 0 for c in corner_values), 'Fixture capacity is not strictly positive on its actual cells')
    require(max(abs(mass[i][j]-mass[j][i]) for i in range(count) for j in range(count)) < 1e-13,
            'Independent affine-capacity mass is asymmetric')
    require(abs(sum(unit)-1) < 2e-12, 'Fixture area changed')

    def load(time):
        rhs = [0.]*count; source_total = 0.
        for ids, x, y, shape, weight, c, reaction, k in volume:
            if scalar.get('manufactured'):
                u = manufactured_value(x, y, time)[0]
                source = (-c+reaction)*u-(2*k[0][0]+4*k[1][1])*math.exp(-time)
            else:
                source = function(scalar['source'], x, y, time)
            source_total += weight*source
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]*source
        for ids, x, y, shape, _, weight, normal, bc, k in boundary:
            if bc['type'] == 'dirichlet':
                continue
            if scalar.get('manufactured'):
                u, gradient = manufactured_value(x, y, time)
                value = sum(normal[i]*k[i][j]*gradient[j] for i in range(2) for j in range(2))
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
            for name, distance in (('left', x-ox), ('right', x-ox-1), ('bottom', y-oy), ('top', y-oy-1)):
                bc = boundaries[name]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    prescribed[i] = manufactured_value(x, y, time)[0] if scalar.get('manufactured') else function(bc['value'], x, y, time)
        return prescribed

    def physical_flux(values):
        result = 0.
        for ids, _, _, _, gradients, weight, normal, _, k in boundary:
            gradient = [sum(g[axis]*values[node] for g, node in zip(gradients, ids)) for axis in range(2)]
            result += weight*sum(normal[i]*k[i][j]*gradient[j] for i in range(2) for j in range(2))
        return result

    initial = [(manufactured_value(*dataset['points'][key][:2], 0)[0] if scalar.get('manufactured')
                else function(scalar['initial'], *dataset['points'][key][:2], 0)) for key in keys]
    return dict(keys=keys, mass=mass, operator=operator, reaction=reaction_matrix, initial=initial,
                load=load, essential=essential, physical_flux=physical_flux, unit=unit,
                capacity_min=min(corner_values), capacity_max=max(corner_values),
                minimum_intercept=min(constants), true_capacity_integral=sum(q[4]*q[5] for q in volume))


def reference_trajectory(problem, dataset, mass_model='exact'):
    system = dense_system(problem, dataset, mass_model)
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
        rate = sum(matvec(mass, derivative)); sink = sum(matvec(system['reaction'], stage))
        time += h
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        steps.append(dict(time=time, evaluation_time=time-h+af*h, time_order=1 if step == 1 else 2,
                          fields=fields, integral=sum(w*u for w, u in zip(system['unit'], current)),
                          stage_rate_integral=rate, stage_source_integral=source,
                          stage_reaction_integral=sink,
                          stage_flux_balance=rate-source-system['physical_flux'](stage)+sink))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
    return steps, system


def actual_storage(problem, dataset):
    # Reintegrate the emitted FE values with c evaluated at each physical point.
    return sum(weight*capacity_at(region_value(problem, cell, 'capacity_regions', 'capacity'), x, y)
               *sum(n*u for n, u in zip(shape, cell['values']))
               for cell in dataset['cells'] for x, y, shape, _, weight in quadrature(cell))


def trajectory_difference(left, right):
    return max(abs(a-b) for l, r in zip(left, right) for key in l['fields']
               for a, b in zip(l['fields'][key], r['fields'][key]))


def run(runner):
    cases = [('p1-storage-mpi1', SPACES[0], 1, 'bdf2', False, True, (0., 0.)),
             ('p1-storage-mpi2', SPACES[0], 2, 'bdf2', False, True, (0., 0.)),
             ('q1-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', False, False, (0., 0.)),
             ('p2-translated-bdf2-mpi2', SPACES[2], 2, 'bdf2', False, False, (2., 1.)),
             ('q1-mms-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', True, False, (0., 0.)),
             ('p2-mms-bdf2-mpi2', SPACES[2], 2, 'bdf2', True, False, (0., 0.))]
    mpi_reference = None
    for label, space, ranks, scheme, manufactured, insulated, offset in cases:
        problem = make_problem(runner, label, space, ranks, scheme, manufactured, insulated, offset)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        center, _ = reference_trajectory(problem, solved['dataset'], 'center')
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(solved['history']) == len(expected) == 4, 'Expected four accepted steps')
        comparisons = []; diagnostics = []; storage = []
        for actual, target, history in zip(snapshots, expected, solved['history']):
            require(abs(history['time']-target['time']) < 1e-14 and
                    abs(history['evaluation_time']-target['evaluation_time']) < 1e-14,
                    'Accepted or stage time changed')
            require(history['time_order'] == target['time_order'], 'Incorrect time order/startup')
            comparisons.append(dict(time=history['time'], **field_difference(target['fields'], actual['fields'], tolerance)))
            errors = {}
            for name in ('integral', 'stage_rate_integral', 'stage_source_integral',
                         'stage_reaction_integral', 'stage_flux_balance'):
                if name in history:
                    errors[name] = abs(history[name]-target[name])
                    require(errors[name] < 2e-9, f'{label}: {name} differs from independent Gauss integral')
            diagnostics.append(dict(time=history['time'], absolute_errors=errors))
            if insulated:
                energy = actual_storage(problem, actual); exact = 5.+history['time']
                require(abs(energy-exact) < 2e-9, 'Actual weighted storage must equal 5+t')
                storage.append(dict(time=history['time'], actual=energy, expected=exact, absolute_error=abs(energy-exact)))
        center_difference = trajectory_difference(expected, center)
        require(center_difference > 100*tolerance, 'Fixture cannot detect cell-center capacity sampling')
        constant_difference = None
        if system['minimum_intercept'] > 0:
            constant, _ = reference_trajectory(problem, solved['dataset'], 'constant')
            constant_difference = trajectory_difference(expected, constant)
            require(constant_difference > 100*tolerance, 'Fixture cannot detect ignored capacity gradient')
        else:
            # A constant-only counterfactual is not positive for this physical-XY
            # fixture. Its center-sampled positive counterfactual remains tested.
            require(offset == (2., 1.) and system['capacity_min'] > 0,
                    'Negative intercept must be valid on the translated physical domain')
        mpi = None
        if insulated:
            require(abs(system['true_capacity_integral']-2.5) < 2e-12, 'Analytic total capacity must be 5/2')
            if mpi_reference is None:
                mpi_reference = snapshots
            else:
                mpi = [field_difference(a['fields'], b['fields'], 2e-9)
                       for a, b in zip(mpi_reference, snapshots)]
        scalar = problem['cfg']['scalar2d']
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured, physical_offset=offset,
                      capacity=scalar['capacity'], capacity_regions=scalar['capacity_regions'],
                      diffusivity_regions=scalar.get('regions', {}), reaction_regions=scalar['reaction_regions'],
                      corner_capacity_min=system['capacity_min'], corner_capacity_max=system['capacity_max'],
                      minimum_intercept=system['minimum_intercept'], total_capacity=system['true_capacity_integral'],
                      comparisons=comparisons, diagnostics=diagnostics, actual_storage=storage, mpi=mpi,
                      reference_only_center_sampling_difference=center_difference,
                      reference_only_ignored_gradient_difference=constant_difference,
                      ignored_gradient_reference_admissible=system['minimum_intercept'] > 0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'affine-capacity'
    runner = Runner(args)
    try:
        run(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
