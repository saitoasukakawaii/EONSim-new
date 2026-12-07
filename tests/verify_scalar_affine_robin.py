"""Independent affine Robin edge integration, time trajectories and heat balance.

The unchanged GEN08 volume and endpoint-time oracle is reused. All natural
loads are removed from its input, then independent physical-edge GL5 matrices
and loads are added. The production boundary kernel is never called.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import shutil
import traceback
from unittest.mock import patch

import verify_scalar_affine_diffusion as diffusion_reference
from verify_scalar_affine_diffusion import (MIXED, bilinear, dense_system as volume_system,
    diagnostic_fields, diffusion_at, make_problem)
from verify_scalar_affine_capacity import affine, capacity_at, trajectory_difference
from verify_scalar_capacity import TIMESTEPS, function, matvec, solve_dense
from verify_scalar_materials import (GAUSS, Runner, SPACES, accepted_snapshots,
    field_difference, generate, norms, polynomial, prepare_fixture_mesh, require)


TENSOR = [[3., 1.], [1., 2.]]
RIGHT = affine(2., .5, 1.25)
TOP = affine(1.5, .75, -.25)
PROFILES = {'affine': [1., 1., 2., 0., 0., 0.],
            'quadratic': [1., 1., 2., 1., 0., 2.],
            'constant': [1., 0., 0., 0., 0., 0.]}


def edge_shape(degree, t):
    require(degree in (1, 2), 'Unsupported reference edge degree')
    return ([1-t, t] if degree == 1 else
            [1-3*t+2*t*t, -t+2*t*t, 4*t*(1-t)])


def edge_quadrature(endpoints, degree):
    first, second = endpoints
    length = math.hypot(second[0]-first[0], second[1]-first[1])
    require(length > 0 and math.isfinite(length), 'Invalid reference edge')
    for t, weight in GAUSS:
        x, y = ((1-t)*first[a]+t*second[a] for a in range(2))
        yield x, y, edge_shape(degree, t), weight*length


def edge_operator(endpoints, degree, coefficient, load=None, model='exact'):
    """Endpoint/endpoint/midpoint ordering; zero coefficient is load-only."""
    require(model in ('exact', 'center'), 'Unknown Robin reference model')
    count = degree+1; matrix = [[0.]*count for _ in range(count)]; rhs = [0.]*count
    center = [(endpoints[0][a]+endpoints[1][a])/2 for a in range(2)]
    for x, y, shape, weight in edge_quadrature(endpoints, degree):
        coefficient_value = capacity_at(coefficient, *(center if model == 'center' else (x, y)))
        value = 0. if load is None else load(x, y)
        for i in range(count):
            rhs[i] += weight*shape[i]*value
            for j in range(count):
                matrix[i][j] += weight*coefficient_value*shape[i]*shape[j]
    return matrix, rhs


def boundary_edges(problem, cell):
    corners = 4 if cell['kind'] == 9 else 3
    vertices = cell['points'][:corners]; ox, oy = problem['offset']
    sides = (('left', 0, ox, (-1., 0.)), ('right', 0, ox+1, (1., 0.)),
             ('bottom', 1, oy, (0., -1.)), ('top', 1, oy+1, (0., 1.)))
    for i, first in enumerate(vertices):
        j = (i+1) % corners; second = vertices[j]
        side = next(((name, normal) for name, axis, limit, normal in sides
                     if abs(first[axis]-limit) < 1e-13 and abs(second[axis]-limit) < 1e-13), None)
        if side is not None:
            name = side[0]
            if problem.get('robin_endpoints') and sorted((first, second)) == sorted(problem['robin_endpoints']):
                name = 'singleton_robin'
            yield dict(side=name, normal=side[1], endpoints=(first, second),
                       local=[i, j, 3+i] if cell['kind'] == 22 else [i, j],
                       degree=2 if cell['kind'] == 22 else 1)


def profile(kind, x, y, time=0., rate=-1.):
    p = PROFILES[kind]; factor = math.exp(rate*time)
    u = sum(a*b for a, b in zip(p, (1., x, y, x*x, x*y, y*y)))
    return u*factor, ((p[1]+2*p[3]*x+p[4]*y)*factor,
                      (p[2]+p[4]*x+2*p[5]*y)*factor)


def natural_value(scalar, boundary, normal, x, y, time):
    if not scalar.get('manufactured'):
        return function(boundary['value'], x, y, time)
    u, gradient = profile(scalar['manufactured'], x, y, time, scalar['manufactured_rate'])
    value = bilinear(normal, diffusion_at(scalar['diffusivity'], x, y), gradient)
    if boundary['type'] == 'robin':
        value += capacity_at(boundary['coefficient'], x, y)*u
    return value


def transient_scalar(degree, manufactured=False, kind='affine', natural_only=False):
    scalar = dict(degree=degree, mode='diffusion', diffusivity=copy.deepcopy(TENSOR),
                  capacity=2., reaction=.5, dt=.035, steps=4, boundaries=[
                      dict(region='left', type='dirichlet'),
                      dict(region='bottom', type='neumann'),
                      dict(region='right', type='robin', coefficient=copy.deepcopy(RIGHT)),
                      dict(region='top', type='robin', coefficient=copy.deepcopy(TOP))])
    if manufactured:
        require(not natural_only, 'Natural-only control uses explicit data')
        scalar.update(manufactured=kind, manufactured_rate=-1.)
        return scalar
    require(kind in ('affine', 'constant'), 'Cubic Robin data needs the quadratic MMS oracle')
    scalar.update(initial=polynomial(PROFILES[kind]),
                  source=polynomial([-(3/2)*a for a in PROFILES[kind]], -1.))
    boundaries = {bc['region']: bc for bc in scalar['boundaries']}
    if natural_only:
        require(kind == 'constant', 'Natural-only control has constant exact spatial field')
        for name in ('left', 'bottom', 'top'):
            boundaries[name].clear(); boundaries[name].update(region=name, type='neumann', value=0.)
        boundaries['right']['value'] = polynomial([2., .5, 1.25, 0., 0., 0.], -1.)
    else:
        boundaries['left']['value'] = polynomial(PROFILES[kind], -1.)
        boundaries['bottom']['value'] = polynomial([-5., 0., 0., 0., 0., 0.], -1.)
        # Full g=n.K.grad(u)+alpha*u for u=(1+x+2y) exp(-t).
        # These explicit coefficients are independently checked with Fractions.
        boundaries['right']['value'] = polynomial([7., 2.5, 5.25, .5, 2.25, 2.5], -1.)
        boundaries['top']['value'] = polynomial([6.5, 2.25, 2.75, .75, 1.25, -.5], -1.)
    return scalar


def volume_problem(problem):
    """Convert MMS volume data to explicit polynomials; remove every natural load."""
    reference = copy.deepcopy(problem); scalar = reference['cfg']['scalar2d']
    if scalar.get('manufactured'):
        kind = scalar.pop('manufactured'); rate = scalar.pop('manufactured_rate')
        p = PROFILES[kind]; source = [(2*rate+.5)*a for a in p]
        source[0] -= 6*p[3]+2*p[4]+4*p[5]
        scalar['source'] = polynomial(source, rate)
        scalar['initial'] = polynomial(p)
        for boundary in scalar['boundaries']:
            if boundary['type'] == 'dirichlet':
                boundary['value'] = polynomial(p, rate)
    for boundary in scalar['boundaries']:
        if boundary['type'] != 'dirichlet':
            boundary['value'] = 0.
            if boundary['type'] == 'robin':
                boundary['coefficient'] = 0.
    return reference


def dense_system(problem, dataset, model='exact'):
    system = volume_system(volume_problem(problem), dataset)
    scalar = problem['cfg']['scalar2d']; keys = system['keys']; count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    boundaries = {bc['region']: bc for bc in scalar['boundaries']}
    traces = []; robin_matrix = [[0.]*count for _ in keys]; minimum = math.inf
    for cell in dataset['cells']:
        for edge in boundary_edges(problem, cell):
            boundary = boundaries[edge['side']]
            ids = [positions[tuple(cell['points'][i])] for i in edge['local']]
            traces.append((edge, boundary, ids))
            if boundary['type'] != 'robin':
                continue
            law = boundary['coefficient']
            values = [capacity_at(law, *p[:2]) for p in edge['endpoints']]
            values += [capacity_at(law, x, y) for x, y, _, _ in edge_quadrature(edge['endpoints'], edge['degree'])]
            require(all(value > 0 and math.isfinite(value) for value in values), 'Fixture lacks positive Robin support')
            minimum = min(minimum, *values)
            local, _ = edge_operator(edge['endpoints'], edge['degree'], law, model=model)
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    robin_matrix[row][col] += local[i][j]
                    system['operator'][row][col] += local[i][j]
    require(math.isfinite(minimum), 'Expected at least one Robin edge')
    volume_load = system['load']

    def load(time):
        rhs, source = volume_load(time)
        for edge, boundary, ids in traces:
            if boundary['type'] == 'dirichlet':
                continue
            _, local = edge_operator(edge['endpoints'], edge['degree'], 0.,
                lambda x, y: natural_value(scalar, boundary, edge['normal'], x, y, time))
            for row, value in zip(ids, local):
                rhs[row] += value
        return rhs, source

    def boundary_integrals(values, time):
        exchange = natural = 0.
        for edge, boundary, ids in traces:
            if boundary['type'] == 'dirichlet':
                continue
            for x, y, shape, weight in edge_quadrature(edge['endpoints'], edge['degree']):
                natural += weight*natural_value(scalar, boundary, edge['normal'], x, y, time)
                if boundary['type'] == 'robin':
                    u = sum(n*values[i] for n, i in zip(shape, ids))
                    exchange += weight*capacity_at(boundary['coefficient'], x, y)*u
        return dict(robin_exchange=exchange, natural_load=natural)

    system.update(load=load, boundary_integrals=boundary_integrals,
                  robin_matrix=robin_matrix, minimum_boundary_coefficient=minimum)
    return system


def reference_trajectory(problem, dataset, model='exact'):
    system = dense_system(problem, dataset, model)
    # Inject only our independently assembled matrix/load. Reuse the unchanged
    # endpoint time equations, restoring the helper module immediately afterward.
    with patch.object(diffusion_reference, 'dense_system', return_value=system):
        expected, _ = diffusion_reference.reference_trajectory(problem, dataset)
    return expected, system


def observed_stages(problem, snapshots, system):
    """Reconstruct stage fields/rates from emitted accepted endpoint data."""
    previous = system['initial']; older = None; velocity = [0.]*len(previous)
    scheme = problem['cfg']['time']['scheme']; previous_h = None; time = 0.
    for step, (h, snapshot) in enumerate(zip(TIMESTEPS, snapshots), 1):
        current = [snapshot['fields'][key][0] for key in system['keys']]
        alpha = scheme == 'generalized_alpha' and step > 1
        if alpha:
            rho = problem['cfg']['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            next_velocity = [snapshot['fields'][key][1] for key in system['keys']]
            derivative = [(1-am)*old+am*new for old, new in zip(velocity, next_velocity)]
        else:
            af = 1.
            if scheme == 'bdf2' and step > 1:
                ratio = h/previous_h
                a0, a1, a2 = (1+2*ratio)/(h*(1+ratio)), -(1+ratio)/h, ratio*ratio/(h*(1+ratio))
            else:
                a0, a1, a2 = 1/h, -1/h, 0.
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(current))]
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        yield time+af*h, stage, derivative
        older, previous, velocity, previous_h = previous, current, next_velocity, h
        time += h


def run_transient(runner):
    cases = [('p1-explicit-be-mpi1', SPACES[0], 1, 'be', False, 'affine', False),
             ('p1-explicit-be-mpi2', SPACES[0], 2, 'be', False, 'affine', False),
             ('q1-mms-alpha', SPACES[1], 2, 'generalized_alpha', True, 'affine', False),
             ('q1-explicit-alpha', SPACES[1], 2, 'generalized_alpha', False, 'affine', False),
             ('p2-mms-bdf2', SPACES[2], 2, 'bdf2', True, 'affine', False),
             ('p2-explicit-bdf2', SPACES[2], 2, 'bdf2', False, 'affine', False),
             ('p2-quadratic-mms-bdf2', SPACES[2], 2, 'bdf2', True, 'quadratic', False),
             ('q1-natural-alpha', SPACES[1], 2, 'generalized_alpha', False, 'constant', True)]
    previous_runs = {}
    for label, space, ranks, scheme, manufactured, kind, natural_only in cases:
        scalar = transient_scalar(space[2], manufactured, kind, natural_only)
        problem = make_problem(runner, label, space, scalar, ranks, scheme)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(expected) == len(solved['history']) == 4, 'Expected four accepted steps')
        comparisons = []; diagnostics = []; exchanges = []
        real_stages = list(observed_stages(problem, snapshots, system))
        reference_stages = list(observed_stages(problem, expected, system))
        for actual, target, history, observed, reference in zip(snapshots, expected, solved['history'], real_stages, reference_stages):
            require(abs(history['time']-target['time']) < 1e-14 and
                    abs(history['evaluation_time']-target['evaluation_time']) < 1e-14, 'Accepted/stage time changed')
            require(history['time_order'] == target['time_order'], 'Incorrect time order/startup')
            comparisons.append(dict(time=history['time'], **field_difference(target['fields'], actual['fields'], tolerance)))
            errors = {name: abs(history[name]-target[name]) for name in diagnostic_fields(history, space[2])}
            if space[2] == 1:
                require('stage_boundary_flux' in history, 'Missing stage gradient flux diagnostic')
                errors['stage_boundary_flux'] = abs(history['stage_boundary_flux']-system['flux'](reference[1]))
            require(all(error < 2e-9 for error in errors.values()), f'{label}: independent stage diagnostics differ')
            diagnostics.append(dict(time=history['time'], absolute_errors=errors))
            time, stage, derivative = observed
            boundary = system['boundary_integrals'](stage, time)
            target_boundary = system['boundary_integrals'](reference[1], reference[0])
            error = abs(boundary['robin_exchange']-target_boundary['robin_exchange'])
            require(error < tolerance, 'Reconstructed Robin exchange differs from dense reference')
            entry = dict(time=history['time'], evaluation_time=time, **boundary, reference_exchange=target_boundary['robin_exchange'], absolute_error=error)
            if natural_only:
                rate = sum(matvec(system['mass'], derivative)); sink = sum(matvec(system['reaction'], stage))
                source = system['load'](time)[1]
                balance = rate+sink+boundary['robin_exchange']-source-boundary['natural_load']
                require(abs(balance) < 2e-9, 'All-natural output violates capacity/reaction/Robin weak balance')
                entry.update(capacity_rate=rate, reaction_sink=sink, source_integral=source,
                             weak_exchange_balance=balance,
                             reconstructed_gradient_balance=history['stage_flux_balance'])
            exchanges.append(entry)
        wrong, _ = reference_trajectory(problem, solved['dataset'], 'center')
        sensitivity = trajectory_difference(expected, wrong)
        require(sensitivity > 100*tolerance, 'Fixture cannot distinguish center-sampled Robin matrix')
        peers = {}
        other = {'p1-explicit-be-mpi2': 'p1-explicit-be-mpi1', 'q1-explicit-alpha': 'q1-mms-alpha',
                 'p2-explicit-bdf2': 'p2-mms-bdf2'}.get(label)
        if other:
            peers[other] = [field_difference(a['fields'], b['fields'], tolerance)
                            for a, b in zip(previous_runs[other], snapshots)]
        previous_runs[label] = snapshots
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured, profile=kind,
                      minimum_boundary_coefficient=system['minimum_boundary_coefficient'],
                      comparisons=comparisons, diagnostics=diagnostics, boundary_exchange=exchanges,
                      all_natural_weak_balance=natural_only, peer_comparisons=peers,
                      reference_only_center_matrix_sensitivity=sensitivity)


def steady_scalar(degree, translated=False, singleton=False):
    if singleton:
        return dict(degree=degree, mode='poisson', diffusivity=copy.deepcopy(TENSOR),
                    capacity=1., reaction=0., source=0., initial=0., boundaries=[
                        dict(region='left', type='neumann', value=0.),
                        dict(region='bottom', type='neumann', value=0.),
                        dict(region='top', type='neumann', value=0.),
                        dict(region='right', type='neumann', value=0.),
                        dict(region='singleton_robin', type='robin', coefficient=affine(-.25, -2., 1.),
                             value=polynomial([-.25, -2., 1., 0., 0., 0.]))])
    scalar = transient_scalar(degree)
    scalar.update(mode='poisson', capacity=1., reaction=0., source=0.)
    for boundary in scalar['boundaries']:
        boundary['value']['rate'] = 0.
    if translated:
        boundaries = {bc['region']: bc for bc in scalar['boundaries']}
        boundaries['right'].update(coefficient=affine(-3., 1., .5),
                                   value=polynomial([2., -2., -5.5, 1., 2.5, 1.]))
        boundaries['top'].clear(); boundaries['top'].update(region='top', type='neumann', value=5.)
    return scalar


def singleton_problem(runner, label, space, scalar):
    # Eight triangles keep both partitions active. A distinct tag on exactly
    # one exterior edge guarantees a single owner independently of the cut.
    folder = runner.work/label
    if folder.exists():
        shutil.rmtree(folder)
    path = generate(folder, 2, 'tri', '2.2', False, True)
    mesh = folder/'mesh.msh'; ids, _ = prepare_fixture_mesh(mesh, False)
    lines = mesh.read_text().splitlines(); first = lines.index('$Nodes')
    coordinates = {int(row[0]): tuple(map(float, row[1:]))
                   for row in (line.split() for line in lines[first+2:first+2+int(lines[first+1])])}
    first = lines.index('$Elements'); selected = []
    for i in range(first+2, first+2+int(lines[first+1])):
        row = list(map(int, lines[i].split())); nodes = row[3+row[2]:]
        if row[1] == 1 and all(coordinates[node][0] == 0. and coordinates[node][1] >= .5 for node in nodes):
            row[3] = row[4] = 5; lines[i] = ' '.join(map(str, row)); selected.append(nodes)
    require(len(selected) == 1, 'Expected one left-upper exterior edge')
    first = lines.index('$PhysicalNames'); lines[first+1] = str(int(lines[first+1])+1)
    lines.insert(lines.index('$EndPhysicalNames'), '1 5 "singleton_robin"')
    mesh.write_text('\n'.join(lines)+'\n')
    cfg = json.loads(path.read_text()); cfg.update(mesh=str(mesh.resolve()), scalar2d=scalar)
    path.write_text(json.dumps(cfg, indent=2)+'\n'); partition = folder/'part'
    runner.command([runner.args.executable, '-case', path, '-prepare', partition, '-parts', 2], folder/'prepare.log')
    return dict(label=label, space=space[0], degree=space[2], folder=folder, cfg=cfg, ranks=2,
                partition=partition, ids=ids, dofs=25 if space[2] == 2 else 9, cells=8,
                offset=(0., 0.), robin_endpoints=[coordinates[node] for node in selected[0]])


def run_steady(runner, labels=None):
    cases = [('mixed-affine-patch', MIXED, (0., 0.), False, 2),
             ('translated-p2-boundary-support', SPACES[2], (2., 1.), False, 2),
             ('single-rank-robin-p1', SPACES[0], (0., 0.), True, 2),
             ('single-rank-robin-p2', SPACES[2], (0., 0.), True, 2)]
    for label, space, offset, singleton, n in cases:
        if labels is not None and label not in labels:
            continue
        scalar = steady_scalar(space[2], offset != (0., 0.), singleton)
        problem = (singleton_problem(runner, label, space, scalar) if singleton else
                   make_problem(runner, label, space, scalar, ranks=2, offset=offset, n=n))
        solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
        exact = (lambda x, y: (1., 0., 0.)) if singleton else (lambda x, y: (1+x+2*y, 1., 2.))
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        comparison = field_difference({key: (exact(*point[:2])[0],) for key, point in dataset['points'].items()}, dataset['fields'], tolerance)
        error = norms(dataset, exact)
        require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-8, 'Steady Robin affine patch is not exact')
        dense = solve_dense(system['operator'], system['load'](0)[0], system['essential'](0))
        dense_comparison = field_difference({key: (u,) for key, u in zip(system['keys'], dense)}, dataset['fields'], tolerance)
        values = [dataset['fields'][key][0] for key in system['keys']]
        boundary = system['boundary_integrals'](values, 0.)
        target_exchange = .25 if singleton else 16/3 if offset != (0., 0.) else 46/3
        require(abs(boundary['robin_exchange']-target_exchange) < 2e-9, 'Incorrect actual-output Robin exchange')
        flux = system['flux'](values); require(abs(flux) < 2e-9, 'Steady affine patch has nonzero net gradient flux')
        require(len(solved['history']) == 1 and 'integral' in solved['history'][0], 'Missing steady integral')
        integral = sum(a*b for a, b in zip(system['unit'], values))
        require(abs(solved['history'][0]['integral']-integral) < 2e-9, 'Steady integral diagnostic differs')
        diagnostics = {'integral': abs(solved['history'][0]['integral']-integral)}
        if space[2] == 1:
            for name, target in dict(stage_rate_integral=0., stage_source_integral=0.,
                                     stage_boundary_flux=flux, stage_flux_balance=-flux).items():
                require(name in solved['history'][0], f'Missing steady diagnostic {name}')
                diagnostics[name] = abs(solved['history'][0][name]-target)
                require(diagnostics[name] < 2e-9, f'Steady diagnostic {name} differs')
        kinds = sorted({cell['kind'] for cell in dataset['cells']})
        require(space != MIXED or kinds == [5, 9], 'Mixed fixture lacks one topology')
        support = dict(minimum_boundary_coefficient=system['minimum_boundary_coefficient'])
        if singleton:
            counts = [dict(cells=0, robin_edges=0) for _ in range(2)]
            for cell in dataset['cells']:
                counts[cell['rank']]['cells'] += 1
                counts[cell['rank']]['robin_edges'] += sum(edge['side'] == 'singleton_robin' for edge in boundary_edges(problem, cell))
            require(all(row['cells'] > 0 for row in counts) and
                    sorted(row['robin_edges'] for row in counts) == [0, 1], 'Robin must belong to exactly one active rank')
            balance = boundary['robin_exchange']-boundary['natural_load']
            require(abs(balance) < 2e-9 and abs(integral-1.) < 2e-9, 'Robin anchoring lost the true constant mean')
            support.update(edges_by_rank=counts, weak_exchange_balance=balance,
                           only_robin_rank=next(rank for rank, row in enumerate(counts) if row['robin_edges']))
        if offset != (0., 0.):
            robin = next(bc for bc in scalar['boundaries'] if bc['type'] == 'robin')
            off_edge_value = capacity_at(robin['coefficient'], *offset)
            require(robin['coefficient']['constant'] < 0 and off_edge_value < 0,
                    'Translated law must be negative away from its Robin boundary')
            support.update(nonpositive_intercept=robin['coefficient']['constant'],
                           non_robin_corner=offset, non_robin_corner_value=off_edge_value)
        runner.record(label, ranks=2, cell_types=kinds, physical_offset=offset, comparison=comparison,
                      dense_comparison=dense_comparison, independent_norms=error,
                      diagnostics=diagnostics,
                      boundary_exchange=boundary, expected_exchange=target_exchange,
                      outward_gradient_flux=flux, support=support)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'affine-robin'; runner = Runner(args)
    try:
        run_transient(runner); run_steady(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
