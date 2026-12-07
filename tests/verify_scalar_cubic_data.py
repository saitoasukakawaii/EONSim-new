"""Explicit cubic data checked by independent GL5 FE and endpoint equations.

Only mesh/basis and dense time-equation helpers are reused. The polynomial
evaluator and complete volume/edge loads below are independent of production.
The exact quadratic patch additionally checks the continuous strong equation,
including affine diffusion divergence, reaction and Robin products.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback
from unittest.mock import patch

import verify_scalar_affine_diffusion as time_reference
from verify_scalar_affine_capacity import affine, capacity_at, exterior_traces, region_value, trajectory_difference
from verify_scalar_affine_diffusion import MIXED, bilinear, diffusion_at, make_problem, diagnostic_fields
from verify_scalar_capacity import quadrature, solve_dense
from verify_scalar_materials import Runner, SPACES, accepted_snapshots, field_difference, norms, polynomial, require


POWERS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2),
          (3, 0), (2, 1), (1, 2), (0, 3))
PROFILE = [1., .75, .5, .2, -.15, .4, .35, -.25, .45, -.3]
K = dict(constant=[[3., 1.], [1., 2.]],
         gradient=[[[.5, .125], [.125, .25]], [[.25, -.125], [-.125, .75]]])
QUADRATIC = [1., 1., 2., 1., 1., 2.]
TRANSIENT_SOURCE = [-19.625, -4.875, -10.375, -1., -.75, -3.5, .5, .25, .75, -.5]
RIGHT_LOAD = [7., 10.25, 12.25, 3.625, 5.625, 6.25, .5, 1.75, 2.25, 2.5]


def function(data, x, y, time=0.):
    if isinstance(data, (int, float)):
        return float(data)
    coefficients = data['polynomial']
    require(len(coefficients) in (6, 10), 'Reference expects six or ten polynomial terms')
    return sum(c*x**i*y**j for c, (i, j) in zip(coefficients, POWERS))*math.exp(data.get('rate', 0.)*time)


def transient_scalar(degree):
    return dict(degree=degree, mode='diffusion', diffusivity=copy.deepcopy(K),
                capacity=affine(2., .25, .5), reaction=affine(.5, .75, .25),
                dt=.035, steps=4, initial=polynomial(list(PROFILE)),
                source=polynomial([1.2, .3, -.6, .25, .15, -.1, .7, -.5, .8, -.4], -.9),
                boundaries=[
                    dict(region='left', type='dirichlet', value=polynomial(list(PROFILE), -.7)),
                    dict(region='bottom', type='neumann',
                         value=polynomial([-.5, .2, .1, .3, -.2, .15, -.4, .3, -.2, .5], -.4)),
                    dict(region='right', type='robin', coefficient=affine(2., .5, 1.25),
                         value=polynomial([2., .4, -.3, .2, .1, .3, .6, -.4, .5, -.2], -.8)),
                    dict(region='top', type='robin', coefficient=affine(1.5, .75, -.25),
                         value=polynomial([1., -.3, .2, .4, -.1, .2, -.2, .5, -.3, .7], -.6))])


def quadratic_scalar(degree=2, transient=False):
    scalar = transient_scalar(degree)
    scalar.update(mode='diffusion' if transient else 'poisson', initial=polynomial(QUADRATIC))
    # For the steady case add c*p to the -c*p-div(K grad p)+r*p coefficients.
    source = list(TRANSIENT_SOURCE)
    if not transient:
        capacity_product = [2., 2.25, 4.5, 2.25, 3., 5., .25, .75, 1., 1.]
        source = [a+b for a, b in zip(source, capacity_product)]
    scalar['source'] = polynomial(source, -1. if transient else 0.)
    rate = -1. if transient else 0.
    scalar['boundaries'] = [
        dict(region='left', type='dirichlet', value=polynomial(QUADRATIC, rate)),
        dict(region='bottom', type='dirichlet', value=polynomial(QUADRATIC, rate)),
        dict(region='right', type='robin', coefficient=affine(2., .5, 1.25), value=polynomial(RIGHT_LOAD, rate)),
        dict(region='top', type='neumann', value=polynomial([5., 4.625, 10.375, .5, 1.625, 2.875], rate))]
    return scalar


def dense_system(problem, dataset):
    """Independent physical-coordinate GL5 integration of all supplied data."""
    scalar = problem['cfg']['scalar2d']; keys = sorted(dataset['fields']); count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == count, 'Reference fixture must have distinct coordinates')
    mass = [[0.]*count for _ in keys]; operator = [[0.]*count for _ in keys]
    reaction = [[0.]*count for _ in keys]; unit = [0.]*count
    volume = []; boundary_points = []; boundaries = {b['region']: b for b in scalar['boundaries']}
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        klaw = region_value(problem, cell, 'regions', 'diffusivity')
        claw = region_value(problem, cell, 'capacity_regions', 'capacity')
        rlaw = region_value(problem, cell, 'reaction_regions', 'reaction')
        for x, y, shape, gradients, weight in quadrature(cell):
            k = diffusion_at(klaw, x, y); c = capacity_at(claw, x, y); r = capacity_at(rlaw, x, y)
            volume.append((ids, x, y, shape, weight))
            for i, row in enumerate(ids):
                unit[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    mass[row][col] += weight*c*shape[i]*shape[j]
                    sink = weight*r*shape[i]*shape[j]
                    reaction[row][col] += sink
                    operator[row][col] += weight*bilinear(gradients[i], k, gradients[j])+sink
        for side, normal, x, y, shape, gradients, weight in exterior_traces(problem, cell):
            bc = boundaries[side]; k = diffusion_at(klaw, x, y)
            alpha = capacity_at(bc['coefficient'], x, y) if bc['type'] == 'robin' else 0.
            boundary_points.append((ids, x, y, shape, gradients, weight, normal, bc, k, alpha))
            if alpha:
                for i, row in enumerate(ids):
                    for j, col in enumerate(ids):
                        operator[row][col] += weight*alpha*shape[i]*shape[j]
    require(abs(sum(unit)-1.) < 2e-12, 'Reference fixture area changed')

    def load(time):
        rhs = [0.]*count; source = 0.
        for ids, x, y, shape, weight in volume:
            value = function(scalar['source'], x, y, time); source += weight*value
            for row, n in zip(ids, shape):
                rhs[row] += weight*n*value
        for ids, x, y, shape, _, weight, _, bc, _, _ in boundary_points:
            if bc['type'] != 'dirichlet':
                value = function(bc['value'], x, y, time)
                for row, n in zip(ids, shape):
                    rhs[row] += weight*n*value
        return rhs, source

    def essential(time):
        prescribed = {}; ox, oy = problem['offset']
        for i, key in enumerate(keys):
            x, y = dataset['points'][key][:2]
            for side, distance in (('left', x-ox), ('right', x-ox-1), ('bottom', y-oy), ('top', y-oy-1)):
                bc = boundaries[side]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    prescribed[i] = function(bc['value'], x, y, time)
        return prescribed

    def flux(values):
        return sum(weight*bilinear(normal, k,
                   [sum(g[a]*values[node] for g, node in zip(gradients, ids)) for a in range(2)])
                   for ids, _, _, _, gradients, weight, normal, _, k, _ in boundary_points)

    def boundary_integrals(values, time):
        natural = exchange = 0.
        for ids, x, y, shape, _, weight, _, bc, _, alpha in boundary_points:
            if bc['type'] != 'dirichlet':
                natural += weight*function(bc['value'], x, y, time)
                exchange += weight*alpha*sum(n*values[node] for n, node in zip(shape, ids))
        return dict(natural_load=natural, robin_exchange=exchange)

    initial = [function(scalar['initial'], *dataset['points'][key][:2]) for key in keys]
    return dict(keys=keys, mass=mass, operator=operator, reaction=reaction, unit=unit,
                initial=initial, load=load, essential=essential, flux=flux,
                boundary_integrals=boundary_integrals)


def reference_trajectory(problem, dataset):
    system = dense_system(problem, dataset)
    with patch.object(time_reference, 'dense_system', return_value=system):
        expected, _ = time_reference.reference_trajectory(problem, dataset)
    return expected, system


def truncate_cubic(problem):
    result = copy.deepcopy(problem); scalar = result['cfg']['scalar2d']
    data = [scalar['source'], scalar['initial']]+[b['value'] for b in scalar['boundaries']]
    for value in data:
        if isinstance(value, dict):
            value['polynomial'] = value['polynomial'][:6]
    return result


def run_transient(runner):
    cases = [('p1-be-mpi1', SPACES[0], 1, 'be'), ('p1-be-mpi2', SPACES[0], 2, 'be'),
             ('q1-alpha', SPACES[1], 2, 'generalized_alpha'), ('mixed-bdf2', MIXED, 2, 'bdf2'),
             ('p2-bdf2', SPACES[2], 2, 'bdf2'), ('p2-alpha', SPACES[2], 2, 'generalized_alpha')]
    peers = {}
    for label, space, ranks, scheme in cases:
        problem = make_problem(runner, label, space, transient_scalar(space[2]), ranks, scheme)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(expected) == len(solved['history']) == 4, 'Expected four accepted states')
        comparisons = []; diagnostics = []
        for actual, target, history in zip(snapshots, expected, solved['history']):
            require(abs(history['time']-target['time']) < 1e-14 and
                    abs(history['evaluation_time']-target['evaluation_time']) < 1e-14 and
                    history['time_order'] == target['time_order'], 'Endpoint/stage/order semantics changed')
            comparisons.append(field_difference(target['fields'], actual['fields'], tolerance))
            errors = {name: abs(history[name]-target[name]) for name in diagnostic_fields(history, space[2])}
            require(all(value < 2e-9 for value in errors.values()), 'Cubic load diagnostics differ from independent FE')
            diagnostics.append(errors)
        wrong, _ = reference_trajectory(truncate_cubic(problem), solved['dataset'])
        sensitivity = trajectory_difference(expected, wrong)
        require(sensitivity > 1000*tolerance, 'Fixture fails to detect truncated cubic data')
        peer = []
        if label == 'p1-be-mpi2':
            peer = [field_difference(a['fields'], b['fields'], tolerance) for a, b in zip(peers['p1-be-mpi1'], snapshots)]
        peers[label] = snapshots
        runner.record(label, ranks=ranks, scheme=scheme, comparisons=comparisons, diagnostics=diagnostics,
                      truncated_cubic_reference_sensitivity=sensitivity, mpi_comparisons=peer,
                      cell_types=sorted({cell['kind'] for cell in solved['dataset']['cells']}))


def run_exact_patch(runner):
    problem = make_problem(runner, 'p2-quadratic-explicit-cubic-patch', SPACES[2], quadratic_scalar(), 2)
    solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
    exact = lambda x, y: (1+x+2*y+x*x+x*y+2*y*y, 1+2*x+y, 2+x+4*y)
    comparison = field_difference({key: (exact(*point[:2])[0],) for key, point in dataset['points'].items()},
                                  dataset['fields'], 2e-8)
    error = norms(dataset, exact)
    require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-8, 'Explicit cubic data failed exact P2 quadratic patch')
    dense = solve_dense(system['operator'], system['load'](0.)[0], system['essential'](0.))
    independent = field_difference({key: (value,) for key, value in zip(system['keys'], dense)}, dataset['fields'], 2e-8)
    integral = solved['history'][0]['integral']; require(abs(integral-15/4) < 2e-9, 'Exact quadratic integral differs')
    runner.record(problem['label'], ranks=2, manufactured=False, comparison=comparison,
                  independent_dense_comparison=independent, independent_norms=error,
                  integral=integral, expected_integral=15/4)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'cubic-data'; runner = Runner(args)
    try:
        run_transient(runner); run_exact_patch(runner); runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
