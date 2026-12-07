"""Regional explicit sources checked by independent GL5 finite elements.

Source selection uses the geometry of this known two-layer fixture, independently
of production physical-tag lookup. Reused dense matrices contain no source;
regional loads are integrated here and advanced with endpoint time equations.
Only P2 reproduces the piecewise quadratic continuous solution exactly.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback
from unittest.mock import patch

import verify_scalar_affine_diffusion as time_reference
from verify_scalar_affine_capacity import affine, region_value, trajectory_difference
from verify_scalar_affine_diffusion import MIXED, make_problem
from verify_scalar_affine_robin import observed_stages
from verify_scalar_capacity import basis, matvec, quadrature, solve_dense
from verify_scalar_cubic_data import (POWERS, dense_system as common_dense_system,
                                      function, transient_scalar as cubic_scalar)
from verify_scalar_materials import (GAUSS, Runner, SPACES, accepted_snapshots,
                                     field_difference, norms, polynomial, require)


def steady_scalar(degree):
    # K overrides the LEFT region; source overrides the RIGHT region.
    return dict(degree=degree, mode='poisson', diffusivity=2., regions={'domain': 1.},
                capacity=1., reaction=0., initial=0., source=2.,
                source_regions={'right_material': 6.}, boundaries=[
                    dict(region='left', type='dirichlet', value=0.),
                    dict(region='right', type='dirichlet', value=0.),
                    dict(region='bottom', type='neumann', value=0.),
                    dict(region='top', type='neumann', value=0.)])


def exact_layered(x, y):
    return ((7*x/6-x*x, 7/6-2*x, 0.) if x < .5 else
            (19*x/12-1.5*x*x-1/12, 19/12-3*x, 0.))


def transient_scalar(degree, insulated=False):
    scalar = cubic_scalar(degree)
    scalar.update(source=polynomial([.3, -.2, .1, 0., 0., 0.], -1.4),
                  source_regions={
                      'domain': polynomial([1.6, .4, -.2, .3, .1, -.15, .8, -.35, .25, .55], -.7),
                      '20': polynomial([-1.1, .25, -.6, -.1, .2, .15, -.45, .65, -.75, .3], .9)},
                  regions={'domain': [[1.5, .2], [.2, 2.5]]},
                  capacity_regions={'right_material': affine(4., -.4, .6)})
    if insulated:
        scalar['reaction'] = 0.
        scalar['boundaries'] = [dict(region=side, type='neumann', value=0.)
                                for side in ('left', 'right', 'bottom', 'top')]
    return scalar


def rectangle_integral(data, x0, x1, y0=0., y1=1., time=0.):
    """Closed polynomial moments, independent of numerical quadrature."""
    if isinstance(data, (int, float)):
        return data*(x1-x0)*(y1-y0)
    value = sum(c*(x1**(i+1)-x0**(i+1))/(i+1)*(y1**(j+1)-y0**(j+1))/(j+1)
                for c, (i, j) in zip(data['polynomial'], POWERS))
    return value*math.exp(data.get('rate', 0.)*time)


def source_integral(problem, time):
    scalar = problem['cfg']['scalar2d']; ox, oy = problem['offset']
    overrides = scalar.get('source_regions', {})
    left = overrides.get('domain', overrides.get('10', scalar['source']))
    right = overrides.get('right_material', overrides.get('20', scalar['source']))
    return (rectangle_integral(left, ox, ox+.5, oy, oy+1., time)+
            rectangle_integral(right, ox+.5, ox+1., oy, oy+1., time))


def dense_system(problem, dataset):
    zero_source = copy.deepcopy(problem)
    zero_source['cfg']['scalar2d']['source'] = 0.
    system = common_dense_system(zero_source, dataset)
    natural_load = system['load']; count = len(system['keys'])
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(system['keys'])}
    volume = []
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        law = region_value(problem, cell, 'source_regions', 'source')
        volume.extend((ids, x, y, shape, weight, law)
                      for x, y, shape, _, weight in quadrature(cell))

    def load(time):
        rhs, _ = natural_load(time); source = 0.
        require(len(rhs) == count, 'Independent load size changed')
        for ids, x, y, shape, weight, law in volume:
            value = function(law, x, y, time); source += weight*value
            for row, n in zip(ids, shape):
                rhs[row] += weight*n*value
        return rhs, source

    system['load'] = load
    return system


def reference_trajectory(problem, dataset):
    system = dense_system(problem, dataset)
    with patch.object(time_reference, 'dense_system', return_value=system):
        expected, _ = time_reference.reference_trajectory(problem, dataset)
    return expected, system


def interface_conormal(dataset):
    errors = []; lengths = {10: 0., 20: 0.}; integrals = {10: 0., 20: 0.}
    for cell in dataset['cells']:
        refs = ((0., 0.), (1., 0.), (0., 1.)); corners = cell['points'][:3]
        tag = 10 if sum(p[0] for p in corners)/3 < .5 else 20
        k = 1. if tag == 10 else 2.
        for i, first in enumerate(corners):
            j = (i+1) % 3; second = corners[j]
            if abs(first[0]-.5) > 1e-13 or abs(second[0]-.5) > 1e-13:
                continue
            length = math.hypot(second[0]-first[0], second[1]-first[1])
            for t, weight in GAUSS:
                r, s = ((1-t)*refs[i][axis]+t*refs[j][axis] for axis in range(2))
                _, _, _, gradients, _ = basis(cell, r, s)
                conormal = k*sum(g[0]*u for g, u in zip(gradients, cell['values']))
                errors.append(abs(conormal-1/6))
                lengths[tag] += weight*length; integrals[tag] += weight*length*conormal
    require(all(abs(length-1.) < 2e-12 for length in lengths.values()), 'Missing material interface trace')
    require(max(errors) < 2e-8, 'P2 interface conormal differs from 1/6')
    return dict(samples=len(errors), max_abs=max(errors), side_integrals=integrals, expected=1/6)


def run_steady(runner):
    for space in (SPACES[0], SPACES[1], MIXED, SPACES[2]):
        problem = make_problem(runner, 'layered-'+space[0], space, steady_scalar(space[2]), layered=True)
        solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
        rhs, source = system['load'](0.)
        values = solve_dense(system['operator'], rhs, system['essential'](0.))
        comparison = field_difference({key: (value,) for key, value in zip(system['keys'], values)},
                                      dataset['fields'], 2e-8 if space[2] == 2 else 2e-9)
        integral = sum(w*u for w, u in zip(system['unit'], values))
        require(abs(solved['history'][0]['integral']-integral) < 2e-9, 'Layered FE integral differs')
        require(abs(source-4.) < 2e-12 and source_integral(problem, 0.) == 4., 'Layered source integral differs')
        error = norms(dataset, exact_layered); exact_checks = {}
        if space[2] == 1:
            require(abs(solved['history'][0]['stage_source_integral']-4.) < 2e-12,
                    'Reported regional source integral differs')
        else:
            nodal = field_difference({key: (exact_layered(*point[:2])[0],)
                                      for key, point in dataset['points'].items()}, dataset['fields'], 2e-8)
            require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-8, 'P2 layered quadratic is not exact')
            require(abs(integral-7/32) < 2e-9, 'P2 continuous integral differs from 7/32')
            interface_values = [dataset['fields'][key][0] for key, p in dataset['points'].items() if abs(p[0]-.5) < 1e-13]
            require(interface_values and max(abs(value-1/3) for value in interface_values) < 2e-8,
                    'P2 interface value differs from 1/3')
            exact_checks = dict(nodal=nodal, interface_conormal=interface_conormal(dataset))
        kinds = sorted({cell['kind'] for cell in dataset['cells']})
        require(space != MIXED or kinds == [5, 9], 'Mixed fixture lacks one topology')
        runner.record(problem['label'], ranks=2, cell_types=kinds, dense_comparison=comparison,
                      source_integral=source, integral=solved['history'][0]['integral'],
                      reference_discrete_integral=integral, continuous_integral=7/32,
                      continuous_norms=error, exact_p2=exact_checks)


def run_balanced_neumann(runner):
    scalar = steady_scalar(1)
    scalar.update(diffusivity=1., regions={}, source_regions={'20': -2.})
    scalar['boundaries'] = [dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')]
    problem = make_problem(runner, 'p1-balanced-pure-neumann', SPACES[0], scalar, layered=True)
    solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
    rhs, source = system['load'](0.)
    require(abs(source) < 2e-12 and abs(sum(rhs)) < 2e-12, 'Signed source fixture is incompatible')
    values = solve_dense(system['operator'], rhs, {0: 0.})
    shift = sum(w*u for w, u in zip(system['unit'], values))/sum(system['unit'])
    values = [u-shift for u in values]
    comparison = field_difference({key: (value,) for key, value in zip(system['keys'], values)},
                                  dataset['fields'], 2e-9)
    mean = sum(w*dataset['fields'][key][0] for w, key in zip(system['unit'], system['keys']))
    require(abs(mean) < 2e-9 and max(values)-min(values) > .1, 'Nullspace normalization lost the nonconstant solution')
    require(abs(solved['history'][0]['stage_source_integral']) < 2e-12, 'Signed source diagnostic is incompatible')
    runner.record(problem['label'], ranks=2, dense_comparison=comparison,
                  source_integral=source, physical_mean=mean, field_range=max(values)-min(values))


def counterfactual(problem, kind):
    result = copy.deepcopy(problem); scalar = result['cfg']['scalar2d']
    if kind == 'fallback-only':
        scalar['source_regions'] = {}
    else:
        for law in scalar['source_regions'].values():
            if kind == 'shared-rate':
                law['rate'] = scalar['source']['rate']
            elif kind == 'truncated-cubic':
                law['polynomial'] = law['polynomial'][:6]
            else:
                raise ValueError(kind)
    return result


def run_transient(runner):
    cases = [('p1-be-mpi1', SPACES[0], 1, 'be', True), ('p1-be-mpi2', SPACES[0], 2, 'be', True),
             ('q1-alpha', SPACES[1], 2, 'generalized_alpha', True),
             ('mixed-bdf2', MIXED, 2, 'bdf2', False), ('p2-bdf2', SPACES[2], 2, 'bdf2', False)]
    peers = {}
    for label, space, ranks, scheme, insulated in cases:
        problem = make_problem(runner, label, space, transient_scalar(space[2], insulated), ranks, scheme, layered=True)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(expected) == len(solved['history']) == 4, 'Expected four accepted states')
        comparisons = []; diagnostics = []; balances = []
        for actual, target, history, observed in zip(snapshots, expected, solved['history'],
                                                    observed_stages(problem, snapshots, system)):
            require(abs(history['time']-target['time']) < 1e-14 and
                    abs(history['evaluation_time']-target['evaluation_time']) < 1e-14 and
                    history['time_order'] == target['time_order'], 'Endpoint/stage/order semantics changed')
            comparisons.append(field_difference(target['fields'], actual['fields'], tolerance))
            names = ['integral']
            if space[2] == 1:
                names += ['stage_rate_integral', 'stage_source_integral', 'stage_flux_balance']
                if 'stage_reaction_integral' in history:
                    names.append('stage_reaction_integral')
            require(all(name in history for name in names), 'Missing scalar diagnostic')
            errors = {name: abs(history[name]-target[name]) for name in names}
            time, stage, derivative = observed
            exact_source = source_integral(problem, time)
            errors['closed_source_moment'] = abs(target['stage_source_integral']-exact_source)
            require(all(value < 2e-9 for value in errors.values()), 'Regional source stage diagnostics differ')
            diagnostics.append(errors)
            if insulated:
                rate = sum(matvec(system['mass'], derivative)); balance = rate-exact_source
                require(abs(balance) < 2e-9, 'Emitted states violate the regional source/storage balance')
                values = [actual['fields'][key][0] for key in system['keys']]
                balances.append(dict(evaluation_time=time, stored_quantity=sum(matvec(system['mass'], values)),
                                     capacity_rate=rate, source_integral=exact_source, residual=balance))
        sensitivity = {}
        for kind in ('fallback-only', 'shared-rate', 'truncated-cubic'):
            wrong, _ = reference_trajectory(counterfactual(problem, kind), solved['dataset'])
            sensitivity[kind] = trajectory_difference(expected, wrong)
            require(sensitivity[kind] > 100*tolerance, f'Fixture cannot detect {kind} regional sources')
        mpi = []
        if label == 'p1-be-mpi2':
            mpi = [field_difference(a['fields'], b['fields'], tolerance)
                   for a, b in zip(peers['p1-be-mpi1'], snapshots)]
        peers[label] = snapshots
        runner.record(label, ranks=ranks, scheme=scheme, comparisons=comparisons,
                      diagnostics=diagnostics, storage_balances=balances,
                      reference_only_sensitivity=sensitivity, mpi_comparisons=mpi,
                      cell_types=sorted({cell['kind'] for cell in solved['dataset']['cells']}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'source-regions'; runner = Runner(args)
    try:
        run_steady(runner); run_balanced_neumann(runner); run_transient(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
