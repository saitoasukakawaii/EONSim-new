"""Time-dependent reaction checked by GL5 FE and endpoint time equations.

Reaction matrices are rebuilt in the independent reference at every common
stage. No production interpolation, assembly or time-stepping code is called.
Closed scalar recurrences and polynomial moments qualify this oracle separately.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_affine_capacity import affine, capacity_at, exterior_traces, region_value
from verify_scalar_affine_diffusion import MIXED, bilinear, diffusion_at, divergence, make_problem
from verify_scalar_capacity import matvec, quadrature, solve_dense
from verify_scalar_cubic_data import transient_scalar as cubic_scalar
from verify_scalar_materials import Runner, SPACES, field_difference, polynomial, require
from verify_scalar_time_series import (effective_events as load_events, function, series_factor, series_integral,
    step_schedule as load_schedule, tabulated, trajectory_gap, verify_trajectory)


LEFT_TABLE = ((0., 0.), (.07, 1.4), (.19, .3), (.23, .7))
RIGHT_TABLE = ((0., 1.6), (.12, 0.), (.25, 0.))


def reaction_law(constant, gradient, samples):
    result = dict(constant=constant, time_series=[list(pair) for pair in samples])
    if gradient is not None:
        result['gradient'] = list(gradient)
    return result


def reaction_at(law, x, y, time):
    if isinstance(law, (int, float)):
        return float(law)
    gx, gy = law.get('gradient', (0., 0.))
    value = law['constant']+gx*x+gy*y
    return value*series_factor(law['time_series'], time) if 'time_series' in law else value


def effective_events(config):
    events = set(load_events(config)); scalar = config['scalar2d']
    if scalar['mode'] == 'diffusion':
        end = scalar['dt']*scalar['steps']
        laws = [scalar.get('reaction', 0.), *scalar.get('reaction_regions', {}).values()]
        events.update(time for law in laws if isinstance(law, dict)
                      for time, _ in law.get('time_series', []) if 0 < time < end)
    return sorted(events)


def step_schedule(config):
    scheduled = copy.deepcopy(config)
    scheduled.setdefault('time_control', {})['events'] = effective_events(config)
    return load_schedule(scheduled)


def transient_scalar(degree, insulated=False, manufactured=False):
    scalar = cubic_scalar(degree)
    scalar.update(dt=.04, steps=8,
                  reaction=reaction_law(.5, (.75, .25), LEFT_TABLE),
                  reaction_regions={'right_material': reaction_law(1.5, (-.25, .5), RIGHT_TABLE)},
                  capacity_regions={'20': affine(3., -.25, .4)},
                  source=tabulated([1.2, .3, -.6, .25, .15, -.1, .7, -.5, .8, -.4],
                                   ((0., .6), (.17, 1.1), (.6, .8))),
                  source_regions={'20': polynomial([-.9, .2, -.5, .1, -.2, .3, -.6, .5, -.7, .4], -.35)})
    if insulated:
        scalar['regions'] = {'domain': [[1.5, .2], [.2, 2.5]]}
        scalar['boundaries'] = [dict(region=side, type='neumann', value=0.)
                                for side in ('left', 'right', 'bottom', 'top')]
    if manufactured:
        scalar.update(manufactured='quadratic', manufactured_rate=-.6)
        for key in ('source', 'source_regions', 'initial'):
            scalar.pop(key)
        for bc in scalar['boundaries']:
            bc.pop('value')
    return scalar


def exact_profile(x, y, time, rate):
    factor = math.exp(rate*time)
    return ((1+x+2*y+x*x+2*y*y)*factor, ((1+2*x)*factor, (2+4*y)*factor),
            (2*factor, 0., 4*factor))


def dense_system(problem, dataset):
    """Independent GL5 mass, static K/Robin, dynamic R and explicit/MMS loads."""
    scalar = problem['cfg']['scalar2d']; keys = sorted(dataset['fields']); count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == count, 'Reference coordinates must identify every DoF')
    mass = [[0.]*count for _ in keys]; stiffness = [[0.]*count for _ in keys]; unit = [0.]*count
    volume = []; traces = []; boundaries = {bc['region']: bc for bc in scalar['boundaries']}
    manufactured = bool(scalar.get('manufactured')); rate = scalar.get('manufactured_rate', 0.)
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        klaw = region_value(problem, cell, 'regions', 'diffusivity')
        claw = region_value(problem, cell, 'capacity_regions', 'capacity')
        rlaw = region_value(problem, cell, 'reaction_regions', 'reaction')
        source = None if manufactured else region_value(problem, cell, 'source_regions', 'source')
        for x, y, shape, gradients, weight in quadrature(cell):
            k = diffusion_at(klaw, x, y); c = capacity_at(claw, x, y)
            volume.append((ids, x, y, shape, weight, rlaw, source, c, k, divergence(klaw)))
            for i, row in enumerate(ids):
                unit[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    mass[row][col] += weight*c*shape[i]*shape[j]
                    stiffness[row][col] += weight*bilinear(gradients[i], k, gradients[j])
        for side, normal, x, y, shape, gradients, weight in exterior_traces(problem, cell):
            bc = boundaries[side]; k = diffusion_at(klaw, x, y)
            alpha = capacity_at(bc['coefficient'], x, y) if bc['type'] == 'robin' else 0.
            traces.append((ids, x, y, shape, gradients, weight, normal, bc, k, alpha))
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    stiffness[row][col] += weight*alpha*shape[i]*shape[j]
    require(abs(sum(unit)-1.) < 2e-12, 'Reference unit-domain area changed')

    def reaction(time):
        matrix = [[0.]*count for _ in keys]
        for ids, x, y, shape, weight, law, *_ in volume:
            value = reaction_at(law, x, y, time)
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    matrix[row][col] += weight*value*shape[i]*shape[j]
        return matrix

    def reaction_integral(values, time):
        return sum(weight*reaction_at(law, x, y, time)*sum(n*values[row] for row, n in zip(ids, shape))
                   for ids, x, y, shape, weight, law, *_ in volume)

    def load(time):
        rhs = [0.]*count; total = 0.
        for ids, x, y, shape, weight, rlaw, source, c, k, div in volume:
            if manufactured:
                u, gradient, hessian = exact_profile(x, y, time, rate)
                value = ((c*rate if scalar['mode'] == 'diffusion' else 0.)+reaction_at(rlaw, x, y, time))*u
                value -= k[0][0]*hessian[0]+2*k[0][1]*hessian[1]+k[1][1]*hessian[2]
                value -= sum(a*b for a, b in zip(div, gradient))
            else:
                value = function(source, x, y, time)
            total += weight*value
            for row, n in zip(ids, shape):
                rhs[row] += weight*n*value
        for ids, x, y, shape, _, weight, normal, bc, k, alpha in traces:
            if bc['type'] == 'dirichlet':
                continue
            if manufactured:
                u, gradient, _ = exact_profile(x, y, time, rate)
                value = bilinear(normal, k, gradient)+alpha*u
            else:
                value = function(bc['value'], x, y, time)
            for row, n in zip(ids, shape):
                rhs[row] += weight*n*value
        return rhs, total

    def essential(time):
        values = {}; ox, oy = problem['offset']
        for i, key in enumerate(keys):
            x, y = dataset['points'][key][:2]
            for side, distance in (('left', x-ox), ('right', x-ox-1), ('bottom', y-oy), ('top', y-oy-1)):
                bc = boundaries[side]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    values[i] = exact_profile(x, y, time, rate)[0] if manufactured else function(bc['value'], x, y, time)
        return values

    def flux(values):
        return sum(weight*bilinear(normal, k,
                   [sum(g[a]*values[row] for g, row in zip(gradients, ids)) for a in range(2)])
                   for ids, _, _, _, gradients, weight, normal, _, k, _ in traces)

    initial = [(exact_profile(*dataset['points'][key][:2], 0., rate)[0] if manufactured
                else function(scalar['initial'], *dataset['points'][key][:2])) for key in keys]
    return dict(keys=keys, mass=mass, stiffness=stiffness, reaction=reaction, unit=unit,
                initial=initial, load=load, essential=essential, flux=flux,
                reaction_integral=reaction_integral)


def advance(config, system, reaction_at_endpoint=False, frozen_reaction=False, restart_events=True,
            reaction_at_previous=False, reaction_in_history=False):
    """Endpoint equations use the same R(t_stage) on both alpha stage parts."""
    mass = system['mass']; keys = system['keys']; previous = system['initial']
    older = None; velocity = [0.]*len(keys); previous_h = None; ready = False; results = []
    scheme = config['time']['scheme']
    for interval in step_schedule(config):
        h = interval['h']; start = interval['start']; end = interval['time']
        alpha = scheme == 'generalized_alpha' and ready
        if alpha:
            rho = config['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho); gamma = .5+am-af
        else:
            af = 1.
        stage_time = start+af*h
        matrix_time = (0. if frozen_reaction else start if reaction_at_previous
                       else end if reaction_at_endpoint else stage_time)
        reaction = system['reaction'](matrix_time)
        operator = [[k+r for k, r in zip(kr, rr)] for kr, rr in zip(system['stiffness'], reaction)]
        # Reference-only fault: contaminate the historical capacity but leave
        # the current matrix unchanged. The correct history contains only M(c).
        history_mass = ([[m+r for m, r in zip(mr, rr)] for mr, rr in zip(mass, reaction)]
                        if reaction_in_history else mass)
        load, source = system['load'](stage_time)
        if alpha:
            leading = am/(gamma*h)
            matrix = [[leading*m+af*k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f+leading*mu-(1-af)*ku+(am/gamma-1)*mv for f, mu, ku, mv in
                   zip(load, matvec(history_mass, previous), matvec(operator, previous), matvec(history_mass, velocity))]
            order = 2
        else:
            if scheme == 'bdf2' and previous_h is not None:
                ratio = h/previous_h
                a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h; a2 = ratio*ratio/(h*(1+ratio)); order = 2
            else:
                a0, a1, a2, order = 1/h, -1/h, 0., 1
            matrix = [[a0*m+k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f-a1*mu-a2*mo for f, mu, mo in
                   zip(load, matvec(history_mass, previous),
                       matvec(history_mass, older) if older is not None else [0.]*len(keys))]
        current = solve_dense(matrix, rhs, system['essential'](end))
        if alpha:
            next_velocity = [(u-v)/(gamma*h)-(1-gamma)/gamma*d for u, v, d in zip(current, previous, velocity)]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
        else:
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        rate = sum(matvec(mass, derivative)); sink = system['reaction_integral'](stage, stage_time)
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        results.append(dict(time=end, accepted_dt=h, evaluation_time=stage_time, time_order=order,
                            event=interval['event'], fields=fields,
                            integral=sum(w*u for w, u in zip(system['unit'], current)),
                            stage_rate_integral=rate, stage_source_integral=source,
                            stage_reaction_integral=sink,
                            stage_flux_balance=rate-source-system['flux'](stage)+sink))
        older, previous, velocity, previous_h, ready = previous, current, next_velocity, h, True
        if interval['event'] and restart_events:
            previous_h = None; ready = False
    return results


def reference_trajectory(problem, dataset, **options):
    system = dense_system(problem, dataset)
    return advance(problem['cfg'], system, **options), system


def storage_balances(config, snapshots, system):
    """Integrate actual emitted endpoints/rates; never substitute reference fields."""
    keys = system['keys']; mass = system['mass']; previous = system['initial']; older = None
    velocity = [0.]*len(keys); previous_h = None; ready = False; records = []
    scheme = config['time']['scheme']
    for interval, snapshot in zip(step_schedule(config), snapshots):
        h = interval['h']; current = [snapshot['fields'][key][0] for key in keys]
        if scheme == 'generalized_alpha' and ready:
            rho = config['time']['rho_infinity']; am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            next_velocity = [snapshot['fields'][key][1] for key in keys]
            derivative = [(1-am)*old+am*new for old, new in zip(velocity, next_velocity)]
        else:
            af = 1.
            if scheme == 'bdf2' and previous_h is not None:
                ratio = h/previous_h
                a0, a1, a2 = (1+2*ratio)/(h*(1+ratio)), -(1+ratio)/h, ratio*ratio/(h*(1+ratio))
            else:
                a0, a1, a2 = 1/h, -1/h, 0.
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        time = interval['start']+af*h
        rate = sum(matvec(mass, derivative)); sink = system['reaction_integral'](stage, time)
        source = system['load'](time)[1]; residual = rate+sink-source
        require(abs(residual) < 2e-9, 'Emitted endpoints violate time-dependent reaction/storage balance')
        records.append(dict(time=interval['time'], evaluation_time=time,
                            stored_quantity=sum(matvec(mass, current)), capacity_rate=rate,
                            reaction_sink=sink, source_integral=source, residual=residual))
        older, previous, velocity, previous_h, ready = previous, current, next_velocity, h, True
        if interval['event']:
            previous_h = None; ready = False
    return records


def run_transient(runner):
    cases = [('p1-be-mpi1', SPACES[0], 1, 'be', True, False),
             ('p1-be-mpi2', SPACES[0], 2, 'be', True, False),
             ('q1-alpha', SPACES[1], 2, 'generalized_alpha', True, False),
             ('mixed-bdf2', MIXED, 2, 'bdf2', True, False),
             ('p2-alpha', SPACES[2], 2, 'generalized_alpha', False, False),
             ('q1-mms-alpha', SPACES[1], 2, 'generalized_alpha', False, True),
             ('p2-mms-bdf2', SPACES[2], 2, 'bdf2', False, True)]
    peers = {}
    for label, space, ranks, scheme, insulated, manufactured in cases:
        scalar = transient_scalar(space[2], insulated, manufactured)
        if space == SPACES[0]:
            # Both regions are zero at t=0: a once-at-start activity decision
            # must not suppress the later reaction operator on either rank.
            scalar['reaction_regions']['right_material']['time_series'] = [[0., 0.], [.12, 1.6], [.25, 0.]]
        problem = make_problem(runner, label, space, scalar, ranks, scheme, layered=True)
        problem['cfg']['time_control']['events'] = [.17, .23]
        events = [.07, .12, .17, .19, .23, .25]
        require(effective_events(problem['cfg']) == events, 'Reaction/load/user event union changed')
        solved = runner.solve(problem); expected, system = reference_trajectory(problem, solved['dataset'])
        snapshots, comparisons, diagnostics = verify_trajectory(problem, solved, expected)
        require(space[2] == 2 or all('stage_reaction_integral' in row for row in solved['history']),
                'Missing time-dependent stage reaction diagnostic')
        times = [row['time'] for row in solved['history']]
        require(all(any(abs(time-event) < 2e-14 for time in times) for event in events), 'Reaction knot was crossed')
        require(times[-1] > .25 and series_factor(LEFT_TABLE, times[-1]) == .7 and
                series_factor(RIGHT_TABLE, times[-1]) == 0., 'Reaction tail was not sampled')
        sensitivity = {}
        for name, options in [('reaction_frozen_at_zero', dict(frozen_reaction=True)),
                              ('reaction_at_previous_time', dict(reaction_at_previous=True)),
                              ('reaction_in_capacity_history', dict(reaction_in_history=True))]+(
                [('reaction_at_endpoint', dict(reaction_at_endpoint=True))] if scheme == 'generalized_alpha' else []):
            wrong = advance(problem['cfg'], system, **options)
            sensitivity[name] = trajectory_gap(expected, wrong)
            require(sensitivity[name] > 2e-6, f'Fixture cannot detect {name}')
        if scheme != 'be':
            wrong = advance(problem['cfg'], system, restart_events=False)
            sensitivity['event_restart_omitted'] = trajectory_gap(expected, wrong)
            require(sensitivity['event_restart_omitted'] > 2e-6, 'Fixture cannot detect lost event restart')
        mpi = []
        if label == 'p1-be-mpi2':
            mpi = [field_difference(a['fields'], b['fields'], 2e-9)
                   for a, b in zip(peers['p1-be-mpi1'], snapshots)]
        peers[label] = snapshots
        balance = storage_balances(problem['cfg'], snapshots, system) if insulated else []
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured, events=events,
                      initial_region_reactions=[reaction_at(scalar['reaction'], .25, .5, 0.),
                                                reaction_at(scalar['reaction_regions']['right_material'], .75, .5, 0.)],
                      endpoints=times, orders=[row['time_order'] for row in solved['history']],
                      comparisons=comparisons, diagnostics=diagnostics, storage_balances=balance,
                      reference_only_sensitivity=sensitivity, mpi_comparisons=mpi,
                      cell_types=sorted({cell['kind'] for cell in solved['dataset']['cells']}))


def steady_scalar(degree, zero_at_origin):
    scalar = dict(degree=degree, mode='poisson', diffusivity=1., capacity=1., initial=0.,
                  boundaries=[dict(region=side, type='neumann', value=0.)
                              for side in ('left', 'right', 'bottom', 'top')])
    if zero_at_origin:
        scalar.update(reaction=reaction_law(.9, (.4, .1), ((0., 0.), (.12, 1.5))),
                      source=2., source_regions={'20': -2.})
    else:
        scalar.update(reaction=reaction_law(2., (.5, .25), ((0., 2.), (.05, 0.))),
                      source=polynomial([8., 2., 1., 0., 0., 0.]))
    return scalar


def run_steady(runner):
    for space, zero in ((SPACES[0], True), (SPACES[2], False)):
        problem = make_problem(runner, 'steady-origin-'+('zero' if zero else 'positive'),
                               space, steady_scalar(space[2], zero), layered=True)
        solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
        reaction = system['reaction'](0.)
        matrix = [[k+r for k, r in zip(kr, rr)] for kr, rr in zip(system['stiffness'], reaction)]
        rhs, source = system['load'](0.)
        values = solve_dense(matrix, rhs, {0: 0.} if zero else {})
        if zero:
            shift = sum(w*u for w, u in zip(system['unit'], values))/sum(system['unit'])
            values = [u-shift for u in values]
        comparison = field_difference({key: (value,) for key, value in zip(system['keys'], values)},
                                      dataset['fields'], 2e-8 if space[2] == 2 else 2e-9)
        actual = [dataset['fields'][key][0] for key in system['keys']]
        integral = sum(w*u for w, u in zip(system['unit'], actual))
        require(len(solved['history']) == 1 and solved['history'][0]['time'] == 0., 'Steady reaction advanced time')
        require(abs(integral-(0. if zero else 2.)) < 2e-9, 'Steady nullspace did not use reaction at t=0')
        if not zero:
            require(max(abs(u-2.) for u in actual) < 2e-8, 'Positive origin reaction failed exact constant state')
        runner.record(problem['label'], ranks=2, reaction_zero_at_origin=zero,
                      comparison=comparison, integral=integral, source_integral=source,
                      reaction_integral=system['reaction_integral'](actual, 0.), evaluation_time=0.)


def example_scalar():
    return dict(degree=1, mode='diffusion', diffusivity=1., regions={'right_material': 2.},
                capacity=2., capacity_regions={'right_material': 3.}, dt=.04, steps=8,
                initial=2., source=1.,
                reaction=reaction_law(.5, (.25, 0.), ((0., 0.), (.08, 1.), (.20, .25))),
                reaction_regions={'right_material': reaction_law(1., (-.25, .25),
                                                               ((0., 1.), (.12, 0.), (.24, .5)))},
                boundaries=[dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')])


def uniform_scalar():
    """Insulated unit square with static c and a spatially uniform decay rate."""
    return dict(degree=1, mode='diffusion', diffusivity=1., capacity=2.,
                reaction=reaction_law(1.5, None, ((0., 0.), (.11, 2.), (.23, .25), (.27, .8))),
                dt=.06, steps=6, initial=2., source=0.,
                boundaries=[dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')])


def uniform_reference(config):
    """Closed decay recurrences, separately derived from the dense FE solve.

For alpha, eliminate the endpoint value in the scalar rate equation instead
of using the FE endpoint matrix. The continuous exponential uses exact
trapezoid integrals of the prescribed piecewise-linear rate.
    """
    scalar = config['scalar2d']; law = scalar['reaction']; capacity = scalar.get('capacity', 1.)
    require(all(value == 0 for value in law.get('gradient', (0., 0.))),
            'Uniform decay requires a spatially constant reaction')
    value = scalar['initial']; older = None; rate = 0.; previous_h = None; ready = False; result = []
    scheme = config['time']['scheme']
    for interval in step_schedule(config):
        h = interval['h']; start = interval['start']; end = interval['time']
        if scheme == 'generalized_alpha' and ready:
            rho = config['time']['rho_infinity']; am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            gamma = .5+am-af; coefficient = reaction_at(law, 0., 0., start+af*h)/capacity
            next_rate = (-(1-am)*rate-coefficient*(value+af*h*(1-gamma)*rate))/(am+af*gamma*h*coefficient)
            current = value+h*((1-gamma)*rate+gamma*next_rate)
        elif scheme == 'bdf2' and previous_h is not None:
            ratio = h/previous_h; coefficient = reaction_at(law, 0., 0., end)/capacity
            current = ((1+ratio)*value-ratio*ratio/(1+ratio)*older)/((1+2*ratio)/(1+ratio)+h*coefficient)
            next_rate = (current-value)/h
        else:
            coefficient = reaction_at(law, 0., 0., end)/capacity
            current = value/(1+h*coefficient); next_rate = -coefficient*current
        continuous = scalar['initial']*math.exp(-law['constant']/capacity*series_integral(law['time_series'], end))
        result.append(dict(time=end, value=current, rate=next_rate, exact_continuous=continuous,
                           discrete_storage=capacity*current, continuous_storage=capacity*continuous))
        older, value, rate, previous_h, ready = value, current, next_rate, h, True
        if interval['event']:
            previous_h = None; ready = False
    return result


def run_uniform_decay(runner):
    for scheme in ('be', 'bdf2', 'generalized_alpha'):
        problem = make_problem(runner, 'uniform-decay-'+scheme, SPACES[1], uniform_scalar(), 2, scheme)
        problem['cfg']['time_control'] = dict(step_sizes=[.04, .06, .03, .05], events=[.19])
        solved = runner.solve(problem); expected, system = reference_trajectory(problem, solved['dataset'])
        snapshots, comparisons, diagnostics = verify_trajectory(problem, solved, expected)
        require(all('stage_reaction_integral' in row for row in solved['history']), 'Missing uniform reaction diagnostic')
        closed = uniform_reference(problem['cfg']); balances = storage_balances(problem['cfg'], snapshots, system)
        require(len(closed) == len(expected), 'Scalar recurrence and FE grids differ')
        records = []
        for snapshot, target, balance in zip(snapshots, closed, balances):
            values = (target['value'], target['rate']) if scheme == 'generalized_alpha' else (target['value'],)
            comparison = field_difference({key: values for key in snapshot['fields']}, snapshot['fields'], 2e-9)
            require(abs(balance['stored_quantity']-target['discrete_storage']) < 2e-9,
                    'Actual storage differs from independent scalar recurrence')
            records.append(dict(time=target['time'], comparison=comparison,
                                stored_quantity=balance['stored_quantity'], discrete_storage=target['discrete_storage'],
                                continuous_storage=target['continuous_storage'],
                                temporal_discretization_error=balance['stored_quantity']-target['continuous_storage']))
        tail = solved['history'][-1]; af = 2/3 if scheme == 'generalized_alpha' and tail['time_order'] == 2 else 1.
        key = system['keys'][0]
        stage = (1-af)*snapshots[-2]['fields'][key][0]+af*snapshots[-1]['fields'][key][0]
        held = tail['stage_reaction_integral']/stage
        require(tail['evaluation_time'] > .27 and abs(held-1.5*.8) < 2e-9, 'Reaction tail did not hold its last value')
        require(abs(records[-1]['temporal_discretization_error']) > 1e-6,
                'Finite-step decay must be distinguished from continuous decay')
        sensitivity = {}
        for name, options in (('reaction_at_previous_time', dict(reaction_at_previous=True)),
                              ('reaction_in_capacity_history', dict(reaction_in_history=True))):
            sensitivity[name] = trajectory_gap(expected, advance(problem['cfg'], system, **options))
            require(sensitivity[name] > 2e-6, f'Uniform decay cannot detect {name}')
        runner.record(problem['label'], ranks=2, scheme=scheme, comparisons=comparisons, diagnostics=diagnostics,
                      closed_decay=records, storage_balances=balances, observed_held_reaction=held,
                      reference_only_sensitivity=sensitivity, continuous_error_is_not_spatial_error=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', '--exe', dest='executable', required=True)
    parser.add_argument('--mpiexec', required=True); parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--checks', choices=('all', 'uniform'), default='all')
    args = parser.parse_args(); selected = args.checks
    args.checks = 'time-reaction' if selected == 'all' else 'time-reaction-uniform'
    require(not args.work.exists() or not any(args.work.iterdir()), 'Use an empty work directory; preserve earlier evidence')
    runner = Runner(args)
    try:
        if selected == 'all':
            run_transient(runner); run_steady(runner)
        run_uniform_decay(runner); runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
