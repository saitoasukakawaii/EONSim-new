"""Prescribed Robin factors checked by independent GL5 and endpoint equations.

The earlier independent oracle supplies volume geometry/material integrals.
Its Robin coefficients are removed before adding the edge matrices below.
Reaction and Robin terms share the current stage but never enter capacity
history. Actual endpoint/rate output is separately reintegrated for boundary
storage balance; no production interpolation, assembly or time helper is used.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_affine_capacity import affine, region_value
from verify_scalar_affine_diffusion import MIXED, bilinear, diffusion_at, make_problem
from verify_scalar_affine_robin import boundary_edges, edge_quadrature
from verify_scalar_capacity import matvec, solve_dense
from verify_scalar_cubic_data import PROFILE, transient_scalar as cubic_scalar
from verify_scalar_materials import Runner, SPACES, field_difference, norms, polynomial, require
from verify_scalar_time_reaction import (dense_system as volume_system,
    effective_events as reaction_events, exact_profile, reaction_law,
    step_schedule as reaction_schedule)
from verify_scalar_time_series import (function, series_factor, tabulated, trajectory_gap,
                                        verify_trajectory)


RIGHT_TABLE = ((0., 1.5), (.09, 0.), (.13, 0.), (.25, 1.1))
TOP_TABLE = ((0., .4), (.15, 1.8), (.27, .6))


def robin_law(constant, gradient, samples):
    result = dict(constant=constant, time_series=[list(pair) for pair in samples])
    if gradient is not None:
        result['gradient'] = list(gradient)
    return result


def robin_at(law, x, y, time):
    if isinstance(law, (int, float)):
        return float(law)
    gx, gy = law.get('gradient', (0., 0.))
    base = law['constant']+gx*x+gy*y
    return base*series_factor(law['time_series'], time) if 'time_series' in law else base


def effective_events(config):
    events = set(reaction_events(config)); scalar = config['scalar2d']
    if scalar['mode'] == 'diffusion':
        final = scalar['dt']*scalar['steps']
        events.update(time for bc in scalar['boundaries'] if bc['type'] == 'robin'
                      and isinstance(bc['coefficient'], dict)
                      for time, _ in bc['coefficient'].get('time_series', []) if 0 < time < final)
    return sorted(events)


def step_schedule(config):
    reference = copy.deepcopy(config)
    reference.setdefault('time_control', {})['events'] = effective_events(config)
    return reaction_schedule(reference)


def edge_operator(endpoints, degree, law, time, load=None):
    count = degree+1; matrix = [[0.]*count for _ in range(count)]; rhs = [0.]*count
    for x, y, shape, weight in edge_quadrature(endpoints, degree):
        coefficient = robin_at(law, x, y, time)
        value = 0. if load is None else load(x, y)
        for i in range(count):
            rhs[i] += weight*shape[i]*value
            for j in range(count):
                matrix[i][j] += weight*coefficient*shape[i]*shape[j]
    return matrix, rhs


def natural_value(scalar, boundary, normal, material, x, y, time, robin_time=None):
    # Explicit g is the complete n.K.grad(u)+a*u; scaling a never rescales g.
    if not scalar.get('manufactured'):
        return function(boundary['value'], x, y, time)
    u, gradient, _ = exact_profile(x, y, time, scalar.get('manufactured_rate', 0.))
    value = bilinear(normal, diffusion_at(material, x, y), gradient)
    if boundary['type'] == 'robin':
        value += robin_at(boundary['coefficient'], x, y, time if robin_time is None else robin_time)*u
    return value


def dense_system(problem, dataset):
    reference = copy.deepcopy(problem)
    for bc in reference['cfg']['scalar2d']['boundaries']:
        if bc['type'] == 'robin':
            bc['coefficient'] = 0.  # Reference-only removal, never a production input.
    system = volume_system(reference, dataset)
    scalar = problem['cfg']['scalar2d']; keys = system['keys']; count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    boundaries = {bc['region']: bc for bc in scalar['boundaries']}; traces = []
    for cell in dataset['cells']:
        material = region_value(problem, cell, 'regions', 'diffusivity')
        for edge in boundary_edges(problem, cell):
            bc = boundaries[edge['side']]
            ids = [positions[tuple(cell['points'][i])] for i in edge['local']]
            if bc['type'] == 'robin':
                law = copy.deepcopy(bc['coefficient'])
                if isinstance(law, dict):
                    law.pop('time_series', None)
                require(all(math.isfinite(robin_at(law, *p[:2], 0.)) and robin_at(law, *p[:2], 0.) > 0
                            for p in edge['endpoints']), 'Fixture Robin base is not positive on the closed edge')
            traces.append((edge, bc, ids, material))

    def robin(time):
        matrix = [[0.]*count for _ in keys]
        for edge, bc, ids, _ in traces:
            if bc['type'] != 'robin':
                continue
            local, _ = edge_operator(edge['endpoints'], edge['degree'], bc['coefficient'], time)
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    matrix[row][col] += local[i][j]
        return matrix

    volume_load = system['load']

    def load(time, robin_time=None):
        rhs, source = volume_load(time)
        # The volume oracle's natural MMS load contains n.K.grad(u), because
        # its Robin coefficient was zeroed. Add only the missing a(t)*u term.
        if scalar.get('manufactured'):
            rt = time if robin_time is None else robin_time
            for edge, bc, ids, _ in traces:
                if bc['type'] != 'robin':
                    continue
                for x, y, shape, weight in edge_quadrature(edge['endpoints'], edge['degree']):
                    u = exact_profile(x, y, time, scalar.get('manufactured_rate', 0.))[0]
                    value = robin_at(bc['coefficient'], x, y, rt)*u
                    for row, n in zip(ids, shape):
                        rhs[row] += weight*n*value
        return rhs, source

    def boundary_integrals(values, time):
        exchange = natural = 0.; by_side = {}
        for edge, bc, ids, material in traces:
            if bc['type'] == 'dirichlet':
                continue
            for x, y, shape, weight in edge_quadrature(edge['endpoints'], edge['degree']):
                natural += weight*natural_value(scalar, bc, edge['normal'], material, x, y, time)
                if bc['type'] == 'robin':
                    value = weight*robin_at(bc['coefficient'], x, y, time)*sum(n*values[i] for n, i in zip(shape, ids))
                    exchange += value; by_side[edge['side']] = by_side.get(edge['side'], 0.)+value
        return dict(robin_exchange=exchange, natural_load=natural, exchange_by_side=by_side)

    system.update(robin=robin, load=load, boundary_integrals=boundary_integrals)
    return system


def advance(config, system, robin_at_endpoint=False, frozen_robin=False,
            robin_in_history=False, restart_events=True, mms_robin_at_initial=False):
    """Endpoint equations for M*udot+(K+R(t_f)+B(t_f))*u_f=F(t_f)."""
    mass = system['mass']; keys = system['keys']; previous = system['initial']; older = None
    velocity = [0.]*len(keys); previous_h = None; ready = False; result = []
    scheme = config['time']['scheme']
    for interval in step_schedule(config):
        h = interval['h']; start = interval['start']; end = interval['time']
        alpha = scheme == 'generalized_alpha' and ready
        if alpha:
            rho = config['time']['rho_infinity']; am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            gamma = .5+am-af
        else:
            af = 1.
        stage_time = start+af*h
        reaction = system['reaction'](stage_time)
        robin = system['robin'](0. if frozen_robin else end if robin_at_endpoint else stage_time)
        operator = [[k+r+b for k, r, b in zip(kr, rr, br)]
                    for kr, rr, br in zip(system['stiffness'], reaction, robin)]
        history_mass = ([[m+b for m, b in zip(mr, br)] for mr, br in zip(mass, robin)]
                        if robin_in_history else mass)
        load, source = system['load'](stage_time, 0. if mms_robin_at_initial else None)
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
        stage = [(1-af)*a+af*b for a, b in zip(previous, current)]
        rate = sum(matvec(mass, derivative)); sink = sum(matvec(reaction, stage))
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        result.append(dict(time=end, accepted_dt=h, evaluation_time=stage_time, time_order=order,
                           event=interval['event'], fields=fields,
                           integral=sum(w*u for w, u in zip(system['unit'], current)),
                           stage_rate_integral=rate, stage_source_integral=source,
                           stage_reaction_integral=sink, stage_robin_exchange=sum(matvec(robin, stage)),
                           stage_flux_balance=rate-source-system['flux'](stage)+sink))
        older, previous, velocity, previous_h, ready = previous, current, next_velocity, h, True
        if interval['event'] and restart_events:
            previous_h = None; ready = False
    return result


def reference_trajectory(problem, dataset, **options):
    system = dense_system(problem, dataset)
    return advance(problem['cfg'], system, **options), system


def storage_balances(problem, snapshots, system):
    """Reintegrate actual endpoint fields and rates with no Dirichlet reactions."""
    config = problem['cfg']; scalar = config['scalar2d']; scheme = config['time']['scheme']
    require(all(bc['type'] != 'dirichlet' for bc in scalar['boundaries']), 'Storage balance requires natural boundaries')
    keys = system['keys']; previous = system['initial']; older = None; velocity = [0.]*len(keys)
    previous_h = None; ready = False; records = []
    for interval, snapshot in zip(step_schedule(config), snapshots):
        h = interval['h']; current = [snapshot['fields'][key][0] for key in keys]
        if scheme == 'generalized_alpha' and ready:
            rho = config['time']['rho_infinity']; am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            next_velocity = [snapshot['fields'][key][1] for key in keys]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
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
        stage = [(1-af)*a+af*b for a, b in zip(previous, current)]
        time = interval['start']+af*h
        boundary = system['boundary_integrals'](stage, time)
        rate = sum(matvec(system['mass'], derivative)); sink = system['reaction_integral'](stage, time)
        source = system['load'](time)[1]
        residual = rate+sink+boundary['robin_exchange']-source-boundary['natural_load']
        require(abs(residual) < 2e-9, 'Actual capacity rate + volume/boundary sinks do not balance prescribed loads')
        records.append(dict(time=interval['time'], evaluation_time=time, residual=residual,
                            stored_quantity=sum(matvec(system['mass'], current)), capacity_rate=rate,
                            reaction_sink=sink, source_integral=source, **boundary))
        older, previous, velocity, previous_h, ready = previous, current, next_velocity, h, True
        if interval['event']:
            previous_h = None; ready = False
    return records


def transient_scalar(degree, natural_only=False, manufactured=False):
    scalar = cubic_scalar(degree)
    scalar.update(dt=.04, steps=8, capacity_regions={'20': affine(3., -.25, .4)},
                  regions={'domain': [[1.5, .2], [.2, 2.5]]},
                  reaction_regions={'20': reaction_law(.4, None, ((0., 1.), (.19, .8), (.27, 1.2)))},
                  initial=tabulated(PROFILE, ((0., 1.), (.017, 9.), (.123, -4.))),
                  source=tabulated([1.2, .3, -.6, .25, .15, -.1, .7, -.5, .8, -.4],
                                   ((0., .6), (.19, 1.1), (.6, .8))),
                  source_regions={'20': polynomial([-.9, .2, -.5, .1, -.2, .3, -.6, .5, -.7, .4], -.35)})
    right, top = scalar['boundaries'][2:]
    right['coefficient'] = robin_law(2., (.5, 1.25), RIGHT_TABLE)
    top['coefficient'] = robin_law(1.5, (.75, -.25), TOP_TABLE)
    right['value'] = tabulated([2., .4, -.3, .2, .1, .3, .6, -.4, .5, -.2],
                               ((0., 1.2), (.11, -.3), (.23, .9)))
    if natural_only:
        scalar['boundaries'][0].update(type='neumann', value=polynomial([-.25, .1, .3, 0., 0., .1], -.2))
    if manufactured:
        scalar.update(manufactured='quadratic', manufactured_rate=-.6)
        for name in ('source', 'source_regions', 'initial', 'regions'):
            scalar.pop(name, None)
        for bc in scalar['boundaries']:
            bc.pop('value', None)
    return scalar


def run_transient(runner):
    cases = [('p1-be-mpi1', SPACES[0], 1, 'be', True, False),
             ('p1-be-mpi2', SPACES[0], 2, 'be', True, False),
             ('q1-alpha', SPACES[1], 2, 'generalized_alpha', True, False),
             ('mixed-bdf2', MIXED, 2, 'bdf2', True, False),
             ('p2-alpha', SPACES[2], 2, 'generalized_alpha', False, False),
             ('p2-bdf2', SPACES[2], 2, 'bdf2', False, False),
             ('q1-mms-alpha', SPACES[1], 2, 'generalized_alpha', False, True),
             ('p2-mms-bdf2', SPACES[2], 2, 'bdf2', False, True)]
    peer = None
    for label, space, ranks, scheme, natural_only, manufactured in cases:
        scalar = transient_scalar(space[2], natural_only, manufactured)
        problem = make_problem(runner, label, space, scalar, ranks, scheme, layered=True)
        problem['cfg']['time_control'] = dict(step_sizes=[.04, .06, .03, .05], events=[.15, .21])
        events = [.09, .13, .15, .19, .21, .25, .27] if manufactured else [.09, .11, .13, .15, .19, .21, .23, .25, .27]
        require(effective_events(problem['cfg']) == events, 'Robin/reaction/load event union is incomplete')
        solved = runner.solve(problem); expected, system = reference_trajectory(problem, solved['dataset'])
        snapshots, comparisons, diagnostics = verify_trajectory(problem, solved, expected)
        times = [row['time'] for row in solved['history']]
        require(all(any(abs(time-knot) < 2e-14 for time in times) for knot in events), 'A Robin knot was crossed')
        require(not any(abs(t-.017) < 2e-14 or abs(t-.123) < 2e-14 for t in times), 'Initial-only knots became events')
        clocks = [row['evaluation_time'] for row in solved['history']]
        require(any(.09 <= t <= .13 for t in clocks) and clocks[-1] > .27, 'Fixture misses closed or held Robin interval')
        sensitivity = {}
        options = [('frozen_robin', dict(frozen_robin=True)), ('robin_in_history', dict(robin_in_history=True))]
        if scheme != 'be':
            options.append(('omitted_event_restart', dict(restart_events=False)))
        if scheme == 'generalized_alpha':
            options.append(('robin_at_endpoint', dict(robin_at_endpoint=True)))
            require(abs(solved['history'][1]['time']-.09) < 2e-14 and
                    abs(solved['history'][1]['evaluation_time']-11/150) < 2e-14,
                    'Closing step must retain a positive pre-closure alpha-stage coefficient')
        if manufactured:
            options.append(('frozen_robin_in_mms', dict(mms_robin_at_initial=True)))
        for name, option in options:
            sensitivity[name] = trajectory_gap(expected, advance(problem['cfg'], system, **option))
            require(sensitivity[name] > 2e-6, f'Fixture cannot detect {name}')
        balance = storage_balances(problem, snapshots, system) if natural_only else []
        closed = [row for row in balance if .09 <= row['evaluation_time'] <= .13]
        require(not balance or closed and all(row['exchange_by_side']['right'] == 0. for row in closed),
                'Closed right Robin edge must contribute zero boundary sink')
        mpi = []
        if label == 'p1-be-mpi1':
            peer = snapshots
        elif label == 'p1-be-mpi2':
            mpi = [field_difference(a['fields'], b['fields'], 2e-9) for a, b in zip(peer, snapshots)]
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured, events=events,
                      endpoints=times, orders=[row['time_order'] for row in solved['history']],
                      comparisons=comparisons, diagnostics=diagnostics, storage_balances=balance,
                      reference_only_sensitivity=sensitivity, mpi_comparisons=mpi,
                      cell_types=sorted({cell['kind'] for cell in solved['dataset']['cells']}))


def steady_scalar(degree, positive):
    scalar = dict(degree=degree, mode='poisson', diffusivity=1., capacity=1., reaction=0.,
                  initial=0., source=0., boundaries=[
                      dict(region=side, type='robin', coefficient=robin_law(1., None, ((0., 0.), (.1, 2.))), value=0.)
                      for side in ('left', 'right', 'bottom', 'top')])
    if positive:
        scalar['boundaries'][1].update(
            coefficient=robin_law(2., (.5, 1.25), ((0., 1.5), (.1, 0.), (.2, 1.))),
            value=polynomial([6., 1.5, 3.75, 0., 0., 0.]))
    else:
        scalar['boundaries'][0]['value'] = -1.; scalar['boundaries'][1]['value'] = 1.
    return scalar


def run_steady(runner):
    for space, positive in ((SPACES[1], False), (SPACES[2], True)):
        label = 'steady-positive-robin-origin' if positive else 'steady-all-robin-closed'
        problem = make_problem(runner, label, space, steady_scalar(space[2], positive), 2)
        solved = runner.solve(problem); data = solved['dataset']; system = dense_system(problem, data)
        exact = (lambda x, y: (2., 0., 0.)) if positive else (lambda x, y: (x-.5, 1., 0.))
        fields = {key: (exact(*point[:2])[0],) for key, point in data['points'].items()}
        comparison = field_difference(fields, data['fields'], 2e-8 if space[2] == 2 else 2e-9)
        error = norms(data, exact); actual = [data['fields'][key][0] for key in system['keys']]
        boundary = system['boundary_integrals'](actual, 0.)
        require(abs(error['integral']-(2. if positive else 0.)) < 2e-9, 'Steady anchoring must use actual Robin values at t=0')
        require(abs(boundary['robin_exchange']-boundary['natural_load']) < 2e-9, 'Steady boundary exchange does not balance')
        require(len(solved['history']) == 1 and solved['history'][0]['time'] == 0., 'Steady Robin table advanced time')
        if not positive:
            require(boundary['robin_exchange'] == 0., 'Closed Robin data must retain its nonzero Neumann load')
        runner.record(label, ranks=2, effective_robin_positive_at_origin=positive,
                      comparison=comparison, independent_norms=error, boundary_integrals=boundary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', '--exe', dest='executable', required=True)
    parser.add_argument('--mpiexec', required=True); parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'time-robin'
    require(not args.work.exists() or not any(args.work.iterdir()), 'Use an empty work directory; preserve earlier evidence')
    runner = Runner(args)
    try:
        run_transient(runner); run_steady(runner); runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
