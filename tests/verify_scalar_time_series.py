"""Independent GL5 and endpoint-time checks for tabulated scalar loads.

The spatial reference integrates emitted cells with five-point quadrature. It
never calls production interpolation, assembly, or time-stepping code. Time
tables, the union of load breakpoints, and endpoint BE/BDF2/generalized-alpha
equations are evaluated here. Continuous storage is reported separately from
the deliberately finite-step numerical trajectory.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_affine_capacity import affine, capacity_at, exterior_traces, region_value
from verify_scalar_affine_diffusion import MIXED, bilinear, diffusion_at, make_problem
from verify_scalar_capacity import matvec, quadrature, solve_dense
from verify_scalar_cubic_data import POWERS, PROFILE, transient_scalar as cubic_scalar
from verify_scalar_materials import Runner, SPACES, accepted_snapshots, field_difference, require


def tabulated(coefficients, samples):
    return dict(polynomial=list(coefficients), time_series=[list(pair) for pair in samples])


def series_factor(samples, time):
    """Linear interpolation by interval scan, with an exact endpoint hold."""
    if time <= samples[0][0]:
        return samples[0][1]
    for (a, left), (b, right) in zip(samples, samples[1:]):
        if time <= b:
            weight = (time-a)/(b-a)
            return (1-weight)*left+weight*right
    return samples[-1][1]


def series_integral(samples, time):
    """Closed trapezoid moments through time, followed by a constant tail."""
    total = 0.
    for (a, left), (b, right) in zip(samples, samples[1:]):
        if time <= a:
            return total
        end = min(time, b)
        end_value = left+(right-left)*(end-a)/(b-a)
        total += (end-a)*(left+end_value)/2
        if time <= b:
            return total
    return total+max(0., time-samples[-1][0])*samples[-1][1]


def function(data, x, y, time=0.):
    if isinstance(data, (int, float)):
        return float(data)
    spatial = sum(c*x**i*y**j for c, (i, j) in zip(data['polynomial'], POWERS))
    temporal = (series_factor(data['time_series'], time) if 'time_series' in data
                else math.exp(data.get('rate', 0.)*time))
    return spatial*temporal


def effective_events(config):
    """All configured loads participate, including an unused default source."""
    scalar = config['scalar2d']; events = set(config.get('time_control', {}).get('events', []))
    if scalar['mode'] == 'diffusion':
        end = scalar['dt']*scalar['steps']
        data = [scalar.get('source', 0.), *scalar.get('source_regions', {}).values(),
                *(bc.get('value', 0.) for bc in scalar['boundaries'])]
        events.update(time for law in data if isinstance(law, dict)
                      for time, _ in law.get('time_series', []) if 0 < time < end)
    return sorted(events)


def step_schedule(config):
    """Construct endpoint intervals independently of emitted runtime times."""
    scalar = config['scalar2d']; end = scalar['dt']*scalar['steps']
    control = config.get('time_control', {}); sizes = control.get('step_sizes', [])
    events = effective_events(config); scheme = config['time']['scheme']
    epsilon = 32*math.ulp(1.)*end
    time = 0.; previous_h = None; requested = sizes[0] if sizes else scalar['dt']
    intervals = []
    while time < end-epsilon:
        if scheme == 'bdf2' and previous_h is not None:
            requested = min(requested, 2*previous_h)
        endpoint = min(time+requested, end)
        future = [event for event in events if event > time+epsilon]
        if future:
            endpoint = min(endpoint, future[0])
        h = endpoint-time
        require(h > 0 and len(intervals) < 1000, 'Reference schedule cannot advance')
        at_event = any(abs(endpoint-event) <= epsilon for event in events)
        intervals.append(dict(start=time, time=endpoint, h=h, event=at_event))
        time = endpoint; previous_h = None if at_event else h
        if sizes:
            requested = sizes[min(len(intervals), len(sizes)-1)]
    return intervals


def transient_scalar(degree):
    scalar = cubic_scalar(degree)
    scalar.update(dt=.04, steps=8,
                  initial=tabulated(PROFILE, ((0., 1.), (.011, 9.), (.15, -4.))),
                  source=tabulated([1.2, .3, -.6, .25, .15, -.1, .7, -.5, .8, -.4],
                                   ((0., .6), (.07, 1.4), (.19, -.5), (.23, .8))),
                  source_regions={'right_material': tabulated(
                      [-.9, .2, -.5, .1, -.2, .3, -.6, .5, -.7, .4],
                      ((0., 1.1), (.12, -.6), (.23, 1.3), (.6, 1.7)))},
                  regions={'domain': [[1.5, .2], [.2, 2.5]]},
                  capacity_regions={'20': affine(3., -.25, .4)})
    scalar['boundaries'][0]['value'] = tabulated(PROFILE, ((0., 1.), (.07, 1.3), (.25, .6), (.6, .9)))
    scalar['boundaries'][1]['value'] = tabulated(
        [-.5, .2, .1, .3, -.2, .15, -.4, .3, -.2, .5], ((0., -.4), (.12, 1.2), (.25, .5)))
    scalar['boundaries'][2]['value'] = tabulated(
        [2., .4, -.3, .2, .1, .3, .6, -.4, .5, -.2], ((0., 1.2), (.19, -.3), (.25, .9)))
    # The remaining Robin value deliberately retains its old exponential law.
    return scalar


def dense_system(problem, dataset):
    """Full independent material, source-region, and exterior-load assembly."""
    scalar = problem['cfg']['scalar2d']; keys = sorted(dataset['fields']); count = len(keys)
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == count, 'Reference coordinates must identify every field DoF')
    mass = [[0.]*count for _ in keys]; operator = [[0.]*count for _ in keys]
    reaction = [[0.]*count for _ in keys]; unit = [0.]*count
    volume = []; traces = []; boundaries = {bc['region']: bc for bc in scalar['boundaries']}
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        klaw = region_value(problem, cell, 'regions', 'diffusivity')
        claw = region_value(problem, cell, 'capacity_regions', 'capacity')
        rlaw = region_value(problem, cell, 'reaction_regions', 'reaction')
        source = region_value(problem, cell, 'source_regions', 'source')
        for x, y, shape, gradients, weight in quadrature(cell):
            k = diffusion_at(klaw, x, y); c = capacity_at(claw, x, y); r = capacity_at(rlaw, x, y)
            volume.append((ids, x, y, shape, weight, source))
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
            traces.append((ids, x, y, shape, gradients, weight, normal, bc, k, alpha))
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    operator[row][col] += weight*alpha*shape[i]*shape[j]
    require(abs(sum(unit)-1.) < 2e-12, 'Reference unit-domain geometry changed')

    def load(time):
        rhs = [0.]*count; source = 0.
        for ids, x, y, shape, weight, law in volume:
            value = function(law, x, y, time); source += weight*value
            for row, n in zip(ids, shape):
                rhs[row] += weight*n*value
        for ids, x, y, shape, _, weight, _, bc, _, _ in traces:
            if bc['type'] != 'dirichlet':
                value = function(bc['value'], x, y, time)
                for row, n in zip(ids, shape):
                    rhs[row] += weight*n*value
        return rhs, source

    def essential(time):
        values = {}; ox, oy = problem['offset']
        for i, key in enumerate(keys):
            x, y = dataset['points'][key][:2]
            for side, distance in (('left', x-ox), ('right', x-ox-1), ('bottom', y-oy), ('top', y-oy-1)):
                bc = boundaries[side]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    values[i] = function(bc['value'], x, y, time)
        return values

    def flux(values):
        return sum(weight*bilinear(normal, k,
                   [sum(g[a]*values[node] for g, node in zip(gradients, ids)) for a in range(2)])
                   for ids, _, _, _, gradients, weight, normal, _, k, _ in traces)

    initial = [function(scalar['initial'], *dataset['points'][key][:2]) for key in keys]
    return dict(keys=keys, mass=mass, operator=operator, reaction=reaction, unit=unit,
                initial=initial, load=load, essential=essential, flux=flux)


def advance(config, system, load_at_endpoint=False, essential_at_stage=False, restart_events=True):
    """Solve endpoint equations, independently of the production stage unknown."""
    mass = system['mass']; operator = system['operator']; keys = system['keys']
    previous = system['initial']; older = None; velocity = [0.]*len(keys)
    scheme = config['time']['scheme']; previous_h = None; ready = False; results = []
    for interval in step_schedule(config):
        h = interval['h']; time = interval['start']; end = interval['time']
        alpha = scheme == 'generalized_alpha' and ready
        if alpha:
            rho = config['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho); gamma = .5+am-af
            leading = am/(gamma*h); stage_time = time+af*h
            load, source = system['load'](end if load_at_endpoint else stage_time)
            matrix = [[leading*m+af*k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f+leading*mu-(1-af)*ku+(am/gamma-1)*mv for f, mu, ku, mv in
                   zip(load, matvec(mass, previous), matvec(operator, previous), matvec(mass, velocity))]
            order = 2
        else:
            af = 1.; stage_time = end
            if scheme == 'bdf2' and previous_h is not None:
                ratio = h/previous_h
                a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h; a2 = ratio*ratio/(h*(1+ratio))
                order = 2
            else:
                a0, a1, a2 = 1/h, -1/h, 0.; order = 1
            load, source = system['load'](end)
            matrix = [[a0*m+k for m, k in zip(mr, kr)] for mr, kr in zip(mass, operator)]
            rhs = [f-a1*mu-a2*mo for f, mu, mo in
                   zip(load, matvec(mass, previous), matvec(mass, older) if older is not None else [0.]*len(keys))]
        current = solve_dense(matrix, rhs, system['essential'](stage_time if essential_at_stage else end))
        if alpha:
            next_velocity = [(u-v)/(gamma*h)-(1-gamma)/gamma*d for u, v, d in zip(current, previous, velocity)]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
        else:
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        capacity_rate = sum(matvec(mass, derivative)); sink = sum(matvec(system['reaction'], stage))
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        results.append(dict(time=end, accepted_dt=h, evaluation_time=stage_time, time_order=order,
                            event=interval['event'], fields=fields,
                            integral=sum(w*u for w, u in zip(system['unit'], current)),
                            stage_rate_integral=capacity_rate, stage_source_integral=source,
                            stage_reaction_integral=sink,
                            stage_flux_balance=capacity_rate-source-system['flux'](stage)+sink))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
        ready = True
        if interval['event'] and restart_events:
            previous_h = None; ready = False
    return results


def reference_trajectory(problem, dataset, **options):
    system = dense_system(problem, dataset)
    return advance(problem['cfg'], system, **options), system


def trajectory_gap(left, right):
    require(len(left) == len(right), 'Counterfactual changed the time grid')
    return max(abs(a-b) for first, second in zip(left, right)
               for key in first['fields'] for a, b in zip(first['fields'][key], second['fields'][key]))


def verify_trajectory(problem, solved, expected):
    snapshots = accepted_snapshots(problem, solved)
    require(len(snapshots) == len(expected) == len(solved['history']), 'Automatic event schedule changed')
    tolerance = 2e-8 if problem['degree'] == 2 else 2e-9
    comparisons = []; diagnostics = []
    for actual, target, history in zip(snapshots, expected, solved['history']):
        for field in ('time', 'accepted_dt', 'evaluation_time', 'time_order'):
            require(abs(history[field]-target[field]) < 2e-14, f'{field} differs from endpoint/event reference')
        comparisons.append(field_difference(target['fields'], actual['fields'], tolerance))
        names = ['integral']
        if problem['degree'] == 1:
            names += ['stage_rate_integral', 'stage_source_integral', 'stage_flux_balance']
            if 'stage_reaction_integral' in history:
                names.append('stage_reaction_integral')
        require(all(name in history for name in names), 'Missing scalar diagnostic')
        errors = {name: abs(history[name]-target[name]) for name in names}
        require(all(value < 2e-9 for value in errors.values()), 'Time-series diagnostics differ from independent FE')
        diagnostics.append(errors)
    return snapshots, comparisons, diagnostics


def run_transient(runner):
    cases = [('p1-be-mpi1', SPACES[0], 1, 'be'), ('p1-be-mpi2', SPACES[0], 2, 'be'),
             ('q1-alpha', SPACES[1], 2, 'generalized_alpha'), ('mixed-bdf2', MIXED, 2, 'bdf2'),
             ('p2-alpha', SPACES[2], 2, 'generalized_alpha'), ('p2-bdf2', SPACES[2], 2, 'bdf2')]
    peers = {}
    for label, space, ranks, scheme in cases:
        problem = make_problem(runner, label, space, transient_scalar(space[2]), ranks, scheme, layered=True)
        # .12 duplicates a load knot; .17 is a genuinely user-prescribed event.
        problem['cfg']['time_control']['events'] = [.12, .17]
        expected_events = [.07, .12, .17, .19, .23, .25]
        require(effective_events(problem['cfg']) == expected_events, 'Fixture event union is incomplete')
        solved = runner.solve(problem); expected, system = reference_trajectory(problem, solved['dataset'])
        snapshots, comparisons, diagnostics = verify_trajectory(problem, solved, expected)
        times = [row['time'] for row in solved['history']]
        require(all(any(abs(time-knot) < 2e-14 for time in times) for knot in expected_events), 'A load knot was crossed')
        require(not any(abs(time-.011) < 2e-14 or abs(time-.15) < 2e-14 for time in times), 'Initial-only knots became events')
        sensitivity = {}
        if scheme != 'be':
            wrong = advance(problem['cfg'], system, restart_events=False)
            sensitivity['omitted_event_restart'] = trajectory_gap(expected, wrong)
            require(sensitivity['omitted_event_restart'] > 2e-6, 'Fixture cannot detect lost event history reset')
        if scheme == 'generalized_alpha':
            for name, option in (('natural_load_at_endpoint', 'load_at_endpoint'),
                                 ('dirichlet_at_stage', 'essential_at_stage')):
                wrong = advance(problem['cfg'], system, **{option: True})
                sensitivity[name] = trajectory_gap(expected, wrong)
                require(sensitivity[name] > 2e-6, f'Fixture cannot detect {name}')
        mpi = []
        if label == 'p1-be-mpi2':
            mpi = [field_difference(a['fields'], b['fields'], 2e-9)
                   for a, b in zip(peers['p1-be-mpi1'], snapshots)]
        peers[label] = snapshots
        runner.record(label, ranks=ranks, scheme=scheme, events=expected_events,
                      endpoints=times, orders=[row['time_order'] for row in solved['history']],
                      comparisons=comparisons, diagnostics=diagnostics,
                      reference_only_sensitivity=sensitivity, mpi_comparisons=mpi,
                      cell_types=sorted({cell['kind'] for cell in solved['dataset']['cells']}))


def uniform_scalar(degree=1):
    return dict(degree=degree, mode='diffusion', diffusivity=1., capacity=1., reaction=0.,
                dt=.04, steps=8, initial=2.,
                source=tabulated([1., 0., 0., 0., 0., 0.],
                                 ((0., 0.), (.07, 2.), (.19, -1.), (.23, .5))),
                boundaries=[dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')])


def uniform_reference(config):
    """Closed scalar recurrences for u'=T(t), independent of dense matrices."""
    scalar = config['scalar2d']; samples = scalar['source']['time_series']
    u = scalar['initial']; old = None; rate = 0.; previous_h = None; ready = False; result = []
    scheme = config['time']['scheme']
    for interval in step_schedule(config):
        h = interval['h']; start = interval['start']; end = interval['time']
        if scheme == 'generalized_alpha' and ready:
            rho = config['time']['rho_infinity']; am = (3-rho)/(2*(1+rho)); af = 1/(1+rho)
            gamma = .5+am-af; load = series_factor(samples, start+af*h)
            next_rate = (load-(1-am)*rate)/am
            new = u+h*((1-gamma)*rate+gamma*next_rate)
        elif scheme == 'bdf2' and previous_h is not None:
            ratio = h/previous_h; load = series_factor(samples, end)
            new = ((1+ratio)*u-ratio*ratio/(1+ratio)*old+h*load)*(1+ratio)/(1+2*ratio)
            next_rate = (new-u)/h
        else:
            load = series_factor(samples, end); new = u+h*load; next_rate = load
        result.append(dict(time=end, value=new, rate=next_rate,
                           exact_continuous=scalar['initial']+series_integral(samples, end)))
        old, u, rate, previous_h, ready = u, new, next_rate, h, True
        if interval['event']:
            previous_h = None; ready = False
    return result


def run_uniform_storage(runner):
    for scheme in ('be', 'bdf2', 'generalized_alpha'):
        problem = make_problem(runner, 'uniform-storage-'+scheme, SPACES[1], uniform_scalar(), 2, scheme)
        solved = runner.solve(problem); expected, _ = reference_trajectory(problem, solved['dataset'])
        snapshots, comparisons, diagnostics = verify_trajectory(problem, solved, expected)
        closed = uniform_reference(problem['cfg']); records = []
        require(len(closed) == len(expected), 'Scalar and FE time grids differ')
        for snapshot, target, row in zip(snapshots, closed, solved['history']):
            values = (target['value'], target['rate']) if scheme == 'generalized_alpha' else (target['value'],)
            check = field_difference({key: values for key in snapshot['fields']}, snapshot['fields'], 2e-9)
            require(abs(row['stage_rate_integral']-row['stage_source_integral']) < 2e-9,
                    'Uniform insulated storage balance failed')
            records.append(dict(time=target['time'], comparison=check,
                                discrete_storage=target['value'], continuous_storage=target['exact_continuous'],
                                temporal_discretization_error=target['value']-target['exact_continuous']))
        tail = solved['history'][-1]
        require(tail['evaluation_time'] > .23 and abs(tail['stage_source_integral']-.5) < 2e-12,
                'The last source sample was not held')
        runner.record(problem['label'], ranks=2, scheme=scheme, comparisons=comparisons,
                      diagnostics=diagnostics, closed_storage=records,
                      continuous_error_is_not_spatial_error=True)


def run_steady(runner):
    scalar = transient_scalar(2); scalar['mode'] = 'poisson'
    problem = make_problem(runner, 'p2-steady-table-origin', SPACES[2], scalar, 2, layered=True)
    solved = runner.solve(problem); system = dense_system(problem, solved['dataset'])
    rhs, _ = system['load'](0.)
    expected = solve_dense(system['operator'], rhs, system['essential'](0.))
    comparison = field_difference({key: (value,) for key, value in zip(system['keys'], expected)},
                                  solved['dataset']['fields'], 2e-8)
    require(len(solved['history']) == 1 and solved['history'][0]['time'] == 0., 'Steady table advanced time')
    runner.record(problem['label'], ranks=2, comparison=comparison, evaluation_time=0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', '--exe', dest='executable', required=True)
    parser.add_argument('--mpiexec', required=True); parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'time-series'; runner = Runner(args)
    try:
        run_transient(runner); run_uniform_storage(runner); run_steady(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
