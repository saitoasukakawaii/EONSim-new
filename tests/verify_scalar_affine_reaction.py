"""Physical-XY affine reaction checked by independent FE evolution and sinks.

Five-point quadrature reconstructs M(c(x)), K and R(r(x)) from emitted FE
geometry. Dense endpoint time equations, explicit loads and reintegrated
output balances do not use production element/assembly/time helpers.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_affine_capacity import (affine, capacity_at as coefficient_at,
    dense_system as capacity_system, make_problem as capacity_problem,
    region_value, trajectory_difference)
from verify_scalar_capacity import (TIMESTEPS, function, manufactured_value,
                                    matvec, quadrature, solve_dense)
from verify_scalar_materials import (Runner, SPACES, accepted_snapshots,
                                     field_difference, norms, require, snapshot)
from verify_scalar_reaction import neumann_boundaries, steady_scalar


def cell_tag(problem, cell):
    if problem.get('singleton_cell'):
        return 20 if tuple(key[0] for key in cell['identity']) == problem['singleton_cell'] else 10
    corners = cell['points'][:4 if cell['kind'] == 9 else 3]
    return 10 if sum(p[0] for p in corners)/len(corners) < problem['offset'][0]+.5 else 20


def reaction_specification(problem, cell):
    scalar = problem['cfg']['scalar2d']; names = {'domain': 10, 'right_material': 20}
    overrides = {names[key] if key in names else int(key): value
                 for key, value in scalar.get('reaction_regions', {}).items()}
    return overrides.get(cell_tag(problem, cell), scalar.get('reaction', 0.))


def reaction_matrix(problem, dataset, model='exact'):
    """Assemble true R or a deliberately wrong reference-only coefficient."""
    require(model in ('exact', 'center', 'constant', 'omitted'), 'Unknown reaction reference')
    keys = sorted(dataset['fields'])
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == len(keys), 'Fixture nodal positions must be unique')
    matrix = [[0.]*len(keys) for _ in keys]; samples = []; corners_all = []; constants = []
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        law = reaction_specification(problem, cell)
        corners = cell['points'][:4 if cell['kind'] == 9 else 3]
        corners_all.extend(coefficient_at(law, *p[:2]) for p in corners)
        constant = law['constant'] if isinstance(law, dict) else law
        constants.append(constant)
        center = coefficient_at(law, *(sum(p[a] for p in corners)/len(corners) for a in range(2)))
        for x, y, shape, _, weight in quadrature(cell):
            true_r = coefficient_at(law, x, y)
            r = true_r if model == 'exact' else center if model == 'center' else constant if model == 'constant' else 0.
            samples.append((ids, x, y, shape, weight, true_r))
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    matrix[row][col] += weight*r*shape[i]*shape[j]
    require(all(math.isfinite(r) and r >= 0 for r in corners_all), 'Fixture reaction is negative on actual cell support')
    require(all(math.isfinite(q[-1]) and q[-1] >= 0 for q in samples), 'Fixture reaction is invalid at quadrature points')
    require(max(abs(matrix[i][j]-matrix[j][i]) for i in range(len(keys))
                for j in range(len(keys))) < 1e-13, 'Independent reaction matrix is asymmetric')
    return matrix, samples, dict(corner_min=min(corners_all), corner_max=max(corners_all),
                                 minimum_intercept=min(constants), integral=sum(q[4]*q[5] for q in samples))


def dense_system(problem, dataset, model='exact'):
    # The existing independent capacity oracle supplies only M, diffusion and
    # boundary terms. Reaction is assembled here at physical quadrature points.
    without_reaction = copy.deepcopy(problem)
    without_reaction['cfg']['scalar2d'].update(reaction=0., reaction_regions={})
    system = capacity_system(without_reaction, dataset)
    matrix, samples, metadata = reaction_matrix(problem, dataset, model)
    system['operator'] = [[k+r for k, r in zip(kr, rr)]
                          for kr, rr in zip(system['operator'], matrix)]
    system['reaction'] = matrix; system['reaction_metadata'] = metadata
    base_load = system['load']

    def load(time):
        rhs, total = base_load(time)
        if problem['cfg']['scalar2d'].get('manufactured'):
            for ids, x, y, shape, weight, true_r in samples:
                value = true_r*manufactured_value(x, y, time)[0]
                total += weight*value
                for i, row in enumerate(ids):
                    rhs[row] += weight*shape[i]*value
        return rhs, total

    system['load'] = load
    return system


def reference_trajectory(problem, dataset, model='exact', reaction_in_history=False):
    system = dense_system(problem, dataset, model)
    mass = system['mass']; operator = system['operator']; keys = system['keys']
    # This counterfactual wrongly adds reaction to the stored capacity used
    # for history while leaving the correct current matrix unchanged.
    history_mass = ([[m+r for m, r in zip(mr, rr)] for mr, rr in zip(mass, system['reaction'])]
                    if reaction_in_history else mass)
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
                   zip(load, matvec(history_mass, previous), matvec(operator, previous), matvec(history_mass, velocity))]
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
                   zip(load, matvec(history_mass, previous), matvec(history_mass, older) if older is not None else [0.]*len(keys))]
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
                          stage_flux_balance=rate-source-system['physical_flux'](stage)+sink))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
    return steps, system


def actual_integrals(problem, dataset, time, derivative=None):
    """Reintegrate emitted values independently of dense reference vectors."""
    scalar = problem['cfg']['scalar2d']; integral = stored = rate = sink = source = 0.
    for cell in dataset['cells']:
        c_law = region_value(problem, cell, 'capacity_regions', 'capacity')
        r_law = reaction_specification(problem, cell)
        local_rate = [derivative[tuple(p)] for p in cell['points']] if derivative else [0.]*len(cell['points'])
        for x, y, shape, _, weight in quadrature(cell):
            c, r = coefficient_at(c_law, x, y), coefficient_at(r_law, x, y)
            u = sum(n*v for n, v in zip(shape, cell['values']))
            integral += weight*u; stored += weight*c*u; sink += weight*r*u
            rate += weight*c*sum(n*v for n, v in zip(shape, local_rate))
            source += weight*function(scalar['source'], x, y, time)
    return dict(integral=integral, stored_quantity=stored, capacity_rate=rate,
                reaction_sink=sink, source_integral=source, balance_abs=abs(rate+sink-source))


def output_balances(problem, snapshots):
    scalar = problem['cfg']['scalar2d']; first = snapshots[0]
    previous = {tuple(point): function(scalar['initial'], *point[:2], 0)
                for point in first['points'].values()}
    older = None; time = 0.; previous_h = None; balances = []
    for step, (h, dataset) in enumerate(zip(TIMESTEPS, snapshots), 1):
        current = {tuple(dataset['points'][key]): value[0] for key, value in dataset['fields'].items()}
        if step == 1 or problem['cfg']['time']['scheme'] == 'be':
            a0, a1, a2 = 1/h, -1/h, 0.
        else:
            ratio = h/previous_h
            a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h; a2 = ratio*ratio/(h*(1+ratio))
        derivative = {point: a0*u+a1*previous[point]+a2*(older[point] if older else 0.)
                      for point, u in current.items()}
        time += h; values = actual_integrals(problem, dataset, time, derivative)
        require(values['balance_abs'] < 2e-9, 'Actual capacity rate + affine reaction sink must balance unit source')
        require(values['reaction_sink'] > .1 and values['capacity_rate'] < -.1, 'Sink evolution is trivial')
        balances.append(dict(time=time, **values)); older, previous, previous_h = previous, current, h
    return balances


def make_problem(runner, label, space, ranks, scheme, manufactured=False,
                 insulated=False, offset=(0., 0.)):
    problem = capacity_problem(runner, label, space, ranks, scheme, manufactured, insulated, offset)
    scalar = problem['cfg']['scalar2d']
    scalar.update(reaction=affine(.75, .8, .4), reaction_regions={'domain': 2.25})
    if space[1] == 'quad':
        scalar.update(reaction=.75, reaction_regions={'domain': affine(2.25, -.5, .75)})
    if offset != (0., 0.):
        scalar.update(reaction=affine(-2.5, 1., .5), reaction_regions={'20': affine(-3., 1., 1.)})
    if insulated:
        scalar.update(reaction=affine(1., 2., 1.), reaction_regions={})
    return problem


def run_transient(runner):
    cases = [('p1-sink-mpi1', SPACES[0], 1, 'bdf2', False, True, (0., 0.)),
             ('p1-sink-mpi2', SPACES[0], 2, 'bdf2', False, True, (0., 0.)),
             ('q1-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', False, False, (0., 0.)),
             ('p2-translated-bdf2-mpi2', SPACES[2], 2, 'bdf2', False, False, (2., 1.)),
             ('q1-mms-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', True, False, (0., 0.)),
             ('p2-mms-bdf2-mpi2', SPACES[2], 2, 'bdf2', True, False, (0., 0.)),
             ('p1-be-mpi2', SPACES[0], 2, 'be', False, True, (0., 0.))]
    mpi_reference = None
    for label, space, ranks, scheme, manufactured, insulated, offset in cases:
        problem = make_problem(runner, label, space, ranks, scheme, manufactured, insulated, offset)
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
            if space[2] == 1:
                require('stage_reaction_integral' in history and 'stage_flux_balance' in history,
                        'Affine reaction must expose stage reaction diagnostics')
            errors = {}
            for name in ('integral', 'stage_rate_integral', 'stage_source_integral',
                         'stage_reaction_integral', 'stage_flux_balance'):
                if name in history:
                    errors[name] = abs(history[name]-target[name])
                    require(errors[name] < 2e-9, f'{label}: {name} differs from independent Gauss integral')
            diagnostics.append(dict(time=history['time'], absolute_errors=errors))
        sensitivity = {}
        for model in ('center', 'omitted', 'constant'):
            if model == 'constant' and system['reaction_metadata']['minimum_intercept'] < 0:
                continue  # Ignoring this gradient is not a nonnegative model.
            wrong, _ = reference_trajectory(problem, solved['dataset'], model)
            sensitivity[model] = trajectory_difference(expected, wrong)
            require(sensitivity[model] > 100*tolerance, f'{label}: cannot detect {model} reaction model')
        wrong_history, _ = reference_trajectory(problem, solved['dataset'], reaction_in_history=True)
        sensitivity['reaction_in_history'] = trajectory_difference(expected, wrong_history)
        require(sensitivity['reaction_in_history'] > 100*tolerance, 'Fixture cannot detect reaction-weighted history')
        balances = output_balances(problem, snapshots) if insulated else []
        mpi = None
        if label == 'p1-sink-mpi1':
            mpi_reference = snapshots
        elif label == 'p1-sink-mpi2':
            mpi = [field_difference(a['fields'], b['fields'], 2e-9) for a, b in zip(mpi_reference, snapshots)]
        scalar = problem['cfg']['scalar2d']
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured, physical_offset=offset,
                      reaction=scalar['reaction'], reaction_regions=scalar['reaction_regions'],
                      reaction_metadata=system['reaction_metadata'], comparisons=comparisons,
                      diagnostics=diagnostics, output_sink_balance=balances, mpi=mpi,
                      reference_only_fault_sensitivity=sensitivity)


def run_steady_boundary_zero(runner):
    scalar = steady_scalar(1, affine(0., 1., 0.), dict(polynomial=[0, 2, 0, 0, 0, 0]))
    problem = runner.problem('q1-boundary-zero-anchor', SPACES[1], scalar, n=2, ranks=2)
    problem['offset'] = (0., 0.)
    solved = runner.solve(problem); dataset = solved['dataset']
    comparison = field_difference({key: (2.,) for key in dataset['fields']}, dataset['fields'], 2e-9)
    error = norms(dataset, lambda x, y: (2., 0., 0.)); integrals = actual_integrals(problem, dataset, 0)
    require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-9, 'Boundary-zero reaction anchor gives wrong solution')
    require(abs(integrals['integral']-2) < 2e-9 and integrals['balance_abs'] < 2e-9,
            'Actual positive-interior reaction must retain nonzero mean and balance source')
    runner.record(problem['label'], ranks=2, expected_constant=2, reaction=scalar['reaction'],
                  comparison=comparison, independent_norms=error, output_sink_balance=integrals)


def run_singleton_anchor(runner):
    scalar = steady_scalar(2, 0, 1); scalar['reaction_regions'] = {'right_material': affine(0., 4., 2.)}
    problem = runner.problem('p2-single-rank-affine-anchor', SPACES[2], scalar, n=2, ranks=2, singleton=True)
    problem['offset'] = (0., 0.)
    solved = runner.solve(problem); dataset = solved['dataset']; system = dense_system(problem, dataset)
    counts = [{10: 0, 20: 0} for _ in range(2)]
    for cell in dataset['cells']:
        counts[cell['rank']][cell_tag(problem, cell)] += 1
    require(sorted(c[20] for c in counts) == [0, 1] and all(c[10] > 0 for c in counts),
            'Affine anchor must occur on exactly one cell/one rank')
    expected = solve_dense(system['operator'], system['load'](0)[0], {})
    comparison = field_difference({key: (u,) for key, u in zip(system['keys'], expected)}, dataset['fields'], 2e-8)
    integrals = actual_integrals(problem, dataset, 0)
    require(integrals['integral'] > .1 and integrals['balance_abs'] < 2e-9,
            'Single-rank affine reaction must anchor global mean and balance unit source')
    runner.record(problem['label'], ranks=2, comparison=comparison, region_cells_by_rank=counts,
                  singleton_source_vertices=problem['singleton_cell'], output_sink_balance=integrals)


def run_effective_zero(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = steady_scalar(space[2], affine(-10., 1., 2.), 0, neumann_boundaries((-1, 1, -2, 2)))
        scalar['reaction_regions'] = {'domain': affine(0., 0., 0.), '20': 0.}
        problem = runner.problem('unused-affine-default-'+space[0], space, scalar, n=2, ranks=2, layered=True)
        problem['offset'] = (0., 0.)
        solved = runner.solve(problem); dataset = solved['dataset']
        expected = {key: (point[0]+2*point[1]-1.5,) for key, point in dataset['points'].items()}
        comparison = field_difference(expected, dataset['fields'], 2e-8 if space[2] == 2 else 2e-9)
        integrals = actual_integrals(problem, dataset, 0)
        require(abs(integrals['integral']) < 2e-9 and integrals['reaction_sink'] == 0,
                'Fully overridden affine default must retain zero-mean Neumann branch')
        before_partition = snapshot(problem['partition']); before_output = snapshot(solved['folder'])
        incompatible = copy.deepcopy(problem['cfg']); incompatible['scalar2d']['source'] = 1
        runner.solve(problem, 'incompatible-source', error='Incompatible pure Neumann load', cfg=incompatible)
        require(snapshot(problem['partition']) == before_partition and snapshot(solved['folder']) == before_output,
                'Rejected singular load modified accepted output or partition')
        runner.record(problem['label'], ranks=2, comparison=comparison,
                      configured_default_reaction=scalar['reaction'], effective_reaction=0,
                      output_integrals=integrals, incompatible_load_rejected=True,
                      accepted_output_unchanged=True, partition_unchanged=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'affine-reaction'; runner = Runner(args)
    try:
        run_transient(runner); run_steady_boundary_zero(runner); run_singleton_anchor(runner); run_effective_zero(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
