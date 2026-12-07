"""Independent FE reaction evolution, sink balance and global anchoring.

The existing capacity oracle supplies five-point FE quadrature, M/K assembly
and dense elimination. This test adds its own regional reaction matrix and
source, uses endpoint alpha / variable-step BDF2 equations, and reintegrates
the emitted fields for the physical reaction sink. No production helper is
called by the reference calculation.
"""
import argparse
import copy
import json
from pathlib import Path
import traceback

from verify_scalar_capacity import (TIMESTEPS, basis, capacity, dense_system as capacity_system,
                                    diffusivity, exterior_traces, function, manufactured_value,
                                    matvec, quadrature, solve_dense)
from verify_scalar_materials import (Runner, SPACES, accepted_snapshots, explicit_patch,
                                     field_difference, norms, require, snapshot)


def make_problem(runner, label, space, ranks, scheme, manufactured=False, insulated=False):
    """Independent overlaps: K on 10/20, c only on20, r only on10."""
    scalar = explicit_patch(space[2], quadratic=True, transient=True)
    scalar.update(capacity=2, capacity_regions={'20': 5}, reaction=.75,
                  reaction_regions={'domain': 2.25},
                  regions={'domain': [[1., .25], [.25, 4.]], '20': [[2., -.25], [-.25, 3.]]})
    if manufactured:
        scalar.pop('source'); scalar.pop('initial'); scalar.pop('regions')
        scalar.update(manufactured='quadratic', manufactured_rate=-1)
        for boundary in scalar['boundaries']:
            boundary.pop('value', None)
    if insulated:
        require(not manufactured, 'Insulated fixture requires explicit source')
        scalar.update(source=1, initial=2)
        scalar['boundaries'] = neumann_boundaries()
    return runner.problem(label, space, scalar, n=2, ranks=ranks, layered=True, scheme=scheme)


def neumann_boundaries(values=(0, 0, 0, 0)):
    return [dict(region=name, type='neumann', value=value)
            for name, value in zip(('left', 'right', 'bottom', 'top'), values)]


def cell_tag(problem, cell):
    if problem.get('singleton_cell'):
        vertices = tuple(key[0] for key in cell['identity'])
        return 20 if vertices == problem['singleton_cell'] else 10
    corners = cell['points'][:4 if cell['kind'] == 9 else 3]
    return 10 if sum(p[0] for p in corners)/len(corners) < .5 else 20


def reaction(problem, cell):
    scalar = problem['cfg']['scalar2d']
    aliases = {'domain': 10, 'right_material': 20}
    overrides = {aliases[key] if key in aliases else int(key): value
                 for key, value in scalar.get('reaction_regions', {}).items()}
    return overrides.get(cell_tag(problem, cell), scalar.get('reaction', 0.))


def reaction_matrix(problem, dataset, override=None):
    keys = sorted(dataset['fields'])
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == len(keys), 'Oracle fixture has coincident nodal coordinates')
    matrix = [[0.]*len(keys) for _ in keys]
    samples = []
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        true_r = reaction(problem, cell)
        coefficient = true_r if override is None else override
        for x, y, shape, _, weight in quadrature(cell):
            samples.append((ids, x, y, shape, weight, true_r))
            for i, row in enumerate(ids):
                for j, col in enumerate(ids):
                    matrix[row][col] += weight*coefficient*shape[i]*shape[j]
    require(max(abs(matrix[i][j]-matrix[j][i]) for i in range(len(keys))
                for j in range(len(keys))) < 1e-13, 'Independent reaction matrix is asymmetric')
    return matrix, samples


def reaction_system(problem, dataset, override=None):
    system = capacity_system(problem, dataset)
    matrix, samples = reaction_matrix(problem, dataset, override)
    system['stiffness'] = [[k+r for k, r in zip(kr, rr)]
                           for kr, rr in zip(system['stiffness'], matrix)]
    system['reaction'] = matrix
    capacity_load = system['load']

    def load(time):
        rhs, total = capacity_load(time)
        if problem['cfg']['scalar2d'].get('manufactured'):
            for ids, x, y, shape, weight, true_r in samples:
                source = true_r*manufactured_value(x, y, time)[0]
                total += weight*source
                for i, row in enumerate(ids):
                    rhs[row] += weight*shape[i]*source
        return rhs, total

    system['load'] = load
    return system


def physical_flux(problem, dataset, keys, values):
    """Outward K grad(u) from FE traces, including essential boundaries."""
    nodal = {tuple(dataset['points'][key]): u for key, u in zip(keys, values)}
    total = 0.
    for cell in dataset['cells']:
        k = diffusivity(cell, problem['cfg']['scalar2d'])
        vertices = cell['points'][:4 if cell['kind'] == 9 else 3]
        origin, first, last = vertices[0], vertices[1], vertices[-1]
        a, b = first[0]-origin[0], last[0]-origin[0]
        c, d = first[1]-origin[1], last[1]-origin[1]
        determinant = a*d-b*c
        local = [nodal[tuple(point)] for point in cell['points']]
        for _, normal, x, y, _, weight in exterior_traces(cell):
            # The bounded fixtures have affine triangles/rectangular quads.
            dx, dy = x-origin[0], y-origin[1]
            r, s = (d*dx-b*dy)/determinant, (-c*dx+a*dy)/determinant
            gradients = basis(cell, r, s)[3]
            gradient = [sum(g[axis]*u for g, u in zip(gradients, local)) for axis in range(2)]
            total += weight*sum(normal[i]*k[i][j]*gradient[j] for i in range(2) for j in range(2))
    return total


def reference_trajectory(problem, dataset, override=None):
    system = reaction_system(problem, dataset, override)
    mass = system['mass']; operator = system['stiffness']; keys = system['keys']
    previous = system['initial']; older = None; velocity = [0.]*len(keys)
    scheme = problem['cfg']['time']['scheme']
    time = 0.; previous_h = None; steps = []
    for step, h in enumerate(TIMESTEPS, 1):
        alpha = scheme == 'generalized_alpha' and step > 1
        if alpha:
            rho = problem['cfg']['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho); gamma = .5+am-af
            leading = am/(gamma*h)
            load, source = system['load'](time+af*h)
            matrix = [[leading*m+af*k for m, k in zip(mr, kr)]
                      for mr, kr in zip(mass, operator)]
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
                   zip(load, matvec(mass, previous), matvec(mass, older) if older else [0.]*len(keys))]
        current = solve_dense(matrix, rhs, system['essential'](time+h))
        if alpha:
            next_velocity = [(u-v)/(gamma*h)-(1-gamma)/gamma*d
                             for u, v, d in zip(current, previous, velocity)]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
        else:
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
        stage = [(1-af)*old+af*new for old, new in zip(previous, current)]
        rate = sum(matvec(mass, derivative))
        sink = sum(matvec(system['reaction'], stage))
        flux = physical_flux(problem, dataset, keys, stage)
        time += h
        fields = {key: ((u, v) if scheme == 'generalized_alpha' else (u,))
                  for key, u, v in zip(keys, current, next_velocity)}
        steps.append(dict(time=time, evaluation_time=time-h+af*h, time_order=1 if step == 1 else 2,
                          fields=fields, integral=sum(w*u for w, u in zip(system['unit_integrals'], current)),
                          stage_rate_integral=rate, stage_source_integral=source,
                          stage_reaction_integral=sink, stage_flux_balance=rate-source-flux+sink))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
    return steps, system


def actual_integrals(problem, dataset, time, derivative=None):
    """Reintegrate actual output values; no dense reference vector is used."""
    scalar = problem['cfg']['scalar2d']
    integral = heat = rate = sink = source = 0.
    for cell in dataset['cells']:
        c, r = capacity(cell, scalar), reaction(problem, cell)
        local_rate = [derivative[tuple(p)] for p in cell['points']] if derivative else [0.]*len(cell['points'])
        for x, y, shape, _, weight in quadrature(cell):
            u = sum(n*v for n, v in zip(shape, cell['values']))
            integral += weight*u; heat += weight*c*u; sink += weight*r*u
            rate += weight*c*sum(n*v for n, v in zip(shape, local_rate))
            source += weight*function(scalar['source'], x, y, time)
    return dict(integral=integral, stored_heat=heat, capacity_rate=rate,
                reaction_sink=sink, source_integral=source, balance_abs=abs(rate+sink-source))


def output_balances(problem, snapshots):
    scalar = problem['cfg']['scalar2d']; first = snapshots[0]
    previous = {tuple(point): function(scalar['initial'], *point[:2], 0)
                for point in first['points'].values()}
    older = None; time = 0.; previous_h = None; balances = []
    for step, (h, dataset) in enumerate(zip(TIMESTEPS, snapshots), 1):
        current = {tuple(dataset['points'][key]): value[0] for key, value in dataset['fields'].items()}
        if step == 1:
            a0, a1, a2 = 1/h, -1/h, 0.
        else:
            ratio = h/previous_h
            a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h; a2 = ratio*ratio/(h*(1+ratio))
        derivative = {point: a0*u+a1*previous[point]+a2*(older[point] if older else 0.)
                      for point, u in current.items()}
        time += h
        integrals = actual_integrals(problem, dataset, time, derivative)
        require(integrals['balance_abs'] < 2e-9, 'Actual output does not balance capacity rate + reaction sink = source')
        require(integrals['reaction_sink'] > .1 and integrals['capacity_rate'] < -.1,
                'Insulated reaction evolution must be nontrivial')
        balances.append(dict(time=time, **integrals))
        older, previous, previous_h = previous, current, h
    return balances


def run_transient(runner):
    cases = [('p1-insulated-mpi1', SPACES[0], 1, 'bdf2', False, True),
             ('p1-insulated-mpi2', SPACES[0], 2, 'bdf2', False, True),
             ('q1-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', False, False),
             ('p2-bdf2-mpi2', SPACES[2], 2, 'bdf2', False, False),
             ('q1-mms-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', True, False),
             ('p2-mms-bdf2-mpi2', SPACES[2], 2, 'bdf2', True, False)]
    mpi_reference = None
    for label, space, ranks, scheme, manufactured, insulated in cases:
        problem = make_problem(runner, label, space, ranks, scheme, manufactured, insulated)
        solved = runner.solve(problem); snapshots = accepted_snapshots(problem, solved)
        expected, system = reference_trajectory(problem, solved['dataset'])
        ignored, _ = reference_trajectory(problem, solved['dataset'], override=0.)
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(snapshots) == len(solved['history']) == len(expected) == 4, 'Expected four accepted steps')
        comparisons = []; diagnostics = []
        for actual, target, history in zip(snapshots, expected, solved['history']):
            for key in ('time', 'evaluation_time'):
                require(abs(history[key]-target[key]) < 1e-14, 'Incorrect accepted/stage time')
            require(history['time_order'] == target['time_order'], 'Incorrect time order/startup')
            comparisons.append(dict(time=history['time'], **field_difference(target['fields'], actual['fields'], tolerance)))
            if space[2] == 1:
                require(all(k in history for k in ('stage_reaction_integral', 'stage_flux_balance')),
                        'Reaction configuration must expose the reaction stage diagnostics')
            error = {}
            for key in ('integral', 'stage_rate_integral', 'stage_source_integral',
                        'stage_reaction_integral', 'stage_flux_balance'):
                if key in history:
                    error[key] = abs(history[key]-target[key])
                    require(error[key] < 2e-9, f'{label}: {key} differs from independent integral')
            diagnostics.append(dict(time=history['time'], absolute_errors=error))
        sensitivity = max(abs(a-b) for correct, wrong in zip(expected, ignored)
                          for key in correct['fields'] for a, b in zip(correct['fields'][key], wrong['fields'][key]))
        require(sensitivity > 100*tolerance, 'Fixture cannot detect omitted reaction matrix')
        balances = output_balances(problem, snapshots) if insulated else []
        mpi = None
        if insulated:
            if mpi_reference is None:
                mpi_reference = snapshots
            else:
                mpi = [field_difference(a['fields'], b['fields'], 2e-9)
                       for a, b in zip(mpi_reference, snapshots)]
        scalar = problem['cfg']['scalar2d']
        total_r = sum(map(sum, system['reaction']))
        require(abs(total_r-1.5) < 2e-12, 'Reaction fallback/override integral must be 2.25/2+.75/2')
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured,
                      diffusivity_regions=scalar.get('regions', {}), capacity_regions=scalar['capacity_regions'],
                      default_reaction=scalar['reaction'], reaction_regions=scalar['reaction_regions'],
                      reaction_coefficient_integral=total_r, comparisons=comparisons,
                      diagnostics=diagnostics, ignored_reaction_field_difference=sensitivity,
                      output_sink_balance=balances, mpi=mpi)


def steady_scalar(degree, reaction_value, source, boundaries=None):
    return dict(degree=degree, mode='poisson', diffusivity=1, capacity=1, dt=.1, steps=1,
                initial=0, source=source, reaction=reaction_value,
                boundaries=neumann_boundaries() if boundaries is None else boundaries)


def run_steady_constant(runner):
    problem = runner.problem('q1-positive-neumann', SPACES[1], steady_scalar(1, 3, 6), n=2, ranks=2)
    solved = runner.solve(problem); dataset = solved['dataset']
    expected = {key: (2.,) for key in dataset['fields']}
    comparison = field_difference(expected, dataset['fields'], 2e-9)
    error = norms(dataset, lambda x, y: (2., 0., 0.))
    integrals = actual_integrals(problem, dataset, 0)
    require(error['l2_error'] < 2e-9 and error['h1_error'] < 2e-9, 'Positive-reaction Neumann constant solution incorrect')
    require(abs(integrals['integral']-2) < 2e-9 and integrals['balance_abs'] < 2e-9,
            'Positive reaction must retain its unique nonzero mean and balance source')
    runner.record(problem['label'], ranks=2, reaction=3, source=6, expected_constant=2,
                  comparison=comparison, independent_norms=error, output_sink_balance=integrals)


def run_singleton_anchor(runner):
    scalar = steady_scalar(2, 0, 1); scalar['reaction_regions'] = {'right_material': 4}
    problem = runner.problem('p2-single-rank-anchor', SPACES[2], scalar, n=2, ranks=2, singleton=True)
    solved = runner.solve(problem); dataset = solved['dataset']; keys = sorted(dataset['fields'])
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    operator, _ = reaction_matrix(problem, dataset); rhs = [0.]*len(keys)
    counts = [{10: 0, 20: 0} for _ in range(2)]
    for cell in dataset['cells']:
        counts[cell['rank']][cell_tag(problem, cell)] += 1
        ids = [positions[tuple(point)] for point in cell['points']]
        for _, _, shape, gradients, weight in quadrature(cell):
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    operator[row][col] += weight*sum(a*b for a, b in zip(gradients[i], gradients[j]))
    require(sorted(c[20] for c in counts) == [0, 1] and all(c[10] > 0 for c in counts),
            'Anchor fixture must have positive reaction on exactly one cell/one rank')
    expected = solve_dense(operator, rhs, {})
    comparison = field_difference({key: (u,) for key, u in zip(keys, expected)}, dataset['fields'], 2e-8)
    integrals = actual_integrals(problem, dataset, 0)
    require(integrals['integral'] > .1 and integrals['balance_abs'] < 2e-9,
            'Single-rank reaction must anchor the global mean and balance unit source')
    runner.record(problem['label'], ranks=2, comparison=comparison, region_cells_by_rank=counts,
                  singleton_source_vertices=problem['singleton_cell'], output_sink_balance=integrals)


def run_effective_zero(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = steady_scalar(space[2], 7, 0, neumann_boundaries((-1, 1, -2, 2)))
        scalar['reaction_regions'] = {'domain': 0, '20': 0}
        problem = runner.problem('effective-zero-'+space[0], space, scalar, n=2, ranks=2, layered=True)
        solved = runner.solve(problem); dataset = solved['dataset']
        require(set(cell_tag(problem, c) for c in dataset['cells']) == {10, 20}
                and all(reaction(problem, c) == 0 for c in dataset['cells']), 'Default reaction not fully overridden')
        expected = {key: (point[0]+2*point[1]-1.5,) for key, point in dataset['points'].items()}
        comparison = field_difference(expected, dataset['fields'], 2e-8 if space[2] == 2 else 2e-9)
        integrals = actual_integrals(problem, dataset, 0)
        require(abs(integrals['integral']) < 2e-9 and integrals['reaction_sink'] == 0,
                'Effective zero reaction must retain the physical zero-mean Neumann branch')
        before_partition = snapshot(problem['partition']); before_output = snapshot(solved['folder'])
        incompatible = copy.deepcopy(problem['cfg']); incompatible['scalar2d']['source'] = 1
        runner.solve(problem, 'incompatible-source', error='Incompatible pure Neumann load', cfg=incompatible)
        require(snapshot(problem['partition']) == before_partition and snapshot(solved['folder']) == before_output,
                'Rejected singular load modified accepted output or partition')
        runner.record(problem['label'], ranks=2, comparison=comparison, configured_default_reaction=7,
                      effective_reaction=0, output_integrals=integrals, incompatible_load_rejected=True,
                      accepted_output_unchanged=True, partition_unchanged=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'reaction'
    runner = Runner(args)
    try:
        run_transient(runner)
        run_steady_constant(runner)
        run_singleton_anchor(runner)
        run_effective_zero(runner)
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
