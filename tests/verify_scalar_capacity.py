"""Regional scalar storage checked against an independent dense FE evolution.

The oracle reconstructs the emitted finite-element mesh, integrates with five
Gauss points per direction, and solves small dense systems without PETSc or
the production assembly/time helpers. Generalized-alpha is eliminated in the
endpoint unknown, independently of the application's stage-unknown mapping.
An insulated source-driven example also checks actual stored heat integral(c*u).
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_materials import (GAUSS, Runner, SPACES, accepted_snapshots,
                                     explicit_patch, field_difference, norms,
                                     require)


TIMESTEPS = (.03, .05, .02, .04)


def make_problem(runner, label, space, ranks, scheme, manufactured=False, insulated=False):
    """Two conforming regions: default c=2 on tag10 and c=5 on named tag20."""
    scalar = explicit_patch(space[2], quadratic=True, transient=True)
    scalar.update(capacity=2, capacity_regions={'20': 5})
    if manufactured:
        scalar.pop('source'); scalar.pop('initial')
        scalar.update(manufactured='quadratic', manufactured_rate=-1)
        for boundary in scalar['boundaries']:
            boundary.pop('value', None)
    if insulated:
        require(not manufactured, 'Insulated user problem must have explicit forcing')
        scalar.update(source=1, initial=2)
        scalar['boundaries'] = [dict(region=name, type='neumann', value=0)
                                for name in ('left', 'right', 'bottom', 'top')]
    return runner.problem(label, space, scalar, n=2, ranks=ranks, layered=True, scheme=scheme)


def function(data, x, y, time):
    if isinstance(data, (float, int)):
        return float(data)
    p = data['polynomial']
    return sum(a*b for a, b in zip(p, (1, x, y, x*x, x*y, y*y)))*math.exp(data.get('rate', 0)*time)


def manufactured_value(x, y, time):
    factor = math.exp(-time)
    return ((1+x+2*y+x*x+2*y*y)*factor,
            ((1+2*x)*factor, (2+4*y)*factor))


def regional_value(cell, default, overrides):
    corners = 4 if cell['kind'] == 9 else 3
    tag = 10 if sum(p[0] for p in cell['points'][:corners])/corners < .5 else 20
    names = {'domain': 10, 'right_material': 20}
    resolved = {names[name] if name in names else int(name): value
                for name, value in overrides.items()}
    return resolved.get(tag, default)


def capacity(cell, scalar):
    return regional_value(cell, scalar['capacity'], scalar.get('capacity_regions', {}))


def diffusivity(cell, scalar):
    value = regional_value(cell, scalar['diffusivity'], scalar.get('regions', {}))
    return [[value, 0.], [0., value]] if isinstance(value, (int, float)) else value


def basis(cell, r, s):
    """Physical nodal basis from interpolation polynomials and the XY Jacobian."""
    if cell['kind'] == 9:
        geometry = [(1-r)*(1-s), r*(1-s), r*s, (1-r)*s]
        derivatives = [(-(1-s), -(1-r)), (1-s, -r), (s, r), (-s, 1-r)]
    else:
        geometry = [1-r-s, r, s]
        derivatives = [(-1., -1.), (1., 0.), (0., 1.)]
    vertices = cell['points'][:len(geometry)]
    x, y = (sum(n*p[d] for n, p in zip(geometry, vertices)) for d in range(2))
    a = sum(p[0]*g[0] for p, g in zip(vertices, derivatives))
    b = sum(p[0]*g[1] for p, g in zip(vertices, derivatives))
    c = sum(p[1]*g[0] for p, g in zip(vertices, derivatives))
    d = sum(p[1]*g[1] for p, g in zip(vertices, derivatives))
    determinant = a*d-b*c
    require(determinant > 0, 'Oracle encountered inverted geometry')
    values = geometry
    if cell['kind'] == 22:
        l = 1-r-s
        values = [l*(2*l-1), r*(2*r-1), s*(2*s-1), 4*l*r, 4*r*s, 4*s*l]
        derivatives = [(-(4*l-1), -(4*l-1)), (4*r-1, 0.), (0., 4*s-1),
                       (4*(l-r), -4*r), (4*s, 4*r), (-4*s, 4*(l-s))]
    gradients = [((d*dr-c*ds)/determinant, (-b*dr+a*ds)/determinant)
                 for dr, ds in derivatives]
    return x, y, values, gradients, determinant


def quadrature(cell):
    for r, wr in GAUSS:
        for t, wt in GAUSS:
            s = t if cell['kind'] == 9 else (1-r)*t
            x, y, shape, gradient, determinant = basis(cell, r, s)
            yield x, y, shape, gradient, wr*wt*determinant*(1 if cell['kind'] == 9 else 1-r)


def exterior_traces(cell):
    refs = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] if cell['kind'] == 9 else [(0., 0.), (1., 0.), (0., 1.)]
    vertices = cell['points'][:len(refs)]
    for i, first in enumerate(vertices):
        j = (i+1) % len(vertices)
        second = vertices[j]
        side = next(((name, normal) for name, axis, limit, normal in (
            ('left', 0, 0, (-1., 0.)), ('right', 0, 1, (1., 0.)),
            ('bottom', 1, 0, (0., -1.)), ('top', 1, 1, (0., 1.)))
            if abs(first[axis]-limit) < 1e-13 and abs(second[axis]-limit) < 1e-13), None)
        if side is None:
            continue
        length = math.hypot(second[0]-first[0], second[1]-first[1])
        for t, w in GAUSS:
            r, s = ((1-t)*refs[i][d]+t*refs[j][d] for d in range(2))
            x, y, shape, _, _ = basis(cell, r, s)
            yield side[0], side[1], x, y, shape, w*length


def dense_system(problem, dataset, mass_override=None):
    scalar = problem['cfg']['scalar2d']
    keys = sorted(dataset['fields'])
    # Coordinates locate already validated integer identities in this simple,
    # non-overlapping fixture; integer source IDs never pass through float.
    positions = {tuple(dataset['points'][key]): i for i, key in enumerate(keys)}
    require(len(positions) == len(keys), 'Fixture must have unique nodal coordinates')
    count = len(keys)
    mass = [[0.]*count for _ in keys]
    stiffness = [[0.]*count for _ in keys]
    unit_integrals = [0.]*count
    volume = []
    boundary = []
    boundaries = {b['region']: b for b in scalar['boundaries']}
    for cell in dataset['cells']:
        ids = [positions[tuple(point)] for point in cell['points']]
        k = diffusivity(cell, scalar)
        true_capacity = capacity(cell, scalar)
        local_capacity = true_capacity if mass_override is None else mass_override
        for x, y, shape, gradient, weight in quadrature(cell):
            volume.append((ids, x, y, shape, weight, true_capacity, k))
            for i, row in enumerate(ids):
                unit_integrals[row] += weight*shape[i]
                for j, col in enumerate(ids):
                    mass[row][col] += weight*local_capacity*shape[i]*shape[j]
                    stiffness[row][col] += weight*sum(gradient[i][a]*k[a][b]*gradient[j][b]
                                                     for a in range(2) for b in range(2))
        for name, normal, x, y, shape, weight in exterior_traces(cell):
            bc = boundaries[name]
            if bc['type'] == 'dirichlet':
                continue
            boundary.append((ids, x, y, shape, weight, normal, bc, k))
            if bc['type'] == 'robin':
                for i, row in enumerate(ids):
                    for j, col in enumerate(ids):
                        stiffness[row][col] += weight*bc['coefficient']*shape[i]*shape[j]
    symmetry = max(abs(mass[i][j]-mass[j][i]) for i in range(count) for j in range(count))
    require(symmetry < 1e-13, 'Independent consistent mass is not symmetric')
    require(abs(sum(unit_integrals)-1) < 2e-12, 'Fixture area is not one')
    if mass_override is None:
        require(abs(sum(map(sum, mass))-3.5) < 2e-12, 'Regional total capacity must be 2/2+5/2')

    def load(time):
        rhs = [0.]*count
        volume_total = 0.
        for ids, x, y, shape, weight, c, k in volume:
            if scalar.get('manufactured'):
                u, _ = manufactured_value(x, y, time)
                # Full Hessian contraction: Hxy=0 for this quadratic oracle.
                source = -c*u-(2*k[0][0]+4*k[1][1])*math.exp(-time)
            else:
                source = function(scalar['source'], x, y, time)
            volume_total += weight*source
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]*source
        for ids, x, y, shape, weight, normal, bc, k in boundary:
            if scalar.get('manufactured'):
                u, gradient = manufactured_value(x, y, time)
                value = sum(normal[a]*k[a][b]*gradient[b] for a in range(2) for b in range(2))
                if bc['type'] == 'robin':
                    value += bc['coefficient']*u
            else:
                value = function(bc['value'], x, y, time)
            for i, row in enumerate(ids):
                rhs[row] += weight*shape[i]*value
        return rhs, volume_total

    def essential(time):
        prescribed = {}
        for i, key in enumerate(keys):
            x, y = dataset['points'][key][:2]
            for name, distance in (('left', x), ('right', x-1), ('bottom', y), ('top', y-1)):
                bc = boundaries[name]
                if bc['type'] == 'dirichlet' and abs(distance) < 1e-13:
                    prescribed[i] = (manufactured_value(x, y, time)[0] if scalar.get('manufactured')
                                     else function(bc['value'], x, y, time))
        return prescribed

    initial = [(manufactured_value(*dataset['points'][key][:2], 0)[0] if scalar.get('manufactured')
                else function(scalar['initial'], *dataset['points'][key][:2], 0)) for key in keys]
    return dict(keys=keys, mass=mass, stiffness=stiffness, initial=initial, load=load,
                essential=essential, unit_integrals=unit_integrals, mass_symmetry_error=symmetry)


def matvec(matrix, vector):
    return [sum(a*b for a, b in zip(row, vector)) for row in matrix]


def solve_dense(matrix, rhs, prescribed):
    """Free-submatrix Dirichlet lifting and Gaussian elimination with pivoting."""
    n = len(rhs)
    free = [i for i in range(n) if i not in prescribed]
    a = [[matrix[i][j] for j in free]+[rhs[i]-sum(matrix[i][j]*v for j, v in prescribed.items())]
         for i in free]
    for i in range(len(free)):
        pivot = max(range(i, len(free)), key=lambda row: abs(a[row][i]))
        require(abs(a[pivot][i]) > 0 and math.isfinite(a[pivot][i]), 'Singular dense oracle system')
        a[i], a[pivot] = a[pivot], a[i]
        for j in range(i+1, len(free)):
            factor = a[j][i]/a[i][i]
            a[j][i] = 0.
            for k in range(i+1, len(free)+1):
                a[j][k] -= factor*a[i][k]
    values = [0.]*n
    for j, v in prescribed.items():
        values[j] = v
    for i in reversed(range(len(free))):
        values[free[i]] = (a[i][-1]-sum(a[i][j]*values[free[j]] for j in range(i+1, len(free))))/a[i][i]
    return values


def reference_trajectory(problem, dataset, mass_override=None):
    """Endpoint-form generalized-alpha or variable-step BDF2, with BE startup."""
    system = dense_system(problem, dataset, mass_override)
    mass = system['mass']; stiffness = system['stiffness']; keys = system['keys']
    previous = system['initial']; older = None; velocity = [0.]*len(keys)
    scheme = problem['cfg']['time']['scheme']
    times = []; time = 0.; previous_h = None
    for step, h in enumerate(TIMESTEPS, 1):
        alpha = scheme == 'generalized_alpha' and step > 1
        if alpha:
            rho = problem['cfg']['time']['rho_infinity']
            am = (3-rho)/(2*(1+rho)); af = 1/(1+rho); gamma = .5+am-af
            leading = am/(gamma*h)
            load, source_integral = system['load'](time+af*h)
            m_previous = matvec(mass, previous); k_previous = matvec(stiffness, previous)
            m_velocity = matvec(mass, velocity)
            matrix = [[leading*m+af*k for m, k in zip(mr, kr)] for mr, kr in zip(mass, stiffness)]
            rhs = [f+leading*mu-(1-af)*ku+(am/gamma-1)*mv
                   for f, mu, ku, mv in zip(load, m_previous, k_previous, m_velocity)]
        else:
            af = 1.
            if scheme == 'bdf2' and step > 1:
                ratio = h/previous_h
                a0 = (1+2*ratio)/(h*(1+ratio)); a1 = -(1+ratio)/h
                a2 = ratio*ratio/(h*(1+ratio))
            else:
                a0, a1, a2 = 1/h, -1/h, 0.
            load, source_integral = system['load'](time+h)
            matrix = [[a0*m+k for m, k in zip(mr, kr)] for mr, kr in zip(mass, stiffness)]
            m_previous = matvec(mass, previous)
            m_older = matvec(mass, older) if older is not None else [0.]*len(keys)
            rhs = [f-a1*mu-a2*mo for f, mu, mo in zip(load, m_previous, m_older)]
        current = solve_dense(matrix, rhs, system['essential'](time+h))
        if alpha:
            next_velocity = [(u-v)/(gamma*h)-(1-gamma)/gamma*d
                             for u, v, d in zip(current, previous, velocity)]
            derivative = [(1-am)*a+am*b for a, b in zip(velocity, next_velocity)]
        else:
            next_velocity = [(u-v)/h for u, v in zip(current, previous)]
            derivative = [a0*u+a1*v+a2*w for u, v, w in
                          zip(current, previous, older if older is not None else [0.]*len(keys))]
        time += h
        fields = {key: ((u, rate) if scheme == 'generalized_alpha' else (u,))
                  for key, u, rate in zip(keys, current, next_velocity)}
        times.append(dict(time=time, evaluation_time=time-h+af*h, time_order=1 if step == 1 else 2,
                          fields=fields, stage_rate_integral=sum(matvec(mass, derivative)),
                          stage_source_integral=source_integral,
                          integral=sum(w*u for w, u in zip(system['unit_integrals'], current)),
                          stored_heat=sum(matvec(mass, current))))
        older, previous, velocity, previous_h = previous, current, next_velocity, h
    return times, system


def stored_heat(dataset, scalar):
    # Reintegrate actual emitted FE values independently of the dense trajectory.
    return sum(weight*capacity(cell, scalar)*sum(n*u for n, u in zip(shape, cell['values']))
               for cell in dataset['cells'] for _, _, shape, _, weight in quadrature(cell))


def run(runner):
    cases = [('p1-insulated-mpi1', SPACES[0], 1, 'bdf2', False, True),
             ('p1-insulated-mpi2', SPACES[0], 2, 'bdf2', False, True),
             ('q1-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', False, False),
             ('p2-bdf2-mpi2', SPACES[2], 2, 'bdf2', False, False),
             ('q1-mms-alpha-mpi2', SPACES[1], 2, 'generalized_alpha', True, False),
             ('p2-mms-bdf2-mpi2', SPACES[2], 2, 'bdf2', True, False)]
    mpi_reference = None
    for label, space, ranks, scheme, manufactured, insulated in cases:
        problem = make_problem(runner, label, space, ranks, scheme, manufactured, insulated)
        if label == 'p2-bdf2-mpi2':
            # The K/c tag union contains K-only tag10 and overlapping tag20.
            # Both K overrides differ from the fallback; explicit data remain
            # arbitrary forcing/boundaries, not a manufactured interface field.
            problem['cfg']['scalar2d']['regions'] = {
                'domain': [[1., .25], [.25, 4.]], '20': [[2., -.25], [-.25, 3.]]}
        solved = runner.solve(problem)
        actual_steps = accepted_snapshots(problem, solved)
        expected_steps, system = reference_trajectory(problem, solved['dataset'])
        wrong_steps, _ = reference_trajectory(problem, solved['dataset'], mass_override=2.)
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        require(len(actual_steps) == len(expected_steps) == len(solved['history']) == 4, 'Expected four accepted steps')
        comparisons = []; energies = []
        for expected, actual, history in zip(expected_steps, actual_steps, solved['history']):
            require(abs(history['time']-expected['time']) < 1e-14, 'Accepted time changed')
            require(abs(history['evaluation_time']-expected['evaluation_time']) < 1e-14, 'Stage time changed')
            require(history['time_order'] == expected['time_order'], 'Unexpected time order/startup')
            comparison = field_difference(expected['fields'], actual['fields'], tolerance)
            comparison['time'] = history['time']; comparisons.append(comparison)
            for diagnostic in ('integral', 'stage_rate_integral', 'stage_source_integral'):
                if diagnostic in history:
                    require(abs(history[diagnostic]-expected[diagnostic]) < 2e-9,
                            f'{label}: {diagnostic} differs from independent integral')
            energy = stored_heat(actual, problem['cfg']['scalar2d'])
            if insulated:
                target = 7.+history['time']
                require(abs(energy-target) < 2e-9, f'Heat storage does not equal 2*integral(c)+t: {energy}, {target}')
                energies.append(dict(time=history['time'], stored_heat=energy, expected=target, absolute_error=abs(energy-target)))
        sensitivity = max(abs(a-b) for correct, wrong in zip(expected_steps, wrong_steps)
                          for key in correct['fields'] for a, b in zip(correct['fields'][key], wrong['fields'][key]))
        require(sensitivity > 100*tolerance, 'Fixture cannot detect ignored regional capacity')
        mpi = None
        if insulated:
            if mpi_reference is None:
                mpi_reference = actual_steps
            else:
                mpi = [field_difference(a['fields'], b['fields'], 2e-9)
                       for a, b in zip(mpi_reference, actual_steps)]
        continuum = None
        if manufactured:
            final_time = solved['history'][-1]['time']
            continuum = norms(solved['dataset'], lambda x, y: (manufactured_value(x, y, final_time)[0],
                                                               *manufactured_value(x, y, final_time)[1]))
        runner.record(label, ranks=ranks, scheme=scheme, manufactured=manufactured,
                      default_capacity=2, right_capacity=5, total_capacity=sum(map(sum, system['mass'])),
                      diffusivity_regions=problem['cfg']['scalar2d'].get('regions', {}),
                      capacity_regions=problem['cfg']['scalar2d']['capacity_regions'],
                      mass_symmetry_error=system['mass_symmetry_error'], comparisons=comparisons,
                      ignored_capacity_field_difference=sensitivity, mpi=mpi, energy=energies,
                      continuum_error=continuum)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'capacity'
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
