"""Affine diffusion identity, constant normalization and collective rejection.

This gate compares accepted histories and published fields, then changes each
configured coefficient to exercise complete checkpoint identity. Geometry
fixtures distinguish closed-cell positive definiteness from interior Gauss
sampling. The optional previous-version executable runs a separate, explicit
bidirectional compatibility probe; it is never replaced by the candidate.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_affine_reaction_restart import affine, legacy_problem as reaction_legacy_problem
from verify_scalar_capacity import basis, make_problem as make_capacity_problem, quadrature
from verify_scalar_capacity_restart import preserved
from verify_scalar_materials import Runner, SPACES, digest, field_difference, require, snapshot
from verify_scalar_reaction_restart import rejected_restart, run_trajectory


def matrix(value):
    return [[value, 0.], [0., value]] if isinstance(value, (int, float)) else copy.deepcopy(value)


def law(constant, gx=0., gy=0.):
    return dict(constant=copy.deepcopy(constant), gradient=[copy.deepcopy(gx), copy.deepcopy(gy)])


def evaluate(coefficient, x, y):
    tensors = [matrix(coefficient['constant']), *(matrix(g) for g in coefficient['gradient'])]
    return [[tensors[0][i][j]+x*tensors[1][i][j]+y*tensors[2][i][j]
             for j in range(2)] for i in range(2)]


def determinant(tensor):
    return tensor[0][0]*tensor[1][1]-tensor[0][1]*tensor[1][0]


def positive_definite(tensor):
    return (all(math.isfinite(x) for row in tensor for x in row) and
            tensor[0][0] > 0 and tensor[1][1] > 0 and determinant(tensor) > 0)


def equivalent_law(value):
    """Alternate scalar/tensor syntax, including signed zero coefficients."""
    result = copy.deepcopy(value) if isinstance(value, dict) else law(value)
    for key, component in [('constant', result['constant']),
                           ('gx', result['gradient'][0]), ('gy', result['gradient'][1])]:
        coefficient = matrix(component)
        coefficient = [[-0. if x == 0 else x for x in row] for row in coefficient]
        if key == 'constant':
            result[key] = coefficient
        else:
            result['gradient'][0 if key == 'gx' else 1] = coefficient
    return result


def make_problem(runner, label, space, scheme):
    problem = make_capacity_problem(runner, label, space, 2, scheme)
    scalar = problem['cfg']['scalar2d']
    scalar.update(diffusivity=law([[3., 1.], [1., 2.]],
                                  [[.5, .125], [.125, .25]],
                                  [[.25, -.05], [-.05, .5]]),
                  regions={'20': law([[2., .25], [.25, 3.]], .25,
                                     [[.1, 0.], [0., -.125]])},
                  capacity=affine(2., .5, 0.),
                  capacity_regions={'20': affine(4., 0., .5)},
                  reaction=affine(.5, .25, 0.),
                  reaction_regions={'20': affine(2., -.25, .5)})
    if space[2] == 2:
        # Every actual tag overrides K/c/r; all unused default coefficients must
        # remain in the signature, independent of each rank's local cell set.
        scalar['regions']['domain'] = [[1., .25], [.25, 4.]]
        scalar['capacity_regions']['domain'] = 2.
        scalar['reaction_regions']['domain'] = 0.
    return problem


def named_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    names = {'domain': '10', '20': 'right_material'}
    for key in ('regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {names[tag]: item for tag, item in scalar[key].items()}
    scalar['diffusivity'] = equivalent_law(scalar['diffusivity'])
    scalar['regions'] = {tag: equivalent_law(item) for tag, item in scalar['regions'].items()}
    return cfg


def change_tensor(coefficient, component, entry, delta=.125):
    key = coefficient['constant'] if component == 'constant' else coefficient['gradient'][component]
    value = matrix(key)
    i, j = {'xx': (0, 0), 'xy': (0, 1), 'yy': (1, 1)}[entry]
    value[i][j] += delta
    if i != j:
        value[j][i] += delta
    if component == 'constant':
        coefficient['constant'] = value
    else:
        coefficient['gradient'][component] = value


def run_restart(runner):
    problems = []
    for label, space, scheme in [('q1-alpha', SPACES[1], 'generalized_alpha'),
                                  ('p2-bdf2', SPACES[2], 'bdf2')]:
        problem = make_problem(runner, label, space, scheme); problems.append(problem)
        scalar = problem['cfg']['scalar2d']
        state = run_trajectory(runner, problem,
                               [('restored', problem['cfg']),
                                ('names-matrices-signed-zero', named_configuration(problem))])
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      material_input={key: scalar[key] for key in
                                      ('diffusivity', 'regions', 'capacity', 'capacity_regions',
                                       'reaction', 'reaction_regions')},
                      all_fallbacks_unused=space[2] == 2,
                      normalized_names_tensors_and_zero_gradients_equal=True, **state['checks'])
        changes = []
        for component, name in [('constant', 'constant'), (0, 'gx'), (1, 'gy')]:
            for regional in (False, True):
                for entry in ('xx', 'xy', 'yy'):
                    cfg = copy.deepcopy(problem['cfg'])
                    coefficient = cfg['scalar2d']['regions']['20'] if regional else cfg['scalar2d']['diffusivity']
                    change_tensor(coefficient, component, entry)
                    changes.append(('changed-' + ('regional' if regional else 'fallback') + '-K-' + name + '-' + entry, cfg))
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d'].pop('regions')
        changes.append(('deleted-diffusion-regions', cfg))
        cfg = copy.deepcopy(problem['cfg'])
        if space[2] == 1:
            cfg['scalar2d']['regions']['domain'] = copy.deepcopy(scalar['diffusivity'])
            changes.append(('added-fallback-equal-diffusion-region', cfg))
        else:
            cfg['scalar2d']['diffusivity'] = scalar['diffusivity']['constant']
            cfg['scalar2d']['regions']['20'] = scalar['regions']['20']['constant']
            changes.append(('removed-all-diffusion-gradients', cfg))
        for key in ('capacity', 'reaction'):
            for component in ('constant', 'gradient'):
                cfg = copy.deepcopy(problem['cfg'])
                if component == 'constant':
                    cfg['scalar2d'][key]['constant'] += .25
                else:
                    cfg['scalar2d'][key]['gradient'][0] += .125
                changes.append(('changed-' + key + '-fallback-' + component, cfg))
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d'][key + '_regions']['20']['gradient'][1] += .125
            changes.append(('changed-' + key + '-regional-gradient', cfg))
        for name, cfg in changes:
            rejected_restart(runner, problem, name, cfg, state)
    return problems


def run_invalid(runner, problem):
    fallback = 'scalar2d.diffusivity'
    regional = 'scalar2d.regions.20'
    invalid = [('unsupported-sequence', 'diffusivity', [2, 1, 0], fallback),
               ('empty-map', 'diffusivity', {}, fallback),
               ('missing-constant', 'diffusivity', dict(gradient=[1, 0]), fallback),
               ('missing-gradient', 'diffusivity', dict(constant=2), fallback),
               ('unknown-key', 'diffusivity', dict(constant=2, gradient=[1, 0], rate=0), fallback),
               ('gradient-length', 'diffusivity', dict(constant=2, gradient=[1]), fallback),
               ('gradient-non-sequence', 'diffusivity', dict(constant=2, gradient=1), fallback),
               ('constant-shape', 'diffusivity', law([2], 1, 0), fallback),
               ('constant-asymmetric', 'diffusivity', law([[2, .5], [.25, 1]], 1, 0), 'symmetric'),
               ('gradient-asymmetric', 'diffusivity', law(2, [[0, .5], [.25, 0]], 0), 'symmetric'),
               ('constant-nan', 'diffusivity', law('.nan', 1, 0), 'finite'),
               ('gradient-infinite', 'diffusivity', law(2, [[0, '.inf'], ['.inf', 0]], 0), 'finite'),
               ('constant-singular-zero-gradient', 'diffusivity', law([[1, 1], [1, 1]], -0., 0.), 'positive definite'),
               ('constant-indefinite-zero-gradient', 'diffusivity', law([[1, 2], [2, 1]], -0., 0.), 'positive definite'),
               ('constant-negative-zero-gradient', 'diffusivity', law(-1, -0., 0.), 'positive definite'),
               ('regional-gradient-length', 'regions', {'20': dict(constant=2, gradient=[1])}, regional),
               ('regional-zero-gradient-singular', 'regions', {'20': law([[1, 1], [1, 1]], 0., -0.)}, 'positive definite'),
               ('non-map', 'regions', [1, 2], 'scalar2d.regions must map tags/names to diffusivity'),
               ('absent-tag', 'regions', {'999': law(2, 1, 0)}, 'Scalar material tag absent from mesh'),
               ('wrong-dimension', 'regions', {'left': law(2, 1, 0)}, 'Unknown physical region'),
               ('duplicate-alias', 'regions', {'20': law(2, 1, 0), 'right_material': law(2, 1, 0)},
                'Duplicate scalar material tag/name')]
    checkpoint = problem['folder'] / 'checkpoint'
    original = preserved(problem, checkpoint, problem['folder'] / 'partial', problem['folder'] / 'full')
    for label, key, item, error in invalid:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d'][key] = item
        name = 'invalid-' + label; destination = problem['folder'] / name / 'checkpoint'
        runner.solve(problem, name, ['-checkpoint', destination], error=error, cfg=cfg)
        require(not destination.exists() or not snapshot(destination), 'Invalid diffusion published a checkpoint')
        require(preserved(problem, checkpoint, problem['folder'] / 'partial',
                          problem['folder'] / 'full') == original,
                'Invalid affine diffusion modified accepted data or partition')
        runner.record(name, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0,
                      original_checkpoint_output_partition_unchanged=True)


def sample_tensors(cell, coefficient):
    corners = 4 if cell['kind'] == 9 else 3
    vertices = [evaluate(coefficient, x, y) for x, y, _ in cell['points'][:corners]]
    nodes = sorted((1+sign*math.sqrt((3+branch*2*math.sqrt(6/5))/7))/2
                   for branch in (-1, 1) for sign in (-1, 1))
    four = [evaluate(coefficient, *basis(cell, r, s if cell['kind'] == 9 else (1-r)*s)[:2])
            for r in nodes for s in nodes]
    five = [evaluate(coefficient, x, y) for x, y, _, _, _ in quadrature(cell)]
    return vertices, four, five


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1, regions={'20': 1},
                      capacity=2, reaction=0., dt=.035, steps=4, initial=1, source=0,
                      boundaries=[dict(region=side, type='dirichlet', value=1)
                                  for side in ('left', 'right', 'bottom', 'top')])
        problem = runner.problem('singleton-' + space[0], space, scalar,
                                 n=2, ranks=2, singleton=True, scheme='bdf2')
        control = runner.solve(problem, 'control', ['-stop_after', 1])
        comparison = field_difference({key: (1.,) for key in control['dataset']['fields']},
                                      control['dataset']['fields'], 2e-9)
        counts = [{10: 0, 20: 0} for _ in range(2)]; selected = []
        for cell in control['dataset']['cells']:
            singleton = tuple(key[0] for key in cell['identity']) == problem['singleton_cell']
            counts[cell['rank']][20 if singleton else 10] += 1
            if singleton:
                selected.append(cell)
        require(len(selected) == 1 and sorted(c[20] for c in counts) == [0, 1] and
                all(c[10] > 0 for c in counts), 'Expected one singleton cell on one active rank')
        cell = selected[0]; failed_rank = cell['rank']
        corner_min = min(x+y for x, y, _ in cell['points'][:3])

        def corner_law(epsilon):
            # Diagonal entries stay positive. Only the determinant changes
            # sign, which a check of diagonal positivity alone cannot detect.
            off_diagonal = 1+epsilon+.5*corner_min
            return law([[1., off_diagonal], [off_diagonal, 1.]],
                       [[0., -.5], [-.5, 0.]], [[0., -.5], [-.5, 0.]])

        positive = corner_law(-.05)
        vertices, four, five = sample_tensors(cell, positive)
        require(not positive_definite(matrix(positive['constant'])) and
                all(positive_definite(t) for t in vertices+four+five),
                'Control must have a non-SPD intercept but SPD actual support')
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['regions'] = {'20': positive}
        accepted = runner.solve(problem, 'non-spd-intercept-accepted', ['-stop_after', 1], cfg=cfg)
        comparison_affine = field_difference({key: (1.,) for key in accepted['dataset']['fields']},
                                             accepted['dataset']['fields'], 2e-9)
        runner.record(problem['label'] + '-controls', ranks=2, comparison=comparison,
                      affine_comparison=comparison_affine, region_cells_by_rank=counts,
                      singleton_rank=failed_rank, singleton_source_vertices=problem['singleton_cell'],
                      non_spd_intercept_accepted=True, coefficient=positive,
                      vertex_determinants=[determinant(t) for t in vertices])
        original_partition = snapshot(problem['partition']); original_output = snapshot(control['folder'])
        faults = [('negative-corner-determinant', corner_law(.001)),
                  ('singular-corner', corner_law(0.)),
                  ('finite-coefficient-overflow', law(1.6e308, 8e307, 0.))]
        for label, coefficient in faults:
            require(all(math.isfinite(x) for component in [coefficient['constant'], *coefficient['gradient']]
                        for row in matrix(component) for x in row), 'Failure coefficients must be finite')
            vertices, four, five = sample_tensors(cell, coefficient)
            if label == 'finite-coefficient-overflow':
                require(any(not math.isfinite(x) for t in vertices for row in t for x in row),
                        'Expected coordinate evaluation overflow')
            else:
                require(all(t[0][0] > 0 and t[1][1] > 0 for t in vertices) and
                        min(determinant(t) for t in vertices) <= 0 and
                        all(positive_definite(t) for t in four+five),
                        'Corner failure must remain hidden from interior quadrature and diagonal checks')
            cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['regions'] = {'20': coefficient}
            checkpoint = problem['folder'] / label / 'checkpoint'
            error = 'Scalar diffusivity must be positive definite and finite at every cell vertex'
            runner.solve(problem, label, ['-checkpoint', checkpoint], error=error, cfg=cfg)
            log = (problem['folder'] / label / 'run.log').read_text()
            stage = 'P2' if space[2] == 2 else 'Scalar'
            require(f'{stage} geometry failed on rank {failed_rank}' in log and
                    set(re.findall(r'(?:Scalar|P2) geometry failed on rank (\d+)', log)) == {str(failed_rank)},
                    'Local diffusion failure did not identify its sole failing rank')
            require(not checkpoint.exists() or not snapshot(checkpoint), 'Local diffusion failure published a checkpoint')
            require(snapshot(problem['partition']) == original_partition and snapshot(control['folder']) == original_output,
                    'Local diffusion failure modified partition or accepted output')
            finite = all(math.isfinite(x) for t in vertices+four+five for row in t for x in row)
            runner.record(problem['label'] + '-' + label, ranks=2, rejected=True,
                          expected_error=error, failing_rank=failed_rank, diffusivity=coefficient,
                          vertex_determinants=[determinant(t) for t in vertices] if finite else None,
                          gauss4_min_determinant=min(determinant(t) for t in four) if finite else None,
                          gauss5_min_determinant=min(determinant(t) for t in five) if finite else None,
                          fields_published=0, checkpoint_files=0, partition_unchanged=True,
                          accepted_output_unchanged=True)


def legacy_problem(runner, label, space, scheme, domain):
    problem = reaction_legacy_problem(runner, label, space, scheme,
                                      'affine-capacity' if domain == 'affine-reaction' else domain)
    if domain == 'affine-reaction':
        problem['cfg']['scalar2d'].update(reaction=affine(.5, .25, 0.),
                                         reaction_regions={'20': affine(2., -.25, .5)})
    return problem


def zero_gradient_variant(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    scalar['diffusivity'] = equivalent_law(scalar['diffusivity'])
    if 'regions' in scalar:
        scalar['regions'] = {tag: equivalent_law(item) for tag, item in scalar['regions'].items()}
    return cfg


def run_zero_compatibility(runner):
    for space, scheme in ((SPACES[1], 'generalized_alpha'), (SPACES[2], 'bdf2')):
        for domain in ('uniform', 'material', 'capacity', 'reaction', 'affine-capacity', 'affine-reaction'):
            label = f'legacy-{space[0]}-{domain}'
            problem = legacy_problem(runner, label, space, scheme, domain)
            state = run_trajectory(runner, problem, [('zero-diffusion-gradient-map', zero_gradient_variant(problem))])
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain,
                          same_binary_input_compatibility=True, explicit_zero_gradient_maps_equal=True,
                          **state['checks'])


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import (checkpoint_data, compare_checkpoints,
                                                      compare_runs, solve)
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct baseline executable is required')
    h5dump = shutil.which('h5dump')
    require(h5dump, 'Activate locked HDF5 before the cross-version probe')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline),
                                      commit=runner.args.baseline_commit)
    runner.store()
    try:
        for space, scheme, domain in ((SPACES[1], 'generalized_alpha', 'affine-reaction'),
                                       (SPACES[2], 'bdf2', 'affine-capacity')):
            label = f'cross-version-{space[0]}-{domain}'; spec = dict(ranks=2, scheme=scheme)
            problem = legacy_problem(runner, label, space, scheme, domain)
            configs = {'baseline': copy.deepcopy(problem['cfg']), 'candidate': zero_gradient_variant(problem)}
            binaries = {'baseline': baseline, 'candidate': candidate}
            tolerance = 2e-8 if space[2] == 2 else 2e-9
            original_partition = snapshot(problem['partition']); full = {}; partial = {}; checkpoints = {}
            for name, binary in binaries.items():
                problem['cfg'] = configs[name]
                full[name] = solve(runner, problem, spec, name+'-full', binary)
                checkpoints[name] = problem['folder']/(name+'-checkpoint')
                partial[name] = solve(runner, problem, spec, name+'-partial', binary,
                                       stop=2, checkpoint=checkpoints[name])
            comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance),
                                partial=compare_runs(partial['baseline'], partial['candidate'], tolerance))
            snapshots = {name: snapshot(folder) for name, folder in checkpoints.items()}
            outputs = {name: snapshot(result['folder']) for name, result in partial.items()}
            for name, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                               ('candidate-to-baseline', 'baseline', 'candidate')):
                problem['cfg'] = configs[destination]
                actual = solve(runner, problem, spec, name, binaries[destination], restart=checkpoints[source])
                expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                                snapshots=full[destination]['snapshots'][2:])
                comparisons[name] = compare_runs(expected, actual, tolerance)
            states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump)
                      for name, folder in checkpoints.items()}
            require(all(snapshot(folder) == snapshots[name] for name, folder in checkpoints.items()),
                    'Cross-version restore modified a checkpoint')
            require(all(snapshot(result['folder']) == outputs[name] for name, result in partial.items()),
                    'Cross-version restore modified source output')
            require(snapshot(problem['partition']) == original_partition, 'Cross-version solve changed partition')
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain, comparisons=comparisons,
                          checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                          checkpoints=states, source_checkpoint_output_partition_unchanged=True)
        require(digest(baseline) == runner.evidence['baseline']['sha256'] and
                digest(candidate) == runner.evidence['binary_sha256'], 'A binary changed during the probe')
    finally:
        runner.args.executable = str(candidate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Optional previous-version executable; run only compatibility probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with baseline')
    args = parser.parse_args(); args.checks = 'affine-diffusion-restart'
    require(bool(args.baseline) == bool(args.baseline_commit),
            'Provide both --baseline-executable and --baseline-commit, or neither')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            problems = run_restart(runner)
            run_invalid(runner, problems[0]); run_local_failure(runner); run_zero_compatibility(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
