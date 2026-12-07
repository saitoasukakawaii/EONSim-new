"""Affine reaction identity, constant-form compatibility and safe rejection.

The separate numerical gate checks the discrete equation. This gate checks
accepted trajectories and checkpoint identity, including unused defaults,
then rejects bad syntax and a negative corner hidden from interior quadrature.
An optional GEN06 executable enables a focused bidirectional compatibility
probe; it is never silently replaced with the candidate executable.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_capacity import basis, make_problem as make_capacity_problem, quadrature
from verify_scalar_capacity_restart import preserved
from verify_scalar_materials import Runner, SPACES, digest, field_difference, require, snapshot
from verify_scalar_reaction_restart import rejected_restart, run_trajectory


def affine(constant, gx=0., gy=0.):
    return dict(constant=constant, gradient=[gx, gy])


def value(coefficient, x, y):
    return coefficient['constant'] + coefficient['gradient'][0]*x + coefficient['gradient'][1]*y


def constant_form(item):
    if isinstance(item, (int, float)):
        return affine(item, -0., 0.)
    result = copy.deepcopy(item)
    result['gradient'] = [-0. if x == 0 else x for x in result['gradient']]
    return result


def make_problem(runner, label, space, scheme):
    problem = make_capacity_problem(runner, label, space, 2, scheme)
    scalar = problem['cfg']['scalar2d']
    scalar.update(regions={'domain': [[1., .25], [.25, 4.]],
                           '20': [[2., -.25], [-.25, 3.]]},
                  capacity=affine(2., .5, 0.),
                  capacity_regions={'20': affine(4., 0., .5)})
    if space[2] == 1:
        scalar.update(reaction=affine(.5, .25, 0.),
                      reaction_regions={'20': affine(2., 0., .5)})
    else:
        # Both actual tags override r. The unused default must still be saved,
        # independent of which regions have cells on an individual rank.
        scalar.update(reaction=affine(.5, .25, 0.),
                      reaction_regions={'domain': 0., '20': affine(2., -.25, .5)})
    return problem


def named_configuration(problem):
    cfg = copy.deepcopy(problem['cfg'])
    scalar = cfg['scalar2d']
    names = {'domain': '10', '20': 'right_material'}
    for key in ('regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {names[tag]: item for tag, item in scalar[key].items()}
    for key in ('capacity', 'reaction'):
        scalar[key] = constant_form(scalar[key])
        scalar[key + '_regions'] = {tag: constant_form(item)
                                   for tag, item in scalar[key + '_regions'].items()}
    return cfg


def run_restart(runner):
    problems = []
    for label, space, scheme in [('q1-alpha', SPACES[1], 'generalized_alpha'),
                                  ('p2-bdf2', SPACES[2], 'bdf2')]:
        problem = make_problem(runner, label, space, scheme)
        problems.append(problem)
        scalar = problem['cfg']['scalar2d']
        state = run_trajectory(runner, problem,
                               [('restored', problem['cfg']),
                                ('named-regions-signed-zero', named_configuration(problem))])
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      material_input={key: scalar[key] for key in
                                      ('diffusivity', 'regions', 'capacity', 'capacity_regions',
                                       'reaction', 'reaction_regions')},
                      reaction_fallback_unused=space[2] == 2,
                      normalized_names_tags_and_zero_gradients_equal=True, **state['checks'])
        changes = []
        for component in ('constant', 'gradient'):
            cfg = copy.deepcopy(problem['cfg'])
            if component == 'constant':
                cfg['scalar2d']['reaction']['constant'] += .25
            else:
                cfg['scalar2d']['reaction']['gradient'][0] += .125
            changes.append(('changed-' + ('unused-' if space[2] == 2 else '') +
                            'reaction-fallback-' + component, cfg))
        for component in ('constant', 'gradient'):
            cfg = copy.deepcopy(problem['cfg'])
            if component == 'constant':
                cfg['scalar2d']['reaction_regions']['20']['constant'] += .25
            else:
                cfg['scalar2d']['reaction_regions']['20']['gradient'][1] += .125
            changes.append(('changed-regional-reaction-' + component, cfg))
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d'].pop('reaction_regions')
        changes.append(('deleted-reaction-regions', cfg))
        cfg = copy.deepcopy(problem['cfg'])
        if space[2] == 1:
            cfg['scalar2d']['reaction_regions']['domain'] = copy.deepcopy(scalar['reaction'])
            changes.append(('added-fallback-equal-reaction-region', cfg))
        else:
            # Replacing all laws by their constants must not collide with a
            # previous signature domain, even though their node zero may agree.
            cfg['scalar2d']['reaction'] = scalar['reaction']['constant']
            cfg['scalar2d']['reaction_regions']['20'] = scalar['reaction_regions']['20']['constant']
            changes.append(('removed-all-reaction-gradients', cfg))
        for label_part, key, regional, component in (
                ('capacity-default-constant', 'capacity', False, 'constant'),
                ('capacity-default-gradient', 'capacity', False, 'gradient'),
                ('capacity-regional-gradient', 'capacity_regions', True, 'gradient')):
            cfg = copy.deepcopy(problem['cfg'])
            law = cfg['scalar2d'][key]['20'] if regional else cfg['scalar2d'][key]
            if component == 'constant':
                law[component] += .25
            else:
                law[component][1] += .125
            changes.append(('changed-' + label_part, cfg))
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['diffusivity'][0][0] += .25
        changes.append(('changed-unused-diffusivity-default', cfg))
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['regions']['20'][0][0] += .25
        changes.append(('changed-regional-diffusivity', cfg))
        for name, cfg in changes:
            rejected_restart(runner, problem, name, cfg, state)
    return problems


def run_invalid(runner, problem):
    fallback = 'scalar2d.reaction must be a nonnegative finite number'
    regional = 'scalar2d.reaction_regions values must be nonnegative finite numbers'
    invalid = [('unsupported-sequence', 'reaction', [2, 1, 0], fallback),
               ('gradient-length', 'reaction', dict(constant=2, gradient=[1]), fallback),
               ('missing-constant', 'reaction', dict(gradient=[1, 0]), fallback),
               ('missing-gradient', 'reaction', dict(constant=2), fallback),
               ('unknown-key', 'reaction', dict(constant=2, gradient=[1, 0], rate=0), fallback),
               ('constant-type', 'reaction', dict(constant=[2], gradient=[1, 0]), fallback),
               ('nan-constant', 'reaction', affine('.nan', 1, 0), fallback),
               ('infinite-gradient', 'reaction', affine(2, '.inf', 0), fallback),
               ('constant-negative', 'reaction', affine(-1, -0., 0.), fallback),
               ('constant-negative-region', 'reaction_regions', {'20': affine(-1, 0., -0.)}, regional),
               ('regional-gradient-length', 'reaction_regions', {'20': dict(constant=2, gradient=[1])}, regional),
               ('non-map', 'reaction_regions', [1, 2],
                'scalar2d.reaction_regions must map tags/names to nonnegative reaction'),
               ('absent-tag', 'reaction_regions', {'999': affine(2, 1, 0)},
                'Scalar reaction tag absent from mesh'),
               ('wrong-dimension', 'reaction_regions', {'left': affine(2, 1, 0)},
                'Unknown physical region'),
               ('duplicate-alias', 'reaction_regions',
                {'20': affine(2, 1, 0), 'right_material': affine(2, 1, 0)},
                'Duplicate scalar reaction tag/name')]
    checkpoint = problem['folder'] / 'checkpoint'
    original = preserved(problem, checkpoint, problem['folder'] / 'partial', problem['folder'] / 'full')
    for label, key, item, error in invalid:
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d'][key] = item
        name = 'invalid-' + label
        destination = problem['folder'] / name / 'checkpoint'
        runner.solve(problem, name, ['-checkpoint', destination], error=error, cfg=cfg)
        require(not destination.exists() or not snapshot(destination),
                'Invalid affine reaction published a checkpoint')
        require(preserved(problem, checkpoint, problem['folder'] / 'partial',
                          problem['folder'] / 'full') == original,
                'Invalid affine reaction modified accepted data or partition')
        runner.record(name, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0,
                      original_checkpoint_output_partition_unchanged=True)


def gauss_values(cell, coefficient):
    nodes = sorted((1+sign*math.sqrt((3+branch*2*math.sqrt(6/5))/7))/2
                   for branch in (-1, 1) for sign in (-1, 1))
    four = [value(coefficient, *basis(cell, r, s if cell['kind'] == 9 else (1-r)*s)[:2])
            for r in nodes for s in nodes]
    five = [value(coefficient, x, y) for x, y, _, _, _ in quadrature(cell)]
    return four, five


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1,
                      capacity=2, reaction=0., reaction_regions={'20': 0.}, dt=.035, steps=4,
                      initial=1, source=0,
                      boundaries=[dict(region=side, type='dirichlet', value=1)
                                  for side in ('left', 'right', 'bottom', 'top')])
        problem = runner.problem('singleton-' + space[0], space, scalar,
                                 n=2, ranks=2, singleton=True, scheme='bdf2')
        control = runner.solve(problem, 'control', ['-stop_after', 1])
        require([int(row['scalar_step']) for row in control['history']] == [1],
                'Singleton control must stop at its first accepted step')
        comparison = field_difference({key: (1.,) for key in control['dataset']['fields']},
                                      control['dataset']['fields'], 2e-9)
        counts = [{10: 0, 20: 0} for _ in range(2)]
        selected = []
        for cell in control['dataset']['cells']:
            singleton = tuple(key[0] for key in cell['identity']) == problem['singleton_cell']
            counts[cell['rank']][20 if singleton else 10] += 1
            if singleton:
                selected.append(cell)
        require(len(selected) == 1 and sorted(c[20] for c in counts) == [0, 1] and
                all(c[10] > 0 for c in counts), 'Expected one singleton cell on one active rank')
        cell = selected[0]; failed_rank = cell['rank']
        corner_min = min(x+y for x, y, _ in cell['points'][:3])
        coefficient = affine(-corner_min, 1., 1.)
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['reaction_regions'] = {'20': coefficient}
        zero_corner = runner.solve(problem, 'zero-corner-accepted', ['-stop_after', 1], cfg=cfg)
        require([int(row['scalar_step']) for row in zero_corner['history']] == [1],
                'Nonnegative affine reaction with a zero corner must be accepted')
        runner.record(problem['label'] + '-controls', ranks=2, comparison=comparison,
                      region_cells_by_rank=counts, singleton_rank=failed_rank,
                      singleton_source_vertices=problem['singleton_cell'],
                      zero_corner_accepted=True,
                      zero_corner_values=[value(coefficient, x, y) for x, y, _ in cell['points'][:3]])
        original_partition = snapshot(problem['partition'])
        original_output = snapshot(control['folder'])
        faults = [('negative-vertex', affine(-corner_min-.001, 1., 1.)),
                  ('finite-coefficient-overflow', affine(1.6e308, 8e307, 0.))]
        for label, coefficient in faults:
            require(all(math.isfinite(x) for x in [coefficient['constant'], *coefficient['gradient']]),
                    'Local failure fixture must have only finite input coefficients')
            vertices = [value(coefficient, x, y) for x, y, _ in cell['points'][:3]]
            four, five = gauss_values(cell, coefficient)
            if label == 'finite-coefficient-overflow':
                require(any(not math.isfinite(x) for x in vertices),
                        'Expected overflow during physical-coordinate evaluation')
            else:
                require(min(vertices) < 0 and min(four) > 0 and min(five) > 0,
                        'Negative corner must remain invisible at all interior Gauss points')
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['reaction_regions'] = {'20': coefficient}
            checkpoint = problem['folder'] / label / 'checkpoint'
            error = 'Scalar reaction must be nonnegative and finite at every cell vertex'
            runner.solve(problem, label, ['-checkpoint', checkpoint], error=error, cfg=cfg)
            log = (problem['folder'] / label / 'run.log').read_text()
            stage = 'P2' if space[2] == 2 else 'Scalar'
            require(f'{stage} geometry failed on rank {failed_rank}' in log and
                    set(re.findall(r'(?:Scalar|P2) geometry failed on rank (\d+)', log)) == {str(failed_rank)},
                    'Local reaction failure did not identify its sole failing rank')
            require(not checkpoint.exists() or not snapshot(checkpoint),
                    'Local reaction failure published a checkpoint')
            require(snapshot(problem['partition']) == original_partition and
                    snapshot(control['folder']) == original_output,
                    'Local reaction failure modified the partition or accepted output')
            runner.record(problem['label'] + '-' + label, ranks=2, rejected=True,
                          expected_error=error, failing_rank=failed_rank, reaction=coefficient,
                          vertex_values=[x if math.isfinite(x) else 'nonfinite' for x in vertices],
                          gauss4_min=min(four) if all(math.isfinite(x) for x in four) else None,
                          gauss5_min=min(five) if all(math.isfinite(x) for x in five) else None,
                          fields_published=0, checkpoint_files=0,
                          partition_unchanged=True, accepted_output_unchanged=True)


def legacy_problem(runner, label, space, scheme, domain):
    problem = make_capacity_problem(runner, label, space, 2, scheme)
    scalar = problem['cfg']['scalar2d']
    scalar.pop('capacity_regions')
    scalar['diffusivity'] = 1.
    if domain != 'uniform':
        scalar.update(diffusivity=[[3., .5], [.5, 4.]],
                      regions={'domain': [[1., .25], [.25, 4.]],
                               '20': [[2., -.25], [-.25, 3.]]})
    if domain in ('capacity', 'reaction', 'affine-capacity'):
        scalar['capacity_regions'] = {'20': 4.}
    if domain in ('reaction', 'affine-capacity'):
        scalar.update(reaction=.5, reaction_regions={'20': 0.})
    if domain == 'affine-capacity':
        scalar['capacity'] = affine(2., .5, 0.)
        scalar['capacity_regions']['20'] = affine(4., 0., .5)
    return problem


def zero_gradient_variant(problem):
    cfg = copy.deepcopy(problem['cfg'])
    scalar = cfg['scalar2d']
    scalar['reaction'] = constant_form(scalar.get('reaction', -0.))
    scalar['reaction_regions'] = {tag: constant_form(item)
                                  for tag, item in scalar.get('reaction_regions', {}).items()}
    return cfg


def run_zero_compatibility(runner):
    # The five historical domain choices occur independently in both solvers.
    # This same-binary gate proves normalization, not cross-version compatibility.
    for space, scheme in ((SPACES[1], 'generalized_alpha'), (SPACES[2], 'bdf2')):
        for domain in ('uniform', 'material', 'capacity', 'reaction', 'affine-capacity'):
            label = f'legacy-{space[0]}-{domain}'
            problem = legacy_problem(runner, label, space, scheme, domain)
            state = run_trajectory(runner, problem,
                                   [('zero-gradient-map', zero_gradient_variant(problem))])
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain,
                          same_binary_input_compatibility=True,
                          explicit_zero_gradient_maps_equal=True, **state['checks'])


def run_cross_version(runner, baseline):
    """Check GEN06 affine-capacity and reaction domains in both directions."""
    from verify_scalar_assembly_compatibility import (checkpoint_data, compare_checkpoints,
                                                      compare_runs, solve)
    candidate = Path(runner.args.executable).resolve()
    baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct baseline executable is required')
    h5dump = shutil.which('h5dump')
    require(h5dump, 'Activate the locked HDF5 environment before the cross-version probe')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline),
                                      commit=runner.args.baseline_commit)
    runner.store()
    try:
        for space, scheme, domain in ((SPACES[1], 'generalized_alpha', 'affine-capacity'),
                                       (SPACES[2], 'bdf2', 'reaction')):
            label = f'cross-version-{space[0]}-{domain}'
            spec = dict(ranks=2, scheme=scheme)
            problem = legacy_problem(runner, label, space, scheme, domain)
            configurations = {'baseline': copy.deepcopy(problem['cfg']),
                               'candidate': zero_gradient_variant(problem)}
            binaries = {'baseline': baseline, 'candidate': candidate}
            tolerance = 2e-8 if space[2] == 2 else 2e-9
            original_partition = snapshot(problem['partition'])
            full = {}; partial = {}; checkpoints = {}
            for name, binary in binaries.items():
                problem['cfg'] = configurations[name]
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
                problem['cfg'] = configurations[destination]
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
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain,
                          comparisons=comparisons,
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
    parser.add_argument('--baseline-executable', '--baseline', dest='baseline', type=Path,
                        help='Optional previous-version executable; run only the compatibility probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with --baseline')
    args = parser.parse_args(); args.checks = 'affine-reaction-restart'
    require(bool(args.baseline) == bool(args.baseline_commit),
            'Provide both --baseline and --baseline-commit, or neither')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            problems = run_restart(runner)
            run_invalid(runner, problems[0])
            run_local_failure(runner)
            run_zero_compatibility(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks,
                          cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']),
                          evidence=str(runner.work / 'evidence.json'))))


if __name__ == '__main__':
    main()
