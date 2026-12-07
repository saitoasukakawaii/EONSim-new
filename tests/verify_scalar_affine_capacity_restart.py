"""Affine capacity restart identity, strict input and rank-local rejection.

The separate numerical gate checks the discrete evolution. These cases reuse
accepted trajectory readers and verify complete material identity, normalized
constant forms, and unchanged published data after a rejected solve/restart.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import traceback

from verify_scalar_capacity import basis, make_problem as make_capacity_problem, quadrature
from verify_scalar_capacity_restart import preserved
from verify_scalar_materials import Runner, SPACES, field_difference, require, snapshot
from verify_scalar_reaction_restart import run_trajectory


def affine(constant, gx=0., gy=0.):
    return dict(constant=constant, gradient=[gx, gy])


def value(coefficient, x, y):
    return coefficient['constant'] + coefficient['gradient'][0]*x + coefficient['gradient'][1]*y


def make_problem(runner, label, space, scheme):
    problem = make_capacity_problem(runner, label, space, 2, scheme)
    scalar = problem['cfg']['scalar2d']
    scalar.update(regions={'domain': [[1., .25], [.25, 4.]],
                           '20': [[2., -.25], [-.25, 3.]]},
                  reaction=.5, reaction_regions={'20': 2.5})
    if space[2] == 1:
        scalar.update(capacity=affine(2., .5, 0.),
                      capacity_regions={'20': affine(4., 0., .5)})
    else:
        # Both actual tags override c. Its unused fallback gradient must still
        # remain in the checkpoint identity, independent of each rank's cells.
        scalar.update(capacity=affine(2., .25, 0.),
                      capacity_regions={'domain': 2., '20': affine(4., -.25, .5)})
    return problem


def named_configuration(problem):
    cfg = copy.deepcopy(problem['cfg'])
    scalar = cfg['scalar2d']
    names = {'domain': '10', '20': 'right_material'}
    for key in ('regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {names[tag]: item for tag, item in scalar[key].items()}

    def signed_zero_form(item):
        if isinstance(item, (int, float)):
            return affine(item, -0., 0.)
        result = copy.deepcopy(item)
        result['gradient'] = [-0. if x == 0 else x for x in result['gradient']]
        return result

    scalar['capacity'] = signed_zero_form(scalar['capacity'])
    scalar['capacity_regions'] = {tag: signed_zero_form(item)
                                  for tag, item in scalar['capacity_regions'].items()}
    return cfg


def rejected_restart(runner, problem, label, cfg, state):
    folder = problem['folder'] / label
    folder.mkdir(parents=True, exist_ok=True)
    config = copy.deepcopy(cfg)
    # A rejected restart must not replace an old field, advance the pointer or
    # add even an unpublished generation at the original checkpoint location.
    config['output'] = str(state['full']['folder'] / 'solution.vtu')
    case = folder / 'case.json'
    case.write_text(json.dumps(config, indent=2) + '\n')
    error = 'Checkpoint mesh/partition/physics mismatch'
    runner.command([runner.args.mpiexec, '-n', problem['ranks'], runner.args.executable,
                    '-case', case, '-partition', problem['partition'],
                    '-restart', state['checkpoint'], '-checkpoint', state['checkpoint']],
                   folder / 'run.log', error=error)
    require(preserved(problem, state['checkpoint'], state['source']['folder'],
                      state['full']['folder']) == state['original'],
            'Rejected affine-capacity restart polluted checkpoint, output or partition')
    runner.record(problem['label'] + '-' + label, ranks=2, rejected=True, expected_error=error,
                  original_checkpoint_output_partition_unchanged=True)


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
                      fallback_unused=space[2] == 2,
                      normalized_names_tags_and_zero_gradients_equal=True, **state['checks'])
        changes = []
        for component in ('constant', 'gradient'):
            cfg = copy.deepcopy(problem['cfg'])
            if component == 'constant':
                cfg['scalar2d']['capacity']['constant'] += .25
            else:
                cfg['scalar2d']['capacity']['gradient'][0] += .125
            changes.append(('changed-' + ('unused-' if space[2] == 2 else '') +
                            'fallback-' + component, cfg))
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['capacity_regions']['20']['gradient'][1] += .125
        changes.append(('changed-regional-gradient', cfg))
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d'].pop('capacity_regions')
        changes.append(('deleted-capacity-regions', cfg))
        if space[2] == 1:
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['capacity_regions']['domain'] = copy.deepcopy(scalar['capacity'])
            changes.append(('added-fallback-equal-region', cfg))
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['reaction'] += .25
            changes.append(('changed-existing-reaction', cfg))
        else:
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['capacity_regions']['20']['constant'] += .25
            changes.append(('changed-regional-constant', cfg))
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['regions']['20'][0][0] += .25
            changes.append(('changed-existing-diffusivity', cfg))
        for name, cfg in changes:
            rejected_restart(runner, problem, name, cfg, state)
    return problems


def run_invalid(runner, problem):
    uniform = 'Invalid scalar2d coefficients/time'
    regional = 'scalar2d.capacity_regions values must be positive finite numbers'
    invalid = [('unsupported-sequence', 'capacity', [2, 1, 0], uniform),
               ('gradient-length', 'capacity', dict(constant=2, gradient=[1]), uniform),
               ('missing-constant', 'capacity', dict(gradient=[1, 0]), uniform),
               ('missing-gradient', 'capacity', dict(constant=2), uniform),
               ('unknown-key', 'capacity', dict(constant=2, gradient=[1, 0], rate=0), uniform),
               ('constant-type', 'capacity', dict(constant=[2], gradient=[1, 0]), uniform),
               ('nan-constant', 'capacity', affine('.nan', 1, 0), uniform),
               ('infinite-gradient', 'capacity', affine(2, '.inf', 0), uniform),
               ('constant-zero', 'capacity', affine(0, -0., 0.), uniform),
               ('constant-negative-region', 'capacity_regions', {'20': affine(-1, 0., -0.)}, regional),
               ('absent-tag', 'capacity_regions', {'999': affine(2, 1, 0)},
                'Scalar capacity tag absent from mesh'),
               ('wrong-dimension', 'capacity_regions', {'left': affine(2, 1, 0)},
                'Unknown physical region'),
               ('duplicate-alias', 'capacity_regions',
                {'20': affine(2, 1, 0), 'right_material': affine(2, 1, 0)},
                'Duplicate scalar capacity tag/name')]
    checkpoint = problem['folder'] / 'checkpoint'
    original = preserved(problem, checkpoint, problem['folder'] / 'partial', problem['folder'] / 'full')
    for label, key, item, error in invalid:
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d'][key] = item
        name = 'invalid-' + label
        destination = problem['folder'] / name / 'checkpoint'
        runner.solve(problem, name, ['-checkpoint', destination], error=error, cfg=cfg)
        require(not destination.exists() or not snapshot(destination),
                'Invalid affine capacity published a checkpoint')
        require(preserved(problem, checkpoint, problem['folder'] / 'partial',
                          problem['folder'] / 'full') == original,
                'Invalid affine capacity modified accepted data or partition')
        runner.record(name, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0,
                      original_checkpoint_output_partition_unchanged=True)


def gauss_values(cell, coefficient):
    # Independent Gauss-Legendre abscissae also prove the invalid corner is not
    # caught by the production four-point-per-direction interior sampling.
    nodes = sorted((1+sign*math.sqrt((3+branch*2*math.sqrt(6/5))/7))/2
                   for branch in (-1, 1) for sign in (-1, 1))
    four = [value(coefficient, *basis(cell, r, (1-r)*s)[:2]) for r in nodes for s in nodes]
    five = [value(coefficient, x, y) for x, y, _, _, _ in quadrature(cell)]
    return four, five


def run_local_failure(runner):
    for space, boundary_case, offset in ((SPACES[0], 'zero-vertex', 0.),
                                         (SPACES[2], 'negative-vertex', .001)):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1,
                      capacity=2, capacity_regions={'20': 2}, dt=.035, steps=4,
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
                all(c[10] > 0 for c in counts), 'Expected exactly one singleton cell on one active rank')
        cell = selected[0]; failed_rank = cell['rank']
        corner_min = min(x+y for x, y, _ in cell['points'][:3])
        faults = [(boundary_case, affine(-corner_min-offset, 1., 1.)),
                  ('finite-coefficient-overflow', affine(1.6e308, 8e307, 0.))]
        original_partition = snapshot(problem['partition'])
        original_output = snapshot(control['folder'])
        runner.record(problem['label'] + '-control', ranks=2, comparison=comparison,
                      region_cells_by_rank=counts, singleton_rank=failed_rank,
                      singleton_source_vertices=problem['singleton_cell'])
        for label, coefficient in faults:
            require(all(math.isfinite(x) for x in [coefficient['constant'], *coefficient['gradient']]),
                    'Local failure fixture must have only finite input coefficients')
            vertices = [value(coefficient, x, y) for x, y, _ in cell['points'][:3]]
            four, five = gauss_values(cell, coefficient)
            if label == 'finite-coefficient-overflow':
                require(any(not math.isfinite(x) for x in vertices),
                        'Expected overflow during physical-coordinate evaluation')
            else:
                require(min(vertices) <= 0 and min(four) > 0 and min(five) > 0,
                        'Corner failure must remain invisible at all interior Gauss points')
            cfg = copy.deepcopy(problem['cfg'])
            cfg['scalar2d']['capacity_regions'] = {'20': coefficient}
            checkpoint = problem['folder'] / label / 'checkpoint'
            error = 'Scalar capacity must be positive and finite at every cell vertex'
            runner.solve(problem, label, ['-checkpoint', checkpoint], error=error, cfg=cfg)
            log = (problem['folder'] / label / 'run.log').read_text()
            stage = 'P2' if space[2] == 2 else 'Scalar'
            require(f'{stage} geometry failed on rank {failed_rank}' in log and
                    set(re.findall(r'(?:Scalar|P2) geometry failed on rank (\d+)', log)) == {str(failed_rank)},
                    'Local capacity failure did not identify its sole failing rank')
            require(not checkpoint.exists() or not snapshot(checkpoint),
                    'Local capacity failure published a checkpoint')
            require(snapshot(problem['partition']) == original_partition and
                    snapshot(control['folder']) == original_output,
                    'Local capacity failure modified the partition or accepted output')
            runner.record(problem['label'] + '-' + label, ranks=2, rejected=True,
                          expected_error=error, failing_rank=failed_rank,
                          capacity=coefficient,
                          vertex_values=[x if math.isfinite(x) else 'nonfinite' for x in vertices],
                          gauss4_min=min(four) if all(math.isfinite(x) for x in four) else None,
                          gauss5_min=min(five) if all(math.isfinite(x) for x in five) else None,
                          fields_published=0, checkpoint_files=0,
                          partition_unchanged=True, accepted_output_unchanged=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args(); args.checks = 'affine-capacity-restart'
    runner = Runner(args)
    try:
        problems = run_restart(runner)
        run_invalid(runner, problems[0])
        run_local_failure(runner)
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
