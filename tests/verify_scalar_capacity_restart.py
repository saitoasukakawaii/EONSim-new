"""Regional scalar capacity: distributed restart identity and input rejection.

The independent numerical trajectory oracle is in verify_scalar_capacity.py.
This check reuses its concrete two-material fixture and verifies accepted
history, normalized region names, checkpoint identity and publication safety.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback

from verify_scalar_capacity import make_problem
from verify_scalar_materials import (Runner, SPACES, TENSOR, accepted_snapshots,
                                     field_difference, norms, require, snapshot)


def compare_history(left, right):
    require(len(left) == len(right) and left, 'Empty or incomplete restored history')
    gap = 0.
    pairs = 0
    for expected, actual in zip(left, right):
        require(expected.keys() == actual.keys(), 'Restored history columns changed')
        gap = max(gap, max(abs(expected[k] - actual[k]) for k in expected))
        pairs += len(expected)
    require(math.isfinite(gap) and gap < 2e-9, f'Restored history difference {gap}')
    return dict(max_abs=gap, scalar_pairs=pairs, tolerance=2e-9)


def preserved(problem, checkpoint, source_output, full_output):
    return dict(partition=snapshot(problem['partition']), checkpoint=snapshot(checkpoint),
                source_output=snapshot(source_output), full_output=snapshot(full_output))


def rejected_restart(runner, problem, label, cfg, checkpoint, source, full, original):
    # Deliberately reuse the accepted output and checkpoint destinations. A
    # premature write, extra generation or publication changes the snapshots.
    folder = problem['folder'] / label
    folder.mkdir(parents=True, exist_ok=True)
    config = copy.deepcopy(cfg)
    config['output'] = str(full['folder'] / 'solution.vtu')
    case = folder / 'case.json'
    case.write_text(json.dumps(config, indent=2) + '\n')
    error = 'Checkpoint mesh/partition/physics mismatch'
    runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable,
                    '-case', case, '-partition', problem['partition'],
                    '-restart', checkpoint, '-checkpoint', checkpoint],
                   folder / 'run.log', error=error)
    require(preserved(problem, checkpoint, source['folder'], full['folder']) == original,
            'Rejected capacity restart polluted checkpoint, output or partition')
    runner.record(problem['label'] + '-' + label, ranks=2, rejected=True,
                  expected_error=error, original_checkpoint_output_partition_unchanged=True)


def run_restart(runner):
    problems = []
    scenarios = [('q1-alpha', SPACES[1], 'generalized_alpha'),
                 ('p2-bdf2', SPACES[2], 'bdf2')]
    for label, space, scheme in scenarios:
        problem = make_problem(runner, label, space, 2, scheme)
        problems.append(problem)
        scalar = problem['cfg']['scalar2d']
        require(scalar['capacity'] == 2 and scalar['capacity_regions'] == {'20': 5},
                'Restart fixture must exercise different fallback and regional capacities')
        full = runner.solve(problem, 'full')
        full_steps = accepted_snapshots(problem, full)
        require([int(row['scalar_step']) for row in full['history']] == [1, 2, 3, 4],
                'Expected four accepted steps')
        for row, time in zip(full['history'], (.03, .08, .10, .14)):
            require(abs(row['time'] - time) < 1e-14, 'Variable step schedule changed')
        require(max(v[0] for v in full['dataset']['fields'].values()) -
                min(v[0] for v in full['dataset']['fields'].values()) > .1,
                'Restart fixture has a trivial constant field')

        checkpoint = problem['folder'] / 'checkpoint'
        partial = runner.solve(problem, 'partial',
                               ['-stop_after', 2, '-checkpoint', checkpoint])
        require([int(row['scalar_step']) for row in partial['history']] == [1, 2],
                'Checkpoint source did not stop after step two')
        partial_steps = accepted_snapshots(problem, partial)
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        prefix_comparisons = [field_difference(a['fields'], b['fields'], tolerance)
                              for a, b in zip(full_steps[:2], partial_steps)]
        pointer = (checkpoint / 'current').read_text().split()
        require(pointer[0] == 'EONSim_checkpoint_v3', 'Checkpoint format changed')
        manifest = (checkpoint / pointer[1] / 'manifest').read_text().split()
        require(manifest[:3] == ['EONSim_checkpoint_v3', '2', '2'] and
                abs(float(manifest[3]) - .08) < 1e-14,
                'Checkpoint is not a two-rank accepted step-two generation')
        original = preserved(problem, checkpoint, partial['folder'], full['folder'])
        comparisons = []
        for variant in ('restored', 'named-region'):
            cfg = copy.deepcopy(problem['cfg'])
            if variant == 'named-region':
                cfg['scalar2d']['capacity_regions'] = {'right_material': 5}
            restored = runner.solve(problem, variant, ['-restart', checkpoint], cfg=cfg)
            require([int(row['scalar_step']) for row in restored['history']] == [3, 4],
                    'Restart did not resume steps three/four')
            restored_steps = accepted_snapshots(problem, restored, restarted=True)
            fields = [field_difference(a['fields'], b['fields'], tolerance)
                      for a, b in zip(full_steps[2:], restored_steps)]
            histories = compare_history(full['history'][2:], restored['history'])
            if scheme == 'generalized_alpha':
                require(all(len(v) == 2 for v in restored['dataset']['fields'].values()),
                        'Missing restored algorithmic rate')
                require(max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3,
                        'Restored algorithmic rate is trivial')
            require(preserved(problem, checkpoint, partial['folder'], full['folder']) == original,
                    'Successful restart modified its input or original output')
            comparisons.append(dict(variant=variant, fields=fields, history=histories))
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      partial_comparisons=prefix_comparisons,
                      restored_comparisons=comparisons, normalized_name_tag_equal=True,
                      original_checkpoint_output_partition_unchanged=True)

        changes = [('changed-capacity', {'20': 6}),
                   ('added-capacity', {'20': 5, 'domain': 3}),
                   ('deleted-capacity', None)]
        if space[2] == 2:
            # Even a redundant declaration is part of the material identity.
            changes.append(('added-fallback-equal-capacity', {'20': 5, 'domain': 2}))
        for name, regions in changes:
            cfg = copy.deepcopy(problem['cfg'])
            if regions is None:
                cfg['scalar2d'].pop('capacity_regions')
            else:
                cfg['scalar2d']['capacity_regions'] = regions
            rejected_restart(runner, problem, name, cfg, checkpoint, partial, full, original)
    return problems


def run_invalid(runner, problem):
    finite = 'scalar2d.capacity_regions values must be positive finite numbers'
    invalid = [('zero', {'20': 0}, finite),
               ('negative', {'20': -1}, finite),
               ('nan', {'20': '.nan'}, finite),
               ('infinity', {'20': '.inf'}, finite),
               ('non-scalar', {'20': [2, 5]}, finite),
               ('non-map', [2, 5], 'scalar2d.capacity_regions must map tags/names to positive capacity'),
               ('absent-tag', {'999': 5}, 'Scalar capacity tag absent from mesh'),
               ('unknown-name', {'missing_region': 5}, 'Unknown physical region'),
               ('wrong-dimension', {'left': 5}, 'Unknown physical region'),
               ('duplicate-alias', {'20': 5, 'right_material': 5}, 'Duplicate scalar capacity tag/name')]
    original_partition = snapshot(problem['partition'])
    for label, regions, error in invalid:
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['capacity_regions'] = regions
        name = 'invalid-' + label
        checkpoint = problem['folder'] / name / 'checkpoint'
        runner.solve(problem, name, ['-checkpoint', checkpoint], error=error, cfg=cfg)
        require(not checkpoint.exists() or not snapshot(checkpoint),
                'Invalid capacity input published a checkpoint')
        require(snapshot(problem['partition']) == original_partition,
                'Invalid capacity input modified its partition')
        runner.record(name, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0, partition_unchanged=True)


def run_empty_region(runner):
    scalar = dict(degree=2, mode='diffusion', diffusivity=copy.deepcopy(TENSOR),
                  capacity=2, capacity_regions={'20': 5}, dt=.04, steps=2,
                  initial=1, source=0,
                  boundaries=[dict(region=name, type='dirichlet', value=1)
                              for name in ('left', 'right', 'bottom', 'top')])
    problem = runner.problem('singleton-capacity-p2', SPACES[2], scalar,
                             n=2, ranks=2, singleton=True)
    solved = runner.solve(problem)
    require([int(row['scalar_step']) for row in solved['history']] == [1, 2],
            'Singleton capacity fixture did not advance two steps')
    error = norms(solved['dataset'], lambda x, y: (1., 0., 0.))
    require(error['l2_error'] < 2e-10 and error['h1_error'] < 2e-9,
            f'Empty-local-capacity-region constant field: {error}')
    counts = [{10: 0, 20: 0} for _ in range(2)]
    for cell in solved['dataset']['cells']:
        source_vertices = tuple(key[0] for key in cell['identity'])
        region = 20 if source_vertices == problem['singleton_cell'] else 10
        counts[cell['rank']][region] += 1
    require(sorted(values[20] for values in counts) == [0, 1],
            'Singleton capacity cell is missing or duplicated')
    require(all(values[10] > 0 for values in counts), 'Both fixture ranks must remain active')
    runner.record(problem['label'], ranks=2, independent_norms=error,
                  region_cells_by_rank=counts, singleton_source_vertices=problem['singleton_cell'],
                  empty_local_regions=[dict(rank=rank, region=20) for rank, values in enumerate(counts)
                                       if values[20] == 0])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    args.checks = 'capacity-restart'
    runner = Runner(args)
    try:
        problems = run_restart(runner)
        run_invalid(runner, problems[0])
        run_empty_region(runner)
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
