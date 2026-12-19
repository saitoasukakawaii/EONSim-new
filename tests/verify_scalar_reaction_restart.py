"""Regional scalar reaction: restart identity and rejected-input publication.

The separate reaction oracle checks the discrete solution. This gate uses the
established two-material mesh to compare accepted full/restarted trajectories,
normalize names and signed zero, and preserve existing data on rejection.
"""
import argparse
import copy
import json
from pathlib import Path
import traceback

from verify_scalar_capacity import make_problem as make_capacity_problem
from verify_scalar_capacity_restart import compare_history, preserved
from verify_scalar_materials import (Runner, SPACES, accepted_snapshots,
                                     field_difference, require, snapshot)


def make_problem(runner, label, space, scheme):
    problem = make_capacity_problem(runner, label, space, 2, scheme)
    scalar = problem['cfg']['scalar2d']
    scalar['regions'] = {'domain': [[1., .25], [.25, 4.]],
                         '20': [[2., -.25], [-.25, 3.]]}
    if space[2] == 1:
        scalar.update(reaction=.5, reaction_regions={'20': 0.})
    else:
        scalar.update(reaction=0., reaction_regions={'20': 2.5})
    require(scalar['capacity'] == 2 and scalar['capacity_regions'] == {'20': 5},
            'Restart fixture must have different fallback and regional capacities')
    return problem


def run_trajectory(runner, problem, variants):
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
    partial = runner.solve(problem, 'partial', ['-stop_after', 2, '-checkpoint', checkpoint])
    require([int(row['scalar_step']) for row in partial['history']] == [1, 2],
            'Checkpoint source did not stop after step two')
    partial_steps = accepted_snapshots(problem, partial)
    tolerance = 2e-8 if problem['degree'] == 2 else 2e-9
    prefix_fields = [field_difference(a['fields'], b['fields'], tolerance)
                     for a, b in zip(full_steps[:2], partial_steps)]
    prefix_history = compare_history(full['history'][:2], partial['history'])
    pointer = (checkpoint / 'current').read_text().split()
    require(len(pointer) == 2 and pointer[0] == 'EONSim_checkpoint_v3',
            'Checkpoint pointer format changed')
    manifest = (checkpoint / pointer[1] / 'manifest').read_text().split()
    require(manifest[:3] == ['EONSim_checkpoint_v3', '2', '2'] and
            abs(float(manifest[3]) - .08) < 1e-14,
            'Checkpoint is not a two-rank accepted step-two generation')
    original = preserved(problem, checkpoint, partial['folder'], full['folder'])
    comparisons = []
    for variant, cfg in variants:
        restored = runner.solve(problem, variant, ['-restart', checkpoint], cfg=cfg)
        require([int(row['scalar_step']) for row in restored['history']] == [3, 4],
                'Restart did not resume steps three/four')
        restored_steps = accepted_snapshots(problem, restored, restarted=True)
        fields = [field_difference(a['fields'], b['fields'], tolerance)
                  for a, b in zip(full_steps[2:], restored_steps)]
        history = compare_history(full['history'][2:], restored['history'])
        if problem['cfg']['time']['scheme'] == 'generalized_alpha':
            require(all(len(v) == 2 for v in restored['dataset']['fields'].values()),
                    'Missing restored algorithmic rate')
            require(max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3,
                    'Restored algorithmic rate is trivial')
        require(preserved(problem, checkpoint, partial['folder'], full['folder']) == original,
                'Successful restart modified its input or original output')
        comparisons.append(dict(variant=variant, fields=fields, history=history))
    return dict(checkpoint=checkpoint, source=partial, full=full, original=original,
                checks=dict(partial_comparisons=prefix_fields, partial_history=prefix_history,
                            restored_comparisons=comparisons,
                            original_checkpoint_output_partition_unchanged=True))


def rejected_restart(runner, problem, label, cfg, state):
    # Reuse both accepted destinations: any premature write or added generation
    # must change a snapshot, even when the rejected input changes no PDE value.
    folder = problem['folder'] / label
    folder.mkdir(parents=True, exist_ok=True)
    config = copy.deepcopy(cfg)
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
            'Rejected reaction restart polluted checkpoint, output or partition')
    runner.record(problem['label'] + '-' + label, ranks=problem['ranks'], rejected=True,
                  expected_error=error, original_checkpoint_output_partition_unchanged=True)


def run_restart(runner):
    problems = []
    for label, space, scheme in [('q1-alpha', SPACES[1], 'generalized_alpha'),
                                  ('p2-bdf2', SPACES[2], 'bdf2')]:
        problem = make_problem(runner, label, space, scheme)
        problems.append(problem)
        scalar = problem['cfg']['scalar2d']
        named = copy.deepcopy(problem['cfg'])
        named_scalar = named['scalar2d']
        named_scalar['regions'] = {'10': scalar['regions']['domain'],
                                   'right_material': scalar['regions']['20']}
        named_scalar['capacity_regions'] = {'right_material': scalar['capacity_regions']['20']}
        named_scalar['reaction_regions'] = {'right_material': scalar['reaction_regions']['20']}
        # Both a fallback zero and a declared regional zero must canonicalize.
        if named_scalar['reaction'] == 0:
            named_scalar['reaction'] = -0.
        if named_scalar['reaction_regions']['right_material'] == 0:
            named_scalar['reaction_regions']['right_material'] = -0.
        state = run_trajectory(runner, problem,
                               [('restored', problem['cfg']), ('named-regions-signed-zero', named)])
        materials = {key: scalar[key] for key in ('diffusivity', 'regions', 'capacity',
                                                 'capacity_regions', 'reaction', 'reaction_regions')}
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      material_input=materials, normalized_names_tags_and_signed_zero_equal=True,
                      **state['checks'])

        regions = scalar['reaction_regions']
        changes = [('changed-fallback-reaction', 'reaction', scalar['reaction'] + .25),
                   ('changed-regional-reaction', 'reaction_regions', {'20': regions['20'] + 1.}),
                   ('added-regional-reaction', 'reaction_regions', {**regions, 'domain': 1.25}),
                   ('deleted-regional-reaction', 'reaction_regions', None)]
        if space[2] == 2:
            # A redundant zero declaration remains part of the new signature.
            changes.append(('added-fallback-equal-zero', 'reaction_regions',
                            {**regions, 'domain': 0.}))
        for name, key, value in changes:
            cfg = copy.deepcopy(problem['cfg'])
            if value is None:
                cfg['scalar2d'].pop(key)
            else:
                cfg['scalar2d'][key] = value
            rejected_restart(runner, problem, name, cfg, state)
    return problems


def run_invalid(runner, problem):
    fallback = 'scalar2d.reaction must be a nonnegative finite number'
    regional = 'scalar2d.reaction_regions values must be nonnegative finite numbers'
    invalid = [('fallback-negative', 'reaction', -1, fallback),
               ('fallback-nan', 'reaction', '.nan', fallback),
               ('fallback-infinity', 'reaction', '.inf', fallback),
               ('fallback-non-scalar', 'reaction', [1, 2], fallback),
               ('region-negative', 'reaction_regions', {'20': -1}, regional),
               ('region-nan', 'reaction_regions', {'20': '.nan'}, regional),
               ('region-infinity', 'reaction_regions', {'20': '.inf'}, regional),
               ('region-non-scalar', 'reaction_regions', {'20': [1, 2]}, regional),
               ('non-map', 'reaction_regions', [1, 2],
                'scalar2d.reaction_regions must map tags/names to nonnegative reaction'),
               ('absent-tag', 'reaction_regions', {'999': 0}, 'Scalar reaction tag absent from mesh'),
               ('unknown-name', 'reaction_regions', {'missing_region': 0}, 'Unknown physical region'),
               ('wrong-dimension', 'reaction_regions', {'left': 0}, 'Unknown physical region'),
               ('duplicate-alias', 'reaction_regions', {'20': 0, 'right_material': 0},
                'Duplicate scalar reaction tag/name')]
    original_partition = snapshot(problem['partition'])
    for label, key, value, error in invalid:
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d'][key] = value
        name = 'invalid-' + label
        checkpoint = problem['folder'] / name / 'checkpoint'
        runner.solve(problem, name, ['-checkpoint', checkpoint], error=error, cfg=cfg)
        require(not checkpoint.exists() or not snapshot(checkpoint),
                'Invalid reaction input published a checkpoint')
        require(snapshot(problem['partition']) == original_partition,
                'Invalid reaction input modified its partition')
        runner.record(name, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0, partition_unchanged=True)


def run_zero_compatibility(runner):
    # This verifies same-binary input/signature equivalence with the GEN04
    # configuration. Cross-binary checkpoint compatibility has a separate gate.
    problem = make_capacity_problem(runner, 'legacy-zero-reaction', SPACES[1], 2,
                                    'generalized_alpha')
    require('reaction' not in problem['cfg']['scalar2d'] and
            'reaction_regions' not in problem['cfg']['scalar2d'],
            'Legacy fixture unexpectedly declares reaction')
    cfg = copy.deepcopy(problem['cfg'])
    cfg['scalar2d'].update(reaction=-0., reaction_regions={})
    state = run_trajectory(runner, problem, [('explicit-zero-empty-map', cfg)])
    runner.record(problem['label'], ranks=2, scheme='generalized_alpha',
                  accepted_steps=[1, 2, 3, 4], explicit_zero_empty_map_equal=True,
                  same_binary_input_compatibility=True, **state['checks'])
    # Even an all-zero nonempty map enters the new signature domain. Reuse the
    # same old-domain checkpoint to check that declaration cannot be ignored.
    cfg['scalar2d']['reaction_regions'] = {'20': -0.}
    rejected_restart(runner, problem, 'nonempty-all-zero-map', cfg, state)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    args.checks = 'reaction-restart'
    runner = Runner(args)
    try:
        problems = run_restart(runner)
        run_invalid(runner, problems[0])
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
