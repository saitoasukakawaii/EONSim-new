"""Tabulated scalar loads: event restart, full identity and safe rejection.

The separate time-series gate compares against independent finite elements.
This gate fixes the event schedule explicitly, restores at an automatic knot,
and verifies that rejected configurations cannot publish over accepted data.
An optional GEN11 binary exercises both directions of no-table restoration.
"""
import argparse
import copy
import json
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_affine_capacity import affine
from verify_scalar_affine_diffusion import make_problem
from verify_scalar_capacity_restart import compare_history, preserved
from verify_scalar_cubic_data import K, transient_scalar
from verify_scalar_materials import (Runner, SPACES, accepted_snapshots, digest,
                                     explicit_patch, field_difference, polynomial,
                                     require, snapshot)
from verify_scalar_reaction_restart import rejected_restart, run_trajectory as run_legacy_trajectory


SIDES = ('left', 'right', 'bottom', 'top')
TAGS = dict(left='1', right='2', bottom='3', top='4')
FAMILIES = ((SPACES[1], 'generalized_alpha'), (SPACES[2], 'bdf2'))
TIMES = (.03, .04, .06, .09, .10, .15, .18, .20)
ORDERS = (1, 1, 1, 1, 1, 1, 2, 1)
EVENTS = (.03, .04, .06, .09, .10, .18)


def tabulated(coefficients, factors):
    return dict(polynomial=list(coefficients),
                time_series=[[time, value] for time, value in factors])


def make_restart_problem(runner, space, scheme):
    scalar = transient_scalar(space[2])
    common = ((0., 1.), (.04, .7), (.09, 1.3), (.18, .8), (.5, 1.5))
    for key in ('source', 'initial'):
        scalar[key] = tabulated(scalar[key]['polynomial'], common)
    # Even this fully covered default source contributes its own clock knot.
    scalar['source']['time_series'].insert(2, [.06, 1.1])
    # The initial function contributes to identity, but only its t=0 value
    # enters this evolution. Its otherwise unique knot must not split a step.
    scalar['initial']['time_series'] = [[0., 1.], [.025, .6], [.5, 1.7]]
    for bc in scalar['boundaries'][:3]:
        bc['value'] = tabulated(bc['value']['polynomial'], common)
    # Keep one old exponential function in the new signature domain too.
    require(scalar['boundaries'][3]['type'] == 'robin', 'Expected fourth Robin boundary')
    scalar.update(
        dt=.05, steps=4,
        source_regions={
            'domain': tabulated([.8, -.4, .3, -.2, .15, .1], common),
            '20': tabulated([2., -.2, .3, .15, .25, -.1, .45, -.35, .2, -.55],
                            ((0., .9), (.04, 1.4), (.09, -.3), (.18, 1.2), (.5, .6)))},
        regions={'domain': copy.deepcopy(K), '20': copy.deepcopy(K)},
        capacity_regions={'domain': affine(2., .25, .5), '20': affine(3., .5, .25)},
        reaction_regions={'domain': affine(.5, .75, .25), '20': affine(.75, .25, .5)})
    problem = make_problem(runner, space[0]+'-time-series-'+scheme,
                           space, scalar, 2, scheme, layered=True)
    problem['cfg']['time_control'] = dict(events=[.03, .10])
    return problem


def normalized_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for key in ('source_regions', 'regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {'right_material': scalar[key]['20'], '10': scalar[key]['domain']}
    scalar['source_regions']['10']['polynomial'] += [-0., 0., -0., 0.]
    for data in [scalar['source'], scalar['initial'], *scalar['source_regions'].values()]:
        data['time_series'][0][0] = -0.
    for bc in scalar['boundaries']:
        bc['region'] = TAGS[bc['region']]
    scalar['boundaries'].reverse()
    # Auto and explicitly declared events describe the same effective clock.
    cfg['time_control']['events'] = list(EVENTS)
    return cfg


def check_clock(history, start):
    steps = list(range(start, start+len(history)))
    require([int(row['scalar_step']) for row in history] == steps,
            'Accepted step numbering changed')
    for row, step in zip(history, steps):
        require(abs(row['time']-TIMES[step-1]) < 1e-14,
                'Automatic/user knots or initial-only knot changed the schedule')
        require(row['time_order'] == ORDERS[step-1],
                'History was not restarted after an event, or was restarted between events')


def run_trajectory(runner, problem, variants):
    full = runner.solve(problem, 'full')
    full_steps = accepted_snapshots(problem, full)
    require(len(full['history']) == len(TIMES), 'Unexpected number of event-limited steps')
    check_clock(full['history'], 1)
    require(max(v[0] for v in full['dataset']['fields'].values())-
            min(v[0] for v in full['dataset']['fields'].values()) > .1,
            'Restart fixture must have a nonconstant field')
    checkpoint = problem['folder']/'checkpoint'
    partial = runner.solve(problem, 'partial', ['-stop_after', 2, '-checkpoint', checkpoint])
    require(len(partial['history']) == 2, 'Checkpoint source did not stop at the first automatic knot')
    check_clock(partial['history'], 1)
    partial_steps = accepted_snapshots(problem, partial)
    tolerance = 2e-8 if problem['degree'] == 2 else 2e-9
    prefix = [field_difference(a['fields'], b['fields'], tolerance)
              for a, b in zip(full_steps[:2], partial_steps)]
    prefix_history = compare_history(full['history'][:2], partial['history'])
    pointer = (checkpoint/'current').read_text().split()
    require(len(pointer) == 2 and pointer[0] == 'EONSim_checkpoint_v3', 'Checkpoint pointer changed')
    manifest = (checkpoint/pointer[1]/'manifest').read_text().split()
    require(manifest[:3] == ['EONSim_checkpoint_v3', '2', '2'] and
            abs(float(manifest[3])-.04) < 1e-14,
            'Expected a two-rank checkpoint at the first automatic knot')
    original = preserved(problem, checkpoint, partial['folder'], full['folder'])
    comparisons = []
    for label, cfg in variants:
        restored = runner.solve(problem, label, ['-restart', checkpoint], cfg=cfg)
        require(len(restored['history']) == len(TIMES)-2, 'Incomplete restored trajectory')
        check_clock(restored['history'], 3)
        snapshots = accepted_snapshots(problem, restored, restarted=True)
        fields = [field_difference(a['fields'], b['fields'], tolerance)
                  for a, b in zip(full_steps[2:], snapshots)]
        history = compare_history(full['history'][2:], restored['history'])
        if problem['cfg']['time']['scheme'] == 'generalized_alpha':
            require(all(len(v) == 2 for v in restored['dataset']['fields'].values()),
                    'Restored generalized-alpha rates are missing')
            require(max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3,
                    'Restored generalized-alpha rate comparison is trivial')
        require(preserved(problem, checkpoint, partial['folder'], full['folder']) == original,
                'Successful restoration changed its input checkpoint or original output')
        comparisons.append(dict(variant=label, fields=fields, history=history))
    runner.record(problem['label'], ranks=2, scheme=problem['cfg']['time']['scheme'],
                  accepted_times=TIMES, time_orders=ORDERS, checkpoint_time=.04,
                  unused_source_and_material_defaults=True, initial_only_knot_excluded=.025,
                  unused_default_source_knot_included=.06, future_knot_excluded=.5,
                  partial_comparisons=prefix, partial_history=prefix_history,
                  restored_comparisons=comparisons, original_checkpoint_output_partition_unchanged=True)
    return dict(checkpoint=checkpoint, source=partial, full=full, original=original)


def changed(cfg, path):
    result = copy.deepcopy(cfg); item = result['scalar2d']
    for key in path[:-1]:
        item = item[key]
    item[path[-1]] += .001
    return result


def run_identity(runner, problem, state):
    paths = [
        ('region-constant', ('source_regions', '20', 'polynomial', 0)),
        ('region-cubic', ('source_regions', '20', 'polynomial', 9)),
        ('region-knot-time', ('source_regions', '20', 'time_series', 2, 0)),
        ('region-first-factor', ('source_regions', '20', 'time_series', 0, 1)),
        ('region-knot-factor', ('source_regions', '20', 'time_series', 2, 1)),
        ('region-future-time', ('source_regions', '20', 'time_series', 4, 0)),
        ('region-future-factor', ('source_regions', '20', 'time_series', 4, 1)),
        ('unused-source-cubic', ('source', 'polynomial', 8)),
        ('unused-source-future-time', ('source', 'time_series', 5, 0)),
        ('unused-source-future-factor', ('source', 'time_series', 5, 1)),
        ('initial-cubic', ('initial', 'polynomial', 7)),
        ('initial-first-factor', ('initial', 'time_series', 0, 1)),
        ('initial-unvisited-time', ('initial', 'time_series', 1, 0)),
        ('initial-unvisited-factor', ('initial', 'time_series', 2, 1)),
        ('dirichlet-factor', ('boundaries', 0, 'value', 'time_series', 2, 1)),
        ('neumann-factor', ('boundaries', 1, 'value', 'time_series', 2, 1)),
        ('robin-factor', ('boundaries', 2, 'value', 'time_series', 2, 1)),
        ('exponential-robin-rate', ('boundaries', 3, 'value', 'rate')),
        ('unused-diffusion-gx', ('diffusivity', 'gradient', 0, 0, 0)),
        ('regional-diffusion-gy', ('regions', '20', 'gradient', 1, 1, 1)),
        ('unused-capacity-gx', ('capacity', 'gradient', 0)),
        ('regional-capacity-gy', ('capacity_regions', '20', 'gradient', 1)),
        ('unused-reaction-gy', ('reaction', 'gradient', 1)),
        ('regional-reaction-constant', ('reaction_regions', '20', 'constant')),
        ('robin-constant', ('boundaries', 2, 'coefficient', 'constant')),
        ('robin-gradient', ('boundaries', 2, 'coefficient', 'gradient', 0))]
    for label, path in paths:
        rejected_restart(runner, problem, 'changed-'+label, changed(problem['cfg'], path), state)
    cfg = copy.deepcopy(problem['cfg'])
    cfg['scalar2d']['source']['time_series'].append([.75, 1.5])
    rejected_restart(runner, problem, 'added-unused-future-knot', cfg, state)
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['initial'].pop('time_series')
    rejected_restart(runner, problem, 'removed-initial-table-same-initial-value', cfg, state)
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source_regions'].pop('domain')
    rejected_restart(runner, problem, 'removed-source-region', cfg, state)
    cfg = copy.deepcopy(problem['cfg']); bc = cfg['scalar2d']['boundaries'][3]
    bc.update(type='neumann'); bc.pop('coefficient')
    rejected_restart(runner, problem, 'changed-boundary-kind', cfg, state)


def rejected_input(runner, problem, state, label, cfg, error, raw_function=None):
    folder = problem['folder']/label; folder.mkdir(parents=True, exist_ok=True)
    config = copy.deepcopy(cfg); config['output'] = str(state['full']['folder']/'solution.vtu')
    text = json.dumps(config, indent=2)+'\n'
    if raw_function is not None:
        marker = json.dumps('__raw_function__')
        require(text.count(marker) == 1, 'Raw function marker is not unique')
        text = text.replace(marker, raw_function)
    case = folder/'case.json'; case.write_text(text)
    log = runner.command([runner.args.mpiexec, '-n', problem['ranks'], runner.args.executable,
                          '-case', case, '-partition', problem['partition'],
                          '-checkpoint', state['checkpoint']], folder/'run.log', error=error)
    require(preserved(problem, state['checkpoint'], state['source']['folder'],
                      state['full']['folder']) == state['original'],
            'Rejected tabulated input changed accepted checkpoint, output or partition')
    runner.record(problem['label']+'-'+label, ranks=problem['ranks'], rejected=True,
                  expected_error=error, original_checkpoint_output_partition_unchanged=True)
    return log


def run_invalid(runner, problem, state):
    invalid = [
        ('null', None), ('scalar', 1.), ('mapping', {'time': 0., 'factor': 1.}),
        ('empty', []), ('single-sample', [[0., 1.]]), ('flat-pair', [0., 1.]),
        ('scalar-row', [[0., 1.], 1.]), ('short-row', [[0., 1.], [.1]]),
        ('long-row', [[0., 1.], [.1, 2., 3.]]),
        ('nested-value', [[0., 1.], [.1, [2.]]]),
        ('positive-start', [[.01, 1.], [.1, 2.]]),
        ('negative-start', [[-.01, 1.], [.1, 2.]]),
        ('negative-later-time', [[0., 1.], [-.1, 2.]]),
        ('repeated-time', [[0., 1.], [.1, 2.], [.1, 3.]]),
        ('decreasing-time', [[0., 1.], [.2, 2.], [.1, 3.]]),
        ('nan-time', [[0., 1.], ['.nan', 2.]]),
        ('infinite-time', [[0., 1.], ['.inf', 2.]]),
        ('nan-factor', [[0., '.nan'], [.1, 2.]]),
        ('infinite-factor', [[0., 1.], [.1, '.inf']])]
    for label, table in invalid:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source']['time_series'] = table
        rejected_input(runner, problem, state, 'invalid-table-'+label, cfg, 'time_series')
    for label, table in [('text-time', [[0., 1.], ['later', 2.]]),
                         ('text-factor', [[0., 1.], [.1, 'higher']])]:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source']['time_series'] = table
        rejected_input(runner, problem, state, 'invalid-table-'+label, cfg, 'bad conversion')
    locations = [('source', ('source',)), ('initial', ('initial',)),
                 ('region', ('source_regions', '20')),
                 ('dirichlet', ('boundaries', 0, 'value')),
                 ('neumann', ('boundaries', 1, 'value')),
                 ('robin', ('boundaries', 2, 'value'))]
    for label, path in locations:
        for rate in (0., -.7):
            cfg = copy.deepcopy(problem['cfg']); value = cfg['scalar2d']
            for key in path:
                value = value[key]
            value['rate'] = rate
            rejected_input(runner, problem, state, f'rate-table-conflict-{label}-{rate}', cfg,
                           'time_series and rate are mutually exclusive')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source'] = '__raw_function__'
    rejected_input(runner, problem, state, 'duplicate-time-series-key', cfg,
                   'Duplicate key: scalar2d.source.time_series',
                   raw_function='{"polynomial": [1,0,0,0,0,0], '
                                '"time_series": [[0,1],[.1,2]], "time_series": [[0,1],[.2,3]]}')


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1., capacity=2.,
                      reaction=0., dt=.035, steps=4, initial=1., source=0.,
                      source_regions={'20': tabulated([1.]+[0.]*9, ((0., 0.), (.03, 4.)))},
                      boundaries=[dict(region=side, type='dirichlet', value=1.) for side in SIDES])
        problem = runner.problem('singleton-table-'+space[0], space, scalar,
                                 n=2, ranks=2, singleton=True, scheme='bdf2')
        checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        selected = [cell for cell in control['dataset']['cells']
                    if tuple(key[0] for key in cell['identity']) == problem['singleton_cell']]
        require(len(selected) == 1 and {cell['rank'] for cell in control['dataset']['cells']} == {0, 1},
                'Overflow fixture needs one source cell on one of two active ranks')
        failed_rank = selected[0]['rank']
        state = dict(checkpoint=checkpoint, source=control, full=control,
                     original=preserved(problem, checkpoint, control['folder'], control['folder']))
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source_regions']['20']['polynomial'][0] = 1e308
        error = 'Non-finite P2 input function' if space[2] == 2 else 'Non-finite scalar function'
        log = rejected_input(runner, problem, state, 'finite-table-stage-product-overflow', cfg, error)
        ranks = set(re.findall(r'(?:Scalar|P2) assembly data failed on rank (\d+)', log))
        require(ranks == {str(failed_rank)}, 'Table overflow did not synchronize its sole failing rank')
        runner.record(problem['label']+'-collective-error', ranks=2, failing_rank=failed_rank,
                      source_cells_by_rank=[int(rank == failed_rank) for rank in range(2)],
                      finite_polynomial_constant=1e308, finite_time_factor=4.,
                      evaluation_time=.03, source_at_initial_time=0., no_failed_step_published=True)


def run_initial_only(runner):
    for space, scheme in FAMILIES:
        scalar = explicit_patch(space[2], quadratic=True, transient=True)
        scalar['initial'] = tabulated(scalar['initial']['polynomial'],
                                      ((0., 1.), (.025, -.5), (.5, 3.)))
        problem = make_problem(runner, 'initial-only-table-'+space[0], space,
                               scalar, 2, scheme, layered=True)
        state = run_legacy_trajectory(runner, problem, [('restored', problem['cfg'])])
        runner.record(problem['label'], ranks=2, scheme=scheme,
                      only_initial_function_has_table=True, no_table_knots_scheduled=True,
                      **state['checks'])
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['initial'].pop('time_series')
        rejected_restart(runner, problem, 'removed-only-table-same-initial-value', cfg, state)
        rejected_restart(runner, problem, 'changed-only-table-future-factor',
                         changed(problem['cfg'], ('initial', 'time_series', 2, 1)), state)


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import checkpoint_data, compare_checkpoints, compare_runs, solve
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct GEN11 executable is required')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 for compatibility checks')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline),
                                       commit=runner.args.baseline_commit)
    runner.store()
    for space, scheme in FAMILIES:
        label = f'gen11-no-table-{space[0]}'; spec = dict(ranks=2, scheme=scheme)
        scalar = explicit_patch(space[2], quadratic=True, transient=True)
        scalar['source_regions'] = {'20': polynomial([1., -.4, .3, -.2, .15, .1, .3, -.1, .2, -.4], -.3)}
        problem = make_problem(runner, label, space, scalar, 2, scheme, layered=True)
        binaries = {'baseline': baseline, 'candidate': candidate}; full = {}; partial = {}; checkpoints = {}
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        original_partition = snapshot(problem['partition'])
        for name, binary in binaries.items():
            full[name] = solve(runner, problem, spec, name+'-full', binary)
            checkpoints[name] = problem['folder']/(name+'-checkpoint')
            partial[name] = solve(runner, problem, spec, name+'-partial', binary, stop=2,
                                  checkpoint=checkpoints[name])
        comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance),
                           partial=compare_runs(partial['baseline'], partial['candidate'], tolerance))
        old = {name: snapshot(folder) for name, folder in checkpoints.items()}
        outputs = {name: snapshot(result['folder']) for name, result in
                   {**{k+'-full': v for k, v in full.items()}, **{k+'-partial': v for k, v in partial.items()}}.items()}
        for name, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                          ('candidate-to-baseline', 'baseline', 'candidate')):
            actual = solve(runner, problem, spec, name, binaries[destination], restart=checkpoints[source])
            expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                            snapshots=full[destination]['snapshots'][2:])
            comparisons[name] = compare_runs(expected, actual, tolerance)
        states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump)
                  for name, folder in checkpoints.items()}
        require(all(snapshot(folder) == old[name] for name, folder in checkpoints.items()) and
                all(snapshot(result['folder']) == outputs[name+'-full'] for name, result in full.items()) and
                all(snapshot(result['folder']) == outputs[name+'-partial'] for name, result in partial.items()) and
                snapshot(problem['partition']) == original_partition,
                'Cross-version restoration changed an input or original output')
        runner.record(label, ranks=2, scheme=scheme, legacy_domain='source-regions-v1',
                      no_time_series=True, comparisons=comparisons,
                      checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                      checkpoints=states, source_checkpoint_output_partition_unchanged=True)
        runner.args.executable = str(candidate)
    require(digest(baseline) == runner.evidence['baseline']['sha256'] and
            digest(candidate) == runner.evidence['binary_sha256'], 'A compatibility binary changed during validation')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--checks', choices=('all', 'restart', 'invalid', 'local-failure'), default='all')
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Run only the GEN11 bidirectional no-table compatibility probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with baseline')
    args = parser.parse_args()
    require(bool(args.baseline) == bool(args.baseline_commit), 'Provide both baseline executable and source commit')
    require(not args.work.exists() or not any(args.work.iterdir()),
            'Use an empty work directory; preserve earlier successful or failed evidence')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            if args.checks in ('all', 'restart', 'invalid'):
                problems = []
                for space, scheme in (FAMILIES[:1] if args.checks == 'invalid' else FAMILIES):
                    problem = make_restart_problem(runner, space, scheme)
                    state = run_trajectory(runner, problem, [('restored', problem['cfg']),
                        ('normalized-names-events-and-signed-zero', normalized_configuration(problem))])
                    problems.append((problem, state))
                    if args.checks != 'invalid':
                        run_identity(runner, problem, state)
                if args.checks in ('all', 'invalid'):
                    run_invalid(runner, *problems[0])
                if args.checks != 'invalid':
                    run_initial_only(runner)
            if args.checks in ('all', 'local-failure'):
                run_local_failure(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
