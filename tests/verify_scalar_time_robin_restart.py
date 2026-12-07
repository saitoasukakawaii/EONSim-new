"""Timed Robin restart identity, closed-edge validity and atomic failures.

The numerical gate owns independent stage-equation checks. This gate compares
Q1/alpha and P2/BDF2 trajectories across an automatic Robin event, protects
accepted files on rejection, and optionally uses an actual GEN13 executable
for bidirectional restoration with static Robin and timed reaction inputs.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import traceback
import xml.etree.ElementTree as ET

from verify_scalar_affine_capacity import affine
from verify_scalar_affine_diffusion import make_problem
from verify_scalar_affine_reaction_restart import value as affine_value
from verify_scalar_affine_robin_restart import (
    ENDPOINT_ERROR, boundary, edge_samples, singleton_problem)
from verify_scalar_capacity_restart import compare_history, preserved
from verify_scalar_materials import (
    Runner, SPACES, accepted_snapshots, digest, field_difference, read_dataset, require, snapshot)
from verify_scalar_reaction_restart import rejected_restart
from verify_scalar_time_reaction_restart import (
    leaf_changes, legacy_scalar, restart_scalar, timed_law)
from verify_scalar_time_series_restart import (
    EVENTS, FAMILIES, ORDERS, TAGS, TIMES, changed, check_clock, rejected_input,
    tabulated)


STAGE_ERROR = 'Scalar Robin coefficient must be nonnegative and finite at the solve stage'


def make_restart_problem(runner, space, scheme):
    scalar = restart_scalar(space[2])
    # Only the two Robin coefficients supply internal automatic knots here.
    # Reaction/load tables still exercise the complete highest signature domain.
    for law in [scalar['reaction'], *scalar['reaction_regions'].values()]:
        law['time_series'] = [[0., .8], [.5, 1.2]]
    right, top = scalar['boundaries'][2:]
    right['coefficient']['time_series'] = [
        [0., 1.], [.04, .7], [.09, 1.3], [.18, .8], [.5, 1.5]]
    top['coefficient'] = timed_law(1.5, ((0., 0.), (.06, 1.1), (.18, .5), (.5, 1.2)))
    problem = make_problem(runner, space[0]+'-time-robin-'+scheme,
                           space, scalar, 2, scheme, layered=True)
    problem['cfg']['time_control'] = dict(events=[.03, .10])
    return problem


def normalized_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for key in ('source_regions', 'regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {'right_material': scalar[key]['20'], '10': scalar[key]['domain']}
    scalar['source_regions']['10']['polynomial'] += [-0., 0., -0., 0.]
    scalar['reaction_regions']['right_material']['gradient'] = [-0., 0.]
    for data in [scalar['source'], scalar['initial'], *scalar['source_regions'].values(),
                 scalar['reaction'], *scalar['reaction_regions'].values()]:
        data['time_series'][0][0] = -0.
    for bc in scalar['boundaries']:
        if bc['type'] == 'robin':
            bc['coefficient']['time_series'][0][0] = -0.
        if bc['region'] == 'top':
            bc['coefficient']['gradient'] = [-0., 0.]
            bc['coefficient']['time_series'][0][1] = -0.
        bc['region'] = TAGS[bc['region']]
    scalar['boundaries'].reverse()
    # Each explicit event is unique; duplication against automatic knots is
    # intentionally normalized by the production effective-clock contract.
    cfg['time_control']['events'] = list(EVENTS)
    return cfg


def restored_snapshots(problem, result, checkpoint_step):
    folder = result['folder']
    entries = ET.parse(folder/f'solution_restart{checkpoint_step}.pvd').findall('.//DataSet')
    require(len(entries) == len(result['history']) and entries,
            'Restored snapshot count differs from accepted steps')
    datasets = []
    for entry, row in zip(entries, result['history']):
        require(abs(float(entry.attrib['timestep'])-row['time']) < 1e-14, 'Restored PVD time mismatch')
        datasets.append(read_dataset(folder/entry.attrib['file'], problem['degree'],
                                     problem['dofs'], problem['cells'], problem['ids']))
    require(datasets[-1]['fields'] == result['dataset']['fields'],
            'Final restored output differs from its accepted snapshot')
    return datasets


def run_trajectory(runner, problem):
    full = runner.solve(problem, 'full')
    full_steps = accepted_snapshots(problem, full)
    require(len(full['history']) == len(TIMES), 'Unexpected Robin-event step count')
    check_clock(full['history'], 1)
    require(max(v[0] for v in full['dataset']['fields'].values())-
            min(v[0] for v in full['dataset']['fields'].values()) > .1,
            'Timed Robin restart field must be nonconstant')
    tolerance = 2e-8 if problem['degree'] == 2 else 2e-9
    # At .15 BDF2 history is ready for its order-two step to .18. On .18 the
    # event has invalidated that history; the following step must be order one.
    states = []
    for stop, position in ((6, 'before-event'), (7, 'on-event')):
        checkpoint = problem['folder']/('checkpoint-'+position)
        partial = runner.solve(problem, 'partial-'+position,
                               ['-stop_after', stop, '-checkpoint', checkpoint])
        require(len(partial['history']) == stop, 'Checkpoint stopped at the wrong step')
        check_clock(partial['history'], 1)
        prefix = [field_difference(a['fields'], b['fields'], tolerance)
                  for a, b in zip(full_steps[:stop], accepted_snapshots(problem, partial))]
        prefix_history = compare_history(full['history'][:stop], partial['history'])
        pointer = (checkpoint/'current').read_text().split()
        require(len(pointer) == 2 and pointer[0] == 'EONSim_checkpoint_v3',
                'Checkpoint pointer format changed')
        manifest = (checkpoint/pointer[1]/'manifest').read_text().split()
        require(manifest[:3] == ['EONSim_checkpoint_v3', '2', str(stop)] and
                abs(float(manifest[3])-TIMES[stop-1]) < 1e-14,
                'Expected fixed-rank checkpoint before/on the Robin event')
        original = preserved(problem, checkpoint, partial['folder'], full['folder'])
        comparisons = []
        variants = [('restored', problem['cfg'])]
        if position == 'on-event':
            variants.append(('normalized', normalized_configuration(problem)))
        for label, cfg in variants:
            restored = runner.solve(problem, label+'-'+position,
                                    ['-restart', checkpoint], cfg=cfg)
            require(len(restored['history']) == len(TIMES)-stop,
                    'Incomplete restored Robin trajectory')
            check_clock(restored['history'], stop+1)
            fields = [field_difference(a['fields'], b['fields'], tolerance)
                      for a, b in zip(full_steps[stop:],
                                      restored_snapshots(problem, restored, stop))]
            history = compare_history(full['history'][stop:], restored['history'])
            if problem['cfg']['time']['scheme'] == 'generalized_alpha':
                require(all(len(v) == 2 for v in restored['dataset']['fields'].values()) and
                        max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3,
                        'Restored generalized-alpha rates are absent or trivial')
            require(preserved(problem, checkpoint, partial['folder'], full['folder']) == original,
                    'Restoration changed accepted checkpoint, output or partition')
            comparisons.append(dict(variant=label, fields=fields, history=history))
        runner.record(problem['label']+'-'+position, ranks=2,
                      scheme=problem['cfg']['time']['scheme'],
                      accepted_times=TIMES, time_orders=ORDERS,
                      checkpoint_step=stop, checkpoint_time=TIMES[stop-1],
                      automatic_robin_knots=[.04, .06, .09, .18],
                      initial_only_knot_excluded=.025, future_knots_excluded=.5,
                      partial_comparisons=prefix, partial_history=prefix_history,
                      restored_comparisons=comparisons,
                      original_checkpoint_output_partition_unchanged=True)
        states.append(dict(checkpoint=checkpoint, source=partial, full=full, original=original))
    return states[-1]


def run_identity(runner, problem, state):
    paths = [
        ('robin-constant', ('boundaries', 2, 'coefficient', 'constant')),
        ('robin-gradient-x', ('boundaries', 2, 'coefficient', 'gradient', 0)),
        ('robin-gradient-y', ('boundaries', 2, 'coefficient', 'gradient', 1)),
        ('robin-first-factor', ('boundaries', 2, 'coefficient', 'time_series', 0, 1)),
        ('robin-knot-time', ('boundaries', 2, 'coefficient', 'time_series', 1, 0)),
        ('robin-knot-factor', ('boundaries', 2, 'coefficient', 'time_series', 2, 1)),
        ('robin-future-time', ('boundaries', 2, 'coefficient', 'time_series', 4, 0)),
        ('robin-future-factor', ('boundaries', 2, 'coefficient', 'time_series', 4, 1)),
        ('other-robin-future-factor', ('boundaries', 3, 'coefficient', 'time_series', 3, 1)),
        ('unused-reaction-future-factor', ('reaction', 'time_series', 1, 1)),
        ('regional-reaction-future-time', ('reaction_regions', '20', 'time_series', 1, 0))]
    # Representative pre-existing fields are split between the two signature
    # implementations; every new Robin identity class is checked in both.
    if problem['degree'] == 1:
        paths += [
            ('unused-K-gradient', ('diffusivity', 'gradient', 0, 0, 0)),
            ('regional-capacity-gradient', ('capacity_regions', '20', 'gradient', 1)),
            ('unused-source-future-factor', ('source', 'time_series', 1, 1)),
            ('initial-future-factor', ('initial', 'time_series', 2, 1)),
            ('dirichlet-future-factor', ('boundaries', 0, 'value', 'time_series', 1, 1)),
            ('neumann-polynomial', ('boundaries', 1, 'value', 'polynomial', 1))]
    else:
        paths += [
            ('regional-K-gradient', ('regions', '20', 'gradient', 1, 1, 1)),
            ('unused-capacity-gradient', ('capacity', 'gradient', 0)),
            ('regional-source-cubic', ('source_regions', '20', 'polynomial', 9)),
            ('regional-source-future-factor', ('source_regions', '20', 'time_series', 1, 1)),
            ('robin-value-future-factor', ('boundaries', 2, 'value', 'time_series', 1, 1)),
            ('other-robin-value-rate', ('boundaries', 3, 'value', 'rate'))]
    for label, path in paths:
        cfg = changed(problem['cfg'], path)
        require(leaf_changes(problem['cfg'], cfg) == [('scalar2d', *path)],
                'Identity mutation changed more than one input leaf')
        rejected_restart(runner, problem, 'changed-'+label, cfg, state)
        runner.evidence['results'][-1]['single_changed_leaf'] = list(path)
        runner.store()
    cfg = copy.deepcopy(problem['cfg'])
    boundary(cfg, 'right')['coefficient']['time_series'].append([.75, 1.5])
    rejected_restart(runner, problem, 'added-future-robin-knot', cfg, state)
    cfg = copy.deepcopy(problem['cfg'])
    original = boundary(problem['cfg'], 'right')['coefficient']
    law = boundary(cfg, 'right')['coefficient']
    law['constant'] += .125; law['gradient'][0] -= .125
    require(all(affine_value(original, 1., y) == affine_value(law, 1., y)
                for y in (0., .25, .5, .75, 1.)),
            'Same-trace identity mutation changed the physical Robin trace')
    rejected_restart(runner, problem, 'same-robin-trace-different-spatial-input', cfg, state)
    cfg = copy.deepcopy(problem['cfg'])
    for bc in cfg['scalar2d']['boundaries']:
        if bc['type'] == 'robin':
            bc['coefficient'].pop('time_series')
            bc['coefficient'].setdefault('gradient', [0., 0.])
    rejected_restart(runner, problem, 'removed-all-robin-tables', cfg, state)


def run_invalid(runner, problem, state):
    good = timed_law(1., ((0., 1.), (.5, 2.)))
    tables = [
        ('null', None), ('single-row', [[0., 1.]]),
        ('short-row', [[0., 1.], [.1]]),
        ('nonzero-start', [[.01, 1.], [.1, 2.]]),
        ('repeated-time', [[0., 1.], [.1, 2.], [.1, 3.]]),
        ('decreasing-time', [[0., 1.], [.2, 2.], [.1, 3.]]),
        ('infinite-time', [[0., 1.], ['.inf', 2.]]),
        ('infinite-factor', [[0., 1.], [.5, '.inf']]),
        ('future-negative-factor', [[0., 1.], [.5, -.01]])]
    for label, table in tables:
        cfg = copy.deepcopy(problem['cfg'])
        boundary(cfg, 'right')['coefficient'] = dict(constant=1., time_series=table)
        rejected_input(runner, problem, state, 'invalid-table-'+label, cfg, 'time_series')
    cases = [
        ('negative-base-all-zero-factor', timed_law(-1., ((0., 0.), (.5, 0.))),
         'Scalar Robin coefficient must be positive and finite'),
        ('missing-constant', dict(time_series=[[0., 1.], [.5, 2.]]),
         'affine Robin coefficient requires constant'),
        ('static-missing-gradient', dict(constant=1.),
         'affine Robin coefficient requires constant and gradient'),
        ('short-gradient', {**good, 'gradient': [1.]}, 'gradient requires two finite numbers'),
        ('nan-gradient', {**good, 'gradient': ['.nan', 0.]}, 'Scalar Robin coefficients must be finite'),
        ('rate-key', {**good, 'rate': 0.}, 'Unknown key: scalar2d.boundaries.coefficient.rate'),
        ('polynomial-key', {**good, 'polynomial': [1., 0., 0., 0., 0., 0.]},
         'Unknown key: scalar2d.boundaries.coefficient.polynomial')]
    for label, law, error in cases:
        cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'right')['coefficient'] = law
        rejected_input(runner, problem, state, 'invalid-'+label, cfg, error)
    cfg = copy.deepcopy(problem['cfg'])
    boundary(cfg, 'right')['coefficient'] = '__raw_function__'
    rejected_input(runner, problem, state, 'duplicate-robin-table-key', cfg,
                   'Duplicate key: scalar2d.boundaries.coefficient.time_series',
                   raw_function='{"constant":1,"time_series":[[0,1],[.1,2]],'
                                '"time_series":[[0,1],[.2,3]]}')


def run_steady_singleton(runner, problem, control):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    scalar.update(mode='poisson', source=0., initial=0.)
    cfg.pop('time', None); cfg.pop('time_control', None)
    for bc in scalar['boundaries']:
        if bc['region'] == 'singleton_robin':
            bc.update(coefficient=timed_law(2., ((0., 1.), (.5, 0.))), value=2.)
        else:
            bc.update(type='neumann', value=0.)
    anchored = runner.solve(problem, 'steady-singleton-anchor', cfg=cfg)
    comparison = field_difference({key: (1.,) for key in anchored['dataset']['fields']},
                                  anchored['dataset']['fields'], 2e-8 if problem['degree'] == 2 else 2e-9)
    original = dict(partition=snapshot(problem['partition']),
                    control=snapshot(control['folder']), anchored=snapshot(anchored['folder']))
    bad = copy.deepcopy(cfg); scalar = bad['scalar2d']; scalar['source'] = 1.
    bc = boundary(bad, 'singleton_robin')
    bc.update(coefficient=timed_law(2., ((0., 0.), (.5, 1.))), value=0.)
    bad['output'] = str(anchored['folder']/'solution.vtu')
    folder = problem['folder']/'steady-zero-at-t0-incompatible'; folder.mkdir()
    case = folder/'case.json'; case.write_text(json.dumps(bad, indent=2)+'\n')
    error = 'Incompatible pure Neumann load'
    runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable,
                    '-case', case, '-partition', problem['partition']], folder/'run.log', error)
    require(original == dict(partition=snapshot(problem['partition']),
                             control=snapshot(control['folder']), anchored=snapshot(anchored['folder'])),
            'Rejected zero-at-t0 Robin load changed accepted files')
    runner.record(problem['label']+'-steady-anchor-and-incompatibility', ranks=2,
                  positive_robin_rank=1, expected_constant=1., comparison=comparison,
                  actual_t0_controls_global_anchor=True, positive_future_does_not_anchor_t0=True,
                  incompatible_load_rejected=True, original_output_partition_unchanged=True)


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        problem = singleton_problem(runner, space)
        samples = ((0., 0.), (.03, 1.), (.14, 1.))
        bc = boundary(problem['cfg'], 'singleton_robin')
        bc.update(coefficient=timed_law(2., samples),
                  value=tabulated([2., 0., 0., 0., 0., 0.], samples))
        checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        comparison = field_difference({key: (1.,) for key in control['dataset']['fields']},
                                      control['dataset']['fields'], 2e-9)
        cells = [cell for cell in control['dataset']['cells']
                 if set(problem['robin_edge']) <= {key[0] for key in cell['identity']}]
        require(len(cells) == 1 and cells[0]['rank'] == 1 and
                {cell['rank'] for cell in control['dataset']['cells']} == {0, 1},
                'Only rank 1 must own the singleton Robin edge; both ranks must own cells')
        state = dict(checkpoint=checkpoint, source=control, full=control,
                     original=preserved(problem, checkpoint, control['folder'], control['folder']))
        # All GL4/GL5 points are valid; only the closed endpoint violates base
        # positivity. A zero initial factor must not conceal this spatial law.
        base = timed_law(-.5 if space[2] == 1 else -.501,
                         ((0., 0.), (.03, 1.)), (0., 1.))
        endpoints, four, five = edge_samples(problem, base)
        require(min(endpoints) <= 0. and min(four+five) > 0.,
                'Closed-edge base fixture must pass both interior quadratures')
        cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'singleton_robin')['coefficient'] = base
        log = rejected_input(runner, problem, state, 'invalid-closed-base-zero-t0-factor',
                             cfg, ENDPOINT_ERROR)
        require(set(re.findall(r'(?:Scalar|P2) geometry failed on rank (\d+)', log)) == {'1'},
                'Closed-edge base failure did not identify its sole rank')
        runner.record(problem['label']+'-closed-base-proof', ranks=2, failing_rank=1,
                      base_endpoint_values=endpoints, base_gauss4_min=min(four),
                      base_gauss5_min=min(five), zero_initial_factor=True,
                      accepted_control=comparison)
        uniform = timed_law(1.e308, ((0., 0.), (.03, 4.)), (0., 0.))
        corner = timed_law(0., ((0., 0.), (.03, 1.)), (0., 1.7e308))
        endpoints, four, five = edge_samples(problem, corner)
        largest = float.fromhex('0x1.fffffffffffffp+1023')
        interval = (largest/max(endpoints), largest/max(four+five))
        factor = (interval[0]+interval[1])/2.
        corner['time_series'][1][1] = factor
        require(all(math.isfinite(v) and v > 0. for v in endpoints+four+five) and
                interval[0] < factor < interval[1] and
                any(not math.isfinite(v*factor) for v in endpoints) and
                all(math.isfinite(v*factor) for v in four+five),
                'Endpoint-only overflow must have finite base and GL4/GL5 products')
        for label, law, proof in [
                ('finite-product-overflow', uniform,
                 dict(finite_base=1.e308, finite_factor=4.)),
                ('endpoint-only-product-overflow', corner,
                 dict(base_endpoint_values=endpoints, finite_factor=factor,
                      factor_interval=interval, max_interior_product=max(v*factor for v in four+five),
                      all_gl4_gl5_products_finite=True, closed_endpoint_product_overflows=True))]:
            cfg = copy.deepcopy(problem['cfg'])
            boundary(cfg, 'singleton_robin')['coefficient'] = law
            log = rejected_input(runner, problem, state, label, cfg, STAGE_ERROR)
            require(set(re.findall(r'(?:Scalar|P2) assembly data failed on rank (\d+)', log)) == {'1'},
                    'Timed Robin stage overflow failed outside its sole local rank')
            runner.record(problem['label']+'-'+label+'-collective-proof', ranks=2, failing_rank=1,
                          robin_edges_by_rank=[0, 1], evaluation_time=.03,
                          effective_robin_at_initial_time=0., no_failed_step_published=True, **proof)
        run_steady_singleton(runner, problem, control)
        require(preserved(problem, checkpoint, control['folder'], control['folder']) == state['original'],
                'Local rejection/steady checks changed accepted transient data')


def compatibility_problem(runner, space, scheme):
    scalar = legacy_scalar(space)
    for law in [scalar['reaction'], *scalar['reaction_regions'].values()]:
        law['time_series'] = [[0., .8], [.5, 1.2]]
    for bc in scalar['boundaries']:
        if bc['type'] == 'robin':
            bc['coefficient'] = affine(2., .25, .5)
    return make_problem(runner, 'gen13-no-robin-table-'+space[0], space,
                        scalar, 2, scheme, layered=True)


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import checkpoint_data, compare_checkpoints, compare_runs, solve
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct actual GEN13 executable is required')
    require(digest(baseline) != digest(candidate), 'Compatibility must use different historical/candidate binaries')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 for compatibility checks')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline),
                                       commit=runner.args.baseline_commit)
    if runner.args.baseline_identity:
        identity = json.loads(runner.args.baseline_identity.read_text())
        require(identity['binary_sha256'] == digest(baseline) and
                identity['actual_build_source']['commit'] == runner.args.baseline_commit,
                'Baseline provenance does not match its actual binary/source')
        runner.evidence['baseline'].update(
            identity_sha256=digest(runner.args.baseline_identity),
            equivalent_merged_main=identity['equivalent_merged_main'])
    runner.store()
    try:
        for space, scheme in FAMILIES:
            problem = compatibility_problem(runner, space, scheme)
            spec = dict(ranks=2, scheme=scheme); binaries = dict(baseline=baseline, candidate=candidate)
            full = {}; partial = {}; checkpoints = {}
            tolerance = 2e-8 if space[2] == 2 else 2e-9
            original_partition = snapshot(problem['partition'])
            for name, binary in binaries.items():
                full[name] = solve(runner, problem, spec, name+'-full', binary)
                checkpoints[name] = problem['folder']/(name+'-checkpoint')
                partial[name] = solve(runner, problem, spec, name+'-partial', binary,
                                      stop=2, checkpoint=checkpoints[name])
            comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance),
                               partial=compare_runs(partial['baseline'], partial['candidate'], tolerance))
            old = {name: snapshot(folder) for name, folder in checkpoints.items()}
            outputs = {name: snapshot(result['folder']) for name, result in
                       {**{k+'-full': v for k, v in full.items()},
                        **{k+'-partial': v for k, v in partial.items()}}.items()}
            for label, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                               ('candidate-to-baseline', 'baseline', 'candidate')):
                restored = solve(runner, problem, spec, label, binaries[destination],
                                 restart=checkpoints[source])
                expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                                snapshots=full[destination]['snapshots'][2:])
                comparisons[label] = compare_runs(expected, restored, tolerance)
            states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump)
                      for name, folder in checkpoints.items()}
            require(all(snapshot(folder) == old[name] for name, folder in checkpoints.items()) and
                    all(snapshot(result['folder']) == outputs[name+'-full'] for name, result in full.items()) and
                    all(snapshot(result['folder']) == outputs[name+'-partial'] for name, result in partial.items()) and
                    snapshot(problem['partition']) == original_partition,
                    'Cross-version restoration changed its input checkpoint, output or partition')
            runner.record(problem['label'], ranks=2, scheme=scheme, no_robin_tables=True,
                          actual_legacy_domain='time-reaction-v1', static_affine_robin=True,
                          comparisons=comparisons,
                          checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'],
                                                                    tolerance),
                          source_checkpoint_output_partition_unchanged=True)
            runner.args.executable = str(candidate)
    finally:
        runner.args.executable = str(candidate)
    require(digest(baseline) == runner.evidence['baseline']['sha256'] and
            digest(candidate) == runner.evidence['binary_sha256'],
            'A compatibility executable changed during validation')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--checks', choices=('all', 'restart', 'invalid', 'local-failure'), default='all')
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Run only actual GEN13 bidirectional no-Robin-table restoration')
    parser.add_argument('--baseline-commit', help='Actual build-source commit of the historical binary')
    parser.add_argument('--baseline-identity', type=Path, help='Optional preserved build-input provenance JSON')
    args = parser.parse_args()
    require(bool(args.baseline) == bool(args.baseline_commit),
            'Provide both baseline executable and actual source commit')
    require(not args.baseline_identity or args.baseline, 'Baseline identity requires a baseline executable')
    require(not args.work.exists() or not any(args.work.iterdir()),
            'Use an empty work directory; preserve earlier evidence')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            if args.checks in ('all', 'restart', 'invalid'):
                problems = []
                for space, scheme in (FAMILIES[:1] if args.checks == 'invalid' else FAMILIES):
                    problem = make_restart_problem(runner, space, scheme)
                    state = run_trajectory(runner, problem); problems.append((problem, state))
                    if args.checks != 'invalid':
                        run_identity(runner, problem, state)
                if args.checks in ('all', 'invalid'):
                    run_invalid(runner, *problems[0])
            if args.checks in ('all', 'local-failure'):
                run_local_failure(runner)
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
