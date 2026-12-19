"""Timed scalar reaction: event restart, complete identity and safe rejection.

The numerical gate supplies independent stage-equation oracles. This gate
restores Q1/alpha and P2/BDF2 at an automatic reaction knot, checks bounded
configuration mutations, and preserves accepted files on parser/stage failure.
An optional actual GEN12 binary checks two older domains in both directions.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_affine_capacity import affine
from verify_scalar_affine_diffusion import make_problem
from verify_scalar_affine_reaction_restart import gauss_values, value as affine_value
from verify_scalar_capacity_restart import compare_history, preserved
from verify_scalar_cubic_data import K, transient_scalar
from verify_scalar_materials import (Runner, SPACES, accepted_snapshots, digest,
    explicit_patch, field_difference, norms, require, snapshot)
from verify_scalar_reaction import neumann_boundaries, steady_scalar
from verify_scalar_reaction_restart import rejected_restart, run_trajectory as legacy_trajectory
from verify_scalar_time_series_restart import (EVENTS, FAMILIES, ORDERS, SIDES,
    TAGS, TIMES, changed, check_clock, rejected_input, tabulated)


STAGE_ERROR = 'Scalar reaction must be nonnegative and finite at the solve stage'


def timed_law(constant, samples, gradient=None):
    result = dict(constant=constant, time_series=[list(row) for row in samples])
    if gradient is not None:
        result['gradient'] = list(gradient)
    return result


def restart_scalar(degree):
    scalar = transient_scalar(degree)
    future = ((0., 1.), (.5, 1.5))
    for key in ('source', 'initial'):
        scalar[key] = tabulated(scalar[key]['polynomial'], future)
    scalar['initial']['time_series'] = [[0., 1.], [.025, .6], [.5, 1.7]]
    for bc in scalar['boundaries'][:3]:
        bc['value'] = tabulated(bc['value']['polynomial'], future)
    common = ((0., 1.), (.04, .7), (.09, 1.3), (.18, .8), (.5, 1.5))
    fallback = ((0., 1.), (.04, .7), (.06, 1.1), (.09, 1.3), (.18, .8), (.5, 1.5))
    scalar.update(
        dt=.05, steps=4,
        source_regions={
            'domain': tabulated([.8, -.4, .3, -.2, .15, .1], future),
            '20': tabulated([2., -.2, .3, .15, .25, -.1, .45, -.35, .2, -.55], future)},
        regions={'domain': copy.deepcopy(K), '20': copy.deepcopy(K)},
        capacity_regions={'domain': affine(2., .25, .5), '20': affine(3., .5, .25)},
        reaction=timed_law(.5, fallback, (.75, .25)),
        reaction_regions={
            'domain': timed_law(.5, ((0., 0.), (.04, 1.4), (.09, 0.), (.18, 1.2), (.5, .6)), (.75, .25)),
            '20': timed_law(.75, common)})
    return scalar


def make_restart_problem(runner, space, scheme):
    problem = make_problem(runner, space[0]+'-time-reaction-'+scheme,
                           space, restart_scalar(space[2]), 2, scheme, layered=True)
    problem['cfg']['time_control'] = dict(events=[.03, .10])
    return problem


def normalized_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for key in ('source_regions', 'regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {'right_material': scalar[key]['20'], '10': scalar[key]['domain']}
    scalar['reaction_regions']['right_material']['gradient'] = [-0., 0.]
    scalar['reaction_regions']['10']['time_series'][0][1] = -0.
    scalar['source_regions']['10']['polynomial'] += [-0., 0., -0., 0.]
    for law in [scalar['reaction'], *scalar['reaction_regions'].values()]:
        law['time_series'][0][0] = -0.
    for bc in scalar['boundaries']:
        bc['region'] = TAGS[bc['region']]
    scalar['boundaries'].reverse()
    cfg['time_control']['events'] = list(EVENTS)
    return cfg


def run_trajectory(runner, problem):
    full = runner.solve(problem, 'full'); full_steps = accepted_snapshots(problem, full)
    require(len(full['history']) == len(TIMES), 'Unexpected reaction-event step count')
    check_clock(full['history'], 1)
    require(max(v[0] for v in full['dataset']['fields'].values())-
            min(v[0] for v in full['dataset']['fields'].values()) > .1,
            'Reaction restart field must be nonconstant')
    checkpoint = problem['folder']/'checkpoint'
    partial = runner.solve(problem, 'partial', ['-stop_after', 2, '-checkpoint', checkpoint])
    require(len(partial['history']) == 2, 'Checkpoint did not stop at the .04 reaction knot')
    check_clock(partial['history'], 1)
    tolerance = 2e-8 if problem['degree'] == 2 else 2e-9
    prefix = [field_difference(a['fields'], b['fields'], tolerance)
              for a, b in zip(full_steps[:2], accepted_snapshots(problem, partial))]
    prefix_history = compare_history(full['history'][:2], partial['history'])
    pointer = (checkpoint/'current').read_text().split()
    require(len(pointer) == 2 and pointer[0] == 'EONSim_checkpoint_v3', 'Checkpoint pointer changed')
    manifest = (checkpoint/pointer[1]/'manifest').read_text().split()
    require(manifest[:3] == ['EONSim_checkpoint_v3', '2', '2'] and
            abs(float(manifest[3])-.04) < 1e-14, 'Expected MPI2 step-two checkpoint at .04')
    original = preserved(problem, checkpoint, partial['folder'], full['folder'])
    comparisons = []
    for label, cfg in [('restored', problem['cfg']),
                       ('normalized-names-events-and-zero', normalized_configuration(problem))]:
        restored = runner.solve(problem, label, ['-restart', checkpoint], cfg=cfg)
        require(len(restored['history']) == len(TIMES)-2, 'Incomplete restored reaction trajectory')
        check_clock(restored['history'], 3)
        fields = [field_difference(a['fields'], b['fields'], tolerance)
                  for a, b in zip(full_steps[2:], accepted_snapshots(problem, restored, restarted=True))]
        history = compare_history(full['history'][2:], restored['history'])
        if problem['cfg']['time']['scheme'] == 'generalized_alpha':
            require(all(len(v) == 2 for v in restored['dataset']['fields'].values()) and
                    max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3,
                    'Missing or trivial restored alpha rate')
        require(preserved(problem, checkpoint, partial['folder'], full['folder']) == original,
                'Restoration changed its input checkpoint, accepted output or partition')
        comparisons.append(dict(variant=label, fields=fields, history=history))
    runner.record(problem['label'], ranks=2, scheme=problem['cfg']['time']['scheme'],
                  accepted_times=TIMES, time_orders=ORDERS, checkpoint_time=.04,
                  actual_reaction_knots=[.04, .09, .18], unused_default_reaction_knot=.06,
                  initial_only_knot_excluded=.025, future_knots_excluded=.5,
                  optional_zero_gradient_and_region_names_equivalent=True,
                  partial_comparisons=prefix, partial_history=prefix_history,
                  restored_comparisons=comparisons, original_checkpoint_output_partition_unchanged=True)
    return dict(checkpoint=checkpoint, source=partial, full=full, original=original)


def leaf_changes(left, right, path=()):
    if isinstance(left, dict) and isinstance(right, dict) and left.keys() == right.keys():
        return [p for key in left for p in leaf_changes(left[key], right[key], (*path, key))]
    if isinstance(left, list) and isinstance(right, list) and len(left) == len(right):
        return [p for i, (a, b) in enumerate(zip(left, right)) for p in leaf_changes(a, b, (*path, i))]
    return [] if left == right else [path]


def run_identity(runner, problem, state):
    paths = [
        ('unused-reaction-constant', ('reaction', 'constant')),
        ('unused-reaction-gradient', ('reaction', 'gradient', 0)),
        ('unused-reaction-future-time', ('reaction', 'time_series', 5, 0)),
        ('unused-reaction-future-factor', ('reaction', 'time_series', 5, 1)),
        ('regional-reaction-constant', ('reaction_regions', '20', 'constant')),
        ('regional-reaction-gradient', ('reaction_regions', 'domain', 'gradient', 1)),
        ('regional-reaction-first-factor', ('reaction_regions', '20', 'time_series', 0, 1)),
        ('regional-reaction-knot-time', ('reaction_regions', '20', 'time_series', 1, 0)),
        ('regional-reaction-future-time', ('reaction_regions', '20', 'time_series', 4, 0)),
        ('regional-reaction-future-factor', ('reaction_regions', '20', 'time_series', 4, 1))]
    # Representative older inputs are split between the two independently
    # implemented signatures; every new reaction identity class is checked in both.
    if problem['degree'] == 1:
        paths += [
            ('unused-source-cubic', ('source', 'polynomial', 8)),
            ('unused-source-future-factor', ('source', 'time_series', 1, 1)),
            ('initial-future-factor', ('initial', 'time_series', 2, 1)),
            ('dirichlet-factor', ('boundaries', 0, 'value', 'time_series', 1, 1)),
            ('neumann-factor', ('boundaries', 1, 'value', 'time_series', 1, 1)),
            ('unused-diffusion-gradient', ('diffusivity', 'gradient', 0, 0, 0)),
            ('regional-capacity-gradient', ('capacity_regions', '20', 'gradient', 1)),
            ('robin-constant', ('boundaries', 2, 'coefficient', 'constant'))]
    else:
        paths += [
            ('regional-source-cubic', ('source_regions', '20', 'polynomial', 9)),
            ('regional-source-future-factor', ('source_regions', '20', 'time_series', 1, 1)),
            ('exponential-robin-rate', ('boundaries', 3, 'value', 'rate')),
            ('robin-value-factor', ('boundaries', 2, 'value', 'time_series', 1, 1)),
            ('regional-diffusion-gradient', ('regions', '20', 'gradient', 1, 1, 1)),
            ('unused-capacity-gradient', ('capacity', 'gradient', 0)),
            ('robin-gradient', ('boundaries', 2, 'coefficient', 'gradient', 0))]
    for label, path in paths:
        cfg = changed(problem['cfg'], path)
        require(leaf_changes(problem['cfg'], cfg) == [('scalar2d', *path)],
                'Identity mutation changed an aliased or unexpected input')
        rejected_restart(runner, problem, 'changed-'+label, cfg, state)
        runner.evidence['results'][-1]['single_changed_leaf'] = list(path); runner.store()
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction']['time_series'].append([.75, 1.5])
    rejected_restart(runner, problem, 'added-unused-future-reaction-knot', cfg, state)
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction_regions'].pop('domain')
    rejected_restart(runner, problem, 'removed-reaction-region', cfg, state)
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for law in [scalar['reaction'], *scalar['reaction_regions'].values()]:
        law.pop('time_series'); law.setdefault('gradient', [0., 0.])
    rejected_restart(runner, problem, 'removed-all-reaction-tables', cfg, state)


def run_invalid(runner, problem, state):
    good = timed_law(1., ((0., 1.), (.1, 2.)))
    cases = [
        ('null-table', dict(constant=1., time_series=None), 'time_series requires at least two'),
        ('single-row', timed_law(1., ((0., 1.),)), 'time_series requires at least two'),
        ('nonzero-start', timed_law(1., ((.01, 1.), (.1, 2.))), 'strictly increasing times'),
        ('repeated-time', timed_law(1., ((0., 1.), (.1, 2.), (.1, 3.))), 'strictly increasing times'),
        ('infinite-time', timed_law(1., ((0., 1.), ('.inf', 2.))), 'time_series samples must be finite'),
        ('infinite-factor', timed_law(1., ((0., 1.), (.1, '.inf'))), 'time_series samples must be finite'),
        ('negative-factor', timed_law(1., ((0., 1.), (.1, -.01))), 'time_series factors must be nonnegative'),
        ('negative-constant-zero-factor', timed_law(-1., ((0., 0.), (.1, 0.))), 'Scalar reaction must be nonnegative'),
        ('missing-constant', dict(time_series=[[0., 1.], [.1, 2.]]), 'affine reaction requires constant'),
        ('short-gradient', {**good, 'gradient': [1.]}, 'gradient requires two finite numbers'),
        ('nan-gradient', {**good, 'gradient': ['.nan', 0.]}, 'Scalar reaction coefficients must be finite'),
        ('rate-conflict', {**good, 'rate': 0.}, 'Unknown key: scalar2d.reaction.rate'),
        ('polynomial-key', {**good, 'polynomial': [1., 0., 0., 0., 0., 0.]},
         'Unknown key: scalar2d.reaction.polynomial'),
        ('static-missing-gradient', dict(constant=1.), 'affine reaction requires constant and gradient')]
    for label, law, error in cases:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction'] = law
        rejected_input(runner, problem, state, 'invalid-'+label, cfg, error)
    cfg = copy.deepcopy(problem['cfg'])
    cfg['scalar2d']['reaction_regions']['20'] = timed_law(1., ((0., 1.), (.1, -1.)))
    rejected_input(runner, problem, state, 'invalid-regional-negative-factor', cfg,
                   'time_series factors must be nonnegative')
    cfg = copy.deepcopy(problem['cfg'])
    cfg['scalar2d']['reaction_regions']['domain'] = timed_law(-.1, ((0., 0.), (.1, 0.)), (1., 0.))
    rejected_input(runner, problem, state, 'zero-factor-does-not-mask-negative-base', cfg,
                   'Scalar reaction must be nonnegative and finite at every cell vertex')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['capacity']['time_series'] = good['time_series']
    rejected_input(runner, problem, state, 'unsupported-capacity-table', cfg,
                   'Unknown key: scalar2d.capacity.time_series')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction_regions']['right_material'] = copy.deepcopy(good)
    rejected_input(runner, problem, state, 'duplicate-reaction-alias', cfg, 'Duplicate scalar reaction tag/name')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction_regions']['left'] = copy.deepcopy(good)
    rejected_input(runner, problem, state, 'wrong-region-dimension', cfg, 'Unknown physical region')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction'] = '__raw_function__'
    rejected_input(runner, problem, state, 'duplicate-reaction-table-key', cfg,
                   'Duplicate key: scalar2d.reaction.time_series',
                   raw_function='{"constant":1,"time_series":[[0,1],[.1,2]],"time_series":[[0,1],[.2,3]]}')


def run_steady_neumann(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = steady_scalar(space[2], timed_law(3., ((0., 0.), (.1, 2.))), 0.)
        scalar['reaction_regions'] = {'20': timed_law(2., ((0., 1.), (.1, 0.)))}
        scalar['source_regions'] = {'20': 2.}
        problem = runner.problem('time-zero-neumann-'+space[0], space, scalar,
                                 n=2, ranks=2, singleton=True)
        anchored = runner.solve(problem, 'positive-at-time-zero')
        selected = [c for c in anchored['dataset']['cells']
                    if tuple(k[0] for k in c['identity']) == problem['singleton_cell']]
        require(len(selected) == 1 and {c['rank'] for c in anchored['dataset']['cells']} == {0, 1},
                'Positive t=0 reaction must occupy one cell on one active rank')
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        comparison = field_difference({k: (1.,) for k in anchored['dataset']['fields']},
                                      anchored['dataset']['fields'], tolerance)
        runner.record(problem['label']+'-anchored', ranks=2, reaction_rank=selected[0]['rank'],
                      expected_constant=1., only_actual_t0_positive_region_anchors=True, comparison=comparison)
        cfg = copy.deepcopy(problem['cfg']); item = cfg['scalar2d']
        item['reaction_regions']['20']['time_series'] = [[0., 0.], [.1, 2.]]
        item.update(source_regions={}, source=0., boundaries=neumann_boundaries((-1., 1., 0., 0.)))
        zero = runner.solve(problem, 'zero-at-time-zero', cfg=cfg)
        expected = {key: (point[0]-.5,) for key, point in zero['dataset']['points'].items()}
        comparison = field_difference(expected, zero['dataset']['fields'], tolerance)
        integral = norms(zero['dataset'], lambda x, y: (x-.5, 1., 0.))
        require(abs(integral['integral']) < 2e-9, 'Zero t=0 sink did not retain physical zero mean')
        runner.record(problem['label']+'-unanchored', ranks=2, comparison=comparison,
                      independent_norms=integral, positive_future_values_do_not_anchor_t0=True)
        original = dict(partition=snapshot(problem['partition']), anchored=snapshot(anchored['folder']),
                        zero=snapshot(zero['folder']))
        folder = problem['folder']/'incompatible-source'; folder.mkdir()
        cfg['scalar2d']['source'] = 1.; cfg['output'] = str(zero['folder']/'solution.vtu')
        case = folder/'case.json'; case.write_text(json.dumps(cfg, indent=2)+'\n')
        # Steady CLI rejects checkpoint options before physics. Omit them so
        # this case actually reaches the original Neumann compatibility check.
        runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable, '-case', case,
                        '-partition', problem['partition']], folder/'run.log', 'Incompatible pure Neumann load')
        require(original == dict(partition=snapshot(problem['partition']), anchored=snapshot(anchored['folder']),
                                 zero=snapshot(zero['folder'])), 'Rejected steady load changed accepted files')
        runner.record(problem['label']+'-incompatible', ranks=2, rejected=True,
                      expected_error='Incompatible pure Neumann load', original_output_partition_unchanged=True)


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1., capacity=2.,
                      reaction=0., reaction_regions={'20': timed_law(1., ((0., 0.), (.03, 4.)))},
                      dt=.035, steps=4, initial=1., source=0.,
                      boundaries=[dict(region=side, type='dirichlet', value=1.) for side in SIDES])
        problem = runner.problem('singleton-timed-reaction-'+space[0], space, scalar,
                                 n=2, ranks=2, singleton=True, scheme='bdf2')
        checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        selected = [cell for cell in control['dataset']['cells']
                    if tuple(key[0] for key in cell['identity']) == problem['singleton_cell']]
        require(len(selected) == 1 and {c['rank'] for c in control['dataset']['cells']} == {0, 1},
                'Stage overflow requires one reacting cell on one active rank')
        failed_rank = selected[0]['rank']
        state = dict(checkpoint=checkpoint, source=control, full=control,
                     original=preserved(problem, checkpoint, control['folder'], control['folder']))
        laws = [('finite-stage-product-overflow', timed_law(1e308, ((0., 0.), (.03, 4.))), {})]
        if space[2] == 1:
            # Mesh generation may order the singleton triangle anywhere in the
            # unit square. Center the finite affine maximum on its actual xmax.
            xmax = max(p[0] for p in selected[0]['points'][:3])
            corner = timed_law(1.7e308*(1.-xmax), ((0., 0.), (.03, 1.)), (1.7e308, 0.))
            vertices = [affine_value(corner, *p[:2]) for p in selected[0]['points'][:3]]
            four, _ = gauss_values(selected[0], corner)
            largest = float.fromhex('0x1.fffffffffffffp+1023')
            interval = (largest/max(vertices), largest/max(four))
            factor = (interval[0]+interval[1])/2
            corner['time_series'][1][1] = factor
            require(all(math.isfinite(v) and v >= 0 for v in vertices) and
                    interval[0] < factor < interval[1] and
                    any(not math.isfinite(v*factor) for v in vertices) and
                    all(math.isfinite(v*factor) and v >= 0 for v in four),
                    'Corner-overflow fixture must have finite base/GL4 and overflowing closed vertex')
            laws.append(('corner-only-stage-product-overflow', corner,
                         dict(base_vertex_values=vertices, time_factor=factor, factor_interval=interval,
                              maximum_gl4_product=max(v*factor for v in four),
                              all_gl4_stage_products_finite=True, closed_vertex_product_overflows=True)))
        for label, law, proof in laws:
            cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['reaction_regions']['20'] = law
            log = rejected_input(runner, problem, state, label, cfg, STAGE_ERROR)
            ranks = set(re.findall(r'(?:Scalar|P2) assembly data failed on rank (\d+)', log))
            require(ranks == {str(failed_rank)}, 'Timed reaction failed outside its sole local assembly rank')
            runner.record(problem['label']+'-'+label+'-collective-error', ranks=2, failing_rank=failed_rank,
                          reaction_cells_by_rank=[int(rank == failed_rank) for rank in range(2)],
                          evaluation_time=.03, effective_reaction_at_initial_time=0.,
                          no_failed_step_published=True, **proof)


def legacy_scalar(space):
    scalar = explicit_patch(space[2], quadratic=True, transient=True)
    scalar.update(reaction=affine(.5, .25, .5),
                  reaction_regions={'domain': affine(.75, .1, .2), '20': affine(1.5, .25, .1)})
    if space[2] == 1:
        scalar['source'] = tabulated(scalar['source']['polynomial'], ((0., 1.), (.5, .7)))
        scalar['initial'] = tabulated(scalar['initial']['polynomial'], ((0., 1.), (.5, 1.2)))
    return scalar


def legacy_problem(runner, space, scheme, prefix):
    return make_problem(runner, prefix+'-'+space[0], space, legacy_scalar(space), 2, scheme, layered=True)


def run_no_table_compatibility(runner):
    for space, scheme in FAMILIES:
        problem = legacy_problem(runner, space, scheme, 'no-reaction-table')
        cfg = copy.deepcopy(problem['cfg']); laws = cfg['scalar2d']['reaction_regions']
        cfg['scalar2d']['reaction_regions'] = {'right_material': laws['20'], '10': laws['domain']}
        state = legacy_trajectory(runner, problem, [('normalized-old-domain', cfg)])
        runner.record(problem['label'], ranks=2, scheme=scheme,
                      legacy_domain='time-series-v1' if space[2] == 1 else 'affine-reaction-v1',
                      no_reaction_tables=True, same_binary_input_compatibility=True, **state['checks'])
        cfg = copy.deepcopy(problem['cfg'])
        cfg['scalar2d']['reaction']['time_series'] = [[0., 1.], [.5, 1.]]
        rejected_restart(runner, problem, 'unused-all-one-table-activates-new-domain', cfg, state)


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import checkpoint_data, compare_checkpoints, compare_runs, solve
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct GEN12 executable is required')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 for compatibility checks')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline), commit=runner.args.baseline_commit)
    runner.store()
    for space, scheme in FAMILIES:
        problem = legacy_problem(runner, space, scheme, 'gen12-no-reaction-table')
        spec = dict(ranks=2, scheme=scheme); binaries = dict(baseline=baseline, candidate=candidate)
        full = {}; partial = {}; checkpoints = {}; tolerance = 2e-8 if space[2] == 2 else 2e-9
        original_partition = snapshot(problem['partition'])
        for name, binary in binaries.items():
            full[name] = solve(runner, problem, spec, name+'-full', binary)
            checkpoints[name] = problem['folder']/(name+'-checkpoint')
            partial[name] = solve(runner, problem, spec, name+'-partial', binary, stop=2, checkpoint=checkpoints[name])
        comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance),
                           partial=compare_runs(partial['baseline'], partial['candidate'], tolerance))
        old = {name: snapshot(folder) for name, folder in checkpoints.items()}
        outputs = {name: snapshot(result['folder']) for name, result in
                   {**{k+'-full': v for k, v in full.items()}, **{k+'-partial': v for k, v in partial.items()}}.items()}
        for label, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                           ('candidate-to-baseline', 'baseline', 'candidate')):
            restored = solve(runner, problem, spec, label, binaries[destination], restart=checkpoints[source])
            expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                            snapshots=full[destination]['snapshots'][2:])
            comparisons[label] = compare_runs(expected, restored, tolerance)
        states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump)
                  for name, folder in checkpoints.items()}
        require(all(snapshot(folder) == old[name] for name, folder in checkpoints.items()) and
                all(snapshot(result['folder']) == outputs[name+'-full'] for name, result in full.items()) and
                all(snapshot(result['folder']) == outputs[name+'-partial'] for name, result in partial.items()) and
                snapshot(problem['partition']) == original_partition, 'Cross-version restoration changed its inputs')
        runner.record(problem['label'], ranks=2, scheme=scheme, no_reaction_tables=True,
                      legacy_domain='time-series-v1' if space[2] == 1 else 'affine-reaction-v1',
                      comparisons=comparisons, checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                      checkpoints=states, source_checkpoint_output_partition_unchanged=True)
        runner.args.executable = str(candidate)
    require(digest(baseline) == runner.evidence['baseline']['sha256'] and
            digest(candidate) == runner.evidence['binary_sha256'], 'A compatibility binary changed during validation')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--checks', choices=('all', 'restart', 'invalid', 'steady', 'local-failure'), default='all')
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Run only actual GEN12 bidirectional no-reaction-table compatibility')
    parser.add_argument('--baseline-commit', help='Source provenance required with the baseline binary')
    args = parser.parse_args()
    require(bool(args.baseline) == bool(args.baseline_commit), 'Provide both baseline executable and source commit')
    require(not args.work.exists() or not any(args.work.iterdir()), 'Use an empty work directory; preserve earlier evidence')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            if args.checks in ('all', 'restart', 'invalid'):
                problems = []
                for space, scheme in (FAMILIES[:1] if args.checks == 'invalid' else FAMILIES):
                    problem = make_restart_problem(runner, space, scheme); state = run_trajectory(runner, problem)
                    problems.append((problem, state))
                    if args.checks != 'invalid':
                        run_identity(runner, problem, state)
                if args.checks in ('all', 'invalid'):
                    run_invalid(runner, *problems[0])
                if args.checks != 'invalid':
                    run_no_table_compatibility(runner)
            if args.checks in ('all', 'steady'):
                run_steady_neumann(runner)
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
