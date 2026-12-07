"""Regional source identity, legacy restoration and publication-safe rejection.

Two fixed-partition trajectories exercise the independent P1/Q1 and P2 drivers.
The numerical oracle lives in verify_scalar_source_regions.py; this gate checks
configured identity, input validation and collective failure publication. The
optional GEN10 executable runs only a focused bidirectional compatibility probe.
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
from verify_scalar_cubic_data import K, quadratic_scalar, transient_scalar
from verify_scalar_materials import (Runner, SPACES, digest, explicit_patch,
    field_difference, polynomial, require, snapshot)
from verify_scalar_reaction_restart import rejected_restart, run_trajectory


BOUNDARY_TAGS = dict(left='1', right='2', bottom='3', top='4')
FAMILIES = ((SPACES[1], 'generalized_alpha'), (SPACES[2], 'bdf2'))


def changed(cfg, path):
    """Change one independently owned input slot, without fixture aliases."""
    result = copy.deepcopy(cfg); item = result['scalar2d']
    for key in path[:-1]:
        item = item[key]
    item[path[-1]] += .125
    return result


def make_restart_problem(runner, space, scheme):
    scalar = transient_scalar(space[2])
    # All four defaults are unused on this mesh. They still identify the
    # configuration, independently of which values were sampled by assembly.
    scalar.update(
        source_regions={
            'domain': polynomial([.8, -.4, .3, -.2, .15, .1], -.45),
            '20': polynomial([2., -.2, .3, .15, .25, -.1, .45, -.35, .2, -.55], -.65)},
        regions={'domain': copy.deepcopy(K), '20': copy.deepcopy(K)},
        capacity_regions={'domain': affine(2., .25, .5), '20': affine(3., .5, .25)},
        reaction_regions={'domain': affine(.5, .75, .25), '20': affine(.75, .25, .5)})
    return make_problem(runner, space[0]+'-source-regions-'+scheme,
                        space, scalar, 2, scheme, layered=True)


def normalized_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for key in ('source_regions', 'regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {'right_material': scalar[key]['20'], '10': scalar[key]['domain']}
    for bc in scalar['boundaries']:
        bc['region'] = BOUNDARY_TAGS[bc['region']]
    scalar['boundaries'].reverse()
    return cfg


def run_restart(runner):
    problems = []
    for space, scheme in FAMILIES:
        problem = make_restart_problem(runner, space, scheme)
        zero_tail = copy.deepcopy(problem['cfg'])
        zero_tail['scalar2d']['source_regions']['domain']['polynomial'] += [-0., 0., -0., 0.]
        state = run_trajectory(runner, problem, [
            ('restored', problem['cfg']),
            ('normalized-names-tags-order', normalized_configuration(problem)),
            ('regional-six-versus-ten-zero-tail', zero_tail)])
        runner.record(problem['label'], ranks=2, scheme=scheme,
                      source_regions=problem['cfg']['scalar2d']['source_regions'],
                      unused_source_and_material_defaults=True,
                      normalized_names_tags_order_and_zero_cubic_equal=True, **state['checks'])
        problems.append((problem, state))

        # Both production drivers must sign all ten coefficients and rate.
        # Each attempted restore mutates only this one regional function slot.
        paths = [(f'region-term-{term}', ('source_regions', '20', 'polynomial', term))
                 for term in range(10)]
        paths.append(('region-rate', ('source_regions', '20', 'rate')))
        paths += [('unused-source-cubic', ('source', 'polynomial', 8)),
                  ('unused-source-rate', ('source', 'rate')),
                  ('initial-cubic', ('initial', 'polynomial', 7)),
                  ('initial-rate', ('initial', 'rate'))]

        # These are focused probes of the complete pre-existing identities in
        # the new domain, rather than a repeat of every earlier material gate.
        if space[2] == 1:
            paths += [
                ('unused-k-gy-xx', ('diffusivity', 'gradient', 1, 0, 0)),
                ('regional-k-gx-yy', ('regions', '20', 'gradient', 0, 1, 1)),
                ('unused-capacity-gx', ('capacity', 'gradient', 0)),
                ('regional-capacity-gy', ('capacity_regions', '20', 'gradient', 1)),
                ('unused-reaction-gy', ('reaction', 'gradient', 1)),
                ('regional-reaction-constant', ('reaction_regions', '20', 'constant')),
                ('dirichlet-cubic', ('boundaries', 0, 'value', 'polynomial', 8)),
                ('neumann-cubic', ('boundaries', 1, 'value', 'polynomial', 9)),
                ('robin-cubic', ('boundaries', 2, 'value', 'polynomial', 7)),
                ('other-robin-rate', ('boundaries', 3, 'value', 'rate')),
                ('robin-a0', ('boundaries', 2, 'coefficient', 'constant')),
                ('robin-ax', ('boundaries', 2, 'coefficient', 'gradient', 0)),
                ('robin-ay', ('boundaries', 2, 'coefficient', 'gradient', 1))]
        else:
            paths += [
                ('unused-k-gx-yy', ('diffusivity', 'gradient', 0, 1, 1)),
                ('regional-capacity-constant', ('capacity_regions', '20', 'constant')),
                ('unused-reaction-gx', ('reaction', 'gradient', 0)),
                ('neumann-cubic', ('boundaries', 1, 'value', 'polynomial', 9)),
                ('robin-ax', ('boundaries', 2, 'coefficient', 'gradient', 0))]
        for label, path in paths:
            rejected_restart(runner, problem, 'changed-'+label, changed(problem['cfg'], path), state)

        for label, all_regions in [('removed-one-source-region', False), ('removed-source-map', True)]:
            cfg = copy.deepcopy(problem['cfg'])
            if all_regions:
                cfg['scalar2d'].pop('source_regions')
            else:
                cfg['scalar2d']['source_regions'].pop('domain')
            rejected_restart(runner, problem, label, cfg, state)
        cfg = copy.deepcopy(problem['cfg']); bc = cfg['scalar2d']['boundaries'][3]
        bc.update(type='neumann'); bc.pop('coefficient')
        rejected_restart(runner, problem, 'changed-boundary-type', cfg, state)
    return problems


def legacy_problem(runner, label, space, scheme, domain):
    if domain == 'cubic-data':
        scalar = quadratic_scalar(space[2], transient=True)
    else:
        require(domain == 'uniform', 'Unknown historical fixture domain')
        scalar = explicit_patch(space[2], quadratic=True, transient=True)
        scalar.update(diffusivity=1., source=0.)
    return make_problem(runner, label, space, scalar, 2, scheme, layered=True)


def run_empty_and_noop_compatibility(runner):
    # Oldest and newest historical domains on both drivers. Actual GEN10
    # restoration is a separate optional probe; these are candidate-only gates.
    for space, scheme in FAMILIES:
        for domain in ('uniform', 'cubic-data'):
            label = f'empty-map-{space[0]}-{domain}'
            problem = legacy_problem(runner, label, space, scheme, domain)
            empty = copy.deepcopy(problem['cfg']); empty['scalar2d']['source_regions'] = {}
            state = run_trajectory(runner, problem, [('empty-source-map', empty)])
            runner.record(label, ranks=2, legacy_domain=domain,
                          omitted_and_empty_source_map_compatible=True, **state['checks'])

            # One zero map and one nonzero fallback-equal map are enough to
            # expose a forbidden effective-value optimization of map identity.
            if (space[2] == 1 and domain != 'cubic-data') or (space[2] == 2 and domain != 'uniform'):
                continue
            equivalent = copy.deepcopy(problem['cfg'])
            equivalent['scalar2d']['source_regions'] = {'20': copy.deepcopy(equivalent['scalar2d']['source'])}
            kind = 'zero' if domain == 'uniform' else 'fallback-equal'
            rejected_restart(runner, problem, kind+'-map-is-distinct', equivalent, state)
            original_cfg = problem['cfg']; problem['cfg'] = equivalent
            checkpoint = problem['folder'] / 'nonempty-checkpoint'
            full = runner.solve(problem, 'nonempty-full')
            partial = runner.solve(problem, 'nonempty-partial', ['-stop_after', 2, '-checkpoint', checkpoint])
            comparison = field_difference(state['full']['dataset']['fields'], full['dataset']['fields'],
                                          2e-8 if space[2] == 2 else 2e-9)
            history = compare_history(state['full']['history'], full['history'])
            nonempty = dict(checkpoint=checkpoint, source=partial, full=full,
                            original=preserved(problem, checkpoint, partial['folder'], full['folder']))
            rejected_restart(runner, problem, 'removed-'+kind+'-map-is-distinct', original_cfg, nonempty)
            moved = copy.deepcopy(equivalent)
            moved['scalar2d']['source_regions']['10'] = moved['scalar2d']['source_regions'].pop('20')
            rejected_restart(runner, problem, 'moved-equal-source-tag', moved, nonempty)
            added = copy.deepcopy(equivalent)
            added['scalar2d']['source_regions']['10'] = copy.deepcopy(added['scalar2d']['source'])
            rejected_restart(runner, problem, 'added-equal-source-count', added, nonempty)
            require(preserved(problem, state['checkpoint'], state['source']['folder'],
                              state['full']['folder']) == state['original'],
                    'No-op map checks modified historical checkpoint or output')
            runner.record(label+'-'+kind+'-map', ranks=2, fields=comparison, history=history,
                          same_load_different_configured_identity=True,
                          moved_tag_and_added_count_rejected=True)
            problem['cfg'] = original_cfg


def rejected_input(runner, problem, state, label, cfg, error, raw_map=None, with_checkpoint=True):
    # Point at accepted destinations even for parse failures, so preservation
    # checks catch both overwritten files and accidentally added generations.
    folder = problem['folder']/label; folder.mkdir(parents=True, exist_ok=True)
    config = copy.deepcopy(cfg); config['output'] = str(state['full']['folder']/'solution.vtu')
    text = json.dumps(config, indent=2)+'\n'
    if raw_map is not None:
        marker = json.dumps(config['scalar2d']['source_regions'])
        # A scalar marker permits genuinely duplicate JSON/YAML map keys;
        # Python dictionaries cannot express the parser contract themselves.
        require(text.count(marker) == 1, 'Raw source-map marker must be unique')
        text = text.replace(marker, raw_map)
    case = folder/'case.json'; case.write_text(text)
    extra = ['-checkpoint', state['checkpoint']] if with_checkpoint else []
    log = runner.command([runner.args.mpiexec, '-n', problem['ranks'], runner.args.executable,
                          '-case', case, '-partition', problem['partition'], *extra],
                         folder/'run.log', error=error)
    require(preserved(problem, state['checkpoint'], state['source']['folder'],
                      state['full']['folder']) == state['original'],
            'Rejected regional source modified accepted output/checkpoint/partition')
    runner.record(problem['label']+'-'+label, ranks=problem['ranks'], rejected=True,
                  expected_error=error, original_checkpoint_output_partition_unchanged=True)
    return log


def run_invalid(runner, problem, state):
    map_error = 'scalar2d.source_regions must map tags/names to source functions'
    invalid = [
        ('sequence-map', [], map_error), ('null-map', None, map_error),
        ('scalar-map', 1., map_error),
        ('unknown-name', {'missing_material': 1.}, 'Unknown physical region'),
        ('wrong-dimension-name', {'left': 1.}, 'Unknown physical region'),
        ('wrong-dimension-tag', {'1': 1.}, 'Scalar source tag absent from mesh'),
        ('absent-tag', {'999': 1.}, 'Scalar source tag absent from mesh'),
        ('duplicate-alias', {'20': 1., 'right_material': 1.}, 'Duplicate scalar source tag/name')]
    values = [
        ('value-sequence', [1., 2.], 'must be a YAML mapping'),
        ('missing-polynomial', {}, 'invalid node; first invalid key: "polynomial"'),
        ('polynomial-not-sequence', dict(polynomial=0), 'requires six or ten polynomial coefficients'),
        *[(f'{n}-terms', dict(polynomial=[0.]*n), 'requires six or ten polynomial coefficients')
          for n in (5, 7, 9, 11)],
        ('nan-scalar', '.nan', 'must be finite'),
        ('infinite-low-term', polynomial(['.inf']+[0.]*5), 'must be finite'),
        ('nan-cubic', polynomial([0.]*6+['.nan', 0., 0., 0.]), 'must be finite'),
        ('infinite-cubic', polynomial([0.]*9+['.inf']), 'must be finite'),
        ('nonfinite-rate', polynomial([0.]*6, '.inf'), 'rate must be finite'),
        ('unknown-function-key', dict(polynomial=[0.]*6, gradient=[0., 0.]), 'Unknown key')]
    invalid.extend((label, {'20': value}, error) for label, value, error in values)
    for label, regions, error in invalid:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source_regions'] = regions
        rejected_input(runner, problem, state, 'invalid-'+label, cfg, error)
    for label, regions in [('empty', {}), ('nonempty', {'20': 0.})]:
        cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
        scalar.update(manufactured='quadratic', source_regions=regions)
        scalar.pop('source'); scalar.pop('initial')
        for bc in scalar['boundaries']:
            bc.pop('value')
        rejected_input(runner, problem, state, 'manufactured-'+label+'-map', cfg,
                       'Manufactured scalar2d cannot use source_regions')
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source_regions'] = '__raw_source_map__'
    rejected_input(runner, problem, state, 'duplicate-literal-region', cfg,
                   'Duplicate scalar2d source region', raw_map='{"20": 1.0, "20": 2.0}')
    rejected_input(runner, problem, state, 'duplicate-function-key', cfg,
                   'Duplicate key: scalar2d.source_regions.20.rate',
                   raw_map='{"20": {"polynomial": [1, 0, 0, 0, 0, 0], "rate": 0, "rate": 1}}')


def run_unanchored_rejection(runner, problems):
    for problem, state in problems:
        cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
        cfg.pop('time'); cfg.pop('time_control')
        scalar.update(mode='poisson', diffusivity=1., capacity=1., reaction=0.,
                      initial=0., source=0., source_regions={'20': 1.},
                      boundaries=[dict(region=side, type='neumann', value=0.) for side in BOUNDARY_TAGS])
        for key in ('regions', 'capacity_regions', 'reaction_regions'):
            scalar.pop(key)
        rejected_input(runner, problem, state, 'source-does-not-anchor-pure-neumann', cfg,
                       'Incompatible pure Neumann load', with_checkpoint=False)


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        scalar = dict(degree=space[2], mode='diffusion', diffusivity=1., capacity=2.,
                      reaction=0., dt=.035, steps=4, initial=1., source=0.,
                      source_regions={'20': polynomial([1.]+[0.]*9)},
                      boundaries=[dict(region=side, type='dirichlet', value=1.) for side in BOUNDARY_TAGS])
        problem = runner.problem('singleton-source-'+space[0], space, scalar,
                                 n=2, ranks=2, singleton=True, scheme='bdf2')
        checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        selected = [cell for cell in control['dataset']['cells']
                    if tuple(key[0] for key in cell['identity']) == problem['singleton_cell']]
        require(len(selected) == 1 and {cell['rank'] for cell in control['dataset']['cells']} == {0, 1},
                'Source overflow needs one region cell on one of two active ranks')
        failed_rank = selected[0]['rank']
        state = dict(checkpoint=checkpoint, source=control, full=control,
                     original=preserved(problem, checkpoint, control['folder'], control['folder']))
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source_regions']['20']['rate'] = 30000.
        error = 'Non-finite P2 input function' if space[2] == 2 else 'Non-finite scalar function'
        log = rejected_input(runner, problem, state, 'finite-rate-stage-overflow', cfg, error)
        ranks = set(re.findall(r'(?:Scalar|P2) assembly data failed on rank (\d+)', log))
        require(ranks == {str(failed_rank)}, 'Source overflow did not synchronize its sole failing rank')
        runner.record(problem['label']+'-collective-error', ranks=2, failing_rank=failed_rank,
                      source_cells_by_rank=[int(rank == failed_rank) for rank in range(2)],
                      finite_input_rate=30000., evaluation_time=.03,
                      source_at_initial_time=1., no_failed_step_published=True)


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import checkpoint_data, compare_checkpoints, compare_runs, solve
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct GEN10 executable is required')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 for the compatibility probe')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline), commit=runner.args.baseline_commit)
    runner.store()
    for space, scheme, domain in ((SPACES[1], 'generalized_alpha', 'cubic-data'),
                                  (SPACES[2], 'bdf2', 'uniform')):
        label = f'gen10-cross-version-{space[0]}-{domain}'; spec = dict(ranks=2, scheme=scheme)
        problem = legacy_problem(runner, label, space, scheme, domain)
        configs = {name: copy.deepcopy(problem['cfg']) for name in ('baseline', 'candidate')}
        configs['candidate']['scalar2d']['source_regions'] = {}
        binaries = {'baseline': baseline, 'candidate': candidate}; full = {}; partial = {}; checkpoints = {}
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        original_partition = snapshot(problem['partition'])
        for name, binary in binaries.items():
            problem['cfg'] = configs[name]; full[name] = solve(runner, problem, spec, name+'-full', binary)
            checkpoints[name] = problem['folder']/(name+'-checkpoint')
            partial[name] = solve(runner, problem, spec, name+'-partial', binary, stop=2, checkpoint=checkpoints[name])
        comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance),
                           partial=compare_runs(partial['baseline'], partial['candidate'], tolerance))
        old = {name: snapshot(folder) for name, folder in checkpoints.items()}
        outputs = {name: snapshot(result['folder']) for name, result in {**{k+'-full': v for k, v in full.items()},
                                                                       **{k+'-partial': v for k, v in partial.items()}}.items()}
        for name, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                          ('candidate-to-baseline', 'baseline', 'candidate')):
            problem['cfg'] = configs[destination]
            actual = solve(runner, problem, spec, name, binaries[destination], restart=checkpoints[source])
            expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                            snapshots=full[destination]['snapshots'][2:])
            comparisons[name] = compare_runs(expected, actual, tolerance)
        states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump) for name, folder in checkpoints.items()}
        require(all(snapshot(folder) == old[name] for name, folder in checkpoints.items()) and
                all(snapshot(result['folder']) == outputs[name+'-full'] for name, result in full.items()) and
                all(snapshot(result['folder']) == outputs[name+'-partial'] for name, result in partial.items()) and
                snapshot(problem['partition']) == original_partition, 'Cross-version restoration modified its inputs')
        runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain, comparisons=comparisons,
                      checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                      checkpoints=states, source_checkpoint_output_partition_unchanged=True)
        runner.args.executable = str(candidate)
    require(digest(baseline) == runner.evidence['baseline']['sha256'] and
            digest(candidate) == runner.evidence['binary_sha256'], 'A binary changed during compatibility checks')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Run only the GEN10 bidirectional compatibility probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with baseline')
    args = parser.parse_args(); args.checks = 'source-regions-restart'
    require(bool(args.baseline) == bool(args.baseline_commit), 'Provide both baseline executable and source commit')
    require(not args.work.exists() or not any(args.work.iterdir()),
            'Use an empty work directory; earlier successful or failed logs must be preserved')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            problems = run_restart(runner)
            run_invalid(runner, *problems[0]); run_unanchored_rejection(runner, problems)
            run_local_failure(runner); run_empty_and_noop_compatibility(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
