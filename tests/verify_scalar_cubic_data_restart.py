"""Cubic data identity, zero-tail compatibility and publication-safe rejection."""
import argparse
import copy
import json
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_affine_robin_restart import (BOUNDARY_TAGS, LEGACY_DOMAINS,
    boundary, legacy_problem as previous_problem, make_problem as affine_robin_problem, singleton_problem)
from verify_scalar_capacity_restart import preserved
from verify_scalar_cubic_data import K, transient_scalar
from verify_scalar_affine_diffusion import make_problem
from verify_scalar_affine_capacity import affine
from verify_scalar_materials import Runner, SPACES, digest, field_difference, polynomial, require, snapshot
from verify_scalar_reaction_restart import rejected_restart, run_trajectory


def data_entries(scalar):
    return [('source', scalar['source']), ('initial', scalar['initial'])]+[
        (bc['region'], bc['value']) for bc in scalar['boundaries']]


def make_restart_problem(runner, label, space, scheme):
    scalar = transient_scalar(space[2])
    # Override every cell for K/c/r. Their unused configured defaults must
    # remain part of the cubic-domain checkpoint identity.
    scalar.update(regions={'domain': copy.deepcopy(K), '20': copy.deepcopy(K)},
                  capacity_regions={'domain': affine(2., .25, .5), '20': affine(3., .5, .25)},
                  reaction_regions={'domain': affine(.5, .75, .25), '20': affine(.75, .25, .5)})
    return make_problem(runner, label, space, scalar, 2, scheme, layered=True)


def normalized_configuration(problem):
    cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
    for key in ('regions', 'capacity_regions', 'reaction_regions'):
        scalar[key] = {'10': scalar[key]['domain'], 'right_material': scalar[key]['20']}
    for bc in scalar['boundaries']:
        bc['region'] = BOUNDARY_TAGS[bc['region']]
    scalar['boundaries'].reverse()
    return cfg


def run_restart(runner):
    problems = []
    for label, space, scheme in [('q1-cubic-alpha', SPACES[1], 'generalized_alpha'),
                                  ('p2-cubic-bdf2', SPACES[2], 'bdf2')]:
        problem = make_restart_problem(runner, label, space, scheme); problems.append(problem)
        state = run_trajectory(runner, problem, [('restored', problem['cfg']),
                                                ('normalized-names-order', normalized_configuration(problem))])
        runner.record(label, ranks=2, scheme=scheme, unused_material_defaults=True, **state['checks'])
        # Every high-degree coefficient of every data location is significant,
        # including coefficients invisible on a particular physical boundary.
        for name, _ in data_entries(problem['cfg']['scalar2d']):
            for term in range(6, 10):
                cfg = copy.deepcopy(problem['cfg']); entries = dict(data_entries(cfg['scalar2d']))
                coefficients = list(entries[name]['polynomial']); coefficients[term] += .125
                entries[name]['polynomial'] = coefficients
                rejected_restart(runner, problem, f'changed-{name}-term-{term}', cfg, state)
        # The complete physical configuration is serialized even when the
        # new domain is selected by explicit cubic data alone.
        for key in ('diffusivity', 'capacity', 'reaction'):
            for regional in (False, True):
                cfg = copy.deepcopy(problem['cfg']); scalar = cfg['scalar2d']
                map_key = 'regions' if key == 'diffusivity' else key+'_regions'
                law = scalar[map_key]['20'] if regional else scalar[key]
                if key == 'diffusivity':
                    law['gradient'][1][0][0] += .125
                else:
                    law['gradient'][1] += .125
                rejected_restart(runner, problem, 'changed-'+key+('-region' if regional else '-unused-fallback'), cfg, state)
        for component in ('constant', 'gx', 'gy'):
            cfg = copy.deepcopy(problem['cfg']); law = boundary(cfg, 'right')['coefficient']
            if component == 'constant':
                law['constant'] += .125
            else:
                law['gradient'][0 if component == 'gx' else 1] += .125
            rejected_restart(runner, problem, 'changed-robin-'+component, cfg, state)
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source']['rate'] -= .125
        rejected_restart(runner, problem, 'changed-source-rate', cfg, state)
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source']['polynomial'][0] += .125
        rejected_restart(runner, problem, 'changed-source-low-degree', cfg, state)
    return problems


def zero_tail_configuration(problem):
    cfg = copy.deepcopy(problem['cfg'])
    def expanded(data):
        # Historical fixtures may share value dictionaries; give every data
        # slot its own copy so later sole-slot mutations really are independent.
        value = copy.deepcopy(data)
        if isinstance(value, dict):
            require(len(value['polynomial']) == 6, 'Historical input must contain six terms')
            value['polynomial'] = value['polynomial']+[-0., 0., -0., 0.]
        return value
    scalar = cfg['scalar2d']
    for key in ('source', 'initial'):
        scalar[key] = expanded(scalar[key])
    for bc in scalar['boundaries']:
        bc['value'] = expanded(bc['value'])
    return cfg


def legacy_problem(runner, label, space, scheme, domain):
    if domain == 'affine-robin':
        return affine_robin_problem(runner, label, space, scheme)
    return previous_problem(runner, label, space, scheme, domain)


def run_zero_compatibility(runner):
    # Each old domain is exercised once; alternate the two production drivers.
    # Both the oldest and the newest domain additionally cover the other driver.
    domains = (*LEGACY_DOMAINS, 'affine-robin')
    cases = [(SPACES[1] if i % 2 == 0 else SPACES[2], domain) for i, domain in enumerate(domains)]
    cases += [(SPACES[2], 'uniform'), (SPACES[1], 'affine-robin')]
    for space, domain in cases:
        scheme = 'generalized_alpha' if space[2] == 1 else 'bdf2'
        label = f'zero-tail-{space[0]}-{domain}'; problem = legacy_problem(runner, label, space, scheme, domain)
        state = run_trajectory(runner, problem, [('explicit-zero-cubic', zero_tail_configuration(problem))])
        runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain,
                      six_and_ten_term_zero_tail_compatible=True, **state['checks'])
        if domain == 'uniform':
            # Activate cubic data in exactly one slot: an omitted source,
            # initial or boundary flag must not remain in a legacy domain.
            for name, original in data_entries(problem['cfg']['scalar2d']):
                cfg = zero_tail_configuration(problem); entries = dict(data_entries(cfg['scalar2d']))
                if isinstance(original, dict):
                    entries[name]['polynomial'][9] = .125
                else:
                    scalar = cfg['scalar2d']; data = polynomial([float(original)]+[0.]*8+[.125])
                    if name in ('source', 'initial'):
                        scalar[name] = data
                    else:
                        boundary(cfg, name)['value'] = data
                rejected_restart(runner, problem, 'sole-cubic-'+name, cfg, state)


def run_invalid(runner, problem):
    invalid = [('five-terms', dict(polynomial=[0.]*5), 'requires six or ten polynomial coefficients'),
               ('seven-terms', dict(polynomial=[0.]*7), 'requires six or ten polynomial coefficients'),
               ('nine-terms', dict(polynomial=[0.]*9), 'requires six or ten polynomial coefficients'),
               ('eleven-terms', dict(polynomial=[0.]*11), 'requires six or ten polynomial coefficients'),
               ('nan-cubic', dict(polynomial=[0.]*6+['.nan', 0., 0., 0.]), 'must be finite'),
               ('infinite-cubic', dict(polynomial=[0.]*9+['.inf']), 'must be finite'),
               ('nonfinite-rate', dict(polynomial=[0.]*9+[1.], rate='.inf'), 'rate must be finite'),
               ('unknown-key', dict(polynomial=[0.]*9+[1.], gradient=[1, 0]), 'Unknown key')]
    original = snapshot(problem['partition'])
    for label, data, error in invalid:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['source'] = data
        checkpoint = problem['folder']/('invalid-'+label)/'checkpoint'
        runner.solve(problem, 'invalid-'+label, ['-checkpoint', checkpoint], error=error, cfg=cfg)
        require(not snapshot(checkpoint) and snapshot(problem['partition']) == original,
                'Invalid cubic input changed checkpoint or partition')
        runner.record('invalid-'+label, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0, partition_unchanged=True)


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        problem = singleton_problem(runner, space); checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        cells = [cell for cell in control['dataset']['cells']
                 if set(problem['robin_edge']) <= {key[0] for key in cell['identity']}]
        require(len(cells) == 1 and cells[0]['rank'] == 1 and
                {cell['rank'] for cell in control['dataset']['cells']} == {0, 1},
                'Overflow fixture must have a boundary owned only by rank 1')
        original = preserved(problem, checkpoint, control['folder'], control['folder'])
        cfg = copy.deepcopy(problem['cfg'])
        boundary(cfg, 'singleton_robin')['value'] = polynomial([1.4e308]+[0.]*8+[1.4e308])
        cfg['output'] = str(control['folder']/'solution.vtu')
        folder = problem['folder']/'cubic-overflow'; folder.mkdir(parents=True, exist_ok=True)
        path = folder/'case.json'; path.write_text(json.dumps(cfg, indent=2)+'\n')
        error = 'Non-finite P2 input function' if space[2] == 2 else 'Non-finite scalar function'
        text = runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable, '-case', path,
                               '-partition', problem['partition'], '-checkpoint', checkpoint], folder/'run.log', error=error)
        require(set(re.findall(r'(?:Scalar|P2) assembly data failed on rank (\d+)', text)) == {'1'},
                'Cubic overflow did not synchronize its sole failing rank')
        require(preserved(problem, checkpoint, control['folder'], control['folder']) == original,
                'Rejected cubic evaluation changed accepted output/checkpoint/partition')
        runner.record('local-cubic-overflow-'+space[0], ranks=2, rejected=True, failing_rank=1,
                      expected_error=error, original_checkpoint_output_partition_unchanged=True)


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import checkpoint_data, compare_checkpoints, compare_runs, solve
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct baseline executable is required')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 for the compatibility probe')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline), commit=runner.args.baseline_commit)
    runner.store()
    for space, scheme, domain in ((SPACES[1], 'generalized_alpha', 'affine-robin'), (SPACES[2], 'bdf2', 'uniform')):
        label = f'cross-version-{space[0]}-{domain}'; spec = dict(ranks=2, scheme=scheme)
        problem = legacy_problem(runner, label, space, scheme, domain)
        configs = {'baseline': copy.deepcopy(problem['cfg']), 'candidate': zero_tail_configuration(problem)}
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
        outputs = {name: snapshot(result['folder']) for name, result in partial.items()}
        for name, destination, source in (('baseline-to-candidate', 'candidate', 'baseline'),
                                          ('candidate-to-baseline', 'baseline', 'candidate')):
            problem['cfg'] = configs[destination]
            actual = solve(runner, problem, spec, name, binaries[destination], restart=checkpoints[source])
            expected = dict(dataset=full[destination]['dataset'], history=full[destination]['history'][2:],
                            snapshots=full[destination]['snapshots'][2:])
            comparisons[name] = compare_runs(expected, actual, tolerance)
        states = {name: checkpoint_data(runner, problem, spec, name, folder, h5dump) for name, folder in checkpoints.items()}
        require(all(snapshot(folder) == old[name] for name, folder in checkpoints.items()) and
                all(snapshot(result['folder']) == outputs[name] for name, result in partial.items()) and
                snapshot(problem['partition']) == original_partition, 'Cross-version restore modified its inputs')
        runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain, comparisons=comparisons,
                      checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                      checkpoints=states, source_checkpoint_output_partition_unchanged=True)
    require(digest(baseline) == runner.evidence['baseline']['sha256'] and
            digest(candidate) == runner.evidence['binary_sha256'], 'A binary changed during compatibility checks')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--baseline-executable', dest='baseline', type=Path, help='Run only a GEN09 bidirectional probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with baseline')
    args = parser.parse_args(); args.checks = 'cubic-data-restart'
    require(bool(args.baseline) == bool(args.baseline_commit), 'Provide both baseline executable and source commit')
    runner = Runner(args)
    try:
        if args.baseline:
            run_cross_version(runner, args.baseline)
        else:
            problems = run_restart(runner); run_invalid(runner, problems[0])
            run_local_failure(runner); run_zero_compatibility(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
