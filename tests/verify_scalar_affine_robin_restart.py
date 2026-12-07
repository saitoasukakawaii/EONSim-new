"""Affine Robin identity, historical normalization and closed-edge rejection.

Accepted trajectories and checkpoint datasets are compared independently of
the separate numerical oracle. A coefficient change preserving the entire
physical Robin trace must still change the configured restart identity. The
optional baseline executable runs only a focused bidirectional GEN08 probe.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import traceback

from verify_scalar_affine_diffusion_restart import (
    change_tensor, legacy_problem as diffusion_legacy_problem,
    make_problem as diffusion_problem, named_configuration as diffusion_named)
from verify_scalar_affine_reaction_restart import affine, constant_form, value
from verify_scalar_capacity_restart import preserved
from verify_scalar_materials import (GAUSS, Runner, SPACES, digest, field_difference,
    generate, polynomial, prepare_fixture_mesh, require, snapshot)
from verify_scalar_reaction_restart import rejected_restart, run_trajectory


BOUNDARY_TAGS = dict(left='1', right='2', bottom='3', top='4')
LEGACY_DOMAINS = ('uniform', 'material', 'capacity', 'reaction', 'affine-capacity',
                  'affine-reaction', 'affine-diffusion')
INPUT_PREFIX = 'Robin coefficient must be positive: scalar2d.boundaries.coefficient: '
ENDPOINT_ERROR = 'Scalar Robin coefficient must be positive and finite at every boundary endpoint'


def boundary(cfg, name):
    return next(b for b in cfg['scalar2d']['boundaries'] if b['region'] == name)


def make_problem(runner, label, space, scheme):
    problem = diffusion_problem(runner, label, space, scheme)
    boundary(problem['cfg'], 'right')['coefficient'] = affine(1.5, .25, .5)
    # A second constant Robin law checks mixed scalar/map normalization within
    # the new domain. The left/bottom essential boundaries remain nontrivial.
    boundary(problem['cfg'], 'top').update(type='robin', coefficient=3.)
    return problem


def named_configuration(problem):
    cfg = diffusion_named(problem)
    for b in cfg['scalar2d']['boundaries']:
        b['region'] = BOUNDARY_TAGS[b['region']]
        if b['type'] == 'robin':
            b['coefficient'] = constant_form(b['coefficient'])
    cfg['scalar2d']['boundaries'].reverse()
    return cfg


def run_restart(runner):
    problems = []
    for label, space, scheme in [('q1-alpha', SPACES[1], 'generalized_alpha'),
                                  ('p2-bdf2', SPACES[2], 'bdf2')]:
        problem = make_problem(runner, label, space, scheme); problems.append(problem)
        scalar = problem['cfg']['scalar2d']
        state = run_trajectory(runner, problem,
                               [('restored', problem['cfg']),
                                ('named-tags-reordered-signed-zero', named_configuration(problem))])
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      boundary_input=scalar['boundaries'],
                      material_input={key: scalar[key] for key in
                                      ('diffusivity', 'regions', 'capacity', 'capacity_regions',
                                       'reaction', 'reaction_regions')},
                      all_material_fallbacks_unused=space[2] == 2,
                      normalized_boundary_names_order_and_signed_zero_equal=True, **state['checks'])
        changes = []
        for component, name in [('constant', 'a0'), (0, 'ax'), (1, 'ay')]:
            cfg = copy.deepcopy(problem['cfg']); coefficient = boundary(cfg, 'right')['coefficient']
            if component == 'constant':
                coefficient['constant'] += .125
            else:
                coefficient['gradient'][component] += .125
            changes.append(('changed-robin-' + name, cfg))
        cfg = copy.deepcopy(problem['cfg']); coefficient = boundary(cfg, 'right')['coefficient']
        coefficient['constant'] += .125; coefficient['gradient'][0] -= .125
        samples = [0., .5, 1., *(t for t, _ in GAUSS)]
        trace_gap = max(abs(value(boundary(problem['cfg'], 'right')['coefficient'], 1., y)-
                            value(coefficient, 1., y)) for y in samples)
        require(trace_gap == 0., 'Same-trace mutation must leave alpha unchanged on x=1')
        changes.append(('same-right-trace-different-configured-law', cfg))
        for component in ('polynomial', 'rate'):
            cfg = copy.deepcopy(problem['cfg']); data = boundary(cfg, 'right')['value']
            if component == 'polynomial':
                data['polynomial'][0] += .125
            else:
                data['rate'] += .125
            changes.append(('changed-robin-value-' + component, cfg))
        cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'top')['coefficient'] += .125
        changes.append(('changed-other-robin-constant', cfg))
        cfg = copy.deepcopy(problem['cfg']); b = boundary(cfg, 'top')
        b['type'] = 'neumann'; b.pop('coefficient')
        changes.append(('changed-boundary-type', cfg))
        cfg = copy.deepcopy(problem['cfg']); right, top = boundary(cfg, 'right'), boundary(cfg, 'top')
        right['region'], top['region'] = top['region'], right['region']
        changes.append(('changed-boundary-tags', cfg))
        cfg = copy.deepcopy(problem['cfg']); b = boundary(cfg, 'right')
        b['coefficient'] = b['coefficient']['constant']
        changes.append(('removed-all-robin-gradients', cfg))
        for component, name in [('constant', 'constant'), (0, 'gx'), (1, 'gy')]:
            for regional in (False, True):
                for entry in ('xx', 'xy', 'yy'):
                    cfg = copy.deepcopy(problem['cfg'])
                    coefficient = cfg['scalar2d']['regions']['20'] if regional else cfg['scalar2d']['diffusivity']
                    change_tensor(coefficient, component, entry)
                    changes.append(('changed-' + ('regional' if regional else 'fallback') + '-K-' + name + '-' + entry, cfg))
        for key in ('capacity', 'reaction'):
            for regional in (False, True):
                for component, name in [('constant', 'constant'), (0, 'gx'), (1, 'gy')]:
                    cfg = copy.deepcopy(problem['cfg'])
                    coefficient = cfg['scalar2d'][key + '_regions']['20'] if regional else cfg['scalar2d'][key]
                    if component == 'constant':
                        coefficient['constant'] += .125
                    else:
                        coefficient['gradient'][component] += .125
                    changes.append(('changed-' + key + '-' + ('regional' if regional else 'fallback') + '-' + name, cfg))
        for key in ('regions', 'capacity_regions', 'reaction_regions'):
            cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d'].pop(key)
            changes.append(('deleted-' + key, cfg))
        for name, cfg in changes:
            rejected_restart(runner, problem, name, cfg, state)
            if name == 'same-right-trace-different-configured-law':
                runner.evidence['results'][-1].update(same_trace=True, physical_edge='x=1, 0<=y<=1',
                                                      sampled_trace_max_abs=trace_gap,
                                                      changed_coefficient=boundary(cfg, 'right')['coefficient'])
                runner.store()
    return problems


def run_invalid(runner, problem):
    invalid = [('missing', None, 'Robin boundary requires coefficient'),
               ('null', None, INPUT_PREFIX),
               ('zero', 0., 'Scalar Robin coefficient must be positive and finite'),
               ('negative', -1., 'Scalar Robin coefficient must be positive and finite'),
               ('nan', '.nan', 'Scalar Robin coefficients must be finite'),
               ('infinite', '.inf', 'Scalar Robin coefficients must be finite'),
               ('sequence', [1, 2], INPUT_PREFIX),
               ('empty-map', {}, 'affine Robin coefficient requires constant and gradient'),
               ('missing-constant', dict(gradient=[1, 0]), 'affine Robin coefficient requires constant and gradient'),
               ('missing-gradient', dict(constant=2), 'affine Robin coefficient requires constant and gradient'),
               ('unknown-key', dict(constant=2, gradient=[1, 0], rate=0),
                'Unknown key: scalar2d.boundaries.coefficient.rate'),
               ('constant-sequence', affine([2], 1, 0), 'affine Robin constant must be a finite number'),
               ('gradient-short', dict(constant=2, gradient=[1]), 'affine Robin gradient requires two finite numbers'),
               ('gradient-long', dict(constant=2, gradient=[1, 0, 0]), 'affine Robin gradient requires two finite numbers'),
               ('gradient-scalar', dict(constant=2, gradient=1), 'affine Robin gradient requires two finite numbers'),
               ('gradient-nested', dict(constant=2, gradient=[[1], 0]), 'affine Robin gradient requires two finite numbers'),
               ('constant-nan', affine('.nan', 1, 0), 'Scalar Robin coefficients must be finite'),
               ('ax-infinite', affine(2, '.inf', 0), 'Scalar Robin coefficients must be finite'),
               ('ay-infinite', affine(2, 0, '-.inf'), 'Scalar Robin coefficients must be finite'),
               ('zero-gradient-zero', affine(-0., 0., -0.), 'Scalar Robin coefficient must be positive and finite'),
               ('zero-gradient-negative', affine(-1., -0., 0.), 'Scalar Robin coefficient must be positive and finite')]
    payloads = []
    for label, item, error in invalid:
        cfg = copy.deepcopy(problem['cfg']); b = boundary(cfg, 'right')
        if label == 'missing':
            b.pop('coefficient')
        else:
            b['coefficient'] = item
        payloads.append((label, json.dumps(cfg, indent=2), error))
    for key in ('constant', 'gradient'):
        cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'right')['coefficient'] = '__duplicate_law__'
        raw = ('{"constant":2,"constant":3,"gradient":[1,0]}' if key == 'constant'
               else '{"constant":2,"gradient":[1,0],"gradient":[0,1]}')
        payloads.append(('duplicate-' + key,
                         json.dumps(cfg, indent=2).replace('"__duplicate_law__"', raw),
                         'Duplicate key: scalar2d.boundaries.coefficient.' + key))
    cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'right')['coefficient'] = '__duplicate_outer__'
    payloads.append(('duplicate-coefficient',
                     json.dumps(cfg, indent=2).replace('"coefficient": "__duplicate_outer__"',
                                                     '"coefficient": 2, "coefficient": 3'),
                     'Duplicate key: scalar2d.boundaries.coefficient'))
    for side, kind in [('left', 'dirichlet'), ('top', 'neumann')]:
        cfg = copy.deepcopy(problem['cfg']); boundary(cfg, side).update(type=kind, coefficient=0.)
        payloads.append(('coefficient-on-' + kind, json.dumps(cfg, indent=2), 'coefficient requires Robin boundary'))
    cfg = copy.deepcopy(problem['cfg']); b = copy.deepcopy(boundary(cfg, 'right')); b['region'] = '999'
    cfg['scalar2d']['boundaries'].append(b)
    payloads.append(('absent-tag', json.dumps(cfg, indent=2), 'Scalar boundary tag absent from mesh'))
    cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'right')['region'] = 'domain'
    payloads.append(('wrong-dimension', json.dumps(cfg, indent=2), 'Unknown physical region: domain'))
    cfg = copy.deepcopy(problem['cfg']); b = copy.deepcopy(boundary(cfg, 'right')); b['region'] = '2'
    cfg['scalar2d']['boundaries'].append(b)
    payloads.append(('duplicate-boundary-alias', json.dumps(cfg, indent=2), 'Duplicate scalar boundary tag/name'))
    checkpoint = problem['folder']/'checkpoint'
    original = preserved(problem, checkpoint, problem['folder']/'partial', problem['folder']/'full')
    for label, payload, error in payloads:
        folder = problem['folder']/('invalid-' + label); folder.mkdir(parents=True, exist_ok=True)
        # Add output at the outer mapping without reparsing duplicate YAML keys.
        cfg_output = json.dumps(str(folder/'solution.vtu'))
        payload = re.sub(r'"output":\s*"[^"\n]*"', lambda _: '"output": ' + cfg_output, payload, count=1)
        case = folder/'case.json'; case.write_text(payload + '\n'); destination = folder/'checkpoint'
        runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable,
                        '-case', case, '-partition', problem['partition'], '-checkpoint', destination],
                       folder/'run.log', error=error)
        require(not list(folder.glob('solution*')) and (not destination.exists() or not snapshot(destination)),
                'Invalid Robin input published output or a checkpoint')
        require(preserved(problem, checkpoint, problem['folder']/'partial', problem['folder']/'full') == original,
                'Invalid Robin input modified accepted data or partition')
        runner.record('invalid-' + label, ranks=2, rejected=True, expected_error=error,
                      fields_published=0, checkpoint_files=0,
                      original_checkpoint_output_partition_unchanged=True)


def singleton_problem(runner, space):
    label = 'singleton-' + space[0]; folder = runner.work/label
    if folder.exists():
        shutil.rmtree(folder)
    path = generate(folder, 2, 'tri', '2.2', False, True)
    mesh = folder/'mesh.msh'; ids, _ = prepare_fixture_mesh(mesh, False)
    lines = mesh.read_text().splitlines(); start = lines.index('$Nodes')
    coordinates = {int(row[0]): tuple(map(float, row[1:]))
                   for row in (line.split() for line in lines[start+2:start+2+int(lines[start+1])])}
    start = lines.index('$Elements'); edges = []
    for i in range(start+2, start+2+int(lines[start+1])):
        row = list(map(int, lines[i].split())); nodes = row[3+row[2]:]
        if row[1] == 1 and all(coordinates[n][0] == 0. and coordinates[n][1] >= .5 for n in nodes):
            row[3] = row[4] = 5; lines[i] = ' '.join(map(str, row)); edges.append(tuple(sorted(nodes)))
    require(len(edges) == 1, 'Expected one left-upper Robin edge')
    start = lines.index('$PhysicalNames'); lines[start+1] = str(int(lines[start+1])+1)
    lines.insert(lines.index('$EndPhysicalNames'), '1 5 "singleton_robin"')
    mesh.write_text('\n'.join(lines)+'\n')
    cfg = json.loads(path.read_text()); cfg['mesh'] = str(mesh.resolve())
    cfg['scalar2d'] = dict(degree=space[2], mode='diffusion', diffusivity=1., capacity=2.,
                           reaction=0., dt=.035, steps=4, initial=1., source=0.,
                           boundaries=[dict(region=side, type='dirichlet', value=1.)
                                       for side in ('left', 'right', 'bottom', 'top')]+[
                               dict(region='singleton_robin', type='robin', coefficient=2., value=2.)])
    cfg['time'] = dict(scheme='bdf2'); cfg['time_control'] = dict(step_sizes=[.03, .05, .02, .04])
    path.write_text(json.dumps(cfg, indent=2)+'\n'); partition = folder/'part'
    runner.command([runner.args.executable, '-case', path, '-prepare', partition, '-parts', 2], folder/'prepare.log')
    return dict(label=label, space=space[0], degree=space[2], folder=folder, cfg=cfg, ranks=2,
                partition=partition, ids=ids, dofs=25 if space[2] == 2 else 9, cells=8,
                robin_edge=edges[0], endpoints=[coordinates[n] for n in edges[0]])


def edge_samples(problem, coefficient):
    first, second = problem['endpoints']
    four = sorted((1+sign*math.sqrt((3+branch*2*math.sqrt(6/5))/7))/2
                  for branch in (-1, 1) for sign in (-1, 1))
    def evaluate(t):
        return value(coefficient, (1-t)*first[0]+t*second[0], (1-t)*first[1]+t*second[1])
    return [evaluate(0.), evaluate(1.)], [evaluate(t) for t in four], [evaluate(t) for t, _ in GAUSS]


def run_local_failure(runner):
    for space in (SPACES[0], SPACES[2]):
        problem = singleton_problem(runner, space); checkpoint = problem['folder']/'accepted-checkpoint'
        control = runner.solve(problem, 'control', ['-stop_after', 1, '-checkpoint', checkpoint])
        comparison = field_difference({key: (1.,) for key in control['dataset']['fields']},
                                      control['dataset']['fields'], 2e-9)
        cells = [cell for cell in control['dataset']['cells']
                 if set(problem['robin_edge']) <= {key[0] for key in cell['identity']}]
        require(len(cells) == 1 and cells[0]['rank'] == 1 and
                {cell['rank'] for cell in control['dataset']['cells']} == {0, 1},
                'Only rank 1 must own the singleton Robin edge; both ranks must own cells')
        positive = affine(-.25, -2., 1.); endpoints, four, five = edge_samples(problem, positive)
        require(min(endpoints+four+five) > 0 and positive['constant'] < 0 and value(positive, .5, .75) < 0,
                'Positive control must be positive only on actual Robin support')
        cfg = copy.deepcopy(problem['cfg']); b = boundary(cfg, 'singleton_robin'); b['coefficient'] = positive
        b['value'] = polynomial([positive['constant'], *positive['gradient'], 0, 0, 0])
        accepted = runner.solve(problem, 'negative-intercept-accepted', ['-stop_after', 1], cfg=cfg)
        affine_comparison = field_difference({key: (1.,) for key in accepted['dataset']['fields']},
                                             accepted['dataset']['fields'], 2e-9)
        runner.record(problem['label'] + '-controls', ranks=2, comparison=comparison,
                      affine_comparison=affine_comparison, robin_edges_by_rank=[0, 1],
                      singleton_rank=1, source_endpoints=problem['robin_edge'],
                      endpoint_positions=problem['endpoints'], coefficient=positive,
                      endpoint_values=endpoints, off_support_value=value(positive, .5, .75))
        original = preserved(problem, checkpoint, control['folder'], accepted['folder'])
        faults = [('negative-endpoint', affine(-.501, 0., 1.)),
                  ('zero-endpoint', affine(-.5, 0., 1.)),
                  ('finite-coefficient-overflow', affine(1.4e308, 0., 1.e308))]
        for label, coefficient in faults:
            require(all(math.isfinite(x) for x in [coefficient['constant'], *coefficient['gradient']]),
                    'Failure fixture coefficients must be finite')
            endpoints, four, five = edge_samples(problem, coefficient)
            if label == 'finite-coefficient-overflow':
                require(any(not math.isfinite(x) for x in endpoints), 'Expected physical endpoint overflow')
            else:
                require(min(endpoints) <= 0 and min(four+five) > 0,
                        'Endpoint violation must be invisible to interior Gauss4/Gauss5 sampling')
            cfg = copy.deepcopy(problem['cfg']); boundary(cfg, 'singleton_robin')['coefficient'] = coefficient
            # Reuse accepted destinations to detect any premature publication.
            cfg['output'] = str(control['folder']/'solution.vtu')
            folder = problem['folder']/label; folder.mkdir(parents=True, exist_ok=True)
            case = folder/'case.json'; case.write_text(json.dumps(cfg, indent=2)+'\n')
            log = runner.command([runner.args.mpiexec, '-n', 2, runner.args.executable,
                                  '-case', case, '-partition', problem['partition'], '-checkpoint', checkpoint],
                                 folder/'run.log', error=ENDPOINT_ERROR)
            stage = 'P2' if space[2] == 2 else 'Scalar'
            require(f'{stage} geometry failed on rank 1' in log and
                    set(re.findall(r'(?:Scalar|P2) geometry failed on rank (\d+)', log)) == {'1'},
                    'Local Robin failure did not identify its sole failing rank')
            require(preserved(problem, checkpoint, control['folder'], accepted['folder']) == original,
                    'Robin endpoint failure polluted checkpoint, output or partition')
            finite = all(math.isfinite(x) for x in endpoints+four+five)
            runner.record(problem['label'] + '-' + label, ranks=2, rejected=True,
                          expected_error=ENDPOINT_ERROR, failing_rank=1, coefficient=coefficient,
                          endpoint_values=endpoints if finite else None,
                          gauss4_min=min(four) if finite else None, gauss5_min=min(five) if finite else None,
                          fields_published=0, checkpoint_generations_added=0,
                          original_checkpoint_output_partition_unchanged=True)


def legacy_problem(runner, label, space, scheme, domain):
    if domain == 'affine-diffusion':
        return diffusion_problem(runner, label, space, scheme)
    return diffusion_legacy_problem(runner, label, space, scheme, domain)


def zero_gradient_variant(problem):
    cfg = copy.deepcopy(problem['cfg'])
    for b in cfg['scalar2d']['boundaries']:
        if b['type'] == 'robin':
            require(isinstance(b['coefficient'], (int, float)), 'Historical baseline must use numeric Robin input')
            b['coefficient'] = affine(b['coefficient'], -0., 0.)
        b['region'] = BOUNDARY_TAGS[b['region']]
    cfg['scalar2d']['boundaries'].reverse()
    return cfg


def run_zero_compatibility(runner):
    for space, scheme in ((SPACES[1], 'generalized_alpha'), (SPACES[2], 'bdf2')):
        for domain in LEGACY_DOMAINS:
            label = f'legacy-{space[0]}-{domain}'
            problem = legacy_problem(runner, label, space, scheme, domain)
            state = run_trajectory(runner, problem, [('zero-robin-gradient-map-tags', zero_gradient_variant(problem))])
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain,
                          same_binary_input_compatibility=True, explicit_zero_gradient_maps_equal=True,
                          **state['checks'])


def run_cross_version(runner, baseline):
    from verify_scalar_assembly_compatibility import (checkpoint_data, compare_checkpoints,
                                                      compare_runs, solve)
    candidate = Path(runner.args.executable).resolve(); baseline = baseline.resolve()
    require(baseline.is_file() and baseline != candidate, 'A distinct baseline executable is required')
    h5dump = shutil.which('h5dump'); require(h5dump, 'Activate locked HDF5 before the compatibility probe')
    runner.evidence['baseline'] = dict(path=str(baseline), sha256=digest(baseline),
                                      commit=runner.args.baseline_commit, existing_build_reused=True)
    runner.store()
    try:
        for space, scheme, domain in ((SPACES[1], 'generalized_alpha', 'affine-diffusion'),
                                       (SPACES[2], 'bdf2', 'uniform')):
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
            require(snapshot(problem['partition']) == original_partition, 'Compatibility solve changed partition')
            runner.record(label, ranks=2, scheme=scheme, legacy_domain=domain, comparisons=comparisons,
                          checkpoint_comparison=compare_checkpoints(states['baseline'], states['candidate'], tolerance),
                          checkpoints=states, source_checkpoint_output_partition_unchanged=True)
        require(digest(baseline) == runner.evidence['baseline']['sha256'] and
                digest(candidate) == runner.evidence['binary_sha256'], 'A binary changed during the probe')
    finally:
        runner.args.executable = str(candidate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True); parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--baseline-executable', dest='baseline', type=Path,
                        help='Existing GEN08 executable; run only the bidirectional compatibility probe')
    parser.add_argument('--baseline-commit', help='Source provenance required with baseline')
    args = parser.parse_args(); args.checks = 'affine-robin-restart'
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
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc()); raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
