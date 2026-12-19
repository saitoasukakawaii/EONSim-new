"""Explicit cross-version scalar assembly and checkpoint compatibility probe.

This manual probe requires two independently built Release executables. It is
not a candidate-against-itself CTest and does not build or select other tests.
Every solve and checkpoint read in its evidence is newly executed; passing old
test receipts are not counted. The three fixed-partition, four-step problems
cover Tri3/P1, Quad4/Q1 and Tri3/P2, tensor/region materials, nonzero mixed
boundary data, generalized-alpha and BDF2, with two representative MPI2 cases.

Run with the locked PETSc/MPI/HDF5 environment active. --work must be empty so
an earlier successful or failed run is never silently overwritten.
"""
import argparse
import copy
import datetime
import math
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True
from verify_scalar_materials import (ROOT, Runner, SPACES, accepted_snapshots,
                                     digest, explicit_patch, field_difference,
                                     require, snapshot)


SCENARIOS = (
    dict(label='tri-p1-regions-alpha-mpi1', space=SPACES[0], ranks=1,
         scheme='generalized_alpha', regions=True, distorted=False),
    dict(label='quad-q1-tensor-alpha-mpi2', space=SPACES[1], ranks=2,
         scheme='generalized_alpha', regions=False, distorted=True),
    dict(label='tri-p2-regions-bdf2-mpi2', space=SPACES[2], ranks=2,
         scheme='bdf2', regions=True, distorted=False),
)
TIMES = (.03, .08, .10, .14)
HISTORY_TOLERANCE = 2e-9
BOUNDARY_TOLERANCE = 2e-9


def source_identity():
    """Record the actual working sources, including uncommitted implementation."""
    paths = [*ROOT.glob('src/physics/scalar*'),
             *ROOT.glob('include/eonsim/scalar*'),
             *ROOT.glob('src/fem/scalar*'),
             ROOT/'cmake/EONSimModules.cmake', Path(__file__).resolve()]
    return dict(commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'],
                                                cwd=ROOT, text=True).strip(),
                status=subprocess.check_output(['git', 'status', '--porcelain'],
                                                cwd=ROOT, text=True).splitlines(),
                files={str(path.relative_to(ROOT)): digest(path)
                       for path in sorted(paths) if path.is_file()})


def compare_history(left, right):
    require(left and len(left) == len(right), 'Empty or unequal history lengths')
    gaps = {}
    for reference, actual in zip(left, right):
        require(reference.keys() == actual.keys(), 'History columns changed')
        for name, value in reference.items():
            gap = abs(value-actual[name])
            require(math.isfinite(gap), 'Non-finite history difference')
            gaps[name] = max(gaps.get(name, 0.), gap)
    require(max(gaps.values()) < HISTORY_TOLERANCE, f'History mismatch: {gaps}')
    return dict(max_abs=max(gaps.values()), per_column_max_abs=gaps,
                rows=len(left), scalar_pairs=sum(map(len, left)),
                tolerance=HISTORY_TOLERANCE)


def compare_runs(left, right, tolerance):
    require(len(left['snapshots']) == len(right['snapshots']), 'Snapshot count changed')
    return dict(final_fields=field_difference(left['dataset']['fields'],
                                              right['dataset']['fields'], tolerance),
                history=compare_history(left['history'], right['history']),
                accepted_snapshots=[field_difference(a['fields'], b['fields'], tolerance)
                                    for a, b in zip(left['snapshots'], right['snapshots'])])


def solve(runner, problem, spec, label, executable, stop=None, restart=None, checkpoint=None):
    runner.args.executable = str(executable)
    extra = []
    if stop is not None:
        extra.extend(['-stop_after', stop])
    if restart is not None:
        extra.extend(['-restart', restart])
    if checkpoint is not None:
        extra.extend(['-checkpoint', checkpoint])
    result = runner.solve(problem, label, extra)
    result['snapshots'] = accepted_snapshots(problem, result, restarted=restart is not None)
    expected_steps = list(range(3, 5)) if restart is not None else list(range(1, (stop or 4)+1))
    require([int(r['scalar_step']) for r in result['history']] == expected_steps,
            'Accepted steps differ from the prescribed trajectory')
    boundary_dofs = 0
    boundary_error = 0.
    for row, dataset, step in zip(result['history'], result['snapshots'], expected_steps):
        require(abs(row['time']-TIMES[step-1]) < 1e-14, 'Accepted time changed')
        require(row['time_order'] == (1 if step == 1 else 2), 'History readiness/order changed')
        expected_components = 2 if spec['scheme'] == 'generalized_alpha' else 1
        require(all(len(v) == expected_components for v in dataset['fields'].values()),
                'Missing or unexpected algorithmic-rate output')
        for key, point in dataset['points'].items():
            x, y = point[:2]
            if abs(x) < 1e-13 or abs(y) < 1e-13:
                # All scenarios impose this nonzero endpoint value on left/bottom.
                expected = (1+x+2*y+x*x+x*y+2*y*y)*math.exp(-row['time'])
                boundary_error = max(boundary_error, abs(dataset['fields'][key][0]-expected))
                boundary_dofs += 1
        if expected_components == 2:
            require(max(abs(v[1]) for v in dataset['fields'].values()) > 1e-3,
                    'Algorithmic-rate comparison is trivial')
    require(boundary_dofs and boundary_error < BOUNDARY_TOLERANCE,
            f'Nonzero endpoint Dirichlet lifting changed: {boundary_error}')
    result['boundary_check'] = dict(owned_boundary_dof_samples=boundary_dofs,
                                    max_abs=boundary_error, tolerance=BOUNDARY_TOLERANCE)
    return result


def checkpoint_data(runner, problem, spec, label, folder, h5dump):
    current = (folder/'current').read_text().split()
    require(len(current) == 2 and current[0] == 'EONSim_checkpoint_v3', 'Checkpoint format changed')
    generation = folder/current[1]
    manifest = (generation/'manifest').read_text().split()
    require(manifest[:3] == ['EONSim_checkpoint_v3', str(spec['ranks']), '2'],
            'Wrong checkpoint rank/step metadata')
    require(abs(float(manifest[3])-.08) < 1e-14 and abs(float(manifest[4])-.02) < 1e-14,
            'Checkpoint time or next dt changed')
    result = dict(manifest=manifest, ranks=[])
    history_field = 'rate' if spec['scheme'] == 'generalized_alpha' else 'previous'
    for rank in range(spec['ranks']):
        log = problem['folder']/f'{label}-checkpoint-rank{rank}.xml'
        output = runner.command([h5dump, '-x', '-m', '%.17g', generation/f'state_rank{rank}.h5'], log)
        arrays = {}
        schema = {}
        for dataset in ET.fromstring(output).findall('.//{*}Dataset'):
            name = dataset.attrib['Name']
            dtype = list(dataset.find('{*}DataType/{*}AtomicType'))[0]
            integer = dtype.tag.endswith('IntegerType')
            values = [(int if integer else float)(v)
                      for v in dataset.find('{*}Data/{*}DataFromFile').text.split()]
            shape = [int(d.attrib['DimSize'])
                     for d in dataset.findall('{*}Dataspace/{*}SimpleDataspace/{*}Dimension')]
            require(len(shape) == 1 and shape[0] == len(values), 'Invalid checkpoint dataset shape')
            require(all(math.isfinite(v) for v in values), 'Non-finite checkpoint dataset')
            arrays[name] = values
            schema[name] = dict(shape=shape, kind='integer' if integer else 'float', **dtype.attrib)
        require(set(arrays) == {'metadata', 'clock', 'scalar', history_field, 'time_metadata'},
                'Checkpoint field schema changed')
        require(arrays['metadata'][:3] == [3, rank, spec['ranks']] and arrays['metadata'][8] == 2,
                'Checkpoint rank identity changed')
        require(len(arrays['scalar']) == len(arrays[history_field]) and arrays['scalar'],
                'Empty or inconsistent checkpoint history')
        expected_metadata = 1. if spec['scheme'] == 'generalized_alpha' else .05
        require(len(arrays['time_metadata']) == 1
                and abs(arrays['time_metadata'][0]-expected_metadata) < 1e-14,
                'Checkpoint history readiness or previous dt changed')
        result['ranks'].append(dict(rank=rank, schema=schema, values=arrays, dump=str(log)))
    return result


def compare_checkpoints(left, right, tolerance):
    require(left['manifest'] == right['manifest'], 'Checkpoint manifests changed')
    require(len(left['ranks']) == len(right['ranks']), 'Checkpoint rank coverage changed')
    records = []
    for a, b in zip(left['ranks'], right['ranks']):
        require(a['rank'] == b['rank'] and a['schema'] == b['schema'], 'Checkpoint schema changed')
        gaps = {}
        scalar_pairs = 0
        for name, values in a['values'].items():
            actual = b['values'][name]
            if a['schema'][name]['kind'] == 'integer':
                # Never round signatures or 64-bit mesh identities through a float.
                require(values == actual, f'Checkpoint integer metadata changed on rank {a["rank"]}')
            gap = max(abs(x-y) for x, y in zip(values, actual))
            require(gap < tolerance, f'Checkpoint {name} changed on rank {a["rank"]}: {gap}')
            gaps[name] = gap
            scalar_pairs += len(values)
        records.append(dict(rank=a['rank'], dataset_max_abs=gaps, scalar_pairs=scalar_pairs))
    return dict(schema_identical=True, manifest_identical=True, integer_metadata_identical=True,
                ranks=records, tolerance=tolerance)


def execute(runner, baseline, candidate, h5dump):
    for spec in SCENARIOS:
        degree = spec['space'][2]
        tolerance = 2e-8 if degree == 2 else 2e-9
        scalar = explicit_patch(degree, quadratic=True, transient=True)
        if spec['regions']:
            scalar['diffusivity'] = [[5., .5], [.5, 6.]]
            scalar['regions'] = {'domain': [[3., 1.], [1., 2.]], '20': [[2., .25], [.25, 4.]]}
        runner.args.executable = str(baseline)
        problem = runner.problem(spec['label'], spec['space'], scalar, n=4, ranks=spec['ranks'],
                                 distorted=spec['distorted'], layered=spec['regions'], scheme=spec['scheme'])
        original_partition = snapshot(problem['partition'])
        full = {name: solve(runner, problem, spec, name+'-full', binary)
                for name, binary in [('baseline', baseline), ('candidate', candidate)]}
        comparisons = dict(uninterrupted=compare_runs(full['baseline'], full['candidate'], tolerance))
        checkpoints = {name: problem['folder']/(name+'-checkpoint') for name in full}
        partial = {name: solve(runner, problem, spec, name+'-partial', binary,
                               stop=2, checkpoint=checkpoints[name])
                   for name, binary in [('baseline', baseline), ('candidate', candidate)]}
        comparisons['partial'] = compare_runs(partial['baseline'], partial['candidate'], tolerance)
        checkpoint_before = {name: snapshot(path) for name, path in checkpoints.items()}
        outputs_before = {name: snapshot(result['folder']) for name, result in partial.items()}
        for name, binary, source, reference in (
                ('baseline-to-candidate', candidate, 'baseline', 'candidate'),
                ('candidate-to-baseline', baseline, 'candidate', 'baseline')):
            actual = solve(runner, problem, spec, name, binary, restart=checkpoints[source])
            expected = dict(dataset=full[reference]['dataset'], history=full[reference]['history'][2:],
                            snapshots=full[reference]['snapshots'][2:])
            comparisons[name] = compare_runs(expected, actual, tolerance)
            comparisons[name]['boundary_check'] = actual['boundary_check']
        require(all(snapshot(path) == checkpoint_before[name] for name, path in checkpoints.items()),
                'A restart modified an input checkpoint')
        require(all(snapshot(result['folder']) == outputs_before[name] for name, result in partial.items()),
                'A restart modified the original published outputs')
        states = {name: checkpoint_data(runner, problem, spec, name, path, h5dump)
                  for name, path in checkpoints.items()}
        checkpoint_comparison = compare_checkpoints(states['baseline'], states['candidate'], tolerance)
        require(snapshot(problem['partition']) == original_partition, 'A solve changed the fixed partition')
        runner.record(spec['label'], status='passed', ranks=spec['ranks'], scheme=spec['scheme'],
                      material='region tensors' if spec['regions'] else 'uniform tensor',
                      tolerance=tolerance, partition_sha256=original_partition,
                      input_configuration=problem['cfg'], comparisons=comparisons,
                      boundary_checks={name: result['boundary_check'] for name, result in full.items()},
                      checkpoint_comparison=checkpoint_comparison, checkpoints=states,
                      input_checkpoint_unchanged=True, original_output_unchanged=True)
        print(f'{spec["label"]}: passed', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--baseline-commit', required=True, help='Source provenance of the baseline executable')
    parser.add_argument('--executable', type=Path, required=True, help='Candidate executable')
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    candidate = args.executable.resolve()
    require(baseline.is_file() and candidate.is_file() and baseline != candidate,
            'Provide distinct existing baseline and candidate executables')
    require(not args.work.exists() or not any(args.work.iterdir()), '--work must be absent or empty')
    h5dump = shutil.which('h5dump')
    require(h5dump, 'Activate the locked HDF5 environment before running this probe')
    args.checks = 'assembly_compatibility'
    runner = Runner(args)
    runner.evidence.pop('binary')
    runner.evidence.pop('binary_sha256')
    runner.evidence.update(task='FEM-GEN-03 cross-version assembly compatibility',
                           timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                           invocation=[sys.executable, *sys.argv],
                           execution='All commands in this report are newly executed; no historical test reuse',
                           baseline=dict(path=str(baseline), sha256=digest(baseline), commit=args.baseline_commit),
                           candidate=dict(path=str(candidate), sha256=digest(candidate), source=source_identity()),
                           tolerances=dict(P1_Q1_fields=2e-9, P2_fields=2e-8,
                                           histories=HISTORY_TOLERANCE, endpoint_boundary=BOUNDARY_TOLERANCE),
                           tolerance_sources=['tests/verify_scalar2d.py', 'tests/verify_scalar_p2_time.py',
                                              'tests/verify_scalar_materials.py'])
    runner.store()
    try:
        execute(runner, baseline, candidate, h5dump)
        require(digest(baseline) == runner.evidence['baseline']['sha256']
                and digest(candidate) == runner.evidence['candidate']['sha256'],
                'A binary changed during verification')
        runner.evidence.update(status='passed',
                               limits='Three four-step fixed-partition scalar problems; MPI1/2. '
                                      'No performance, repartition restart, spatial/time-order study, '
                                      'general constraint, or new material capability qualification.')
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(f'{len(runner.evidence["results"])} scenarios, '
          f'{len(runner.evidence["commands"])} newly executed commands: {runner.work/"evidence.json"}')


if __name__ == '__main__':
    main()
