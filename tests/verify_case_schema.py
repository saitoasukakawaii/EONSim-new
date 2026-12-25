"""Versioned schema export and real native inspect/dry-run capability checks.

No Python schema interpreter shadows production. The normal gate uses the
standard library plus EONSim; --qualify-jsonschema explicitly adds independent
Draft 2020-12 classification of the very same positive/negative inputs.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
import traceback

from verification_workdir import parse_work_args

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def load_json(text):
    return json.loads(text, parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))


def snapshot(path):
    path = Path(path)
    if not path.exists():
        return None
    return {str(item.relative_to(path)): hashlib.sha256(item.read_bytes()).hexdigest() if item.is_file() else None
            for item in sorted(path.rglob('*'))}


def compare_plans(first, second):
    """Global physical/graph counts must be independent of the MPI partition.

    Mesh fingerprints and restart signatures intentionally contain partition
    identity; output paths and ranks also differ and are not compared.
    """
    for key in ('model', 'native_entry', 'fields', 'constraints', 'graph_entries', 'boundary_facets',
                'interface', 'physical_names', 'operator', 'gauge', 'time_scheme', 'evaluation_time',
                'events', 'solver_tolerances', 'restart_supported', 'stages_evaluated'):
        require(first[key] == second[key], f'partition-dependent plan {key}: {first[key]} != {second[key]}')
    for key in ('dimension', 'nodes', 'cells', 'cell_types'):
        require(first['mesh'][key] == second['mesh'][key], 'partition-dependent mesh ' + key)


class Runner:
    def __init__(self, args):
        self.args = args
        self.work = args.work.resolve()
        require(not self.work.exists() or not any(self.work.iterdir()), 'Use a fresh work directory; previous evidence is retained')
        self.work.mkdir(parents=True, exist_ok=True)
        self.exe = args.exe.resolve()
        self.commands, self.records, self.classifications = [], [], []
        self.validator = None
        self.env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1',
                        OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
        self.schema = load_json((ROOT / 'docs/schema/eonsim-case-v1.schema.json').read_text())
        if args.qualify_jsonschema:
            from jsonschema import Draft202012Validator
            Draft202012Validator.check_schema(self.schema)
            self.validator = Draft202012Validator(self.schema)

    def save(self, status):
        payload = dict(status=status, executable_sha256=hashlib.sha256(self.exe.read_bytes()).hexdigest(),
                       checks=self.args.checks, schema_qualification=bool(self.validator),
                       schema_classifications=self.classifications, records=self.records, commands=self.commands)
        (self.work / 'evidence.json').write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n')

    def run(self, name, command, error=None, stdout_only=False):
        started = time.monotonic()
        result = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, env=self.env, timeout=240)
        log = self.work / f'command-{len(self.commands)+1:03d}.log'
        combined = result.stdout + result.stderr
        log.write_text(combined)
        if stdout_only:
            log.with_suffix('.stdout').write_text(result.stdout)
            log.with_suffix('.stderr').write_text(result.stderr)
        passed = result.returncode == 0 if error is None else result.returncode != 0 and re.search(error, combined) is not None
        paths = {str(self.exe): '${EXE}', str(self.args.mpiexec): '${MPIEXEC}'}
        argv = [paths.get(str(item), str(item).replace(str(self.work) + '/', '${WORK}/')) for item in command]
        self.commands.append(dict(name=name, argv=argv, exit_code=result.returncode, expected_rejection=error is not None,
                                  passed=passed, seconds=time.monotonic()-started, log=log.name,
                                  log_sha256=hashlib.sha256(log.read_bytes()).hexdigest()))
        self.save('running' if passed else 'failed')
        print(name + ': ' + ('pass' if passed else 'FAIL'), flush=True)
        require(passed, f'{name} failed; see {log.name}')
        return result.stdout if stdout_only else combined

    def qualify(self, name, case, expected=True):
        if self.validator is None:
            return
        errors = list(self.validator.iter_errors(case))
        accepted = not errors
        self.classifications.append(dict(name=name, expected_valid=expected, actual_valid=accepted))
        require(accepted == expected, f'Draft 2020-12 classification {name}: {[e.message for e in errors[:3]]}')

    def case(self, name, data, directory=None, valid_schema=True):
        directory = Path(directory or self.work)
        path = directory / (name + '.json')
        self.qualify(name, data, valid_schema)
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
        return path

    def prefix(self, case, ranks=1, partition=None):
        command = ([self.args.mpiexec, '-n', ranks] if ranks > 1 else []) + [self.exe, '-case', case]
        if partition is not None:
            command += ['-partition', partition]
        return command

    def prepare(self, name, case):
        part = self.work / ('parts-' + name)
        self.run('prepare-' + name, self.prefix(case) + ['-prepare', part, '-parts', 2])
        return part

    def inspect(self, name, case, model, ranks=1, partition=None, alias=False, restart=None, checkpoint=None, output=None, options=()):
        output = output or self.work / 'publications' / name / 'solution.vtu'
        protected = self.work / 'publications'
        before = snapshot(protected)
        checkpoint_before = snapshot(checkpoint) if checkpoint else None
        command = self.prefix(case, ranks, partition) + ['-dry_run' if alias else '-inspect', '-output', output,
                                                       '-ksp_max_it', 0, '-snes_max_it', 0]
        if model == 'scalar3d':
            command += ['-hex_ksp_max_it', 0]
        if restart:
            command += ['-restart', restart]
        if checkpoint:
            command += ['-checkpoint', checkpoint]
        text = self.run(name, [*command, *options])
        lines = [line[len('problem_plan='):] for line in text.splitlines() if line.startswith('problem_plan=')]
        require(len(lines) == 1 and text.splitlines().count('status=validated') == 1, 'Expected exactly one validated plan')
        plan = load_json(lines[0])
        require(plan['schema_version'] == 1 and plan['mode'] == 'inspect' and plan['model'] == model and plan['ranks'] == ranks,
                'Incorrect plan identity')
        require(plan['fields'] and all(field['components'] > 0 and field['dofs'] > 0 for field in plan['fields']), 'Missing actual fields')
        require(plan['constraints'] >= 0 and plan['boundary_facets'] > 0, 'Missing prepared constraint/boundary counts')
        if plan['operator'] == 'partial_assembly':
            require(plan['graph_entries'] == 0, 'Partial assembly unexpectedly reports a retained fine AIJ graph')
        else:
            require(plan['graph_entries'] > 0, 'Missing retained native graph count')
        require(isinstance(plan['mesh']['fingerprint'], str) and isinstance(plan['restart_signature'], str), 'Lossy numeric identity in JSON report')
        require(math.isfinite(plan['evaluation_time']) and plan['evaluation_time'] >= 0, 'Invalid reported time')
        require(plan['stages_evaluated'] in (0, 1) and 'future' in plan['validation_scope'], 'Missing stage scope')
        require(plan['output'] == str(Path(output).resolve()), 'Wrong resolved output')
        require(snapshot(protected) == before, 'inspect published field/history output')
        if checkpoint:
            require(snapshot(checkpoint) == checkpoint_before, 'inspect wrote or changed checkpoint files')
        require(not any(key in text for key in ('fsi_step=', 'scalar_step=', 'fluid_step=', 'fluid_boundary_step=')),
                'inspect advanced a time step')
        stored = copy.deepcopy(plan)
        stored['output'] = str(Path(output).relative_to(self.work))
        self.records.append(dict(name=name, passed=True, plan=stored))
        self.save('running')
        return plan

    def reject(self, name, case, error, ranks=1, partition=None, extra=()):
        before = snapshot(self.work / 'publications')
        text = self.run(name, self.prefix(case, ranks, partition) + ['-inspect', '-output', self.work / 'publications' / name / 'solution.vtu', *extra], error)
        require('problem_plan=' not in text and 'status=validated' not in text, 'Rejected input received a validated plan')
        require(snapshot(self.work / 'publications') == before, 'Rejected inspection published output')
        self.records.append(dict(name=name, passed=True, rejection=True))


def basic_cases(runner):
    source = runner.args.source_root.resolve()
    recipe = module(ROOT / 'cases/recipes/generate.py', 'schema_recipes')
    recipe.CASES = source / 'cases'
    gen2 = module(source / 'cases/scalar2d/generate.py', 'schema_mesh2d')
    gen3 = module(source / 'cases/scalar3d/generate.py', 'schema_mesh3d')
    gentet = module(source / 'cases/poisson/generate_mesh.py', 'schema_tets')
    cases = {}
    tet = runner.work / 'tet'
    tet.mkdir()
    gentet.write_mesh(tet / 'mesh.msh', 2, warp=True)
    poisson = dict(mesh='mesh.msh', output='solution.vtu', poisson=dict(diffusivity=1, exact_solution='affine', dirichlet_tags=[1, 2, 3, 4, 5, 6]))
    cases['poisson'] = (runner.case('case', poisson, tet), 'poisson', dict(nodes=27, cells=48, types={'Tet4': 48}, dofs={'scalar': 27}))
    channel = dict(mesh='mesh.msh', output='solution.vtu', fluid=dict(mode='stokes'), time_control=dict(step_sizes=[], events=[]))
    # Of the 27 nodes, 24 are on x/y walls or ends. Two more fix only z at the slip walls.
    cases['fluid_channel'] = (runner.case('channel', channel, tet), 'fluid',
                              dict(nodes=27, cells=48, types={'Tet4': 48}, dofs={'velocity': 81, 'pressure': 27},
                                   constraints=24*3+2+1, gauge='point', time_scheme='steady'))
    for name, topology, degree in (('scalar2d_p1', 'tri', 1), ('scalar2d_q1', 'quad', 1), ('scalar2d_p2', 'tri', 2)):
        path = gen2.generate(runner.work / name, n=2, topology=topology, version='4.1')
        data = load_json(path.read_text())
        data['scalar2d']['degree'] = degree
        path = runner.case('versioned', dict(data, schema_version=1), path.parent)
        cases[name] = (path, 'scalar2d', dict(nodes=9, cells=8 if topology == 'tri' else 4,
                      types={'Tri3': 8} if topology == 'tri' else {'Quad4': 4}, dofs={'scalar': 25 if degree == 2 else 9}))
    path = recipe.generate('scalar2d_tables', runner.work / 'scalar2d_tables')
    data = load_json(path.read_text())
    data['scalar2d']['initial'] = dict(polynomial=[1, 0, 0, 0, 0, 0], time_series=[[0, 1], [.07, 2], [.4, 3]])
    path = runner.case('initial-table', data, path.parent)
    cases['scalar2d_tables'] = (path, 'scalar2d', dict(nodes=9, cells=6, types={'Tri3': 4, 'Quad4': 2}, dofs={'scalar': 9}))
    for basis in ('nodal', 'hierarchical'):
        name = 'stokes_' + basis
        path = recipe.generate('stokes_patch', runner.work / name)
        data = load_json(path.read_text())
        data['stokes2d']['velocity_basis'] = basis
        path = runner.case('basis', data, path.parent)
        cases[name] = (path, 'stokes2d', dict(nodes=9, cells=8, types={'Tri3': 8}, dofs={'velocity': 50, 'pressure': 9}))
    boundaries = [dict(region=tag, type='dirichlet') for tag in range(1, 7)]
    data = dict(schema_version=1, mesh='mesh.msh', output='solution.vtu', scalar3d=dict(manufactured='linear', boundaries=boundaries))
    cases['scalar3d_tet'] = (runner.case('scalar3d', data, tet), 'scalar3d', dict(nodes=27, cells=48, types={'Tet4': 48}, dofs={'scalar': 27}))
    for kind in ('hex', 'mixed'):
        name = 'scalar3d_' + kind
        directory = runner.work / name
        _, cells, faces, _ = gen3.write_mesh(directory / 'mesh.msh', kind=kind, subdivisions=2, version='4.1')
        cases[name] = (runner.case('case', data, directory), 'scalar3d', dict(nodes=45, cells=16 if kind == 'hex' else 24,
                      types={'Hex8': 16} if kind == 'hex' else {'Hex8': 8, 'Prism6': 16}, dofs={'scalar': 45}))
        if kind == 'mixed':
            # One 4x4 block per unique ordered node pair, including the diagonal.
            pairs = {(i, j) for _, _, nodes in cells for i in nodes for j in nodes}
            boundary_nodes = {i for _, _, nodes, _ in faces for i in nodes}
            velocity = [dict(tag=t, type='velocity', value=[.1, 0, 0], ramp_time=.06) for t in range(1, 7)]
            # The clipped third step must land exactly at .06 despite the previous clock correction.
            tagged = dict(mesh='mesh.msh', output='solution.vtu', time=dict(scheme='bdf2'), time_control=dict(step_sizes=[.018, .036]),
                          fluid=dict(mode='transient', dt=.03, steps=2, boundaries=velocity, pressure_normalization='mean'))
            cases['fluid_tagged'] = (runner.case('tagged', tagged, directory), 'fluid',
                                     dict(nodes=45, cells=24, types={'Hex8': 8, 'Prism6': 16}, dofs={'velocity': 135, 'pressure': 45},
                                          constraints=3*len(boundary_nodes)+1, gauge='mean', time_scheme='bdf2',
                                          graph_entries=16*len(pairs), boundary_facets=len(faces)))
    # 4^3 fine cubes, 2^3 coarse cubes, six tetrahedra each. One boundary
    # tetrahedron splits into three at an extra slave trace vertex.
    nodes = 5**3 + 3**3 + 1
    cells = 6*(4**3 + 2**3) + 2
    # The 25 clamped vertices and 26 dependent slave vertices are disjoint.
    independent = nodes - 25 - 26
    for name, field, components in (('fixed_scalar', 'scalar', 1), ('fixed_elastic', 'displacement', 3)):
        path = recipe.generate(name, runner.work / name)
        runner.qualify(name, load_json(path.read_text()))
        cases[name] = (path, 'fixed_interface', dict(nodes=nodes, cells=cells, types={'Tet4': cells},
                       dofs={field: components*independent}, interface='reference_projection'))
    for kind in ('matching', 'nonmatching'):
        if kind == 'nonmatching':
            path = recipe.generate('fsi_nonmatching', runner.work / 'fsi_nonmatching')
        else:
            gen = module(source / 'cases/fsi/generate_domains.py', 'schema_matching_fsi')
            path = gen.generate(runner.work / 'fsi_matching', n=2)
        data = load_json(path.read_text())
        if kind == 'nonmatching':
            # Exercise the history-open guard, not only final field publication.
            data['fsi'].update(output_interval=1, pressure_face_history=True)
        path = runner.case('versioned', dict(data, schema_version=1), path.parent)
        cases['fsi_' + kind] = (path, 'fsi', dict(interface='reference_projection' if kind == 'nonmatching' else 'matching'))
    return cases


def check_counts(plan, expected):
    for key in ('nodes', 'cells'):
        if key in expected:
            require(plan['mesh'][key] == expected[key], f'Independent mesh {key}: {plan["mesh"][key]} != {expected[key]}')
    if 'types' in expected:
        require(plan['mesh']['cell_types'] == expected['types'], 'Native report lost actual cell topology')
    if 'dofs' in expected:
        require({field['name']: field['dofs'] for field in plan['fields']} == expected['dofs'], 'Native plan DoFs do not match the independent entity count')
    for key in ('interface', 'constraints', 'graph_entries', 'boundary_facets', 'gauge', 'time_scheme'):
        if key in expected:
            require(plan[key] == expected[key], f'Incorrect {key}: {plan[key]} != {expected[key]}')


def check_fluid_couplings(runner, channel):
    base = load_json(channel.read_text())
    signatures = set()
    for method in ('monolithic', 'piso', 'simple', 'chorin', 'ipcs', 'ripcs'):
        name = 'coupling-' + method
        data = dict(base, fluid=dict(mode='transient', coupling=method))
        plan = runner.inspect(name, runner.case(name, data, channel.parent), 'fluid')
        require(plan['time_scheme'] == 'be' and plan['stages_evaluated'] == 0, 'Unexpected coupling preflight')
        if method != 'monolithic':
            require(method in plan['preconditioner'].lower(), f'Inspection did not identify {method}')
        signature = plan['restart_signature']
        require(signature and signature not in signatures, f'Indistinguishable restart signature for {method}')
        signatures.add(signature)
    for mode, scheme, settings in (
            ('transient', 'bdf2', dict(coupling='piso', piso_correctors=10)),
            ('steady', 'be', dict(coupling='simple', pressure_relaxation=1)),
            ('stokes', 'be', dict(coupling='simple'))):
        name = 'coupling-' + mode + '-' + scheme
        data = dict(base, fluid=dict(mode=mode, **settings), time=dict(scheme=scheme))
        plan = runner.inspect(name, runner.case(name, data, channel.parent), 'fluid')
        require(plan['time_scheme'] == ('steady' if scheme == 'be' else scheme), 'Unexpected coupling time scheme')


def run_basic(runner, cases):
    mpi = {'poisson', 'scalar2d_p2', 'scalar2d_tables', 'stokes_hierarchical', 'scalar3d_mixed', 'fsi_nonmatching', 'fixed_scalar', 'fixed_elastic'}
    plans, parts = {}, {}
    for name, (case, model, counts) in cases.items():
        if name == 'fsi_matching':
            # The legacy solve remains available, but G8's new FSI preflight is
            # bounded to the projected reference interface. It must not advance.
            runner.reject('inspect-unsupported-fsi-matching', case, 'inspect.*reference_projection|reference_projection.*inspect')
            continue
        checkpoint = runner.work / 'inspection-checkpoints' / name if name in ('scalar2d_tables', 'fluid_tagged') or model == 'fsi' else None
        plan = runner.inspect(name, case, model, checkpoint=checkpoint)
        check_counts(plan, counts)
        # Fluid and projected FSI validate setup without evaluating a residual or tangent.
        expected_stages = 0 if model in ('fsi', 'fluid') else 1
        require(plan['stages_evaluated'] == expected_stages, 'Plan misstates setup-only versus evaluated-stage scope')
        if model == 'fluid':
            require(plan['native_entry'] == 'solve_fluid' and plan['evaluation_time'] == 0, 'Incorrect fluid entry or start time')
            require({f['name']: f['components'] for f in plan['fields']} == {'velocity': 3, 'pressure': 1}, 'Incorrect fluid fields')
            require(plan['restart_supported'] == (name == 'fluid_tagged'), 'Incorrect fluid restart capability')
            if plan['restart_supported']:
                require(plan['restart_signature'], 'Transient fluid identity missing')
        plans[name] = plan
        # Both fluid fixtures reuse meshes already partitioned by the scalar cases.
        reuse = {'fluid_channel': 'poisson', 'fluid_tagged': 'scalar3d_mixed'}.get(name)
        if name in mpi or reuse:
            part = parts[reuse] if reuse else runner.prepare(name, case)
            parts[name] = part
            other = runner.inspect(name + '-mpi2', case, model, 2, part, checkpoint=checkpoint)
            compare_plans(plan, other)
    case = cases['fluid_channel'][0]
    check_fluid_couplings(runner, case)
    traction = load_json(case.read_text())
    traction['fluid'].update(mode='transient', outlet='traction', coupling='monolithic')
    traction.update(time=dict(scheme='generalized_alpha'), time_control=dict(events=[.01]), solver=dict(pc_recipe='physics'))
    plan = runner.inspect('dry-run-traction', runner.case('traction', traction, case.parent), 'fluid', alias=True)
    check_counts(plan, dict(constraints=21*3+4, gauge='none', time_scheme='generalized_alpha'))
    require(plan['events'] == [.01] and plan['evaluation_time'] == 0 and plan['stages_evaluated'] == 0,
            'Fluid inspection advanced to the first event')
    case = cases['scalar2d_tables'][0]
    alias = runner.inspect('dry-run-alias', case, 'scalar2d', alias=True,
                           output=Path(plans['scalar2d_tables']['output']))
    require(alias == plans['scalar2d_tables'], 'dry_run and inspect prepared different plans')
    plan = plans['scalar2d_tables']
    require(plan['events'] == [.03, .05, .12], 'Automatic events include initial-only or future knots, or omit a load/operator knot')
    require(abs(plan['evaluation_time']-.03) < 1e-15, 'Inspect did not use the first event-clipped stage')
    future = load_json(case.read_text())
    future['scalar2d']['reaction'] = dict(constant=1e308, time_series=[[0, 0], [.03, 0], [.12, 10], [.4, 10]])
    path = runner.case('future-overflow', future, case.parent)
    report = runner.inspect('future-scope', path, 'scalar2d')
    require(report['evaluation_time'] == .03 and report['stages_evaluated'] == 1, 'Inspection evaluated an unadvertised future stage')
    return plans, parts


def run_high_order(runner):
    recipe = module(ROOT / 'cases/recipes/generate.py', 'schema_high_recipes')
    recipe.CASES = runner.args.source_root.resolve() / 'cases'
    for degree in (2, 3):
        base = recipe.generate('hex_q2' if degree == 2 else 'hex_q3_partial', runner.work / f'hex-q{degree}')
        for assembly in ('assembled', 'partial_assembly'):
            data = load_json(base.read_text())
            data['scalar3d']['assembly'] = assembly
            name = f'hex-q{degree}-{assembly}'
            path = runner.case(assembly, data, base.parent)
            plan = runner.inspect(name, path, 'scalar3d')
            check_counts(plan, dict(nodes=45, cells=16, types={'Hex8': 16}, dofs={'scalar': (4*degree+1)*(2*degree+1)**2}))
            require(plan['operator'] == assembly, 'Plan misreports actual operator representation')
            require(plan['stages_evaluated'] == 1, 'Prepared static Hex operator was not reported as an evaluated stage')
            require(not plan['restart_supported'], 'High-order scalar falsely advertises checkpoint support')
            if degree == 2 and assembly == 'assembled':
                override = runner.inspect('hex-outer-pc-override', path, 'scalar3d', options=('-hex_pc_type', 'none'))
                require(override['preconditioner'] == 'none', 'Inspect ignored the active outer Hex preconditioner')
                coarse = runner.inspect('hex-coarse-pc-override', path, 'scalar3d', options=('-hex_coarse_pc_type', 'jacobi'))
                require(coarse['preconditioner'] == 'Q1 coarse jacobi plus Qp Jacobi', 'Inspect ignored the active Q1 preconditioner')
            if assembly == 'partial_assembly':
                part = runner.prepare(name, path)
                parallel = runner.inspect(name + '-mpi2', path, 'scalar3d', 2, part)
                compare_plans(plan, parallel)


def qualify_solid_options(runner):
    case = dict(mesh='cube.msh', output='solid.vtu')
    pressure = dict(type='follower_pressure', tag=2, value=-1.5)
    fixed = dict(type='displacement', tag=1, value=[0, 0, 0])
    solid = dict(mode='static', cell_fields=True, matrix_free=True, boundaries=[fixed, pressure],
                 load_control=dict(initial_increment=.25, minimum_increment=.1, maximum_increment=1,
                                   growth=1, reduction=.5, max_retries=0, max_increments=4))
    runner.qualify('solid-options', dict(case, solid=solid))
    runner.qualify('solid-preload-defaults', dict(case, solid=dict(mode='unload', load_control={})))
    reference = [dict(fixed, ramp_time=0), dict(pressure, type='pressure', ramp_time=0, components=[0]),
                 dict(type='traction', tag=3, value=[1, 0, 0], ramp_time=0)]
    runner.qualify('solid-reference-loads', dict(case, solid=dict(solid, boundaries=reference)))
    periodic = dict(pressure, type='pressure', pressure_time=dict(period=1, amplitude=1))
    runner.qualify('fluid-periodic-pressure', dict(case, fluid=dict(mode='transient',
                   boundaries=[dict(fixed, type='velocity'), periodic])))
    fluid = dict(mode='steady', boundaries=[dict(fixed, type='velocity'), pressure])
    runner.qualify('fluid-no-follower', dict(case, fluid=fluid), False)
    for key, value in (('cell_fields', 1), ('matrix_free', 'false')):
        runner.qualify('solid-' + key, dict(case, solid=dict(solid, **{key: value})), False)
    for key, value in (('components', [0]), ('ramp_time', 1), ('value', [0, 1, 0]), ('tag', 0)):
        boundary = dict(pressure, **{key: value})
        runner.qualify('follower-' + key, dict(case, solid=dict(solid, boundaries=[fixed, boundary])), False)
    for key, value in (('initial_increment', 0), ('minimum_increment', -1), ('maximum_increment', 1.1),
                       ('growth', .99), ('reduction', 1), ('max_retries', -1), ('max_increments', 0), ('extra', 1)):
        runner.qualify('load-control-' + key, dict(case, solid=dict(solid, load_control={key: value})), False)
    arc = dict(mode='static', arc_length={})
    runner.qualify('arc-length-defaults', dict(case, solid=arc))
    controls = dict(radius=.25, minimum_radius=.25, maximum_radius=.25, load_scale=2.,
                    growth=1., reduction=.75, steps=3, max_retries=0)
    runner.qualify('arc-length-matrix-free', dict(case, solid=dict(arc, matrix_free=True, arc_length=controls)))
    for key, value in (('mode', 'unload'), ('load_control', {}), ('steps', 1), ('arc_length', True)):
        runner.qualify('arc-conflict-' + key, dict(case, solid=dict(arc, **{key: value})), False)
    for key, value in (('radius', 0), ('minimum_radius', -1), ('maximum_radius', 0), ('load_scale', 0),
                       ('growth', .99), ('reduction', 1), ('steps', 0), ('max_retries', -1), ('extra', 1)):
        runner.qualify('arc-length-' + key, dict(case, solid=dict(arc, arc_length={key: value})), False)


def run_rejections(runner, cases, parts):
    def reject(name, base, change, error, valid_schema=False, mpi=False):
        case, model, _ = cases[base]
        data = load_json(case.read_text())
        change(data)
        path = runner.case(name, data, case.parent, valid_schema)
        part = parts.get(base) if mpi else None
        runner.reject(name, path, error, 2 if part else 1, part)
    reject('reject-version', 'poisson', lambda d: d.update(schema_version=2), 'schema_version')
    reject('reject-unknown-root', 'poisson', lambda d: d.update(unimplemented=True), 'Unknown key')
    reject('reject-multiple-physics', 'poisson', lambda d: d.update(motion={'mode': 'rigid'}), 'exactly one physics')
    reject('reject-stokes-basis', 'stokes_hierarchical', lambda d: d['stokes2d'].update(velocity_basis='modal'), 'velocity_basis')
    reject('reject-stokes-time', 'stokes_hierarchical', lambda d: d.update(time={'scheme': 'be'}), 'static data without time')
    reject('reject-stokes-mms-source', 'stokes_hierarchical', lambda d: d['stokes2d'].update(manufactured='patch'), 'supplies its own')
    reject('reject-stokes-vector-width', 'stokes_hierarchical', lambda d: d['stokes2d'].update(source=[1, 2, 3]), 'two physical components')
    reject('reject-scalar3d-basis', 'scalar3d_mixed', lambda d: d['scalar3d'].update(basis='nodal'), 'Unknown key')
    reject('reject-degree1-pa', 'scalar3d_mixed', lambda d: d['scalar3d'].update(assembly='partial_assembly'), 'degree|partial_assembly')
    reject('reject-degree1-cubic', 'scalar3d_mixed', lambda d: d['scalar3d'].update(manufactured='cubic'), 'degree|manufactured')
    reject('reject-high-order-mixed', 'scalar3d_mixed', lambda d: d['scalar3d'].update(degree=2), 'Hex|hex', True, True)
    reject('reject-scalar3d-mms-value', 'scalar3d_mixed', lambda d: d['scalar3d']['boundaries'][0].update(value=0), 'supplies boundary values')
    reject('reject-unknown-region', 'scalar3d_mixed', lambda d: d['scalar3d']['boundaries'][0].update(region='absent_boundary'), 'physical name|region|boundary', True, True)
    reject('reject-new-model-pc-recipe', 'scalar3d_mixed', lambda d: d.update(solver={'pc_recipe': 'physics'}), 'requires independent fluid or FSI')
    reject('reject-table-order', 'scalar2d_tables', lambda d: d['scalar2d']['reaction'].update(time_series=[[0, 1], [.03, 2], [.02, 1]]), 'strictly increasing', True)
    reject('reject-nonmatching-bdf2', 'fsi_nonmatching', lambda d: d.update(time={'scheme': 'bdf2'}), 'requires backward Euler')
    reject('reject-nonmatching-rcr', 'fsi_nonmatching', lambda d: d['fsi']['domains'].update(rcr_outlet=dict(tag=1, proximal_resistance=1, distal_resistance=1, compliance=1)), 'does not yet support RCR')
    case = cases['stokes_hierarchical'][0]
    data = load_json(case.read_text())
    data['mesh'] = str(cases['scalar2d_q1'][0].parent / 'mesh.msh')
    path = runner.case('reject-stokes-quad', data, case.parent, True)
    runner.reject('reject-stokes-quad', path, 'Tri3|triangles|triangular')
    for mode, key in (('stokes', 'events'), ('steady', 'step_sizes')):
        reject('reject-fluid-' + key, 'fluid_channel',
               lambda d: d.update(fluid=dict(mode=mode), time_control={key: [.01]}), 'require transient fluid')
    for method in ('piso', 'chorin', 'ipcs', 'ripcs'):
        reject('reject-steady-' + method, 'fluid_channel',
               lambda d: d['fluid'].update(coupling=method), 'require transient fluid')
    for name, options, error in (
            ('unknown', dict(coupling='other'), 'Unknown fluid.coupling'),
            ('unused-count', dict(piso_correctors=2), 'requires fluid.coupling=piso'),
            ('unused-relaxation', dict(coupling='ipcs', pressure_relaxation=.3), 'requires fluid.coupling=simple'),
            ('few', dict(coupling='piso', piso_correctors=1), 'fluid.piso_correctors'),
            ('many', dict(coupling='piso', piso_correctors=11), 'fluid.piso_correctors'),
            ('fractional', dict(coupling='piso', piso_correctors=2.5), 'fluid.piso_correctors'),
            ('zero', dict(coupling='simple', pressure_relaxation=0), 'fluid.pressure_relaxation'),
            ('excess', dict(coupling='simple', pressure_relaxation=1.1), 'fluid.pressure_relaxation'),
            ('nan', dict(coupling='simple', pressure_relaxation='.nan'), 'fluid.pressure_relaxation')):
        reject('reject-coupling-' + name, 'fluid_tagged', lambda d: d['fluid'].update(options), error)
    reject('reject-projection-alpha', 'fluid_channel',
           lambda d: d.update(fluid=dict(mode='transient', coupling='ipcs'), time=dict(scheme='generalized_alpha')),
           'generalized_alpha')
    for recipe in ('', 'physics'):
        reject('reject-coupling-recipe-' + (recipe or 'empty'), 'fluid_channel',
               lambda d: d.update(fluid=dict(mode='steady', coupling='simple'), solver=dict(pc_recipe=recipe)),
               'solver.pc_recipe')
    reject('reject-fsi-coupling', 'fsi_nonmatching', lambda d: d['fsi'].update(coupling='piso'), 'Unknown key')
    reject('reject-2d-coupling', 'stokes_hierarchical', lambda d: d['stokes2d'].update(coupling='simple'), 'Unknown key')
    reject('reject-fluid-open-gauge', 'fluid_tagged',
           lambda d: d['fluid']['boundaries'][0].update(type='pressure', value=0),
           'Pressure gauge conflicts with free normal boundary', True, True)
    reject('reject-fluid-missing-field', 'fluid_channel',
           lambda d: d.update(solver=dict(fields=dict(velocity=dict(residual_scale=1)))),
           'Missing solver field: pressure', True)
    for physics, value in (('solid', {'mode': 'static'}), ('motion', {'mode': 'rigid'})):
        data = dict(mesh='unused.msh', output='solution.vtu', **{physics: value})
        path = runner.case('legacy-' + physics, data, valid_schema=True)
        runner.reject('inspect-unsupported-' + physics, path, 'Native inspect currently supports')
    fixed = dict(type='displacement', tag=1, value=[0, 0, 0])
    pressure = dict(type='pressure', tag=2, value=1)
    for name, settings, reason in (
            ('solid-duplicate-load', dict(traction=0, boundaries=[fixed, pressure]), r'solid\.traction and solid\.boundaries'),
            ('solid-velocity', dict(boundaries=[fixed, dict(fixed, tag=2, type='velocity')]), 'Solid boundary type'),
            ('solid-no-support', dict(boundaries=[pressure]), 'At least one displacement boundary'),
            ('solid-ramp', dict(boundaries=[fixed, dict(pressure, ramp_time=1)]), 'constant-in-time'),
            ('solid-periodic', dict(boundaries=[fixed, dict(pressure, pressure_time=dict(period=1, amplitude=1))]),
             'pressure_time requires transient fluid')):
        data = dict(mesh='unused.msh', output='solution.vtu', solid=dict(mode='static', **settings))
        runner.reject(name, runner.case(name, data, valid_schema=False), reason)
    # The parser checks radius ordering after applying defaults, before it
    # reaches the unsupported solid inspection path.
    for name, settings, valid_schema in (
            ('arc-minimum', dict(arc_length=dict(minimum_radius=.06)), True),
            ('arc-maximum', dict(arc_length=dict(radius=.11)), True),
            ('arc-steps', dict(arc_length={}, steps=1), False)):
        data = dict(mesh='unused.msh', output='solution.vtu', solid=dict(mode='static', **settings))
        path = runner.case(name, data, valid_schema=valid_schema)
        runner.reject(name, path, r'solid\.arc_length')
    case = cases['poisson'][0]
    target = runner.work / 'forbidden-prepare'
    runner.reject('reject-inspect-prepare', case, 'does not create partitions', extra=['-prepare', target, '-parts', 2])
    require(not target.exists(), 'Rejected inspect/prepare wrote partitions')


def run_restart(runner, cases, parts):
    case = cases['scalar2d_tables'][0]
    part = parts.get('scalar2d_tables') or runner.prepare('restart-scalar', case)
    checkpoint = runner.work / 'checkpoint-fixture'
    output = runner.work / 'solve-fixture' / 'solution.vtu'
    command = runner.prefix(case, 2, part)
    runner.run('create-partial-checkpoint', command + ['-checkpoint', checkpoint, '-stop_after', 1, '-output', output])
    saved = snapshot(checkpoint)
    require(saved, 'No real checkpoint fixture was written')
    partial = runner.inspect('inspect-restored-stage', case, 'scalar2d', 2, part, restart=checkpoint, checkpoint=checkpoint)
    require(partial['stages_evaluated'] == 1 and abs(partial['evaluation_time']-.05) < 1e-15, 'Restored inspection ignored next event')
    require(snapshot(checkpoint) == saved, 'Restored inspection mutated accepted state')
    changed = load_json(case.read_text())
    changed['scalar2d']['initial']['time_series'][-1][1] = 4
    path = runner.case('changed-future-initial', changed, case.parent)
    runner.reject('reject-future-initial-identity', path, 'Checkpoint mesh/partition/physics mismatch', 2, part,
                  ['-restart', checkpoint, '-checkpoint', checkpoint])
    require(snapshot(checkpoint) == saved, 'Failed identity inspection mutated accepted state')
    runner.run('complete-checkpoint-fixture', command + ['-restart', checkpoint, '-checkpoint', checkpoint, '-output', output])
    runner.run('reject-solve-after-final-time', command + ['-restart', checkpoint, '-output', output], 'final time already reached')
    completed = runner.inspect('inspect-completed-restart', case, 'scalar2d', 2, part, restart=checkpoint, checkpoint=checkpoint)
    require(completed['stages_evaluated'] == 0 and abs(completed['evaluation_time']-.24) < 2e-15, 'Completed restart falsely advertises a newly evaluated stage')

    case = cases['fluid_tagged'][0]
    part = parts.get('fluid_tagged') or runner.prepare('restart-fluid', case)
    checkpoint = runner.work / 'fluid-checkpoint'
    command = runner.prefix(case, 2, part)
    runner.run('create-fluid-checkpoint', command + ['-checkpoint', checkpoint, '-output', output.with_name('fluid.vtu')])
    saved = snapshot(checkpoint)
    require(saved, 'Missing fluid checkpoint')
    completed = runner.inspect('inspect-completed-fluid', case, 'fluid', 2, part, restart=checkpoint, checkpoint=checkpoint)
    require(completed['stages_evaluated'] == 0 and completed['evaluation_time'] == .06,
            'Fluid inspection ignored the accepted checkpoint time')
    runner.run('reject-fluid-after-final-time', command + ['-restart', checkpoint, '-output', output], 'final time already reached')
    changed = load_json(case.read_text())
    changed['fluid']['viscosity'] = 2
    path = runner.case('changed-viscosity', changed, case.parent)
    runner.reject('reject-fluid-identity', path, 'Checkpoint mesh/partition/physics mismatch', 2, part, ['-restart', checkpoint])
    require(snapshot(checkpoint) == saved, 'Fluid inspection mutated accepted state')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', required=True, type=Path)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--source-root', type=Path, default=ROOT)
    parser.add_argument('--checks', choices=('all', 'basic', 'high_order', 'restart'), default='all')
    parser.add_argument('--qualify-jsonschema', action='store_true')
    args = parse_work_args(parser)
    runner = Runner(args)
    try:
        raw = runner.run('schema-export', [runner.exe, '-schema'], stdout_only=True)
        require(load_json(raw) == runner.schema, 'Embedded native schema differs from its source JSON')
        runner.records.append(dict(name='schema-export', passed=True))
        if runner.validator is not None:
            qualify_solid_options(runner)
        if args.checks in ('all', 'basic', 'restart'):
            cases = basic_cases(runner)
            parts = {}
            if args.checks in ('all', 'basic'):
                _, parts = run_basic(runner, cases)
                run_rejections(runner, cases, parts)
            if args.checks in ('all', 'restart'):
                run_restart(runner, cases, parts)
        if args.checks in ('all', 'high_order'):
            run_high_order(runner)
        runner.save('passed')
    except Exception:
        runner.save('failed')
        raise
    print(f'Schema/native inspection passed: {len(runner.records)} records, {len(runner.commands)} commands; JSON Schema qualification={bool(runner.validator)}')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)
