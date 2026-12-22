"""Check interactive progress, batch logs and failure reporting on native solves."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import select
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

CASES = Path(__file__).resolve().parents[1] / 'cases'


def run(command, *, failure=False, env=None):
    result = subprocess.run(command, capture_output=True, text=True, timeout=30, env=env)
    if (result.returncode != 0) != failure:
        raise RuntimeError(result.stdout + result.stderr)
    if failure:
        assert '[OK]' not in result.stdout and 'status=success' not in result.stdout
        return result.stdout + result.stderr
    return result.stdout


def terminal(command, *, slurm=False):
    # Keep the slave open while draining this small, two-step transcript.
    master, slave = os.openpty()
    try:
        env = os.environ.copy()
        for key in ('OMPI_COMM_WORLD_RANK', 'PMI_RANK', 'PMIX_RANK', 'SLURM_PROCID'):
            env.pop(key, None)
        if slurm:
            env['SLURM_PROCID'] = '0'
        subprocess.run(command, stdout=slave, check=True, timeout=30, env=env)
        chunks = []
        while select.select([master], [], [], 0)[0]:
            chunks.append(os.read(master, 4096))
        return b''.join(chunks).decode()
    finally:
        os.close(slave)
        os.close(master)


def data_rows(log):
    return [line.split() for line in log.splitlines() if re.match(r'^\s*\d+\s', line)]


def check_table(log, steps, *, stopped=False, ale=False):
    lines = log.strip().splitlines()
    assert lines[0].startswith('EONSim') and lines[-1].startswith('[OK]'), log
    if stopped:
        assert f'Stopped at step {steps[-1]}' in log, log
    else:
        assert 'Stopped at step' not in log and lines[-1].startswith('[OK] Completed'), log
    assert log.count('[OK]') == 1 and 'fluid_step=' not in log and 'status=success' not in log, log
    columns = ['Step', 'Time', 'dt', 'SNES', 'KSP', 'Residual']
    if ale:
        columns.append('MeshKSP')
    headers = [line.split()[:len(columns)] for line in lines if line.lstrip().startswith('Step ')]
    assert headers == [columns], log
    rows = data_rows(log)
    assert [int(row[0]) for row in rows] == steps, log
    increment = .1 if ale else .05
    for row in rows:
        step, time, dt, snes, ksp, residual = row[:6]
        assert math.isclose(float(time), increment * int(step)) and float(dt) == increment, row
        assert int(snes) >= 0 and int(ksp) >= 0 and math.isfinite(float(residual)), row
        if ale:
            assert int(row[6]) > 0, row


def check_rigid(args):
    case = args.work / 'rigid.json'
    config = dict(mesh=str(CASES / 'poisson/cube.msh'), output='rigid.vtu',
                  motion=dict(mode='rigid', dt=1, steps=2),
                  time_control=dict(step_sizes=[1, 1e-8, 1e-8, 1]))
    case.write_text(json.dumps(config))
    command = [args.executable, '-case', case, '-log_format', 'table']
    rows = data_rows(run(command))
    assert [int(row[0]) for row in rows] == [1, 2, 3, 4], rows
    for row, expected in zip(rows, [1., 1.00000001, 1.00000002, 2.]):
        assert math.isclose(float(row[1]), expected, rel_tol=0, abs_tol=1e-14), row

    # The velocity stays finite while the position update overflows.
    del config['time_control']
    config['motion'].update(dt=1e200, force=1e200, stiffness=0, damping=1, mass=1, steps=1)
    case.write_text(json.dumps(config))
    error = run(command, failure=True)
    assert 'status=failed' in error and 'rigid' in error.lower(), error


def check_fsi_physics(args):
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        work = Path(tmp).resolve()
        run([sys.executable, CASES / 'fsi/generate_wall.py', '--output', work, '--periodic-flow'])
        case = work / 'case.json'
        cfg = json.loads(case.read_text())
        cfg['fsi'].update(steps=5, output_interval=5)
        case.write_text(json.dumps(cfg))
        command = [args.executable, '-case', case]
        legacy = run(command + ['-log_format', 'kv'])
        assert 'fsi_physics ' not in legacy, legacy
        with (work / 'solution.csv').open() as stream:
            history = list(csv.DictReader(stream))
        assert len(history) == 5 and float(history[1]['evaluation_time']) < float(history[1]['time'])

        # Turning off history must not disable the inlet balance in the log.
        cfg['fsi']['output_interval'] = 0
        cfg['output'] = 'logged.vtu'
        case.write_text(json.dumps(cfg))
        path = work / 'steps.log'
        table = run(command + ['-log_format', 'table', '-log_interval', '4',
                               '-log_file', path, '-log_physics'])
        assert [int(row[0]) for row in data_rows(table)] == [1, 4, 5], table
        for label in ('Area dx', 'Min fluid J', 'Min solid J', 'Stage net inflow'):
            assert table.count(label) == 3, table
        assert 'fsi_step=' not in table and 'fsi_physics ' not in table, table
        assert not (work / 'logged.csv').exists()
        for suffix in ('.vtu', '_solid.vtu'):
            assert (work / ('logged' + suffix)).read_bytes() == (work / ('solution' + suffix)).read_bytes()
        log = path.read_text()
        steps = re.findall(r'^fsi_step=.*', log, re.M)
        assert len(steps) == 5 and steps == re.findall(r'^fsi_step=.*', legacy, re.M), log
        physical = re.findall(r'^fsi_physics (.*)', log, re.M)
        assert len(physical) == len(history), log
        for line, reference in zip(physical, history):
            row = dict(field.split('=', 1) for field in line.split())
            assert row['mass_source'] == 'flux', row
            for key in ('step', 'time', 'evaluation_time', 'area_displacement_x', 'area_displacement_y',
                        'area_displacement_z', 'endpoint_min_fluid_j', 'endpoint_min_solid_j',
                        'stage_inlet_flow', 'stage_outlet_flow', 'stage_wall_flux', 'stage_divergence',
                        'stage_mass_residual', 'volume_secant_rate', 'secant_mass_residual'):
                assert row[key] == reference[key], (key, row, reference)
            assert abs(float(row['stage_mass_residual']) + float(row['stage_divergence'])) < 1e-12, row


def check_output_failures(args, schema, short):
    table = short + ['-log_format', 'table']
    # PETSc opens this viewer during finalization, after the solve itself.
    missing = ['-log_view', ':' + str(args.work / 'missing/events.log')]
    hex_case = [args.executable, '-case', CASES / 'scalar3d/high_order_q3.yaml',
                '-output', args.work / 'hex.vtu']
    for command in (short, table, hex_case):
        failure = run(command + missing, failure=True)
        assert 'PetscFinalize failed' in failure and 'status=failed' in failure, failure
    success = run(hex_case)
    assert success.count('status=success') == 1, success
    assert any(line.startswith('scalar_hex ') and line.endswith(' status=success')
               for line in success.splitlines()), success
    if sys.platform.startswith('linux'):
        for command in (schema, short, table):
            with open('/dev/full', 'wb') as full:
                result = subprocess.run(command, stdout=full, stderr=subprocess.PIPE,
                                        text=True, timeout=30)
            assert result.returncode != 0 and 'status=failed' in result.stderr, result


def check_parallel_vtu(args, base, parts):
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        work = Path(tmp)
        command = [args.mpiexec, '-n', '2', *base, '-partition', parts, '-output', work/'flow.vtu']
        run(command + ['-stop_after', '1'])

        def snapshot():
            result = {}
            for suffix in ('', '_boundary'):
                index = work/f'flow{suffix}.pvtu'
                result[index] = index.read_bytes()
                pieces = [work/p.attrib['Source'] for p in ET.parse(index).findall('.//Piece')]
                assert pieces == [work/f'flow_rank{rank}{suffix}.vtu' for rank in (0, 1)]
                for piece in pieces:
                    result[piece] = piece.read_bytes()
            return result

        previous = snapshot()
        retry = command + ['-stop_after', '2', '-vtu_format', 'binary']
        for target, stage in (('flow_rank1_boundary.vtu', 'VTU piece write failed on rank 1'),
                              ('flow_boundary.pvtu', 'PVTU index write failed on rank 0')):
            blocked = work/target
            mode = blocked.stat().st_mode
            log = work/(target+'.log')
            try:
                blocked.chmod(0o444)
                message = run(retry + ['-log_file', log], failure=True)
                assert stage in message and target in message, message
                record = log.read_text()
                assert stage in record and record.rstrip().endswith('status=failed'), record
                assert snapshot() == previous
                assert not list(work.glob('.eonsim-vtu-*'))
            finally:
                blocked.chmod(mode)
        run(retry)
        for file, payload in snapshot().items():
            if file.suffix == '.vtu':
                assert b'<AppendedData encoding="raw">' in payload and payload != previous[file]
        assert not list(work.glob('.eonsim-vtu-*'))


def records(log, label):
    return [dict(re.findall(r'(\w+)=(\S+)', line)) for line in log.splitlines()
            if line.startswith(label + ' ')]


def check_profile(args, serial, mpi, legacy, fields):
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        path = Path(tmp).resolve() / 'steps.log'
        flags = ['-log_format', 'table', '-log_interval', '4', '-log_phases']
        result = subprocess.run(serial + flags + ['-log_file', path, '-log_heartbeat', '.001'],
                                capture_output=True, text=True, check=True, timeout=30)
        check_table(result.stdout, [1, 4, 8, 10])
        assert '[Progress]' in result.stderr and '[Progress]' not in result.stdout, result
        assert result.stdout.count('SNES final/initial') == 4 and 'Profile' in result.stdout
        assert (args.work / 'flow.vtu').read_bytes() == fields
        log = path.read_text()
        assert log.rstrip().endswith('status=success') and 'status=failed' not in log
        assert re.findall(r'^fluid_step=.*', log, re.M) == re.findall(r'^fluid_step=.*', legacy, re.M)
        steps = records(log, 'phase_step')
        assert [int(row['step']) for row in steps] == list(range(1, 11)), steps
        monitors = records(log, 'snes_progress')
        for row in steps:
            norms = [item for item in monitors if item['step'] == row['step']]
            assert [int(n['iteration']) for n in norms] == list(range(int(row['snes']) + 1)), norms
            assert norms[0]['norm'] == row['initial_norm'] and norms[-1]['norm'] == row['last_norm']
            assert all(math.isfinite(float(v)) and float(v) >= 0
                       for k, v in row.items() if k.endswith('_seconds')), row
            assert math.isclose(float(row['jacobian_seconds']) + float(row['residual_assembly_seconds']),
                                float(row['assembly_seconds']), abs_tol=1e-10), row
        total, = records(log, 'phase_total')
        for key in ('assembly_seconds', 'kernel_seconds', 'insert_seconds', 'linear_seconds',
                    'nonlinear_seconds', 'jacobian_seconds', 'residual_assembly_seconds'):
            assert float(total[key]) > 0 and math.isclose(
                sum(float(row[key]) for row in steps), float(total[key])), key
        assert float(total['wall_seconds']) >= float(total['nonlinear_seconds'])
        assert float(total['input_seconds']) > 0 and float(total['setup_seconds']) > 0
        assert math.isclose(float(total['step_work_seconds']), sum(float(r['wall_seconds']) for r in steps))
        assert float(total['pc_setup_seconds']) > 0 and float(total['output_seconds']) > 0
        # Fresh files only. A failed launch must not truncate a prior run.
        run(serial + ['-log_file', path], failure=True)
        assert path.read_text() == log
        failure = path.with_name('failed.log')
        run(serial + flags + ['-log_file', failure, '-snes_max_it', '0'], failure=True)
        failed = failure.read_text()
        assert 'step_rejected' in failed and failed.rstrip().endswith('status=failed'), failed
        assert 'status=success' not in failed and 'fluid_step=' not in failed
        detail = run(serial + ['-log_convergence', '-snes_monitor', '-stop_after', '2'])
        iterations = re.findall(r'^fluid_step=.*?snes_iterations=(\d+)', detail, re.M)
        assert 'SNES Function norm' in detail and len(records(detail, 'snes_progress')) == sum(
            int(it) + 1 for it in iterations), detail
        parallel = run(mpi + ['-log_phases', '-log_heartbeat', '0', '-stop_after', '2'])
        overall, = records(parallel, 'phase_total')
        ranks = records(parallel, 'phase_rank')
        assert [r['rank'] for r in ranks] == ['0', '1'] and overall['steps'] == '2', parallel
        for key in ('wall_seconds', 'assembly_seconds', 'linear_seconds', 'kernel_seconds'):
            assert float(overall[key]) == max(float(r[key]) for r in ranks), ranks
        viewer = path.with_name('events.log')
        for option in (['-log_heartbeat', 'bad'], ['-log_heartbeat', '-1'], ['-log_physics'],
                       ['-log_file', args.work / 'flow.vtu'], ['-log_file', args.work / 'flow_boundary.vtu'],
                       ['-log_file', viewer, '-log_view', ':' + str(viewer)]):
            assert option[0] in run(serial + option, failure=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', required=True, type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    flags = ['-log_format', 'table', '-log_interval', '4']
    schema = [args.executable, '-schema']
    assert run(schema + flags) == run(schema)
    for option in ('-inspect', '-dry_run'):
        inspect = [args.executable, '-case', CASES / 'poisson/case.yaml', option]
        assert run(inspect + flags) == run(inspect)
    base = [args.executable, '-case', CASES / 'fluid/transient.yaml']
    output = args.work / 'flow.vtu'
    serial = base + ['-output', output]
    legacy = run(serial)
    fields = output.read_bytes()
    assert legacy.rstrip().endswith('status=success'), legacy
    assert re.findall(r'^fluid_step=(\d+) time=', legacy, re.M) == [str(i) for i in range(1, 11)], legacy
    assert run(serial + ['-log_format', 'auto']) == legacy
    assert run(serial + ['-log_format', 'kv', '-log_interval', '4']) == legacy

    table_output = args.work / 'table.vtu'
    log = run(base + ['-output', table_output, '-log_format', 'table', '-log_interval', '4'])
    check_table(log, [1, 4, 8, 10])
    assert table_output.read_bytes() == fields, 'Log mode changed the serial solution'
    short = serial + ['-stop_after', '2']
    if 'OMP default' in log:
        env = os.environ.copy()
        env.pop('OMP_NUM_THREADS', None)
        assert 'OMP default 1  |' in run(short + flags, env=env)
        env['OMP_NUM_THREADS'] = '2'
        assert 'OMP default 2  |' in run(short + flags, env=env)
    if sys.platform.startswith('linux'):
        check_table(terminal(short), [1, 2], stopped=True)
        assert terminal(short + ['-log_format', 'kv']).rstrip().endswith('status=success')
        assert terminal(short, slurm=True).rstrip().endswith('status=success')
        check_table(terminal(short + ['-log_format', 'table'], slurm=True), [1, 2], stopped=True)
    check_output_failures(args, schema, short)
    check_rigid(args)

    checkpoint = args.work / 'checkpoint'
    run(serial + ['-stop_after', '4', '-checkpoint', checkpoint])
    resume = run(serial + ['-restart', checkpoint, '-log_format', 'table', '-log_interval', '4'])
    check_table(resume, [5, 8, 10])

    domains = CASES / 'fsi/domains'
    fsi = [args.executable, '-case', domains / 'case.yaml',
           '-output', args.work / 'fsi.vtu', '-stop_after', '1']
    assert 'field_residual ' in run(fsi)
    pretty = run(fsi + ['-log_format', 'table'])
    assert 'Mean dx' in pretty and 'Fluid Fx' in pretty and 'field_residual ' not in pretty, pretty
    assert 'fsi_solid.vtu' in pretty and 'fsi.vtu' in pretty, pretty
    verbose = run(fsi + ['-log_format', 'table', '-solver_report'])
    assert 'solver_report ' in verbose and 'field_residual ' in verbose, verbose
    failed = run(fsi + ['-log_format', 'table', '-snes_max_it', '0'], failure=True)
    for field in ('status=failed', 'DIVERGED_MAX_IT', 'step=1 ', 'accepted_time=0 ',
                  'attempted_dt=0.02 ', 'retries=0'):
        assert field in failed, failed
    alpha = json.loads((domains / 'case.yaml').read_text())
    alpha.update(mesh=str(domains / 'fluid.msh'), output='alpha.vtu',
                 time=dict(scheme='generalized_alpha', rho_infinity=.5))
    alpha['fsi']['domains']['solid_mesh'] = str(domains / 'solid.msh')
    alpha_case = args.work / 'alpha.json'
    alpha_case.write_text(json.dumps(alpha))
    staged = run([args.executable, '-case', alpha_case, '-stop_after', '2', '-log_format', 'table',
                  '-log_physics'])
    assert 'Stage Fx' in staged and len(data_rows(staged)) == 2, staged
    assert staged.count('Stage net inflow') == 2, staged
    check_fsi_physics(args)

    parts = args.work / 'parts'
    prepared = run(base + ['-prepare', parts, '-parts', '2', '-log_format', 'table'])
    assert prepared.rstrip().endswith('status=success'), prepared
    mpi = [args.mpiexec, '-n', '2', *serial, '-partition', parts]
    # Open MPI can give its children a terminal even when our pipe captures mpiexec.
    assert run([args.mpiexec, '-n', '1', *serial]).rstrip().endswith('status=success')
    assert run(mpi).rstrip().endswith('status=success')
    check_parallel_vtu(args, base, parts)
    check_profile(args, serial, mpi, legacy, fields)
    sampled = ['-log_format', 'table', '-log_interval', '3']
    check_table(run(mpi + sampled + ['-stop_after', '5']), [1, 3, 5], stopped=True)
    ale = [args.executable, '-case', CASES / 'motion/shear.yaml']
    ale_parts = args.work / 'ale-parts'
    run(ale + ['-prepare', ale_parts, '-parts', '2'])
    log = run([args.mpiexec, '-n', '2', *ale, '-partition', ale_parts,
               '-output', args.work / 'shear.vtu', *sampled])
    check_table(log, [1, 3, 5], ale=True)
    for key in ('-log_format', '-log_interval'):
        assert key in run(serial + [key], failure=True)
    for key, value in (('-log_format', 'unknown'), ('-log_interval', '0'), ('-log_interval', '2x'),
                       ('-log_interval', '2147483648'), ('-log_interval', '-2')):
        error = run(serial + [key, value], failure=True)
        assert key in error, error


if __name__ == '__main__':
    main()
