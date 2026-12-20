"""Check interactive progress, batch logs and failure reporting on native solves."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import select
import subprocess
import sys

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
    staged = run([args.executable, '-case', alpha_case, '-stop_after', '2', '-log_format', 'table'])
    assert 'Stage Fx' in staged and len(data_rows(staged)) == 2, staged

    parts = args.work / 'parts'
    prepared = run(base + ['-prepare', parts, '-parts', '2', '-log_format', 'table'])
    assert prepared.rstrip().endswith('status=success'), prepared
    mpi = [args.mpiexec, '-n', '2', *serial, '-partition', parts]
    # Open MPI can give its children a terminal even when our pipe captures mpiexec.
    assert run([args.mpiexec, '-n', '1', *serial]).rstrip().endswith('status=success')
    assert run(mpi).rstrip().endswith('status=success')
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
