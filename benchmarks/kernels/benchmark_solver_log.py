"""Single-rank, paired Release checks for EONSim solver logging.

Run with --baseline OLD --candidate NEW --work EMPTY_DIR (ideally local disk).
The profiled runs share PETSc CSV event logging and the legacy EONSim reports.
The daily runs omit them. Separate candidate runs enable -log_phases with
and without these shared instruments.
Timings overlap and must not be added:
* callback_seconds covers physics callbacks (cells, boundaries and insertion).
  assembly_seconds includes the enclosing assembly work. Both stop before the
  final physical acceptance pass. The kernel/insert timers include it.
* FSI kernel_seconds sums separate fluid and solid PETSc events on the
  single-worker path. Jacobian events also evaluate the local residual.
  Element output copies are included. FSIInsert and post-solve force replay
  are separate, as is the one-time construction of the assembly plan.
* linear_seconds spans EONSim KSP callbacks. PETSc KSPSolve and PCSetUp are
  inclusive events. solve_seconds is the nonlinear solve window summed over
  accepted steps, not the end-to-end duration.
* table_seconds is the application's rounded overall time through output.
  process_seconds includes startup, I/O and finalization.
"""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import time


CASES = {
    'fluid': ('fluid/transient.yaml', 10, .05),
    'elastic': ('fsi/elastic.yaml', 10, .02),
    'domains': ('fsi/domains/case.yaml', 5, .02),
}
THREADS = dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
SOLVER_TIMES = ('setup_seconds', 'solve_seconds', 'callback_seconds', 'assembly_seconds',
                'assembly_finalize_seconds', 'linear_seconds', 'finalize_seconds')
ELEMENT_TIMES = ('kernel_seconds', 'insert_seconds')
EVENTS = {'PCSetUp': 'petsc_pc_setup_seconds', 'KSPSolve': 'petsc_ksp_solve_seconds'}
FSI_KERNELS = {'FSIFluidRes': 'fsi_fluid_residual_seconds',
               'FSIFluidAleJac': 'fsi_fluid_ale_jacobian_seconds',
               'FSISolidRes': 'fsi_solid_residual_seconds',
               'FSISolidJac': 'fsi_solid_jacobian_seconds'}
TIMES = ('process_seconds', 'table_seconds', *SOLVER_TIMES, *ELEMENT_TIMES, *EVENTS.values(),
         *FSI_KERNELS.values(), 'fsi_force_replay_seconds')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(log, marker):
    return [dict(re.findall(r'(\w+)=([^\s]+)', line))
            for line in log.splitlines() if line.startswith(marker)]


def seconds(value):
    x = float(value)
    require(math.isfinite(x) and x >= 0, f'Invalid duration {value}')
    return x


def events(path, fluid):
    expected = dict(EVENTS)
    if not fluid:
        expected.update(FSI_KERNELS, FSIInsert='insert_seconds', FSIForceReplay='fsi_force_replay_seconds')
    times = {}
    with path.open(newline='') as src:
        for row in csv.DictReader(src):
            event = row['Event Name']
            if event in expected and row['Stage Name'] == 'Main Stage':
                key = expected[event]
                require(key not in times and int(row['Rank']) == 0 and float(row['Count']) > 0,
                        f'Invalid single-rank event {row}')
                times[key] = seconds(row['Time'])
    missing = [event for event, key in expected.items() if key not in times]
    require(not missing, f'Missing PETSc events in {path}: {missing}')
    if not fluid:
        # In assembly.cpp the four measured regions run sequentially before
        # insertion. Force replay uses workspace.unmeasured for local kernels.
        times['kernel_seconds'] = sum(times[key] for key in FSI_KERNELS.values())
    return times


def profile(log, name, folder):
    _, count, dt = CASES[name]
    fluid = name == 'fluid'
    marker = 'fluid_step' if fluid else 'fsi_step'
    steps = records(log, marker + '=')
    reports = records(log, 'solver_report ')
    require(log.count('status=success') == 1 and 'step_retry=' not in log and
            len(steps) == len(reports) == count, 'Missing step or solver report, or unexpected retry')
    trajectory = []
    for i, (step, report) in enumerate(zip(steps, reports), 1):
        require(int(step[marker]) == i and math.isclose(float(step['time']), i * dt, abs_tol=1e-13),
                f'Unexpected time grid at step {i}')
        require(int(report['ranks']) == 1 and report['linear_started'] == report['linear_completed'],
                f'Incomplete KSP solves at step {i}')
        state = {key: float(step[key]) for key in ('time', 'residual', 'evaluation_time')}
        if not fluid:
            for key in ('position', 'velocity', 'fluid_force', 'body_balance', 'power_balance',
                        'endpoint_min_fluid_j', 'endpoint_min_solid_j'):
                state[key] = float(step[key])
        if fluid and i == count:
            flow, = records(log, 'inlet_flow=')
            for key in ('inlet_flow', 'outlet_flow', 'pressure_drop', 'velocity_l2_error', 'divergence_l2'):
                state[key] = float(flow[key])
        require(all(map(math.isfinite, state.values())), f'Nonfinite physical value at step {i}')
        trajectory.append(dict(step=i, snes=int(step['snes_iterations']), ksp=int(report['linear_iterations']),
                               jacobians=int(report['jacobian_assemblies']), pc=report['pc'],
                               solver=report['ksp'], **state))
    times = {key: sum(seconds(row[key]) for row in reports) for key in SOLVER_TIMES}
    if fluid:
        rows = records(log, 'fluid_element_report ')
        require([int(r['step']) for r in rows] == list(range(1, count + 1)), 'Missing element report')
        times.update({key: sum(seconds(r[key]) for r in rows) for key in ELEMENT_TIMES})
    else:
        # The legacy FSI assembly plan measures startup, not per-cell kernels.
        require(len(records(log, 'fsi_assembly_plan ')) == 1, 'Missing FSI assembly plan')
        execution, = records(log, 'fsi_execution_plan ')
        require(int(execution['threads_requested']) == 1, 'FSI kernel timing requires one worker')
    times.update(events(folder / 'petsc.csv', fluid))
    return times, trajectory


def table(log, trajectory, phases):
    done = re.findall(r'^\[OK\] Completed in (\S+) s$', log, re.M)
    require(len(done) == 1 and '[Retry]' not in log, 'Missing completion or unexpected retry')
    if phases:
        require('Profile' in log and 'PC setup' in log, 'Missing phase summary')
    rows = [line.split() for line in log.splitlines() if re.match(r'^\s*\d+\s', line)]
    expected = [step for step in trajectory if step['step'] in (1, len(trajectory)) or step['step'] % 4 == 0]
    require(len(rows) == len(expected), 'Unexpected table sampling')
    for row, step in zip(rows, expected):
        require(int(row[0]) == step['step'] and math.isclose(float(row[1]), step['time']) and
                int(row[3]) == step['snes'] and int(row[4]) == step['ksp'],
                f'Time or iterations changed on sampled step {row}')
    return {'table_seconds': seconds(done[0])}


def run(exe, case, name, mode, folder, reference):
    folder.mkdir(parents=True)
    command = [str(exe), '-case', str(case), '-output', 'solution.vtu']
    if mode in ('profiled', 'combined'):
        command += ['-log_format', 'kv', '-solver_report', '-log_view', ':petsc.csv:ascii_csv',
                    '-fluid_element_report' if name == 'fluid' else '-fsi_assembly_report']
        if mode == 'combined':
            command.append('-log_phases')
    else:
        command += ['-log_format', 'table', '-log_interval', '4']
        if mode == 'phases':
            command.append('-log_phases')
    env = {**os.environ, **THREADS}
    log_path = folder / 'solve.log'
    # Drain the pipe during execution. Avoid wait(timeout)'s POSIX polling
    # granularity when both descriptors are redirected to ordinary files.
    start = time.perf_counter()
    result = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=90)
    elapsed = time.perf_counter() - start
    log_path.write_bytes(result.stdout)
    require(result.returncode == 0, f'Solver exit {result.returncode}, see {log_path}')
    log = log_path.read_text()
    files = {p.name: digest(p) for p in folder.glob('*.vtu') if p.stat().st_size}
    require('solution.vtu' in files and (name == 'fluid' or 'solution_solid.vtu' in files),
            f'Missing output in {folder}')
    require(reference.setdefault('vtu_sha256', files) == files, f'VTU content differs in {folder}')
    if mode in ('profiled', 'combined'):
        times, trajectory = profile(log, name, folder)
        require(reference.setdefault('trajectory', trajectory) == trajectory,
                f'Accepted state or solver work changed in {folder}')
        if mode == 'combined':
            total, = records(log, 'phase_total ')
            for metric, source in [('assembly_seconds', 'assembly_seconds'), ('kernel_seconds', 'kernel_seconds'),
                                   ('insert_seconds', 'insert_seconds'), ('linear_seconds', 'linear_seconds'),
                                   ('pc_setup_seconds', 'petsc_pc_setup_seconds'),
                                   ('ksp_solve_seconds', 'petsc_ksp_solve_seconds')]:
                require(math.isclose(seconds(total[metric]), times[source], rel_tol=2e-5, abs_tol=1e-8),
                        f'Phase {metric} differs from legacy measurement in {folder}')
    else:
        times = table(log, reference['trajectory'], mode == 'phases')
    return dict(process_seconds=elapsed, **times), command


def summarize(samples, path):
    comparisons = [('profiled', 'baseline', 'profiled'), ('profiled', 'baseline', 'combined'),
                   ('daily', 'baseline', 'daily'),
                   ('daily', 'baseline', 'phases'), ('daily', 'candidate', 'phases')]
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['case', 'reference', 'comparison', 'metric', 'reference_median_s',
                         'comparison_median_s', 'change_percent', 'reference_range_s', 'comparison_range_s'])
        for name in CASES:
            for mode, version, comparison in comparisons:
                pair = [[r for r in samples if r['case'] == name and r['mode'] == m and r['version'] == v]
                        for m, v in [(mode, version), (comparison, 'candidate')]]
                for key in TIMES:
                    if key not in pair[0][0]:
                        continue
                    values = [[r[key] for r in group] for group in pair]
                    x, y = map(statistics.median, values)
                    writer.writerow([name, version + '/' + mode, 'candidate/' + comparison, key, x, y,
                                     100 * (y / x - 1) if x else '',
                                     *[f'{min(t)}..{max(t)}' for t in values]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--candidate', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--repeats', type=int, default=7)
    args = parser.parse_args()
    work = args.work.resolve()
    if args.repeats < 1 or (work.exists() and (not work.is_dir() or any(work.iterdir()))):
        parser.error('Use a positive repeat count and an empty work directory')
    work.mkdir(parents=True, exist_ok=True)
    apps = {'baseline': args.baseline.resolve(strict=True), 'candidate': args.candidate.resolve(strict=True)}
    evidence = dict(threads=THREADS, ranks=1, repeats=args.repeats, warmups=1, cases={},
                    binaries={k: dict(path=str(p), sha256=digest(p)) for k, p in apps.items()})
    samples = []
    with (work / 'samples.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, ['case', 'mode', 'version', 'run', *TIMES])
        writer.writeheader()
        for name, (rel, _, _) in CASES.items():
            case = Path(__file__).resolve().parents[2] / 'cases' / rel
            reference = evidence['cases'][name] = dict(input=rel, sha256=digest(case), commands={})
            for group in [[('profiled', 'baseline'), ('profiled', 'candidate'), ('combined', 'candidate')],
                          [('daily', 'baseline'), ('daily', 'candidate'), ('phases', 'candidate')]]:
                for i in range(args.repeats + 1):
                    # Rotate all three positions, keeping the baseline first during warmup.
                    offset = i % len(group)
                    for mode, version in group[offset:] + group[:offset]:
                        folder = work / name / f'{i:02d}-{mode}-{version}'
                        times, command = run(apps[version], case, name, mode, folder, reference)
                        reference['commands'][mode + '/' + version] = command
                        if i:
                            sample = dict(case=name, mode=mode, version=version, run=i, **times)
                            samples.append(sample)
                            writer.writerow(sample)
                            stream.flush()
            print(f'{name}: accepted states, iteration counts and VTU files match', flush=True)
    summarize(samples, work / 'summary.csv')
    (work / 'evidence.json').write_text(json.dumps(evidence, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
