"""Prepare the Linux long-flow study, or run one arm with a fixed CPU budget.

Prepare once in a fresh directory using the baseline executable. Omit --case
to prepare fluid26, fluid55, fsi21 and fsi43. The offline run creates parts1
for every case and parts2 and parts4 for FSI, outside all solve timers.

  python3 benchmarks/kernels/run_long_flow.py --prepare --work WORK --archive LOG --exe BASELINE
  python3 benchmarks/kernels/run_long_flow.py --work WORK --archive LOG --exe BASELINE --case fluid26 --tag old
  python3 benchmarks/kernels/run_long_flow.py --work WORK --archive LOG --exe NEW --case fluid26 --tag opt -fluid_aij_slots

Both arms use the same case.yaml (32 steps, dt=0.02, fluid ramp_time=0.1).
--short selects the original two-step pilot (fluid dt=0.05, FSI dt=0.02).
--study --candidate NEW runs all 16 arms serially after preparation.
Use benchmark_long_flow.py for pairwise checks.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def prepare(args):
    from benchmark_million_flow import CASES, prepare as prepare_mesh, require

    setup = argparse.Namespace(work=args.work.resolve(), archive=args.archive.resolve(),
                               baseline=args.exe.resolve())
    setup.work.mkdir(parents=True, exist_ok=True)
    setup.archive.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for key in ([args.case] if args.case else CASES):
        # Use the original generator, topology and one-rank partition verbatim.
        # prepare_mesh creates a fresh case directory and refuses existing logs.
        prepare_mesh(setup, key)
        root = setup.work/key
        (root/'parts').rename(root/'parts1')
        case = root/'case.yaml'
        pilot = case.read_text()
        case.rename(root/'short.yaml')
        if key.startswith('fluid'):
            require(all(pilot.count(line) == 1 for line in
                        ('  steps: 2\n', '  dt: 0.05\n', '  ramp_time: 0.1\n')),
                    f'Unexpected transient fluid template for {key}')
            case.write_text(pilot.replace('steps: 2\n', 'steps: 32\n').replace('dt: 0.05\n', 'dt: 0.02\n'))
        else:
            cfg = json.loads(pilot)
            require(cfg['fsi']['steps'] == 2 and cfg['fsi']['dt'] == .02,
                    f'Unexpected elastic FSI template for {key}')
            cfg['fsi']['steps'] = 32
            case.write_text(json.dumps(cfg, indent=2)+'\n')
            for ranks in (4, 2):
                with (setup.archive/f'{key}-prep{ranks}.log').open('x') as log:
                    subprocess.run([setup.baseline, '-case', case, '-prepare', root/f'parts{ranks}',
                                    '-parts', str(ranks)], check=True, env=env,
                                   stdout=log, stderr=subprocess.STDOUT)
        print(f'Prepared {case}', flush=True)


def rank_process(out, cores, command):
    rank = int(os.environ.get('OMPI_COMM_WORLD_RANK', '0'))
    n = int(os.environ.get('OMPI_COMM_WORLD_SIZE', '1'))
    os.sched_setaffinity(0, set(map(int, cores.split(',')[rank::n])))
    child = subprocess.Popen(command)
    (out/f'rank-{rank}.pid').write_text(str(child.pid))
    _, status, usage = os.wait4(child.pid, 0)
    child.returncode = os.waitstatus_to_exitcode(status)
    (out/f'rank-{rank}.rss').write_text(str(usage.ru_maxrss))
    sys.exit(child.returncode)


def measure(a, extra):
    key, tag, n = a.case, a.tag, a.ranks
    root = a.work.resolve()/key
    stem = f'{key}-{tag}-p{n}'
    out = root/f'{tag}-p{n}'
    cfg = root/('case.yaml' if not a.short else 'short.yaml')
    partition = root/f'parts{n}'
    if not re.fullmatch(r'[\w-]+', tag) or not partition.is_dir():
        raise ValueError('Invalid tag or missing prepared partition')
    steps = int(re.search(r'"?steps"?\s*:\s*([0-9]+)', cfg.read_text())[1])
    c = list(map(int, a.cores.split(',')))
    if len(set(c)) != len(c) or len(c) % n or not set(c) <= os.sched_getaffinity(0):
        raise ValueError('Use a distinct list of CPUs evenly divisible by MPI ranks')
    nt = len(c)//n
    flags = ['-fsi_coo', '-fsi_threads', str(nt), '-fsi_assembly_report'] if key.startswith('fsi') else [
        '-fluid_threads', str(nt), '-fluid_matrix_cache_mb', '768', '-fluid_element_report']
    cmd = [str(a.exe.resolve()), '-case', str(cfg), '-partition', str(partition), '-output', str(out/'solution.vtu'),
           '-log_format', 'kv', '-log_phases', '-solver_report', '-linear_report', '-nonlinear_true_residual',
           '-ksp_type', 'fgmres', '-ksp_rtol', '1e-9', '-ksp_atol', '1e-13',
           '-ksp_max_it', '1600' if n > 1 and key == 'fsi43' else '650',
           '-ksp_gmres_restart', '80', '-nonlinear_adaptive_pc', '-schur_pc', '-schur_local_ilu',
           '-nonlinear_krylov_predict', '-log_heartbeat', '30', '-log_view', ':petsc.csv:ascii_csv', *flags, *extra]
    worker = [sys.executable, str(Path(__file__).resolve()), '--rank', str(out), a.cores, *cmd]
    launcher = ['mpiexec', '--bind-to', 'none', '-n', str(n)] if n > 1 else []
    env = dict(os.environ, OMP_NUM_THREADS=str(nt), OMP_PROC_BIND='close', OMP_PLACES='cores',
               MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    out.mkdir()
    a.archive.mkdir(parents=True, exist_ok=True)
    log = a.archive/(stem+'.log')
    peak = samples = 0
    pids = [None]*n
    profile = []
    start = time.monotonic()
    with log.open('x') as f:
        with subprocess.Popen(launcher+worker, env=env, stdout=f, stderr=subprocess.STDOUT, cwd=out) as proc:
            while proc.poll() is None:
                total = 0
                for i in range(n):
                    try:
                        if pids[i] is None:
                            pids[i] = int((out/f'rank-{i}.pid').read_text())
                        total += int(Path(f'/proc/{pids[i]}/statm').read_text().split()[1])
                    except (FileNotFoundError, ProcessLookupError, ValueError, IndexError):
                        pass
                total = total*os.sysconf('SC_PAGE_SIZE')//1024
                peak = max(peak, total)
                samples += 1
                if samples % 5 == 1:
                    profile.append([round(time.monotonic()-start, 3), total, log.stat().st_size])
                time.sleep(.05)
    duration = time.monotonic()-start
    sizes = [int(p.read_text()) if p.exists() else 0 for p in (out/f'rank-{i}.rss' for i in range(n))]
    meta = dict(case=key, mode=tag, steps=steps, ranks=n, threads=nt, cores=a.cores, cmd=cmd,
                process=duration, exit=proc.returncode, max_rank_kib=max(sizes), rank_peaks_kib=sizes,
                peak_kib=peak if n>1 else sizes[0], sampled_peak_kib=peak, samples=samples)
    (a.archive/(stem+'.json')).write_text(json.dumps(meta, indent=2))
    (a.archive/(stem+'.memory.csv')).write_text('elapsed,rss_kib,log_bytes\n'+''.join(
        f'{t},{v},{length}\n' for t, v, length in profile))
    print(stem, proc.returncode, round(duration, 2), meta['peak_kib'], flush=True)
    if proc.returncode or min(sizes) <= 0:
        print(log.read_text()[-1200:])
        sys.exit(1)


def study(args):
    """Keep the CPU set, time grid, error gates and partition fixed within each pair."""
    for key, ranks in [('fsi21', 1), ('fluid26', 1), ('fluid55', 1), ('fsi21', 4),
                       ('fsi21', 2), ('fsi43', 1), ('fsi43', 4), ('fsi43', 2)]:
        flags = ['-fluid_aij_slots']
        if key.startswith('fsi'):
            flags = ['-schur_fsi_sweep', '-nonlinear_pc_max_reuse', '16', '-nonlinear_krylov_history', '4']
            if ranks == 1:
                # This case has a Laplacian mesh block. Keep the other fields on ILU.
                flags += ['-fieldsplit_mesh_pc_type', 'icc',
                          '-fieldsplit_mesh_pc_factor_mat_ordering_type', 'natural']
        for tag, exe, options in [('ref', args.exe, []), ('opt', args.candidate, flags)]:
            arm = argparse.Namespace(work=args.work, archive=args.archive, exe=exe, cores=args.cores,
                                     case=key, tag=tag, ranks=ranks, short=False)
            measure(arm, options)


if __name__ == '__main__':
    if sys.argv[1:2] == ['--rank']:
        rank_process(Path(sys.argv[2]), sys.argv[3], sys.argv[4:])
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ['work', 'archive', 'exe']:
        parser.add_argument('--'+k, type=Path, required=True)
    if '--prepare' in sys.argv[1:]:
        from benchmark_million_flow import CASES
        parser.add_argument('--prepare', action='store_true')
        parser.add_argument('--case', choices=CASES)
        prepare(parser.parse_args())
        sys.exit(0)
    parser.add_argument('--cores', default='2,4,6,8')
    if '--study' in sys.argv[1:]:
        parser.add_argument('--study', action='store_true')
        parser.add_argument('--candidate', type=Path, required=True)
        study(parser.parse_args())
        sys.exit(0)
    parser.add_argument('--case', required=True, choices=['fluid26', 'fluid55', 'fsi21', 'fsi43'])
    parser.add_argument('--tag', required=True)
    parser.add_argument('--ranks', type=int, choices=[1, 2, 4], default=1)
    parser.add_argument('--short', action='store_true')
    args, petsc = parser.parse_known_args()
    measure(args, petsc)
