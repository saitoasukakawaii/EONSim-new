"""Single-node Open MPI measurement on a prepartitioned case (Linux, Python 3.6+)."""
import argparse
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile
import time


@contextmanager
def mpi_session(cmd, log, env):
    """Keep the detached MPI launcher tied to this measurement."""
    def interrupted(signum, frame):
        raise SystemExit(128 + signum)

    previous = {s: signal.signal(s, interrupted) for s in (signal.SIGTERM, signal.SIGINT)}
    child = None
    try:
        child = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        yield child
    finally:
        for sig, handler in previous.items():
            signal.signal(sig, handler)
        if child is not None and child.poll() is None:
            # Let mpirun propagate cancellation to its ranks on sampler errors.
            child.terminate()
            try:
                child.wait(timeout=15)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()


def rank_memory(exe, sample_pss, proc=Path('/proc')):
    # pathlib.glob may stat a disappearing PID before yielding its status
    # on Python 3.6. Only enumerate names outside the per-process guard.
    rss = ranks = peak = pss = pss_ranks = 0
    for name in os.listdir(str(proc)):
        if not name.isdigit():
            continue
        directory = proc/name
        try:
            if os.readlink(str(directory/'exe')) != str(exe):
                continue
            resident = int((directory/'status').read_text().split('VmRSS:')[1].split()[0])
            peak = max(peak, resident)
            rss += resident
            ranks += 1
            if sample_pss:
                if (directory/'smaps_rollup').is_file():
                    pss += int((directory/'smaps_rollup').read_text().split('Pss:')[1].split()[0])
                else:
                    pss += sum(int(row.split()[1]) for row in (directory/'smaps').read_text().splitlines()
                               if row.startswith('Pss:'))
                pss_ranks += 1
        except (OSError, IndexError, ValueError):
            continue
    return rss, ranks, peak, pss, pss_ranks


def inner_options(field, spec):
    """Right-preconditioned, fixed-budget child solves; m includes the retained columns."""
    parts = spec.split(':')
    method = parts[0]
    stem = '-fieldsplit_' + field + '_'
    prefix = stem + 'ksp_'
    if method in ('frozen', 'fused', 'seed') and len(parts) == 3:
        k, samples = map(int, parts[1:])
        if not (1 <= k <= 8 and k <= samples <= 16):
            raise ValueError('frozen space requires 1 <= k <= 8 and k <= samples <= 16')
        flags = {stem+'frozen_ritz': str(k), stem+'frozen_samples': str(samples),
                 stem+'frozen_fused': 'false' if method == 'frozen' else 'true'}
        if method == 'seed':
            if k >= samples:
                raise ValueError('GCRO-DR seed requires k < samples')
            flags[stem+'frozen_gcrodr'] = 'true'
        return flags
    if len(parts) not in (2, 3):
        raise ValueError('use gmres:m, fgmres:m, hpddm:m, gcrodr:m:k, frozen:k:m, fused:k:m or seed:k:m')
    m = int(parts[1])
    if not 2 <= m <= 64:
        raise ValueError('inner iteration budget must be in 2..64')
    flags = {prefix+'max_it': str(m), prefix+'gmres_restart': str(m),
             prefix+'rtol': '1e-12', prefix+'converged_maxits': 'true'}
    if method in ('gmres', 'fgmres') and len(parts) == 2:
        flags.update({prefix+'type': method, prefix+'pc_side': 'right'})
    elif (method == 'gcrodr' and len(parts) == 3) or (method == 'hpddm' and len(parts) == 2):
        flags.update({prefix+'type': 'hpddm', prefix+'hpddm_variant': 'flexible',
                      prefix+'hpddm_type': 'gcrodr' if method == 'gcrodr' else 'gmres'})
        if method == 'gcrodr':
            k = int(parts[2])
            if not 1 <= k < m:
                raise ValueError('GCRO-DR requires 1 <= k < m')
            flags.update({prefix+'hpddm_recycle': str(k), prefix+'hpddm_recycle_target': 'SM'})
    else:
        raise ValueError('invalid inner solver specification ' + spec)
    return flags


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('size', choices=('34', '257'))
    parser.add_argument('exe', type=Path)
    parser.add_argument('case', type=Path)
    parser.add_argument('partition', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--matrix-study', action='store_true',
                        help='bind assembly and ICC teams together, collect process evidence')
    parser.add_argument('--batch-timeout', type=int, default=0)
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--history', type=int, choices=range(7), default=0)
    parser.add_argument('--retain', action='store_true', help='keep verified directions during numeric PC refresh')
    parser.add_argument('--growth', type=float, default=1.5)
    parser.add_argument('--ranks', type=int, choices=(16, 32, 64, 128))
    parser.add_argument('--sample-pss', action='store_true',
                        help='sample smaps_rollup every 20 polls (diagnostic runs only)')
    parser.add_argument('--placement', choices=('default','local','compact','spread'), default='default',
                        help='dual NUMA node profiles; local sets first-touch, compact/spread also change rank order')
    parser.add_argument('--overlap', type=int, choices=range(4))
    parser.add_argument('--reuse', type=int, default=12)
    parser.add_argument('--icc-threads', type=int, choices=(1, 2, 4),
                        help='reserve this many physical cores per rank for local ICC')
    parser.add_argument('--inspect-pc', action='store_true')
    parser.add_argument('--screen-only', action='store_true',
                        help='keep time series and logs but discard temporary visualization files')
    parser.add_argument('--block-trace', action='store_true',
                        help='record nested solver events in one stderr log per MPI rank')
    parser.add_argument('--recycle-block', choices=('solid', 'mesh'),
                        help='test Fischer projection on this child instead of a zero-start PREONLY apply')
    parser.add_argument('--inner-step', choices=('richardson', 'gmres'), default='richardson')
    parser.add_argument('--solid-inner', help='structure child, e.g. gcrodr:3:1 or fgmres:2')
    parser.add_argument('--ale-inner', help='mesh child, e.g. frozen:2:4, fused:2:4 or seed:1:3')
    parser.add_argument('--profile', type=Path)
    parser.add_argument('--tuning', type=Path, help='small two-column overlay on the selected profile')
    args = parser.parse_args()
    if args.matrix_study and (not args.batch_timeout or args.steps>200):
        parser.error('matrix study requires a bounded window and timeout')
    if args.batch_timeout and (args.batch_timeout < 1 or args.steps > 200):
        parser.error('Invalid bounded trial')
    if args.steps < 1 or args.reuse < 1:
        parser.error('positive steps and reuse required')
    exe = args.exe.resolve()
    out = args.out.resolve()
    case = args.case.resolve()
    np, binding = (32, 'ppr:2:l3cache') if args.size == '34' else (128, 'core')
    if args.ranks:
        np = args.ranks
        binding = 'core' if np == 128 else 'ppr:{}:l3cache'.format(np // 16)
    if args.retain and not args.history:
        parser.error('--retain requires --history 1..6')
    profile = args.profile or Path(__file__).with_name(args.size + '.opts')
    cfg = json.loads(case.read_text())
    fsi = cfg['fsi']
    fsi.update(steps=args.steps, output_interval=args.steps, pressure_face_history=True)
    for obj, name in [(cfg, 'mesh'), (fsi['domains'], 'solid_mesh'), (fsi, 'initial_field_file')]:
        obj[name] = str((case.parent / obj[name]).resolve())
    opts = dict(line.split() for line in profile.read_text().splitlines() if line.strip())
    if args.tuning:
        opts.update(line.split() for line in args.tuning.read_text().splitlines() if line.strip())
    opts.update({'-pc_plan_report': 'false', '-nonlinear_krylov_predict': 'true' if args.history else 'false',
                 '-nonlinear_initial_jacobian_reuse': 'true', '-nonlinear_pc_max_reuse': str(args.reuse),
                 '-nonlinear_pc_probe_interval': str(args.reuse), '-nonlinear_pc_iteration_growth': str(args.growth)})
    if args.history:
        opts['-nonlinear_krylov_history'] = str(args.history)
    else:
        for key in ('history', 'ordinals', 'batched', 'spmm', 'gram', 'retain_on_refresh'):
            opts.pop('-nonlinear_krylov_'+key, None)
    if args.retain:
        opts['-nonlinear_krylov_retain_on_refresh'] = 'true'
    if args.overlap is not None:
        opts['-fieldsplit_solid_pc_asm_overlap'] = str(args.overlap)
    if args.icc_threads:
        opts['-eon_icc_threads'] = str(args.icc_threads)
    icc_threads = int(opts.get('-eon_icc_threads', 1))
    assembly_threads = int(opts.pop('-fsi_threads', icc_threads)) if args.matrix_study else 1
    threads = max(icc_threads, assembly_threads)
    if any(t not in (1, 2, 4) for t in (assembly_threads, icc_threads)) or threads*np > 128:
        parser.error('Assembly and ICC need 1, 2 or 4 cores per rank and at most 128 cores')
    if threads > 1:
        if icc_threads > 1 and 'eon_icc' not in opts.values():
            parser.error('ICC threading requires an eon_icc factor')
        binding += ':PE={}'.format(threads)
    for field, spec in [('solid', args.solid_inner), ('mesh', args.ale_inner)]:
        if spec is None:
            continue
        if opts.get('-ksp_type') != 'fgmres' or opts.get('-nonlinear_true_residual') != 'true':
            parser.error('inner solvers require verified outer FGMRES')
        stem = '-fieldsplit_' + field + '_'
        if args.recycle_block == field or any(k.startswith((stem+'ksp_', stem+'frozen_')) for k in opts):
            parser.error('conflicting child settings for ' + field)
        if spec.startswith(('frozen:', 'fused:', 'seed:')) and opts.get('-pc_trace_compact') != 'true':
            parser.error('frozen correction requires compact nodal trace')
        try:
            opts.update(inner_options(field, spec))
        except ValueError as error:
            parser.error(str(error))
    if any(k.endswith('_frozen_ritz') for k in opts):
        opts['-pc_frozen_report'] = 'true'
    if args.recycle_block:
        if opts.get('-ksp_type') != 'fgmres' or opts.get('-nonlinear_true_residual') != 'true':
            parser.error('block projection requires outer FGMRES with true residual checks')
        prefix = '-fieldsplit_' + args.recycle_block + '_ksp_'
        if any(key.startswith(prefix) for key in opts):
            parser.error('profile already configures the selected child KSP')
        # This budget is for one approximate inverse application. The outer
        # residual and Newton stopping criteria still use the original problem.
        opts.update({prefix+'type': args.inner_step, prefix+'norm_type': 'none', prefix+'max_it': '1',
                     prefix+'guess_type': 'fischer', prefix+'guess_fischer_model': '1,4'})
        if args.inner_step == 'gmres':
            opts[prefix+'convergence_test'] = 'skip'
    extra = []
    if args.inspect_pc:
        extra += ['-solver_report', '-solver_rank_report']
        for field in ('solid', 'mesh'):
            prefix = '-fieldsplit_' + field + '_ksp_'
            if opts.get(prefix+'type') == 'hpddm':
                extra.append(prefix+'view')
    affinity = []
    local = []
    if args.placement != 'default':
        if threads != 1 or opts.pop('-fsi_threads', '1') != '1':
            parser.error('NUMA profiles require one physical core per rank')
        if not shutil.which('numactl'):
            parser.error('NUMA profiles require numactl on the compute node')
        local = ['numactl', '--localalloc']
        if args.placement in ('compact', 'spread'):
            binding = 'ppr:{}:numa'.format(np // 2)
            affinity = ['--rank-by', 'slot' if args.placement == 'compact' else 'numa']
    if not args.block_trace and opts.get('-pc_outer_trace', 'false').lower() in ('true', 'yes', '1'):
        parser.error('outer timing requires --block-trace')
    out.mkdir()
    (out/'case.json').write_text(json.dumps(cfg, indent=1))
    scratch = tempfile.TemporaryDirectory(dir=str(out)) if args.screen_only else None
    output_dir = Path(scratch.name) if scratch else out
    cmd = ['mpirun', '-np', str(np), '--map-by', binding, '--bind-to', 'core'] + affinity + local + [str(exe),
           '-case', str(out/'case.json'), '-partition', str(args.partition.resolve()),
           '-output', str(output_dir/'sol.vtu'), '-skip_petscrc', '-linear_report', '-log_format', 'kv',
           '-log_phases', '-fsi_threads', str(assembly_threads), '-fsi_assembly_report', '-options_left']
    cmd += [word for item in opts.items() for word in item] + extra
    if args.block_trace:
        pos = cmd.index(str(exe))
        cmd[pos:pos] = [
            'bash', '-c', 'dir=$1; shift; exec "$@" 2>"$dir/rank.$OMPI_COMM_WORLD_RANK.log"',
            'trace', str(out)]
        cmd += ['-pc_block_trace', 'true', '-log_view', ':' + str(out/'petsc.log')]
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    if threads > 1:
        env.update(OMP_DYNAMIC='FALSE', OMP_PLACES='cores', OMP_PROC_BIND='close')
    cpu = {}
    if args.matrix_study:
        # Leave BLAS serial. Assembly and ICC each enter a num_threads
        # region, never nested. Capture the launcher mask before libgomp
        # narrows the primary thread's own affinity.
        env.update(OMP_MAX_ACTIVE_LEVELS='1', OMP_THREAD_LIMIT=str(threads),
                   OMP_DYNAMIC='FALSE', BLIS_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
        pos = cmd.index(str(exe))
        cmd[pos:pos] = ['bash','-c',
            'dir=$1; shift; grep -E "^(Cpus|Mems)_allowed_list:" /proc/self/status >"$dir/mask.$OMPI_COMM_WORLD_RANK"; exec "$@"',
            'bind',str(out)]
    meta = dict(command=cmd, placement=args.placement, exe_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                job=env.get('SLURM_JOB_ID'), host=os.uname().nodename, size=args.size, steps=args.steps,
                screen_only=args.screen_only)
    (out/'run.json.tmp').write_text(json.dumps(meta, indent=1))
    (out/'run.json.tmp').replace(out/'run.json')
    peak = peak_rank = peak_pss = samples = max_ranks = 0
    guard = False
    start = time.monotonic()
    with (out/'run.log').open('wb') as log, mpi_session(cmd, log, env) as p:
        while p.poll() is None:
            rss, ranks, rank, pss, pss_ranks = rank_memory(exe, args.sample_pss and samples % 20 == 0)
            if args.matrix_study:
                for pid in os.listdir('/proc'):
                    if not pid.isdigit():
                        continue
                    try:
                        base=Path('/proc')/pid
                        if os.readlink(str(base/'exe'))!=str(exe):
                            continue
                        fields=(base/'stat').read_text().rsplit(')',1)[1].split()
                        cpu[pid]=(int(fields[11])+int(fields[12]))/float(os.sysconf('SC_CLK_TCK'))
                    except (OSError, ValueError, IndexError):
                        continue
            peak_rank = max(peak_rank, rank)
            max_ranks = max(max_ranks, ranks)
            peak = max(peak, rss)
            if pss_ranks == np:
                peak_pss = max(peak_pss, pss)
            samples += 1
            avail = int(Path('/proc/meminfo').read_text().split('MemAvailable:')[1].split()[0])
            if (avail < (20 if args.batch_timeout else 8) * 1024**2
                    or shutil.disk_usage(str(out)).free < (20 if args.batch_timeout else 5) * 1024**3
                    or (args.batch_timeout and time.monotonic()-start >= args.batch_timeout)):
                guard = True
                break
            try:
                p.wait(timeout=.25)
            except subprocess.TimeoutExpired:
                pass
        if not guard:
            p.wait()
    rc = p.returncode
    if args.matrix_study:
        meta.update(cpu_seconds_sampled=sum(cpu.values()),sampled_processes=len(cpu),
                    team=threads,blas_threads=1,affinity={f.name:f.read_text() for f in out.glob('mask.*')})
    meta.update(process_seconds=time.monotonic()-start, sampled_peak_kib=peak, samples=samples,
                max_ranks=max_ranks, resource_guard=guard, exit=rc,
                rank_peak_kib=peak_rank, sampled_pss_kib=peak_pss or None)
    (out/'run.json.tmp').write_text(json.dumps(meta, indent=1))
    (out/'run.json.tmp').replace(out/'run.json')
    log = (out/'run.log').read_text(errors='replace').splitlines()
    totals = [line for line in log if line.startswith('phase_total ')]
    print(out.name, 'rc', rc, 'time', meta['process_seconds'], 'KiB', peak, 'ranks', max_ranks, flush=True)
    if rc or guard or max_ranks != np or 'status=success' not in log or len(totals) != 1:
        raise SystemExit('incomplete run, see ' + str(out/'run.log'))
    fields = dict(pair.split('=', 1) for pair in totals[0].split()[1:])
    if int(fields['steps']) != args.steps or int(fields['rejected']) or fields['aggregation'] != 'max_rank':
        raise SystemExit('unexpected trajectory')
    print(totals[0], flush=True)
    if scratch:
        for name in ('sol.csv', 'sol_pressure_faces.csv'):
            shutil.copyfile(str(output_dir/name), str(out/name))
        scratch.cleanup()
    if args.block_trace and len(list(out.glob('rank.*.log'))) != np:
        raise SystemExit('missing MPI trace files')


if __name__ == '__main__':
    run()
