"""Two-step Tet4 fluid and elastic FSI study. Run under locked Linux Release.

Replay existing, unmodified measurements, writing only the report CSV files:
  python3 benchmarks/kernels/benchmark_million_flow.py --read-only \
    --work /path/to/cases --archive /path/to/logs --old-tag old --new-tag new
To generate meshes, prepare one partition, and run fresh measurements, use
--baseline /path/to/old --candidate /path/to/new instead of --read-only.
Use fresh output tags/paths. --parallel runs a fluid/FSI pair concurrently
on disjoint CPU sets as in the original study. Adjust CPU lists to the host.

One sample per arm. Timers overlap. In threaded FSI element_batch_seconds
includes insertion. Reported differences refer to the old discrete solution,
not an exact solution. The VTUs contain final fields, the logs step histories.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

from benchmark_solver_log import records, require, seconds

ROOT = Path(__file__).resolve().parents[2]
CASES = ('fluid26', 'fsi21', 'fluid55', 'fsi43')
ENV = dict(OMP_NUM_THREADS='4', OMP_PLACES='cores', OMP_PROC_BIND='close',
           OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
COMMON = ['-log_format', 'kv', '-log_phases', '-solver_report', '-linear_report',
          '-nonlinear_true_residual', '-ksp_type', 'fgmres', '-ksp_rtol', '1e-9',
          '-ksp_atol', '1e-13', '-ksp_max_it', '650', '-ksp_gmres_restart', '80',
          '-nonlinear_adaptive_pc', '-schur_pc', '-log_heartbeat', '30']


def mesh_size(key):
    n = int(re.search(r'\d+$', key)[0])
    return n, 6*n**3 if key.startswith('fluid') else 12*n**3+3


def prepare(args, key):
    root = args.work/key
    root.mkdir()
    n, _ = mesh_size(key)
    fluid = key.startswith('fluid')
    generator = 'poisson/generate_mesh.py' if fluid else 'fsi/generate_domains.py'
    subprocess.run([sys.executable, ROOT/'cases'/generator, '--subdivisions', str(n),
                    '--output', root/'mesh.msh' if fluid else root], check=True)
    case = root/'case.yaml'
    if fluid:
        cfg = (ROOT/'cases/fluid/transient.yaml').read_text()
        cfg = cfg.replace('../poisson/cube.msh', 'mesh.msh').replace('../../results/fluid/transient.vtu', 'solution.vtu')
        case.write_text(cfg.replace('steps: 10', 'steps: 2'))
    else:
        case.write_text(case.read_text().replace('"steps": 5', '"steps": 2'))
    with (args.archive/f'{key}-prep.log').open('x') as log:
        subprocess.run([args.baseline, '-case', case, '-prepare', root/'parts', '-parts', '1'],
                       stdout=log, stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, **{k: '1' for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')}))


def measure(args, key, candidate):
    tag, exe = (args.new_tag, args.candidate) if candidate else (args.old_tag, args.baseline)
    root = args.work/key
    output = root/tag
    output.mkdir()
    fluid = key.startswith('fluid')
    cores = args.fluid_cores if fluid else args.fsi_cores
    flags = ['-fluid_element_report'] if fluid else ['-fsi_coo', '-fsi_threads', '4', '-fsi_assembly_report']
    if candidate:
        flags += ['-schur_local_ilu', '-nonlinear_krylov_predict']
        if fluid:
            flags += ['-fluid_threads', '4', '-fluid_matrix_cache_mb', '768']
    cmd = [str(exe), '-case', str(root/'case.yaml'), '-partition', str(root/'parts'),
           '-output', str(output/'solution.vtu'), *COMMON, *flags]
    stem = f'{key}-{tag}'
    with (args.archive/(stem+'.log')).open('x') as log:
        start = time.monotonic()
        with subprocess.Popen(['taskset', '-c', cores, *cmd], cwd=output, env=dict(os.environ, **ENV),
                              stdout=log, stderr=subprocess.STDOUT) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
        result = dict(case=key, mode=tag, process=time.monotonic()-start, peak_kib=usage.ru_maxrss,
                      exit=child.returncode, cores=cores, cmd=cmd)
    with (args.archive/(stem+'.json')).open('x') as meta:
        json.dump(result, meta, indent=2)
    require(child.returncode == 0, f'Unsuccessful solve, see {stem}.log')


def arrays(path):
    # ET releases each DataArray before reading the next one. Never split
    # connectivity (millions of integer entries) into Python strings or lists.
    stack = []
    for event, node in ET.iterparse(path, events=('start', 'end')):
        if event == 'start':
            stack.append(node.tag)
            if node.tag == 'Piece':
                yield 'Piece', node.attrib, ''
        else:
            if node.tag == 'DataArray':
                require(node.attrib.get('format') == 'ascii', f'Expected ASCII arrays in {path}')
                yield stack[-2], node.attrib, node.text or ''
            node.clear()
            stack.pop()


def compare_vtu(old, new):
    dims, seen, metrics = {}, set(), {}
    for left, right in zip(arrays(old), arrays(new), strict=True):
        group, attr, a = left
        require((group, attr) == right[:2], f'VTU layout changed in {new}')
        b = right[2]
        if group == 'Piece':
            require(not dims, f'Expected one serial piece in {old}')
            dims = dict(points=int(attr['NumberOfPoints']), cells=int(attr['NumberOfCells']))
            continue
        name = attr.get('Name', 'coordinates')
        require((group, name) not in seen, f'Duplicate {group}/{name} in {new}')
        seen.add((group, name))
        if attr['type'].startswith(('Int', 'UInt')):
            require(a == b, f'Connectivity, IDs or tags changed in {new} {name}')
            continue
        require(attr['type'] == 'Float64', f'Unexpected precision in {new} {name}')
        count = 0
        max_abs = ref2 = diff2 = 0.
        for x, y in zip(re.finditer(r'\S+', a), re.finditer(r'\S+', b), strict=True):
            value, other = float(x[0]), float(y[0])
            delta = abs(value-other)
            if not math.isfinite(delta):
                raise ValueError(f'Invalid field in {new} {name}')
            max_abs = max(max_abs, delta)
            ref2 += value*value
            diff2 += delta*delta
            count += 1
        width = int(attr.get('NumberOfComponents', 1))
        expected = dims['cells'] if group == 'CellData' else dims['points']
        require(count == expected*width > 0 and math.isfinite(ref2+diff2), f'Invalid {name} in {new}')
        metrics[group+'/'+name] = dict(count=count, max_abs=max_abs, rms=math.sqrt(diff2/count),
                                       relative_l2=math.sqrt(diff2/ref2) if ref2 else '')
    required = {('Cells', k) for k in ('connectivity', 'offsets', 'types')}
    require(required <= seen and 'Points/coordinates' in metrics, f'Missing mesh in {new}')
    return dims, metrics


def compare_fields(args, key):
    root = args.work/key
    old, new = root/args.old_tag, root/args.new_tag
    expected = {'solution.vtu': {'velocity', 'pressure'}}
    if key.startswith('fsi'):
        expected['solution.vtu'].add('mesh_displacement')
        expected['solution_solid.vtu'] = {'velocity', 'displacement'}
    files = {p.name for p in old.glob('solution*.vtu')}
    require(set(expected) <= files == {p.name for p in new.glob('solution*.vtu')}, f'VTU set changed in {key}')
    fields, cells = [], 0
    for name in sorted(files):
        dims, stats = compare_vtu(old/name, new/name)
        if name in expected:
            cells += dims['cells']
            require(all('PointData/'+k in stats for k in expected[name]), f'Incomplete fields in {name}')
        for field, row in stats.items():
            fields.append(dict(case=key, old=args.old_tag, new=args.new_tag, file=name, field=field, **dims, **row))
    require(cells == mesh_size(key)[1], f'Unexpected volume cell count in {key}')
    return fields


def number(value):
    result = float(value)
    require(math.isfinite(result), f'Nonfinite measurement {value}')
    return result


def read_run(args, key, tag):
    stem = f'{key}-{tag}'
    meta = json.loads((args.archive/(stem+'.json')).read_text())
    log = (args.archive/(stem+'.log')).read_text()
    cmd = meta['cmd']
    require(meta['case'] == key and meta['mode'] == tag and meta['exit'] == 0 and
            'status=success' in log.splitlines(), f'Incomplete measurement {stem}')
    rtol, atol = [seconds(cmd[cmd.index(k)+1]) for k in ('-ksp_rtol', '-ksp_atol')]
    fluid = key.startswith('fluid')
    marker = 'fluid_step' if fluid else 'fsi_step'
    steps = records(log, marker+'=')
    reports, timing = records(log, 'solver_report '), records(log, 'phase_step ')
    total, = records(log, 'phase_total ')
    require(len(steps) == len(reports) == len(timing) == int(total['steps']) == 2 and
            total['ranks'] == '1' and int(total['rejected']) == 0, f'Unexpected trajectory {stem}')
    require('linear_residual_unavailable' not in log and 'linear_iteration_limit' not in log,
            f'Missing correction evidence {stem}')
    linear, acceptance = records(log, 'linear_residual '), records(log, 'field_residual ')
    names = {'velocity', 'pressure'} if fluid else {'velocity', 'pressure', 'mesh', 'structure'}
    require(len(acceptance) == len(names)*len(steps) and all(a['accepted'] == '1' for a in acceptance),
            f'Physical acceptance failed {stem}')
    trajectory, corrections = [], []
    counts = ('linear_iterations', 'linear_completed', 'jacobian_assemblies', 'pc_refreshes',
              'pc_reuses', 'pc_rebuild_retries', 'true_residual_checks', 'true_residual_rejections',
              'recycle_projections')
    for i, (s, r, t) in enumerate(zip(steps, reports, timing)):
        require(int(s[marker]) == int(t['step']) == i+1 and s['snes_iterations'] == t['snes'] and
                int(r['linear_iterations']) == int(t['ksp']) and r['ranks'] == '1' and
                r['ksp'] == 'fgmres' and r['pc'] == 'fieldsplit' and
                int(r['snes_reason']) > 0 and int(r['ksp_reason']) > 0, f'Unconverged step {stem} {i+1}')
        group = acceptance[i*len(names):(i+1)*len(names)]
        require({a['name'] for a in group} == names, f'Incomplete field checks {stem} {i+1}')
        physical = {k: number(v) for k, v in s.items() if k not in (marker, 'snes_iterations')}
        if not fluid:
            require(min(physical['endpoint_min_fluid_j'], physical['endpoint_min_solid_j']) > 0,
                    f'Invalid element in {stem} {i+1}')
        elif i == len(steps)-1:
            summary, = records(log, 'inlet_flow=')
            physical.update({k: number(v) for k, v in summary.items()})
        n = int(r['linear_completed'])
        require(n == int(r['linear_started']) and int(r['true_residual_checks']) >= n,
                f'Incomplete current-operator checks {stem} {i+1}')
        block = linear[len(corrections):len(corrections)+n]
        require(len(block) == n, f'Incomplete linear evidence {stem} {i+1}')
        for j, c in enumerate(block, 1):
            norm, rhs = seconds(c['norm']), seconds(c['rhs_norm'])
            limit = max(atol, rtol*rhs)
            require(int(c['solve']) == j and norm <= limit, f'True linear residual failed {stem} {i+1} {j}')
            corrections.append(dict(case=key, mode=tag, step=i+1, solve=j, norm=norm, rhs_norm=rhs,
                                    limit=limit, fraction=norm/limit if limit else 0.))
        trajectory.append(dict(case=key, mode=tag, step=i+1, dt=number(t['dt']), snes=int(t['snes']),
                               **{a['name']+'_rms': seconds(a['rms']) for a in group},
                               **{a['name']+'_limit': seconds(a['limit']) for a in group},
                               **{k: int(r[k]) for k in counts}, **physical,
                               **{k: seconds(v) for k, v in t.items() if k.endswith('_seconds')}))
    require(len(corrections) == len(linear) > 0, f'Unmatched linear residuals {stem}')
    plan = records(log, 'fluid_element_report ' if fluid else 'fsi_assembly_plan ')[0]
    require(int(plan['local_cells' if fluid else 'cells']) == mesh_size(key)[1], f'Unexpected size {stem}')
    row = dict(case=key, mode=tag, cells=mesh_size(key)[1], dofs=int(reports[0]['dofs']),
               cores=meta['cores'], peak_kib=int(meta['peak_kib']), process_seconds=seconds(meta['process']),
               matrix_mode=plan['matrix_mode'] if fluid else 'coo' if int(plan['coo']) else 'values',
               plan_seconds=seconds(plan['matrix_setup_seconds' if fluid else 'setup_seconds']),
               snes=sum(t['snes'] for t in trajectory), last_residual=trajectory[-1]['residual'],
               metric='velocity_l2_error' if fluid else 'position', ksp_rtol=rtol, ksp_atol=atol,
               linear_residual_max=max(c['norm'] for c in corrections),
               max_limit_fraction=max(c['fraction'] for c in corrections),
               **{k: sum(int(r[k]) for r in reports) for k in counts},
               **{k: seconds(v) for k, v in total.items() if k.endswith('_seconds')})
    row['physical_metric'] = trajectory[-1][row['metric']]
    row['krylov_predict'] = int(reports[0].get('krylov_predict', 0))
    row['recycle_seconds'] = sum(seconds(r['recycle_seconds_rank0']) for r in reports)
    prefix = '' if fluid else 'fieldsplit_flow_'
    nodes = records(log, 'solver_node ')
    for field in (['velocity', 'pressure'] if fluid else ['velocity', 'pressure', 'mesh', 'structure']):
        name = (prefix if field in ('velocity', 'pressure') else '') + 'fieldsplit_' + field + '_'
        expected = 'ilu' if tag == args.new_tag and field != 'pressure' else 'gamg'
        actual = [n['pc'] for n in nodes if n['prefix'] == name]
        require(actual == [expected]*len(steps), f'Unexpected {field} preconditioner in {stem}: {actual}')
        row[field+'_pc'] = expected
    require(row['krylov_predict'] == int(tag == args.new_tag), f'Unexpected predictor in {stem}')
    if fluid:
        row.update(kernel_scope=plan.get('kernel_scope', 'cell'),
                   threads_requested=int(plan.get('threads_requested', 1)),
                   threads_used=int(plan.get('threads_used', 1)),
                   matrix_cache_bytes=int(plan['matrix_cache_bytes']),
                   thread_scratch_bytes=int(plan.get('thread_scratch_bytes', 0)))
    else:
        execution, = records(log, 'fsi_execution_plan ')
        row.update(kernel_scope='thread_batch_including_insert', threads_requested=int(execution['threads_requested']),
                   coo_value_bytes=int(plan['coo_value_bytes']), coo_runs=int(execution.get('coo_runs', 0)),
                   coo_scatter_bytes=int(execution['coo_scatter_bytes']),
                   coo_map_bytes=execution.get('coo_map_bytes', ''))
    return row, trajectory, corrections


def report(args):
    tables = dict(summary=[], fields=[], steps=[], corrections=[])
    for key in args.cases:
        a, old_steps, old_linear = read_run(args, key, args.old_tag)
        b, new_steps, new_linear = read_run(args, key, args.new_tag)
        require(all(a[k] == b[k] for k in ('dofs', 'ksp_rtol', 'ksp_atol', 'cores')), f'Inconsistent settings {key}')
        differences = []
        for left, right in zip(old_steps, new_steps, strict=True):
            for k in ('step', 'time', 'dt', 'time_order', 'evaluation_time'):
                require(left[k] == right[k], f'Physical trajectory changed in {key} {k}')
            for k in ('residual', 'position', 'velocity', 'fluid_force', 'body_balance', 'power_balance',
                      'interface_power', 'body_power', 'area_displacement_x', 'area_displacement_y',
                      'endpoint_min_fluid_j', 'endpoint_min_solid_j', 'pressure_drop', 'velocity_l2_error',
                      'divergence_l2', 'inlet_flow', 'outlet_flow'):
                if k in left:
                    differences.append(abs(left[k]-right[k]))
        field_rows = compare_fields(args, key)
        b['field_max'] = max(r['max_abs'] for r in field_rows)
        b['diag_max'] = max(differences)
        tables['summary'].extend([a, b])
        tables['fields'].extend(field_rows)
        tables['steps'].extend(old_steps+new_steps)
        tables['corrections'].extend(old_linear+new_linear)
        print(f"{key}: wall {a['wall_seconds']:.4f} -> {b['wall_seconds']:.4f} s, "
              f"max field difference {b['field_max']:.4g}, max diagnostic difference {b['diag_max']:.4g}", flush=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        with (args.report_dir/(name+'.csv')).open('w', newline='', encoding='utf-8') as out:
            writer = csv.DictWriter(out, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            writer.writeheader()
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', required=True, type=Path)
    parser.add_argument('--archive', type=Path, default=ROOT/'results/million-flow')
    parser.add_argument('--report-dir', type=Path, help='CSV destination (default: archive)')
    parser.add_argument('--cases', nargs='+', choices=CASES, default=CASES)
    parser.add_argument('--old-tag', default='old')
    parser.add_argument('--new-tag', default='opt')
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--candidate', type=Path)
    parser.add_argument('--fluid-cores', default='2,4,6,8')
    parser.add_argument('--fsi-cores', default='0,10,12,14')
    parser.add_argument('--parallel', action='store_true', help='Run fluid and FSI concurrently on disjoint CPU sets')
    parser.add_argument('--read-only', action='store_true', help='Do not launch solves or modify source data')
    args = parser.parse_args()
    args.work, args.archive = args.work.resolve(), args.archive.resolve()
    args.report_dir = args.report_dir or args.archive
    if args.old_tag == args.new_tag or not all(re.fullmatch(r'[\w-][\w.-]*', t) for t in (args.old_tag, args.new_tag)):
        parser.error('Provide distinct output tags without path separators')
    if len(set(args.cases)) != len(args.cases):
        parser.error('Select each case only once')
    if not args.read_only:
        if not args.baseline or not args.candidate:
            parser.error('Fresh runs require --baseline and --candidate')
        args.baseline, args.candidate = args.baseline.resolve(), args.candidate.resolve()
        args.work.mkdir(parents=True, exist_ok=True)
        args.archive.mkdir(parents=True, exist_ok=True)
        for key in args.cases:
            prepare(args, key)
        groups = [[k for k in args.cases if k.startswith(prefix)] for prefix in ('fluid', 'fsi')]
        with ThreadPoolExecutor(max_workers=2 if args.parallel else 1) as pool:
            for i in range(max(map(len, groups))):
                for candidate in (False, True):
                    jobs = [pool.submit(measure, args, g[i], candidate) for g in groups if i < len(g)]
                    for job in jobs:
                        job.result()
    report(args)


if __name__ == '__main__':
    main()
