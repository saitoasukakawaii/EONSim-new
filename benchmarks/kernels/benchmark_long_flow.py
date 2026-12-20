"""Validate and compare long Tet4 flow runs collected by run_long_flow.py.

  python3 benchmarks/kernels/benchmark_long_flow.py --work /path/to/cases \
    --archive /path/to/logs --cases fluid26 fluid55 fsi21 fsi43 --ranks 1 2 4

This script never launches a solver. Paired fields compare the last snapshot,
including stored ghosts, within one partitioning. Pressure is not recentered.
mean_delta is new minus old over stored components, not a volume integral.
accuracy.csv additionally compares physical diagnostics between MPI sizes.
Timings overlap. Each total is the maximum of the individual rank totals.
PETSc events include nested work. For threaded FSI, element_batch_seconds
includes insertion. For single-thread FSI use kernel_seconds and insert_seconds.
peak_kib is the sampled simultaneous RSS sum for MPI and ru_maxrss for serial.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from benchmark_million_flow import CASES, ROOT, arrays, mesh_size, number, records, require, seconds


EVENTS = {'MatSolve': 'petsc_mat_solve', 'PCApply': 'petsc_pc_apply',
          'PCSetUp': 'petsc_pc_setup', 'KSPSolve': 'petsc_ksp_solve'}
COUNTS = ('linear_iterations', 'linear_completed', 'jacobian_assemblies', 'pc_refreshes',
          'pc_reuses', 'pc_rebuild_retries', 'true_residual_checks', 'true_residual_rejections',
          'recycle_projections', 'pc_matrix_probes', 'pc_deferred_probes')
TIMELINE = ('step', 'time', 'dt', 'time_order', 'evaluation_time')
FLUID_METRICS = ('inlet_flow', 'outlet_flow', 'pressure_drop', 'velocity_l2_error', 'divergence_l2')
FSI_METRICS = ('position', 'velocity', 'fluid_force', 'body_balance', 'power_balance',
               'interface_power', 'body_power', 'area_displacement_x', 'area_displacement_y',
               'endpoint_min_fluid_j', 'endpoint_min_solid_j')


def timers(row):
    return {k: seconds(v) for k, v in row.items() if k.endswith('_seconds')}


def rank_totals(path, log, meta, run, total):
    ranks = run['ranks']
    peaks = meta['rank_peaks_kib']
    require(len(peaks) == ranks and min(peaks) > 0 and max(peaks) == meta['max_rank_kib']
            and meta['peak_kib'] > 0 and meta['samples'] > 0
            and meta['peak_kib'] == (peaks[0] if ranks == 1 else meta['sampled_peak_kib']),
            f'Invalid RSS data for {run}')
    phases = sorted(records(log, 'phase_rank '), key=lambda r: int(r['rank']))
    require([int(r['rank']) for r in phases] == list(range(ranks)), f'Missing phase rank in {run}')
    rows = [dict(**run, rank=i, peak_kib=peaks[i], **timers(r)) for i, r in enumerate(phases)]
    for key, value in timers(total).items():
        require(max(r[key] for r in rows) == value, f'Inconsistent phase maximum {key} in {run}')
    with path.open(newline='') as src:
        for event in csv.DictReader(src):
            name = EVENTS.get(event['Event Name'])
            if not name or event['Stage Name'] != 'Main Stage':
                continue
            i = int(event['Rank'])
            require(0 <= i < ranks and name+'_seconds' not in rows[i], f'Invalid event {event} in {path}')
            rows[i][name+'_seconds'] = seconds(event['Time'])
            rows[i][name+'_calls'] = int(event['Count'])
    keys = [name+suffix for name in EVENTS.values() for suffix in ('_seconds', '_calls')]
    require(all(k in row for row in rows for k in keys), f'Incomplete PETSc events in {path}')
    return rows, {k: max(r[k] for r in rows) for k in keys}


def trajectory(log, run, summary):
    fluid = run['case'].startswith('fluid')
    marker = 'fluid_step' if fluid else 'fsi_step'
    names = {'velocity', 'pressure'} if fluid else {'velocity', 'pressure', 'mesh', 'structure'}
    steps, phases = records(log, marker+'='), records(log, 'phase_step ')
    reports, acceptance = records(log, 'solver_report '), records(log, 'field_residual ')
    linear, fields = records(log, 'linear_residual '), records(log, 'linear_field_residual ')
    nsteps = summary['steps']
    require(len(steps) == len(reports) == len(phases) == nsteps and
            len(acceptance) == nsteps*len(names) and len(fields) == len(linear)*len(names)
            and 'linear_residual_unavailable' not in log and 'linear_iteration_limit' not in log,
            f'Incomplete solver evidence for {run}')
    if fluid:
        final, = records(log, 'inlet_flow=')
        steps[-1].update(final)
    rows, corrections = [], []
    for i, (s, r, t) in enumerate(zip(steps, reports, phases), 1):
        where = f'{run}, step {i}'
        n = int(r['linear_completed'])
        require(int(s[marker]) == int(t['step']) == i and int(t['attempts']) == 1
                and int(r['ranks']) == run['ranks'] and int(r['dofs']) == summary['dofs']
                and s['snes_iterations'] == t['snes'] and int(r['linear_iterations']) == int(t['ksp'])
                and int(r['snes_reason']) > 0 and r['ksp'] == summary['ksp']
                and 0 <= n == int(r['linear_started']) and int(r['true_residual_checks']) >= n,
                f'Inconsistent solve at {where}')
        # A converged initial guess needs no KSP call and can leave KSP_ITERATING.
        require((n > 0 and int(r['ksp_reason']) > 0) or
                (n == 0 and int(r['ksp_reason']) >= 0 and int(t['snes']) == int(t['ksp']) == 0),
                f'Unconverged linear solve at {where}')
        physical = {k: number(v) for k, v in s.items() if k not in (marker, 'snes_iterations')}
        # fluid_step prints fewer significant digits than phase_step.
        for k in ('time', 'residual'):
            require(math.isclose(seconds(t[k]), physical[k], rel_tol=1e-13), f'Inconsistent {k} at {where}')
            physical[k] = seconds(t[k])
        require(seconds(t['dt']) > 0, f'Invalid dt at {where}')
        if not fluid:
            require(min(physical['endpoint_min_fluid_j'], physical['endpoint_min_solid_j']) > 0
                    and physical['accepted_dt'] == number(t['dt']), f'Invalid FSI state at {where}')
        row = dict(**run, step=i, dt=number(t['dt']), snes=int(t['snes']),
                   snes_reason=int(r['snes_reason']), ksp_reason=int(r['ksp_reason']),
                   initial_norm=seconds(t['initial_norm']), last_norm=seconds(t['last_norm']),
                   **{k: int(r[k]) for k in COUNTS}, **physical, **timers(t))
        group = acceptance[(i-1)*len(names):i*len(names)]
        require({f['name'] for f in group} == names and all(f['accepted'] == '1' for f in group),
                f'Physical acceptance failed at {where}')
        for f in group:
            for k in ('rms', 'limit', 'constraint_max', 'constraint_limit'):
                row[f['name']+'_'+k] = seconds(f[k])
        rows.append(row)
        for j in range(1, n+1):
            idx = len(corrections)
            require(idx < len(linear), f'Missing correction at {where}')
            c = linear[idx]
            norm, rhs = seconds(c['norm']), seconds(c['rhs_norm'])
            rtol = seconds(c.get('requested_rtol', summary['ksp_rtol']))
            atol = seconds(c.get('requested_atol', summary['ksp_atol']))
            limit = max(atol, rtol*rhs)
            require(int(c['solve']) == j and norm <= limit <= max(summary['ksp_atol'], summary['ksp_rtol']*rhs),
                    f'Failed true residual at {where}, correction {j}: {norm} vs {limit}')
            check = dict(**run, step=i, solve=j, norm=norm, rhs_norm=rhs, rtol=rtol, atol=atol,
                         limit=limit, fraction=norm/limit if limit else 0.)
            block = fields[idx*len(names):(idx+1)*len(names)]
            require({f['name'] for f in block if int(f['solve']) == j} == names,
                    f'Incomplete linear field diagnostics at {where}, correction {j}')
            for f in block:
                for k in ('rms', 'constraint_max'):
                    check[f['name']+'_'+k] = seconds(f[k])
            corrections.append(check)
    require(len(corrections) == len(linear) > 0, f'Unmatched linear residuals in {run}')
    return rows, corrections


def read_run(args, key, tag, ranks):
    run = dict(case=key, mode=tag, ranks=ranks)
    stem = f'{key}-{tag}-p{ranks}'
    meta = json.loads((args.archive/(stem+'.json')).read_text())
    log = (args.archive/(stem+'.log')).read_text()
    total, = records(log, 'phase_total ')
    require(all(meta[k] == v for k, v in run.items()) and meta['exit'] == 0
            and 'status=success' in log.splitlines() and meta['steps'] == args.steps == int(total['steps'])
            and int(total['ranks']) == ranks and int(total['rejected']) == 0
            and total['aggregation'] == 'max_rank', f'Incomplete measurement {stem}')
    path = args.work/key/f'{tag}-p{ranks}'/'petsc.csv'
    rank_rows, events = rank_totals(path, log, meta, run, total)
    cmd = meta['cmd']
    settings = {flag[1:]: value for flag, value in zip(cmd, cmd[1:]) if flag.startswith('-ksp_')}
    reports = records(log, 'solver_report ')
    first = reports[0]
    summary = dict(**run, steps=args.steps, cells=mesh_size(key)[1], dofs=int(first['dofs']),
                   cores=meta['cores'], threads=meta['threads'], peak_kib=meta['peak_kib'],
                   max_rank_kib=meta['max_rank_kib'], sampled_peak_kib=meta.get('sampled_peak_kib', ''),
                   process_seconds=seconds(meta['process']), **timers(total), **events,
                   ksp=settings['ksp_type'], pc=first['pc'], ksp_rtol=seconds(settings['ksp_rtol']),
                   ksp_atol=seconds(settings['ksp_atol']), restart=int(settings['ksp_gmres_restart']),
                   ksp_max_it=int(settings['ksp_max_it']), krylov_predict=int(first.get('krylov_predict', 0)),
                   krylov_history=first.get('krylov_history', ''))
    rows, corrections = trajectory(log, run, summary)
    metric = 'velocity_l2_error' if key.startswith('fluid') else 'position'
    summary.update(snes=sum(t['snes'] for t in rows), last_residual=rows[-1]['residual'],
                   zero_linear_steps=sum(t['linear_completed'] == 0 for t in rows),
                   metric=metric, physical_metric=rows[-1][metric],
                   linear_residual_max=max(c['norm'] for c in corrections),
                   max_limit_fraction=max(c['fraction'] for c in corrections),
                   **{k: sum(t[k] for t in rows) for k in COUNTS})
    for k in ('recycle_seconds_rank0', 'true_residual_seconds_rank0', 'pc_monitor_seconds_rank0'):
        summary[k] = sum(seconds(r[k]) for r in reports)
    pc_types = {}
    for node in records(log, 'solver_node '):
        m = re.fullmatch(r'(?:fieldsplit_flow_)?fieldsplit_(velocity|pressure|mesh|structure)_(sub_)?',
                         node['prefix'])
        if m:
            name = m[1]+'_'+(m[2] or '')+'pc'
            pc_types.setdefault(name, set()).add(node['pc'])
    summary.update({k: '|'.join(sorted(v)) for k, v in pc_types.items()})
    # Include PETSc overrides, e.g. ASM overlap and local ILU levels, which
    # cannot be distinguished from the solver_node PC type alone.
    summary['solver_options'] = json.dumps(cmd[cmd.index('-log_format'):])
    if key.startswith('fluid'):
        plan = records(log, 'fluid_element_report ')[0]
        summary.update(matrix_mode=plan['matrix_mode'], kernel_scope=plan.get('kernel_scope', 'cell'),
                       plan_seconds=seconds(plan['matrix_setup_seconds']),
                       threads_used=int(plan.get('threads_used', 1)),
                       matrix_cache_bytes=int(plan['matrix_cache_bytes']))
        cells = int(plan['local_cells'])
    else:
        plan, = records(log, 'fsi_assembly_plan ')
        execution, = records(log, 'fsi_execution_plan ')
        summary.update(matrix_mode='coo' if int(plan['coo']) else 'values',
                       plan_seconds=seconds(plan['setup_seconds']), coo_value_bytes=int(plan['coo_value_bytes']),
                       coo_scatter_bytes=int(execution['coo_scatter_bytes']),
                       kernel_scope='thread_batch_including_insert' if summary['element_batch_seconds'] else 'cell')
        cells = int(plan['cells'])
    require(cells == summary['cells'], f'Unexpected mesh size in {stem}')
    return summary, rows, corrections, rank_rows


def compare_piece(old, new, required, boundary, ranks):
    # Same partition only. A boundary or one region may be empty on a rank.
    # Keep only one ASCII DataArray per arm in memory, even for connectivity.
    seen, fields, dims = set(), {}, {}
    arity = 3 if boundary else 4
    for left, right in zip(arrays(old), arrays(new), strict=True):
        group, attr, a = left
        require((group, attr) == right[:2], f'VTU layout changed in {new}')
        b = right[2]
        if group == 'Piece':
            require(not dims, f'Unexpected second piece in {new}')
            dims = dict(points=int(attr['NumberOfPoints']), cells=int(attr['NumberOfCells']))
            require(min(dims.values()) >= 0, f'Invalid dimensions in {new}')
            continue
        name = attr.get('Name', 'coordinates')
        field = group+'/'+name
        require(field not in seen, f'Duplicate {field} in {new}')
        seen.add(field)
        width = int(attr.get('NumberOfComponents', 1))
        expected = dims['cells'] if group in ('Cells', 'CellData') else dims['points']
        if attr['type'].startswith(('Int', 'UInt')):
            require(a == b, f'Connectivity, partition or ID mismatch in {new} {field}')
            count = 0
            for token in re.finditer(r'\S+', a):
                value = int(token[0])
                count += 1
                if ((name == 'connectivity' and not 0 <= value < dims['points']) or
                    (name == 'offsets' and value != count*arity) or
                    (name == 'types' and value != (5 if boundary else 10)) or
                    (name == 'owner' and not 0 <= value < ranks)):
                    raise ValueError(f'Invalid {field} in {new}')
            require(count == expected*(arity if name == 'connectivity' else width), f'Truncated {field} in {new}')
            continue
        require(attr['type'] == 'Float64' and width > 0, f'Invalid precision or width {field} in {new}')
        count = 0
        ref2 = diff2 = signed = max_abs = 0.
        for x, y in zip(re.finditer(r'\S+', a), re.finditer(r'\S+', b), strict=True):
            ref = float(x[0])
            diff = float(y[0])-ref
            ref2 += ref*ref
            diff2 += diff*diff
            signed += diff
            max_abs = max(max_abs, abs(diff))
            count += 1
        require(count == expected*width and math.isfinite(ref2+diff2), f'Invalid {field} in {new}')
        fields[field] = dict(count=count, width=width, max_abs=max_abs, mean_delta=signed/count if count else '',
                             rms=math.sqrt(diff2/count) if count else '',
                             relative_l2=math.sqrt(diff2/ref2) if ref2 else '')
    topology = {'Cells/connectivity', 'Cells/offsets', 'Cells/types', 'CellData/physical_tag',
                'CellData/mesh_element_id', 'PointData/mesh_node_id', 'PointData/owner', 'PointData/algebra_node_id'}
    require(topology <= seen and all(k in fields and fields[k]['width'] == v for k, v in required.items()),
            f'Missing topology or fields in {new}')
    return dims, fields


def compare_fields(args, key, ranks):
    sides = [args.work/key/f'{tag}-p{ranks}' for tag in (args.old_tag, args.new_tag)]
    n, _ = mesh_size(key)
    fsi = key.startswith('fsi')
    rows = []
    expected = set()
    for solid in range(2 if fsi else 1):
        stem = 'solution_solid' if solid else 'solution'
        required = {'Points/coordinates': 3, 'PointData/velocity': 3}
        if solid:
            required['PointData/displacement'] = 3
        else:
            required['PointData/pressure'] = 1
            required['PointData/mesh_displacement' if fsi else 'PointData/momentum_residual'] = 3
        for suffix in ('', '_boundary'):
            files = [stem+(f'_rank{i}' if ranks > 1 else '')+suffix+'.vtu' for i in range(ranks)]
            expected.update(files)
            if ranks > 1:
                for side in sides:
                    index = side/(stem+suffix+'.pvtu')
                    refs = [p.attrib['Source'] for p in ET.parse(index).iter('Piece')]
                    require(refs == files, f'Incomplete parallel index {index}')
            cells = 0
            for rank, name in enumerate(files):
                dims, fields = compare_piece(sides[0]/name, sides[1]/name, required, bool(suffix), ranks)
                cells += dims['cells']
                for field, values in fields.items():
                    rows.append(dict(case=key, old=args.old_tag, new=args.new_tag, ranks=ranks, rank=rank,
                                     file=name, field=field, **dims, **values))
            # generate_domains.py refines one solid tet. The joined mesh
            # omits both copies of the matching internal interface.
            count = (10 if fsi else 12)*n**2 if suffix else 6*n**3+3*solid
            require(cells == count, f'Unexpected {stem}{suffix} cell count {cells}, expected {count}')
    for side in sides:
        require({p.name for p in side.glob('solution*.vtu')} == expected, f'Unexpected snapshot set in {side}')
    return rows


def diagnostics(a, b):
    key = a[0]['case']
    identity = dict(case=key, old=a[0]['mode'], new=b[0]['mode'], old_ranks=a[0]['ranks'], ranks=b[0]['ranks'])
    for x, y in zip(a, b, strict=True):
        require(all(x[k] == y[k] for k in TIMELINE), f'Inconsistent trajectory in {identity} step {x["step"]}')
    metrics = ['residual', 'initial_norm', 'last_norm'] + [k for k in a[0] if k.endswith(('_rms', '_constraint_max'))]
    metrics.extend(FLUID_METRICS if key.startswith('fluid') else FSI_METRICS)
    for name in metrics:
        # Flow diagnostics are emitted once after the last accepted step.
        pairs = [(x, y) for x, y in zip(a, b) if name in x and name in y]
        require(len(pairs) == (1 if name in FLUID_METRICS else len(a)), f'Missing {name} in {identity}')
        x, y = max(pairs, key=lambda pair: abs(pair[0][name]-pair[1][name]))
        yield dict(**identity, metric=name, samples=len(pairs), step=x['step'], max_abs=abs(x[name]-y[name]),
                   old_value=x[name], new_value=y[name], old_final=a[-1][name], new_final=b[-1][name])


def report(args):
    tables = dict(summary=[], ranks=[], fields=[], steps=[], corrections=[], comparison=[], accuracy=[])
    for key in args.cases:
        reference = {}
        for ranks in sorted(args.ranks):
            if key.startswith('fluid') and ranks != 1:
                continue
            pair = []
            for tag in (args.old_tag, args.new_tag):
                row, steps, corrections, rank_rows = read_run(args, key, tag, ranks)
                tables['summary'].append(row)
                tables['steps'].extend(steps)
                tables['corrections'].extend(corrections)
                tables['ranks'].extend(rank_rows)
                if tag in reference:
                    tables['accuracy'].extend(diagnostics(reference[tag], steps))
                else:
                    reference[tag] = steps
                pair.append((row, steps))
            (a, before), (b, after) = pair
            require(all(a[k] == b[k] for k in ('dofs', 'threads', 'cores', 'ksp', 'ksp_rtol', 'ksp_atol',
                                              'restart', 'ksp_max_it')),
                    f'Inconsistent pair for {key} with {ranks} ranks')
            fields = compare_fields(args, key, ranks)
            checks = list(diagnostics(before, after))
            tables['fields'].extend(fields)
            tables['accuracy'].extend(checks)
            b['field_max'] = max(f['max_abs'] for f in fields)
            b['pressure_max'] = max(f['max_abs'] for f in fields if f['field'] == 'PointData/pressure')
            b['diag_max'] = max(c['max_abs'] for c in checks)
            for k in (*timers(a), 'linear_iterations', 'peak_kib', 'max_rank_kib'):
                tables['comparison'].append(dict(case=key, ranks=ranks, old=args.old_tag, new=args.new_tag,
                                                 metric=k, old_value=a[k], new_value=b[k],
                                                 reduction_pct=100*(1-b[k]/a[k]) if a[k] else '',
                                                 old_over_new=a[k]/b[k] if b[k] else ''))
            print(f"{key} p{ranks}: wall {a['wall_seconds']:.4f} -> {b['wall_seconds']:.4f} s, "
                  f"max field difference {b['field_max']:.4g}, max diagnostic difference {b['diag_max']:.4g}",
                  flush=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        with (args.report_dir/(name+'.csv')).open('w', newline='', encoding='utf-8') as out:
            writer = csv.DictWriter(out, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
            writer.writeheader()
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', required=True, type=Path)
    parser.add_argument('--archive', type=Path, default=ROOT/'results/long-flow')
    parser.add_argument('--report-dir', type=Path, help='CSV destination (default: archive)')
    parser.add_argument('--cases', nargs='+', choices=CASES, default=CASES)
    parser.add_argument('--ranks', nargs='+', type=int, choices=(1, 2, 4), default=(1, 2, 4))
    parser.add_argument('--steps', type=int, default=32)
    parser.add_argument('--old-tag', default='old')
    parser.add_argument('--new-tag', default='opt')
    args = parser.parse_args()
    args.report_dir = args.report_dir or args.archive
    if args.old_tag == args.new_tag or not all(re.fullmatch(r'[\w-]+', t) for t in (args.old_tag, args.new_tag)):
        parser.error('Provide distinct run tags without path separators')
    if len(set(args.cases)) != len(args.cases) or len(set(args.ranks)) != len(args.ranks) or args.steps <= 0:
        parser.error('Select unique cases and ranks and a positive step count')
    if 1 not in args.ranks and all(key.startswith('fluid') for key in args.cases):
        parser.error('Fluid cases only support one MPI rank')
    report(args)


if __name__ == '__main__':
    main()
