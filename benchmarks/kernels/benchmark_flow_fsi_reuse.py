"""Paired single-rank Release measurement of fluid assembly, ALE tangents and LU reuse.

Use an empty local --work directory. Pin the parent process to one CPU.
Each run uses the same prepared partition, PETSc events and residual diagnostics.
A baseline direct solve is the numerical reference, not an exact PDE solution.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

from benchmark_solver_log import THREADS, digest, records, require, seconds

ROOT = Path(__file__).resolve().parents[2]
ADAPTIVE = ['-ksp_type', 'fgmres', '-ksp_rtol', '1e-11', '-ksp_atol', '1e-14',
            '-ksp_norm_type', 'unpreconditioned', '-nonlinear_true_residual', '-nonlinear_adaptive_pc']
MODES = {'old_direct': [], 'new_direct': [], 'old_adaptive': ADAPTIVE,
         'new_reuse': ['-nonlinear_lu_reuse'],
         'old_tuned': ADAPTIVE + ['-nonlinear_pc_max_reuse', '16', '-nonlinear_pc_iteration_growth', '6'],
         'old_coo': ['-fluid_coo']}


def prepare(folder, exe, fluid, n):
    folder.mkdir()
    script = 'poisson/generate_mesh.py' if fluid else 'fsi/generate_domains.py'
    mesh = folder / 'mesh.msh'
    subprocess.run([sys.executable, ROOT/'cases'/script, '--subdivisions', str(n),
                    '--output', mesh if fluid else folder], check=True)
    case = folder / 'case.yaml'
    if fluid:
        cfg = (ROOT/'cases/fluid/transient.yaml').read_text()
        case.write_text(cfg.replace('../poisson/cube.msh', mesh.name)
                        .replace('../../results/fluid/transient.vtu', 'solution.vtu'))
    subprocess.run([exe, '-case', case, '-prepare', folder/'parts', '-parts', '1'],
                   cwd=folder, check=True, stdout=subprocess.DEVNULL)
    return {p.name: digest(p) for p in [case, *folder.glob('*.msh')]}


def fields(folder, fluid):
    data, structure = {}, {}
    for name in ['solution.vtu'] if fluid else ['solution.vtu', 'solution_solid.vtu']:
        piece = ET.parse(folder/name).find('.//Piece')
        structure[name] = dict(piece.attrib)
        for group in ['Cells', 'Points', 'PointData', 'CellData']:
            for a in piece.findall(group+'/DataArray'):
                key = name + '/' + group + '/' + a.get('Name', 'xyz')
                items = a.text.split()
                if a.get('type').startswith('Float'):
                    values = list(map(float, items))
                    require(values and all(map(math.isfinite, values)), key)
                    data[key] = values
                else:
                    structure[key] = items
    require(len(data) >= 3, 'Missing fields')
    return structure, data


def run(exe, case, mode, flags, index, reference):
    fluid = case.name == 'fluid'
    out = case / f'{index:02}-{mode}'
    out.mkdir()
    cmd = [exe, '-case', case/'case.yaml', '-partition', case/'parts',
           '-output', out/'solution.vtu', '-pc_type', 'lu', '-pc_factor_mat_solver_type', 'mumps',
           '-log_format', 'kv', '-log_phases', '-solver_report', '-linear_report',
           '-log_view', ':petsc.csv:ascii_csv', *flags]
    cmd += ['-fluid_element_report'] if fluid else ['-fsi_coo', '-fsi_assembly_report']
    start = time.perf_counter()
    result = subprocess.run(cmd, cwd=out, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=300)
    elapsed = time.perf_counter() - start
    log = result.stdout
    (out/'run.log').write_text(log)
    require(result.returncode == 0 and 'status=success' in log, str(out))
    total, = records(log, 'phase_total ')
    steps = records(log, 'fluid_step=' if fluid else 'fsi_step=')
    reports = records(log, 'solver_report ')
    corrections = records(log, 'linear_residual ')
    require(len(steps) == len(reports) == (10 if fluid else 5) and total['rejected'] == '0', str(out))
    history = [(float(s['time']), int(s['snes_iterations']), int(r['jacobian_assemblies']))
               for s, r in zip(steps, reports)]
    require(reference.setdefault('history', history) == history, 'Time grid or Newton work changed')
    reuse = mode in ('old_adaptive', 'old_tuned', 'new_reuse', 'old_reuse', 'new_predict')
    require(all(r['pc'] == 'lu' and r['ksp'] == ('fgmres' if reuse else 'preonly') and
                min(int(r['snes_reason']), int(r['ksp_reason'])) > 0 and r['ranks'] == '1'
                for r in reports), 'Unexpected solver or convergence')
    require(sum(int(r['linear_completed']) for r in reports) == len(corrections) > 0, 'Linear count')
    for c in corrections:
        require(seconds(c['norm']) <= max(1e-14, 1e-11*seconds(c['rhs_norm'])), f'Linear residual {c}')
    with (out/'petsc.csv').open() as src:
        events = {r['Event Name']: r for r in csv.DictReader(src) if r['Stage Name'] == 'Main Stage'}
    numeric = int(events['MatLUFactorNum']['Count'])
    symbolic = int(events['MatLUFactorSym']['Count'])
    require(symbolic == 1 and numeric == (sum(int(r['pc_refreshes']) for r in reports)
                                        if reuse else len(corrections)), 'LU factor count')
    if reuse:
        require(sum(int(r['true_residual_checks']) for r in reports) >= len(corrections) and
                sum(int(r['pc_reuses']) for r in reports) + numeric == len(corrections), 'Reuse checks')
    if mode in ('new_reuse', 'old_reuse', 'new_predict'):
        require(all(r['lu_reuse'] == '1' for r in reports), 'Inactive LU reuse')
    if mode == 'new_predict':
        require(all(r.get('krylov_predict') == '1' for r in reports), 'Inactive prediction')
    timing = {k: seconds(x) for k, x in total.items() if k.endswith('_seconds')}
    timing['process_seconds'] = elapsed
    timing['factor_seconds'] = seconds(events['MatLUFactorNum']['Time'])
    timing['mat_solve_count'] = int(events['MatSolve']['Count'])
    timing['mat_solve_seconds'] = seconds(events['MatSolve']['Time'])
    timing['ale_seconds'] = 0 if fluid else seconds(events['FSIFluidAleJac']['Time'])
    metric = 'velocity_l2_error' if fluid else 'position'
    if fluid:
        steps[-1].update(records(log, 'inlet_flow=')[0])
        plan = records(log, 'fluid_element_report ')[0]
        if mode.startswith('new'):
            require(plan['matrix_mode'] == 'block_coo', 'Expected compressed COO')
    else:
        require(all(min(float(s['endpoint_min_fluid_j']), float(s['endpoint_min_solid_j'])) > 0
                    and max(abs(float(s[k])) for k in ('power_balance', 'body_balance')) < 2e-9
                    for s in steps), 'Interface balance or mesh quality')
    require(all(math.isfinite(float(value)) for s in steps for value in s.values()), 'Invalid diagnostic')
    before = reference.setdefault('steps', steps)
    diagnostics = max(abs(float(s[k])-float(b[k])) for s, b in zip(steps, before) for k in b)
    structure, data = fields(out, fluid)
    shape, ref = reference.setdefault('fields', (structure, data))
    require(shape == structure and data.keys() == ref.keys(), 'Mesh or field names changed')
    errors = {k: max(abs(a-b) for a, b in zip(values, ref[k], strict=True)) for k, values in data.items()}
    (out/'errors.json').write_text(json.dumps(errors, indent=2))
    require(max(errors.values()) < 2e-9 and diagnostics < 2e-9, f'Accuracy regression in {out}')
    row = dict(dofs=int(reports[0]['dofs']), newton=sum(s[1] for s in history),
               krylov=sum(int(r['linear_iterations']) for r in reports),
               symbolic=symbolic, numeric=numeric, field_max=max(errors.values()), diag_max=diagnostics,
               last_residual=float(steps[-1]['residual']), physical_metric=float(steps[-1][metric]),
               linear_residual_max=max(float(c['norm']) for c in corrections), **timing)
    require(all(map(math.isfinite, row.values())), 'Invalid measurement')
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('baseline', 'candidate', 'work'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--repeats', type=int, default=6)
    p.add_argument('--fluid', type=int, default=12)
    p.add_argument('--fsi', type=int, default=9)
    choice = p.add_mutually_exclusive_group()
    choice.add_argument('--pair-only', action='store_true',
                        help='Run just old_direct and new_reuse for the larger validation pair')
    choice.add_argument('--triangular-only', action='store_true',
                        help='Compare reused LU with and without verified Krylov prediction')
    args = p.parse_args()
    os.environ.update(THREADS)
    require(args.repeats > 0, 'Specify at least one repeat')
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    require(not any(work.iterdir()), 'Select an empty work directory')
    old, new = args.baseline.resolve(), args.candidate.resolve()
    modes = {k: MODES[k] for k in ('old_direct', 'new_reuse')} if args.pair_only else MODES
    if args.triangular_only:
        modes = {'old_reuse': MODES['new_reuse'],
                 'new_predict': MODES['new_reuse'] + ['-nonlinear_krylov_predict']}
    meta = dict(baseline=digest(old), candidate=digest(new), flags=modes, repeats=args.repeats)
    with (work/'samples.csv').open('w', newline='') as samples, (work/'summary.csv').open('w', newline='') as summary:
        writer = totals = None
        for name, n in [('fluid', args.fluid), ('fsi', args.fsi)]:
            folder = work/name
            meta[name] = dict(n=n, hashes=prepare(folder, old, name == 'fluid', n))
            (work/'metadata.json').write_text(json.dumps(meta, indent=2))
            groups = {k: [] for k in modes if name == 'fluid' or k != 'old_coo'}
            reference = {}
            for i in range(args.repeats+1):
                order = list(groups)
                if i and i % 2 == 0:
                    order.reverse()
                for mode in order:
                    row = run(old if mode.startswith('old') else new, folder, mode, modes[mode], i, reference)
                    print(name, i, mode, round(row['wall_seconds'], 4), row['numeric'], row['field_max'], flush=True)
                    if i == 0:
                        continue
                    if writer is None:
                        writer = csv.DictWriter(samples, ['case', 'mode', 'round', *row])
                        totals = csv.DictWriter(summary, ['case', 'mode', *row])
                        writer.writeheader()
                        totals.writeheader()
                    writer.writerow(dict(case=name, mode=mode, round=i, **row))
                    samples.flush()
                    groups[mode].append(row)
            for mode, rows in groups.items():
                stats = {k: (max if k.endswith('_max') else statistics.median)(r[k] for r in rows)
                         for k in rows[0]}
                totals.writerow(dict(case=name, mode=mode, **stats))
            summary.flush()


if __name__ == '__main__':
    main()
