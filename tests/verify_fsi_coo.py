"""FSI execution parity: sparse assembly, threads, solver reuse and accepted state."""
import argparse
import copy
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

from verify_fsi_inlet import Runner, check_rcr_history
from verify_fsi_moving_port import cap, circular_case, verify_volume_rates

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'cases/fsi'))
from generate_domains import generate


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def records(text, marker):
    prefix = marker if marker.endswith('=') else marker + ' '
    return [dict(re.findall(r'(\w+)=([^\s]+)', line)) for line in text.splitlines()
            if line.startswith(prefix)]


def check_batch_injection(text, mode):
    """Validate one complete injection record despite merged MPI stream prefixes."""
    # A different rank's partial stderr write can precede this flushed stdout
    # record on the same line. Match the complete token sequence, while still
    # counting every marker so duplicate or malformed records cannot disappear.
    # After the last field only horizontal whitespace and the line end are
    # allowed; an appended key must not silently override the validated fields.
    marker = 'fsi_batch_failure'
    matches = list(re.finditer(
        r'(?<!\w)fsi_batch_failure mode=(?P<mode>\w+) thread=(?P<thread>\d+) '
        r'team=(?P<team>\d+) batch=(?P<batch>\d+)[ \t]*(?=\r?\n|\Z)', text))
    require(text.count(marker) == 1 and len(matches) == 1,
            f'{mode}: missing, duplicate or malformed batch injection record')
    fault = matches[0].groupdict()
    team, thread = int(fault['team']), int(fault['thread'])
    require(fault['mode'] == mode and team > 1,
            f'{mode}: missing single injection in an actual multi-thread team')
    require(int(fault['batch']) == 1,
            f'{mode}: fault did not follow a complete first kernel/scatter batch')
    require(0 <= thread < team and (thread > 0 if mode.startswith('worker') else thread == 0),
            f'{mode}: failure came from the wrong OpenMP thread')
    return fault


def owned_fields(path, ranks, elastic):
    """Use the owner copy on each domain's global support; also check its ghosts."""
    result = {}
    for solid in ((False, True) if elastic else (False,)):
        parts, support = [], set()
        for rank in range(ranks):
            suffix = ('_solid' if solid else '')+(f'_rank{rank}' if ranks > 1 else '')+'.vtu'
            tree = ET.parse(path.with_name(path.stem+suffix))
            arrays = {a.attrib['Name']: (int(a.attrib.get('NumberOfComponents', 1)),
                      list(map(float, a.text.split()))) for a in tree.findall('.//PointData/DataArray')}
            xyz = list(map(float, tree.find('.//Points/DataArray').text.split()))
            count = len(xyz)//3
            require(len(xyz) == 3*count and all(map(math.isfinite, xyz)), 'Invalid VTU coordinates')
            require(all(width > 0 and len(values) == width*count and all(map(math.isfinite, values))
                        for width, values in arrays.values()), 'Invalid VTU field values or shape')
            used = set(map(int, tree.find('.//Cells/DataArray[@Name="connectivity"]').text.split()))
            require(all(0 <= i < count for i in used), 'Invalid VTU connectivity')
            support.update(int(arrays['mesh_node_id'][1][i]) for i in used)
            arrays['coordinates'] = (3, xyz)
            parts.append(arrays)
        require(support, 'Missing physical domain output')
        owners = set()
        for rank, arrays in enumerate(parts):
            for i, node_id in enumerate(arrays['mesh_node_id'][1]):
                node = int(node_id)
                if node not in support or int(arrays['owner'][1][i]) != rank:
                    continue
                require(node not in owners, 'Duplicate owned physical node')
                owners.add(node)
                for name, (width, values) in arrays.items():
                    if name not in ('owner', 'mesh_node_id', 'algebra_node_id'):
                        result[solid, node, name] = values[width*i:width*(i+1)]
        require(owners == support, 'Physical node has no owner copy')
        for arrays in parts:
            for i, node_id in enumerate(arrays['mesh_node_id'][1]):
                node = int(node_id)
                if node not in support:
                    continue
                for name, (width, values) in arrays.items():
                    if name not in ('owner', 'mesh_node_id', 'algebra_node_id'):
                        require(max(abs(x-y) for x, y in zip(result[solid, node, name],
                                values[width*i:width*(i+1)])) < 2e-9, 'Inconsistent ghost field')
    return result


def compare_fields(expected, actual):
    require(expected and expected.keys() == actual.keys(), 'Missing or changed owned field support')
    maximum = 0.
    for key in expected:
        require(len(expected[key]) == len(actual[key]), 'Changed field tensor shape')
        maximum = max(maximum, *(abs(x-y) for x, y in zip(expected[key], actual[key])))
    require(math.isfinite(maximum) and maximum < 2e-9, f'Owned field discrepancy: {maximum}')
    return maximum


def compare_histories(expected, actual):
    require(expected and len(expected) == len(actual), 'Missing accepted history rows')
    maximum = 0.
    for left, right in zip(expected, actual):
        require(left.keys() == right.keys(), 'Changed history columns')
        for key in left:
            delta = abs(left[key]-right[key])/(1+max(abs(left[key]), abs(right[key])))
            maximum = max(maximum, delta)
    require(math.isfinite(maximum) and maximum < 2e-9, f'Physical history discrepancy: {maximum}')
    return maximum


def solver_trajectory(text):
    reports, steps = records(text, 'solver_report'), records(text, 'fsi_step=')
    require(reports and len(reports) == len(steps), 'Incomplete accepted solver trajectory')
    return [(int(step['snes_iterations']), int(report['linear_iterations']))
            for report, step in zip(reports, steps)]


def matrix_trajectory(text):
    result = []
    for report in records(text, 'solver_report'):
        values = [float(report[key]) for key in ('dofs', 'nnz')]
        require(all(math.isfinite(value) and value > 0 and value.is_integer() for value in values),
                'Invalid matrix size report')
        result.append(tuple(map(int, values)))
    return result


def check_reuse(text, reference):
    """Retries invalidate a session; successful unchanged solves must retain it."""
    result, previous, rejected = [], 0, False
    for line in text.splitlines():
        if line.startswith('step_retry='):
            rejected = True
        if not line.startswith('solver_report '):
            continue
        report = dict(re.findall(r'(\w+)=([^\s]+)', line))
        reused, generation = int(report['solver_reused']), int(report['solver_generation'])
        require(reused in (0, 1) and generation > 0, 'Invalid nonlinear session record')
        if reference or previous == 0 or rejected:
            require(reused == 0 and generation > previous,
                    'A fresh or failed nonlinear session was unexpectedly reused')
            if not rejected:
                require(generation == previous+1, 'Unexpected nonlinear session reconstruction')
        else:
            require(reused == 1 and generation == previous,
                    'A successful unchanged nonlinear session was reconstructed')
        result.append(dict(reused=reused, generation=generation))
        previous, rejected = generation, False
    return result


class AssemblyRunner(Runner):
    """Use the existing command/log lifecycle for both rigid and elastic FSI."""
    def __init__(self, *args, threads=1, overlap=False, **kwargs):
        super().__init__(*args, **kwargs)
        self.threads = threads
        self.overlap = overlap
        self.evidence = []

    def solve(self, label, cfg, ranks=1, coo=False, extra=(), fail=None, reference=None,
              residual_coo=None):
        # The ordinary AIJ comparison isolates all new execution mechanisms.
        # reference=False also permits a threaded AIJ matrix with default Vec COO.
        reference = not coo if reference is None else reference
        threads = 1 if reference else self.threads
        residual_coo = not reference if residual_coo is None else residual_coo
        cfg = copy.deepcopy(cfg)
        output = self.work/(label+'.vtu')
        cfg['output'] = str(output)
        case = self.work/(label+'.json')
        case.write_text(json.dumps(cfg))
        part = self.work/f'part-{ranks}'
        if not part.exists():
            self.command([self.exe, '-case', case, '-prepare', part, '-parts', ranks], label+'-prepare')
        binding = ['--bind-to', 'none'] if self.threads > 1 else []
        command = [self.mpi, *binding, '-n', ranks, self.exe, '-case', case, '-partition', part,
                   '-fsi_assembly_report', '-solver_report']
        if coo:
            command.append('-fsi_coo')
        command.extend(['-fsi_threads', threads])
        if not residual_coo:
            command.extend(['-fsi_residual_coo', 'false'])
        if reference:
            command.extend(['-nonlinear_reuse', 'false'])
        if self.overlap:
            enabled = 'false' if reference else 'true'
            command.extend(['-fsi_overlap', enabled, '-nonlinear_fused_reductions', enabled])
        command.extend(extra)
        text = self.command(command, label, fail)
        evidence = dict(label=label, ranks=ranks, coo=coo, residual_coo=residual_coo,
                        element_threads_per_rank=threads, reference=reference,
                        command=list(map(str, command)), expected_failure=fail, log=label+'.log')
        self.evidence.append(evidence)
        if self.overlap:
            communication = records(text, 'nonlinear_communication')
            if not fail:
                require(communication and all(int(row['overlap']) == int(not reference) and
                        int(row['fused_reductions']) == int(not reference) for row in communication),
                        'Requested overlap/reduction execution path was not used')
            evidence['communication'] = communication
        plans = records(text, 'fsi_assembly_plan')
        require(len(plans) == 1, 'The fixed assembly plan must be reported once on rank zero')
        plan = plans[0]
        require(int(plan['coo']) == int(coo), 'Requested assembly backend was not used')
        require(int(plan['cells']) > 0 and 0 <= int(plan['interface_cells']) <= int(plan['cells']),
                'Invalid assembly cell counts')
        entries, value_bytes = int(plan['coo_entries']), int(plan['coo_value_bytes'])
        require((entries > 0 and value_bytes >= 8*entries) if coo else entries == value_bytes == 0,
                'Invalid COO value buffer report')
        timers = [float(v) for k, v in plan.items() if k.endswith('_seconds')]
        require(timers and all(math.isfinite(v) and v >= 0 for v in timers), 'Invalid assembly setup timing')
        executions = records(text, 'fsi_execution_plan')
        require(len(executions) == 1, 'Missing or duplicated execution plan')
        execution = executions[0]
        require(int(execution['threads_requested']) == threads and
                int(execution['residual_coo']) == int(residual_coo), 'Requested execution path was not used')
        size, largest = (int(execution[key]) for key in ('residual_value_bytes', 'residual_value_bytes_max'))
        require((0 < largest <= size) if residual_coo else size == largest == 0,
                'Invalid residual COO buffer report')
        require(int(execution['batch_cells']) > 1 if threads > 1 else int(execution['batch_cells']) == 1,
                'Unexpected local kernel batch mode')
        compact, fallback = (int(execution[key]) for key in ('aij_block_cells', 'aij_dense_fallback_cells'))
        require(compact == (0 if coo else int(plan['cells'])) and fallback == 0,
                'Expected compact physical-block AIJ insertion for the supported interface aliases')
        runs = coo and '-fsi_coo_runs' not in extra
        require(int(execution['coo_runs']) == int(runs), 'Requested COO scatter path was not used')
        segments, contributions, storage = (int(execution[k]) for k in
            ('coo_segments', 'coo_contributions', 'coo_map_bytes'))
        require((0 < segments <= contributions) if runs else segments == 0, 'Invalid COO segment count')
        require(storage > 0 if coo else storage == 0, 'Invalid COO scatter storage')
        evidence['execution_plan'] = execution
        evidence['solver_sessions'] = check_reuse(text, reference)
        if fail:
            require('status=success' not in text and not output.exists()
                    and not list(self.work.glob(label+'_rank*.vtu')), 'Failed solve published physical output')
            return {}, [], text
        require(text.count('status=success') == 1, 'Missing or duplicate success marker')
        reports = records(text, 'solver_report')
        steps = text.count('fsi_step=')
        require(steps > 0 and len(reports) >= steps, 'Missing successful nonlinear solve reports')
        require(all(int(r['snes_reason']) > 0 and int(r['ksp_reason']) > 0 for r in reports),
                'Unconverged solve reported as successful')
        evidence['iteration_trajectory'] = solver_trajectory(text)
        evidence['matrix_trajectory'] = matrix_trajectory(text)
        history = self.work/(label+'.csv')
        if '-restart' in extra:
            prefix = label+'_restart'
            found = [p for p in self.work.glob(prefix+'*.csv') if p.stem[len(prefix):].isdigit()]
            require(len(found) == 1, 'Missing or ambiguous restart history')
            history = found[0]
        with history.open() as stream:
            rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
        require(len(rows) == steps, 'History does not match accepted steps')
        for row in rows:
            require(all(map(math.isfinite, row.values())), 'Nonfinite accepted history')
            require(abs(row['evaluation_body_balance']) < 2e-9 and abs(row['evaluation_power_balance']) < 2e-9,
                    'Accepted force or power balance failed')
            require(min(v for k, v in row.items() if k.endswith('_j')) > 0, 'Accepted invalid geometry')
        elastic = cfg['fsi'].get('body', 'rigid') == 'elastic'
        return owned_fields(output, ranks, elastic), rows, text


def parity(run, cfg, label, ranks=(1, 2), jacobian=False, threaded=True):
    observations, diagnostics = {}, []
    reference = None
    for count in ranks:
        pair = []
        for coo in (False, True):
            name = f'{label}-r{count}-'+('coo' if coo else 'values')
            extra = ['-snes_test_jacobian'] if jacobian and count == 2 else []
            fields, rows, text = run.solve(name, cfg, count, coo, extra)
            iterations, matrices = solver_trajectory(text), matrix_trajectory(text)
            pair.append((fields, rows, iterations, matrices))
            observations[count, coo] = (fields, rows, name)
            if reference is None:
                reference = fields, rows, iterations
            require(iterations == reference[2],
                    f'{name}: Newton/Krylov trajectory changed: {iterations} versus {reference[2]}')
            diagnostics.append(dict(label=name, field_difference=compare_fields(reference[0], fields),
                                    history_difference=compare_histories(reference[1], rows),
                                    iteration_trajectory=iterations, matrix_trajectory=matrices,
                                    solver_sessions=check_reuse(text, not coo)))
            if extra:
                ratios = list(map(float, re.findall(r'\|\|J - Jfd\|\|_F/\|\|J\|\|_F\s*=\s*([\deE.+-]+)', text)))
                require(ratios and all(math.isfinite(v) for v in ratios) and max(ratios) < 1e-6,
                        'Full reduced FSI Jacobian differs from independent global finite differences')
                diagnostics[-1]['jacobian_relative_difference'] = max(ratios)
        compare_fields(pair[0][0], pair[1][0])
        require(pair[0][3] == pair[1][3],
                f'{label} r{count}: default AIJ and COO matrix sizes differ: {pair[0][3]} versus {pair[1][3]}')
        if threaded and run.threads > 1 and count == 2:
            name = f'{label}-r{count}-threaded-values'
            fields, rows, text = run.solve(name, cfg, count, reference=False)
            iterations, matrices = solver_trajectory(text), matrix_trajectory(text)
            require(iterations == pair[0][2] and matrices == pair[0][3],
                    'Threaded AIJ changed solver iterations or matrix size')
            diagnostics.append(dict(label=name, field_difference=compare_fields(pair[0][0], fields),
                                    history_difference=compare_histories(pair[0][1], rows),
                                    iteration_trajectory=iterations, matrix_trajectory=matrices,
                                    solver_sessions=check_reuse(text, False)))
    return observations, diagnostics


def batch_failures(run, cfg):
    """Second-batch rank-local faults join workers and drain or discard prior work."""
    attempted = copy.deepcopy(cfg)
    attempted['fsi'].update(steps=1, dt=.008, output_interval=1)
    attempted['time_control'] = dict(step_sizes=[.008], max_retries=2,
                                     minimum_dt=1e-6, reduction=.5)
    replay = copy.deepcopy(attempted)
    replay['fsi']['dt'] = .004
    replay['time_control']['step_sizes'] = [.004]
    stop = ['-stop_after', 1]
    expected, accepted, expected_text = run.solve('batch-replay', replay, 2, False, stop)
    result = []
    previous_timeout = run.timeout
    run.timeout = 60  # A barrier regression must fail promptly, not hang the suite.
    try:
        # Keep four faults, but cover both partial COO buffers and ordinary
        # matrix/vector insertion stashes before a rejected or fatal batch.
        for mode, coo, residual_coo in (('worker', True, True), ('insert', False, False)):
            fields, rows, text = run.solve('batch-'+mode, attempted, 2, coo,
                [*stop, '-verify_fsi_batch_failure', mode], reference=False, residual_coo=residual_coo)
            check_batch_injection(text, mode)
            require(text.count('step_retry=') == 1 and len(rows) == 1
                    and abs(rows[0]['accepted_dt']-.004) < 1e-15,
                    f'{mode}: one injected rejection did not cut back exactly once')
            require(solver_trajectory(text) == solver_trajectory(expected_text),
                    f'{mode}: batch recovery changed accepted-grid solver iterations')
            result.append(dict(mode=mode, coo=coo, residual_coo=residual_coo, batch=1,
                               retries=1, field_difference=compare_fields(expected, fields),
                               history_difference=compare_histories(accepted, rows),
                               iteration_trajectory=solver_trajectory(text)))
        for mode, coo in (('worker_fatal', False), ('insert_fatal', True)):
            _, _, text = run.solve('batch-'+mode, attempted, 2, coo,
                [*stop, '-verify_fsi_batch_failure', mode], reference=False,
                fail='Injected fatal FSI batch failure')
            check_batch_injection(text, mode)
            require('step_retry=' not in text and 'fsi_step=' not in text,
                    f'{mode}: fatal batch failure was retried or published an accepted step')
            result.append(dict(mode=mode, coo=coo, residual_coo=True, batch=1, expected_fatal=True))
    finally:
        run.timeout = previous_timeout
    return result


def split_blocks(run, cfg, common):
    """Check M5 using the actual constrained RCR solve, including retained time steps."""
    cfg = copy.deepcopy(cfg)
    cfg['fsi'].update(steps=8, output_interval=8)
    base, history, _ = run.solve('split-reference', cfg, 2, True, common)
    split = common + ('-fsi_matnest 5 -fsi_matnest_check true -eon_outer true '
                      '-eon_outer_spmv true -eon_outer_reuse true -nonlinear_krylov_spmm true '
                      '-eon_velocity_inverse_refresh_interval 1 -eon_velocity_refresh_interval 5 '
                      '-eon_coupling_refresh_interval 3 -eon_pp_refresh_interval 2 '
                      '-eon_up_refresh_interval 1 -eon_pu_refresh_interval 2 '
                      '-eon_su_refresh_interval 4 -eon_as_refresh_interval 5').split()
    run.solve('split-inconsistent', cfg, 2, True, split + ['-eon_up_max_age', '-1'],
              fail='M5 requires consistent refresh periods')
    evidence = {}
    for adaptive in (False, True):
        label = 'split-adaptive' if adaptive else 'split-periods'
        opts = split.copy()
        if adaptive:
            opts += ('-eon_velocity_refresh_tolerance 1e10 -eon_velocity_max_age 6 '
                     '-eon_velocity_inverse_refresh_tolerance 1e10 -eon_velocity_inverse_max_age 3 '
                     '-eon_pressure_refresh_tolerance 1e10 -eon_pressure_max_age 4 '
                     '-eon_solid_refresh_tolerance 1e10 -eon_solid_max_age 5 '
                     '-eon_ale_refresh_tolerance 1e10 -eon_ale_max_age 6 '
                     '-eon_pp_refresh_tolerance 1e10 -eon_pp_max_age 6 '
                     '-eon_coupling_refresh_tolerance 1e10 -eon_coupling_max_age 6').split()
        fields, accepted, text = run.solve(label, cfg, 2, True, opts)
        gates, events = records(text, 'linear_residual'), records(text, 'nest_coo')
        pc, products = records(text, 'nest_refresh'), records(text, 'nest_product')
        updates = records(text, 'nest_update')
        require(len(gates) == len(events) == len(pc) == len(updates) == len(products) > 8,
                'Incomplete split solver trace')
        require(all(g['A'] == g['P'] == 'nest' and float(g['ratio']) <= 1 for g in gates),
                'M5 lost the operator pair or true residual gate')
        require(all(u['direct'] == '1' and u['leaves'] == '16' and 0 <= float(u['check']) <= 1e-11
                    for u in updates), 'Split multiply disagrees with PETSc')
        require(all(r['mask'] == '65535' and r['root_aij'] == '0' for r in events),
                'Stale tangent or monolithic AIJ write')
        require(all(int(p['halos']) == int(p['spmv']) + int(p['spmm']) for p in products)
                and int(products[-1]['spmv']) > 0 and int(products[-1]['spmm']) > 0,
                'Missing fused halo, SpMV or H4 product')
        periods = [5, 1, 3, 3, 2, 2, 3, 3, 4, 3, 3, 3, 3, 3, 5, 4, 1, 2]
        caps = [6] * 18
        caps[10], caps[16], caps[17] = 5, 3, 4
        age = 0
        seen = 0
        for event, refresh in zip(events, pc):
            require(event['parent'] == refresh['parent'], 'Split parent mismatch')
            if refresh['parent'] == '1':
                age = 0
                expected = (1 << 18) - 1
            else:
                age += 1
                expected = sum(1 << i for i, interval in enumerate(caps if adaptive else periods)
                               if age % interval == 0)
                seen |= int(refresh['mask'])
            require(int(refresh['mask']) == expected, f'Unexpected M5 update at age {age}, {refresh}')
        require(seen == (1 << 18) - 1, 'Some independently scheduled blocks were never updated')
        evidence[label] = dict(field_difference=compare_fields(base, fields),
                               history_difference=compare_histories(history, accepted))
    return evidence


def native_blocks(run, original):
    """Constrained RCR tangent, pressure ports, independent updates and deferred AIJ."""
    cfg = copy.deepcopy(original)
    cfg.pop('time_control', None)
    cfg['fsi'].update(steps=5, dt=.002, output_interval=5)
    common = ('-ksp_type fgmres -ksp_pc_side right -ksp_norm_type unpreconditioned '
              '-ksp_rtol 1e-9 -ksp_atol 1e-15 -ksp_max_it 320 -ksp_gmres_restart 90 '
              '-nonlinear_true_residual true -nonlinear_adaptive_pc true '
              '-nonlinear_pc_max_reuse 8 -nonlinear_pc_probe_interval 8 -nonlinear_pc_iteration_growth 40 '
              '-nonlinear_krylov_predict true -nonlinear_krylov_history 4 -nonlinear_krylov_batched true '
              '-nonlinear_krylov_retain_on_refresh true -nonlinear_krylov_gram true '
              '-nonlinear_inexact_newton true -nonlinear_forcing_guard true '
              '-nonlinear_forcing_initial .001 -nonlinear_forcing_max .01 '
              '-pc_recipe physics -pc_plan_schur_approx nodal_trace -pc_trace_compact true '
              '-pc_trace_response impedance -pc_trace_impedance .04 -pc_trace_direct true -pc_trace_sparse true '
              '-fieldsplit_solid_pc_type asm -fieldsplit_solid_pc_asm_overlap 2 '
              '-fieldsplit_solid_sub_pc_type icc -fieldsplit_solid_sub_pc_factor_levels 3 '
              '-fieldsplit_mesh_pc_type asm -fieldsplit_mesh_sub_pc_type icc '
              '-fieldsplit_fluid_fieldsplit_velocity_pc_type bjacobi '
              '-fieldsplit_fluid_fieldsplit_velocity_sub_pc_type ilu '
              '-fieldsplit_fluid_fieldsplit_pressure_pc_type bjacobi '
              '-fieldsplit_fluid_fieldsplit_pressure_sub_pc_type lu '
              '-linear_report -nonlinear_correction_report true -fsi_matnest_report true '
              '-eon_refresh_report true -eon_pressure_refresh_interval 2 '
              '-eon_solid_refresh_interval 3 -eon_ale_refresh_interval 4').split()
    run.solve('native-no-coo', cfg, 2, False, common + ['-fsi_matnest', '3'],
              fail='Native MatNest requires -fsi_coo true', reference=False)
    run.solve('native-invalid-product', cfg, 2, True,
              common + ['-fsi_matnest', '4', '-nonlinear_krylov_spmm', 'true'],
              fail='Invalid FSI MatNest mode, PC recipe or AIJ-only product')
    baseline, history, _ = run.solve('native-reference', cfg, 2, True, common)
    checks = split_blocks(run, cfg, common)
    for mode, audit, velocity in [(3, True, False), (4, True, False), (4, False, False), (3, False, True)]:
        label = 'native-{}-{}-{}'.format(mode, int(audit), int(velocity))
        opts = common + ['-fsi_matnest', str(mode), '-fsi_matnest_check', str(audit).lower(),
                         '-eon_velocity_refresh_interval', str(int(velocity))]
        fields, rows, log = run.solve(label, cfg, 2, True, opts)
        gates, events = records(log, 'linear_residual'), records(log, 'nest_coo')
        updates = records(log, 'nest_update')
        require(len(gates) == len(events) > 4 and updates, 'Missing native corrections')
        require(all(e['conversion'] == '0' and 0 <= float(e['check']) <= 1e-11 for e in updates),
                'Native operator failed constrained AIJ verification')
        require(all(float(g['ratio']) <= 1 and g['history'] == '4' and g['forcing'] == '1'
                    and (g['A'], g['P']) == (('mpiaij','nest') if mode == 3 else ('nest','mpiaij'))
                    for g in gates), 'Failed H4/EW solve or unexpected matrix path')
        kinds = {}
        for event in records(log, 'selective_refresh'):
            kinds.setdefault(event['correction'], set()).add(event['kind'])
        require({'pressure', 'solid', 'ale'} <= set.union(*kinds.values()), 'Missing independent update')
        skipped = 0
        for event in events:
            refresh = kinds.get(event['correction'], set())
            full = event['parent'] == '1'
            require(full == ('parent' in refresh), 'Parent generations disagree')
            expected = 4095 if full or mode == 4 else (
                (15 if 'pressure' in refresh else 0) | (128 if 'solid' in refresh else 0) |
                (2048 if 'ale' in refresh else 0) | (1 if velocity else 0))
            require(int(event['mask']) == expected, 'Published the wrong native leaves')
            if velocity and not full:
                require('velocity' in refresh, 'Lost velocity PC update')
            if event['root_aij'] == '0':
                require(mode == 4 and not audit and not full, 'Stale AIJ reference')
                skipped += 1
        if mode == 3 and not velocity:
            require(any(e['mask'] == '0' for e in events), 'No unchanged PC generation was retained')
        require(mode != 4 or audit or skipped, 'Always assembled the redundant AIJ')
        checks[label] = dict(deferred=skipped, field_difference=compare_fields(baseline, fields),
                             history_difference=compare_histories(history, rows))
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=1, help='Element threads per rank for optimized execution paths')
    parser.add_argument('--overlap', action='store_true',
                        help='Compare owned/halo overlap and fused reductions against the ordinary reference')
    args = parser.parse_args()
    if not 1 <= args.threads <= 256:
        parser.error('threads must be between 1 and 256')
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    runners, report = [], {}

    for body in ('rigid', 'shared-elastic', 'dual-neo'):
        directory = work/body
        cfg = json.loads(generate(directory).read_text())
        if body == 'rigid':
            cfg['fsi'] = dict(body='rigid', mass=2., damping=.3, stiffness=5., pressure=1.)
            cfg['solver'].pop('fields', None)
        elif body == 'shared-elastic':
            cfg['fsi'].pop('domains')
        else:
            cfg['fsi'].update(material='neo_hookean', pressure=2.)
        cfg['fsi'].update(dt=.01, steps=3, output_interval=1, stabilization_tau=.05)
        cfg['time'] = dict(scheme='generalized_alpha', rho_infinity=.5)
        cfg['time_control'] = dict(step_sizes=[.008, .012, .01])
        run = AssemblyRunner(args.executable, args.mpiexec, directory, threads=args.threads, overlap=args.overlap)
        runners.append(run)
        observations, report[body] = parity(run, cfg, body)
        if body == 'dual-neo':
            # Mixed widths and interface elimination with fresh and reused solver sessions.
            for coo in (False, True):
                expected, history, stem = observations[2, coo]
                fields, rows, text = run.solve(stem+'-vbr', cfg, 2, coo, [
                    '-eon_matrix_format', 'vbr', '-eon_matrix_report',
                    '-ksp_type', 'fgmres', '-ksp_rtol', '1e-11', '-ksp_atol', '1e-14',
                    '-nonlinear_true_residual'])
                require(any(r['format'] == 'vbr' for r in records(text, 'eon_matrix')),
                        'Missing VBR selection')
                require(any(int(r['linear_iterations']) > 0 for r in records(text, 'solver_report')),
                        'VBR test did not iterate')
                report[body].append(dict(label=stem+'-vbr',
                    field_difference=compare_fields(expected, fields),
                    history_difference=compare_histories(history, rows),
                    iteration_trajectory=solver_trajectory(text)))
        if body == 'shared-elastic':
            for ranks in (1, 2):
                expected, history, stem = observations[ranks, True]
                original = (directory/(stem+'.log')).read_text()
                fields, rows, text = run.solve(f'scalar-coo-r{ranks}', cfg, ranks, True,
                                               ['-fsi_coo_runs', 'false'])
                packed, scalar = (records(log, 'fsi_execution_plan')[0] for log in (original, text))
                require(packed['coo_contributions'] == scalar['coo_contributions'] and
                        int(packed['coo_map_bytes']) < int(scalar['coo_map_bytes']),
                        'COO segments must compress the same physical tangent contributions')
                require(matrix_trajectory(text) == matrix_trajectory(original) and
                        solver_trajectory(text) == solver_trajectory(original),
                        'Segmented COO changed sparsity or nonlinear/linear iterations')
                report[body].append(dict(label=f'scalar-coo-r{ranks}',
                    field_difference=compare_fields(expected, fields),
                    history_difference=compare_histories(history, rows)))
        if body == 'rigid':
            expected = owned_fields(directory/'rigid-r2-values_step1.vtu', 2, False)
            for coo in (False, True):
                fields, rows, _ = run.solve('rigid-fd' if coo else 'rigid-fd-values', cfg, 2, coo,
                                            ['-fsi_fd_tangent', '-stop_after', 1])
                report['finite-difference-reference' if coo else 'finite-difference-default'] = dict(
                    field_difference=compare_fields(expected, fields),
                    history_difference=compare_histories(observations[2, False][1][:1], rows))
            if run.threads > 1:
                # 162 fluid tetrahedra give both ranks more than one 64-cell
                # batch; the original n=2 rigid fixture cannot exercise reuse
                # of the team or partially assembled preceding batches.
                failure_directory = work/'batch-failures'
                generate(failure_directory, n=3)
                failure_run = AssemblyRunner(args.executable, args.mpiexec, failure_directory,
                                             threads=args.threads, overlap=args.overlap)
                runners.append(failure_run)
                report['batch-failures'] = batch_failures(failure_run, cfg)

    directory = work/'moving-port'
    cfg, geometry = circular_case(directory, (1., 0., 0.), (0., 0., 0.))
    cfg['fsi'].update(steps=3, output_interval=1)
    cfg['time'] = dict(scheme='generalized_alpha', rho_infinity=.5)
    cfg['time_control'] = dict(step_sizes=[.015, .013, .017])
    run = AssemblyRunner(args.executable, args.mpiexec, directory, threads=args.threads, overlap=args.overlap,
                         interface_area=geometry['interface_area'])
    runners.append(run)
    observations, report['moving-port'] = parity(run, cfg, 'moving', jacobian=True)
    model = cfg['fsi']['domains']['rcr_outlet']
    for count, coo in observations:
        fields, rows, name = observations[count, coo]
        check_rcr_history(run, name, model, rows)
        area, flow, original_area, _ = cap(directory, fields, model['tag'], (1., 0., 0.))
        require(abs(area/original_area-1) > 1e-6 and abs(flow-rows[-1]['endpoint_rcr_flow']) < 2e-12,
                'Moving outlet or independently reconstructed current flux was not exercised')
        verify_volume_rates(rows[0]['endpoint_volume'], rows[1:])

    # Checkpoint state is independent of sparse assembly representation, in both directions.
    report['restart'] = []
    for source_coo in (False, True):
        label = 'restart-from-'+('coo' if source_coo else 'values')
        checkpoint = directory/(label+'-checkpoint')
        run.solve(label+'-seed', cfg, 2, source_coo, ['-checkpoint', checkpoint, '-stop_after', 1])
        fields, tail, text = run.solve(label, cfg, 2, not source_coo, ['-restart', checkpoint])
        reference, rows, reference_name = observations[2, False]
        iterations = solver_trajectory(text)
        require(iterations == solver_trajectory((directory/(reference_name+'.log')).read_text())[1:],
                'Cross-backend restart changed Newton/Krylov iterations')
        report['restart'].append(dict(source_coo=source_coo, field_difference=compare_fields(reference, fields),
                                     history_difference=compare_histories(rows[1:], tail),
                                     iteration_trajectory=iterations))
        check_rcr_history(run, label, model, tail, restart=1)

    # Keep the same geometry but restore the fixed-port constraints and coupling path.
    fixed = copy.deepcopy(cfg)
    domains = fixed['fsi']['domains']
    del domains['rcr_outlet']['moving_plane_axis']
    for key, tag in [('mesh_constraints', model['tag']), ('solid_constraints', 12)]:
        next(c for c in domains[key] if c['tag'] == tag)['components'] = [0, 1, 2]
    report['native-blocks'] = native_blocks(run, fixed)
    fixed_observations, report['fixed-port'] = parity(run, fixed, 'fixed', ranks=(2,), threaded=False)
    for fields, rows, name in fixed_observations.values():
        check_rcr_history(run, name, domains['rcr_outlet'], rows)

    # A real nonlinear cutback must reset the COO buffer and all time/circuit histories.
    retried = copy.deepcopy(cfg)
    retried['fsi'].update(dt=.10)
    retried['fsi']['inlet']['flow_rate'].update(mean=.12, amplitude=.03)
    retried['time_control'] = dict(step_sizes=[.004, .004, .10])
    checkpoint = directory/'retry-checkpoint'
    _, seed, _ = run.solve('retry-seed', retried, 2, True, ['-checkpoint', checkpoint, '-stop_after', 2])
    retried['time_control'].update(max_retries=18, minimum_dt=1e-10, reduction=.5)
    fields, rows, text = run.solve('retry-coo', retried, 2, True,
                                 ['-restart', checkpoint, '-snes_max_it', 3, '-stop_after', 3])
    require(len(rows) == 1 and 'step_retry=' in text and rows[0]['accepted_dt'] < .10,
            'Expected a real rejected nonlinear step before COO recovery')
    verify_volume_rates(seed[-1]['endpoint_volume'], rows)
    check_rcr_history(run, 'retry-coo', model, rows, restart=2)
    retried['time_control']['step_sizes'] = [.004, .004, rows[0]['accepted_dt']]
    replay, trajectory, replay_text = run.solve('retry-values-replay', retried, 2, False, ['-stop_after', 3])
    require(solver_trajectory(text) == solver_trajectory(replay_text)[-1:],
            'Recovered retry changed Newton/Krylov iterations relative to accepted-grid replay')
    report['retry'] = dict(retries=text.count('step_retry='), accepted_dt=rows[0]['accepted_dt'],
                           field_difference=compare_fields(replay, fields),
                           history_difference=compare_histories(trajectory[-1:], rows),
                           iteration_trajectory=solver_trajectory(text))

    # A failed solve cannot publish a partial field or replace its accepted checkpoint.
    digest = lambda: {str(p.relative_to(checkpoint)): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in checkpoint.rglob('*') if p.is_file()}
    before = digest()
    failed = copy.deepcopy(cfg)
    failed['fsi']['dt'] = .10
    failed['fsi']['inlet']['flow_rate'].update(mean=.12, amplitude=.03)
    failed['time_control'] = dict(step_sizes=[.004, .004, .10])
    run.solve('failed-coo', failed, 2, True,
              ['-restart', checkpoint, '-checkpoint', checkpoint, '-snes_max_it', 0], fail='retries exhausted')
    require(before and digest() == before, 'Failed COO solve changed the accepted checkpoint')

    for option in (['-fsi_coo'], ['-fsi_coo_runs', 'false'], ['-fsi_threads', 1], ['-fsi_residual_coo', 'false']):
        run.command([run.exe, '-case', ROOT/'cases/fluid/stokes.yaml', *option],
                    'unsupported-fluid-'+option[0][1:], fail='require the monolithic FSI problem')

    report['element_threads_per_rank'] = args.threads
    report['overlap_comparison'] = args.overlap
    report['commands'] = [entry for runner in runners for entry in runner.evidence]
    report['executable_sha256'] = hashlib.sha256(Path(args.executable).read_bytes()).hexdigest()
    (work/'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(f'PASS: FSI sparse assembly, {args.threads} threads, solver reuse, MPI, ports, Jacobian, restart and cutback; '
          f'{len(report["commands"])} solves')


if __name__ == '__main__':
    main()
