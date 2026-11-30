"""Validate the measured single-owner GAMG coarse layout for each frozen tube."""
import math
from tube_protocol import records


EXPERIMENT='single-rank-v1'
# Rows were measured on the original field splits before testing Telescope.
# The respective baselines are A20 at 4 ranks, B20 at 32 and C4 at 64.
COARSE_FIELDS = (
    'fieldsplit_fluid_fieldsplit_velocity_mg_coarse_',
    'fieldsplit_fluid_fieldsplit_pressure_mg_coarse_',
    'fieldsplit_solid_mg_coarse_',
    'fieldsplit_mesh_mg_coarse_',
)
COARSE_ROWS = {4: (8, 5, 8, 18), 32: (42, 12, 39, 10), 64: (11, 3, 14, 50)}


COARSE_KRYLOV = {'ksp_type': 'gmres', 'pc_type': 'jacobi', 'ksp_rtol': '1e-10',
                 'ksp_max_it': '200', 'ksp_norm_type': 'unpreconditioned'}


def solver_flags(ranks):
    flags = []
    wrapper = {'ksp_type': 'preonly', 'ksp_norm_type': 'none', 'pc_type': 'telescope',
               'pc_telescope_reduction_factor': str(ranks), 'pc_telescope_ignore_dm': 'true'}
    for prefix in COARSE_FIELDS:
        for key, value in wrapper.items():
            flags.extend(['-' + prefix + key, value])
        for key, value in COARSE_KRYLOV.items():
            flags.extend(['-' + prefix + 'telescope_' + key, value])
    return flags


def coarse_receipt(log, ranks, steps, wrapped, effective_options):
    """Verify ownership, actual inner options, and the final coarse solve on each step."""
    if ranks not in COARSE_ROWS:
        raise ValueError('Undeclared GAMG coarse layout')
    parents = ('preonly', 'telescope') if wrapped else ('gmres', 'jacobi')
    result = {}
    for prefix, rows in zip(COARSE_FIELDS, COARSE_ROWS[ranks]):
        inner_prefix = '-' + prefix + ('telescope_' if wrapped else '')
        for key, expected in COARSE_KRYLOV.items():
            if effective_options.get(inner_prefix + key) != expected:
                raise ValueError('Unexpected effective coarse Krylov option: ' + inner_prefix + key)
        result[prefix] = dict(rows=rows, owner=0, krylov_communicator=1 if wrapped else ranks,
                              last_iterations=[], last_reported_norms=[], last_ksp_reasons=[])
    # Synchronized solver_node records follow their solver_report. Check each
    # step individually so a duplicate tree cannot stand in for a missing one.
    reports = ('\n' + log).split('\nsolver_report ')
    if len(reports) != steps + 1:
        raise ValueError('Incomplete set of coarse solver reports')
    for step, report in enumerate(reports[1:], 1):
        header, _, body = report.partition('\n')
        if int(records(['solver_report ' + header], 'solver_report ')[0]['step']) != step:
            raise ValueError('Unexpected step in coarse solver report')
        nodes = records(body.splitlines(), 'solver_node ')
        for prefix, field in result.items():
            rows = field['rows']
            parent = [node for node in nodes if node['prefix'] == prefix]
            if sorted(int(node['rank']) for node in parent) != list(range(ranks)):
                raise ValueError('Missing coarse parent on an active rank: ' + prefix)
            for node in parent:
                if (int(node['comm_size']) != ranks or (node['ksp'], node['pc']) != parents or
                        int(node['ksp_reason']) <= 0 or int(node['pc_reason']) != 0 or
                        int(node['operator_rows']) != rows or
                        int(node['operator_local_rows']) != (rows if int(node['rank']) == 0 else 0)):
                    raise ValueError('Field coarse solver or ownership changed: ' + prefix)
            if wrapped:
                inner = [node for node in nodes if node['prefix'] == prefix + 'telescope_']
            else:
                inner = [node for node in parent if int(node['rank']) == 0]
            if len(inner) != 1:
                raise ValueError('Missing or duplicate effective coarse Krylov solve: ' + prefix)
            node = inner[0]
            iterations = int(node['last_iterations'])
            norm = float(node['reported_norm'])
            reason = int(node['ksp_reason'])
            if (int(node['rank']) != 0 or int(node['comm_size']) != field['krylov_communicator'] or
                    (node['ksp'], node['pc']) != ('gmres', 'jacobi') or int(node['norm_type']) != 2 or
                    int(node['operator_local_rows']) != rows or int(node['operator_rows']) != rows or
                    int(node['pc_reason']) != 0 or reason not in (2, 3) or not 0 <= iterations <= 200 or
                    not math.isfinite(norm) or norm < 0):
                raise ValueError('Effective coarse GMRES/Jacobi differs from the qualified solver: ' + prefix)
            field['last_iterations'].append(iterations)
            field['last_reported_norms'].append(norm)
            field['last_ksp_reasons'].append(reason)
    return result

def measured_receipt(log, ranks, steps, child_pc='jacobi'):
    """Verify actual operators and effective solver calls for this run's four field GAMGs."""
    generations = {}
    for report in records(log.splitlines(), 'physics_coarse '):
        if report.get('policy') == 'measured_single_owner':
            generations.setdefault(report['prefix'], []).append(report)
    if set(generations) != set(COARSE_FIELDS):
        raise ValueError('Missing or unexpected measured field GAMG decision')
    reports = ('\n' + log).split('\nsolver_report ')
    if len(reports) != steps + 1:
        raise ValueError('Missing per-step solver tree')
    result = {field: [] for field in COARSE_FIELDS}
    latest = {}
    for step, report in enumerate(reports[1:], 1):
        # Setup decisions for step j precede its report header, possibly after
        # the preceding step's tree. Unchanged hierarchies retain their decision.
        new = {row['prefix']:row for row in records(reports[step-1].splitlines(),'physics_coarse ')
               if row.get('policy') == 'measured_single_owner'}
        latest.update(new)
        header, _, body = report.partition('\n')
        if int(records(['solver_report ' + header], 'solver_report ')[0]['step']) != step:
            raise ValueError('Nonconsecutive measured solver reports')
        nodes = records(body.splitlines(), 'solver_node ')
        for field in COARSE_FIELDS:
            parent = sorted((n for n in nodes if n['prefix'] == field), key=lambda n: int(n['rank']))
            if [int(n['rank']) for n in parent] != list(range(ranks)):
                raise ValueError('Incomplete parent communicator: ' + field)
            rows = int(parent[0]['operator_rows'])
            owned = [int(n['operator_local_rows']) for n in parent]
            owners = [rank for rank,n in enumerate(owned) if n]
            if rows <= 0 or any(n < 0 for n in owned) or sum(owned) != rows:
                raise ValueError('Invalid actual coarse operator row layout: ' + field)
            wrapped = parent[0]['pc'] == 'telescope'
            parent_type = ('preonly', 'telescope') if wrapped else ('gmres', 'jacobi')
            if any((n['ksp'], n['pc']) != parent_type or int(n['comm_size']) != ranks
                   or int(n['operator_rows']) != rows or int(n['operator_columns']) != rows
                   or int(n['ksp_reason']) <= 0 or int(n['pc_reason']) != 0
                   or int(n['measured_calls']) <= 0 for n in parent):
                raise ValueError('Parent solver or application count mismatch: ' + field)
            decision = latest.get(field)
            if (not decision or int(decision['rows']) != rows or int(decision['parents']) != ranks
                    or int(decision['owners']) != len(owners) or int(decision['owner']) != owners[-1]
                    or decision['decision'] != ('reduce' if wrapped else 'retain')
                    or (decision['reason'] == 'eligible') != wrapped):
                raise ValueError('Actual solver differs from the live coarse decision: ' + field)
            calls = int(parent[0]['measured_calls'])
            if (any(int(n['measured_calls']) != calls or int(n['verified_child_calls'])+int(n['retained_coarse_calls'])!=calls
                    or int(n['verified_child_calls'])!=int(parent[0]['verified_child_calls']) for n in parent)
                    or (field not in new and result[field] and calls <= result[field][-1]['calls'])):
                raise ValueError('Missing measured parent solve on this step: ' + field)
            child = [n for n in nodes if n['prefix'] == field+'telescope_']
            if wrapped:
                if (len(owners) != 1 or len(child) != 1 or int(child[0]['comm_size']) != 1
                        or int(child[0]['operator_local_rows']) != rows
                        or int(child[0]['operator_rows']) != rows or int(child[0]['operator_columns']) != rows
                        or not 0 < int(child[0]['measured_calls']) <= int(parent[0]['verified_child_calls'])
                        or any(int(n['verified_child_calls'])<=0 for n in parent)):
                    raise ValueError('Inconsistent parent and child solves: ' + field)
            elif child:
                raise ValueError('Unexpected reduced child: ' + field)
            expected_pc = child_pc if wrapped else 'jacobi'
            if decision.get('child_pc','jacobi') != expected_pc:
                raise ValueError('Requested child preconditioner differs from the decision: ' + field)
            effective = child or parent
            for n in effective:
                if ((n['ksp'],n['pc']) != ('gmres',expected_pc) or int(n['norm_type']) != 2
                        or float(n['rtol']) != 1e-10 or int(n['max_it']) != 200
                        or not 0 <= int(n['last_iterations']) <= 200 or int(n['ksp_reason']) not in (2,3)
                        or int(n['pc_reason']) or not math.isfinite(float(n['reported_norm']))
                        or float(n['reported_norm']) < 0
                        or any(not math.isfinite(float(n[k])) or float(n[k]) <= 0
                               or float(n[k]) != float(parent[0][k]) for k in ('atol','dtol'))):
                    raise ValueError('Invalid effective coarse solve: ' + field)
            result[field].append(dict(rows=rows,owned=owned,effective_pc=effective[0]['pc'],last_iterations=int(effective[0]['last_iterations']),child_rank=int(child[0]['rank']) if child else None,
                calls=calls,child_generation_calls=int(child[0]['measured_calls']) if wrapped else None,
                verified_child_calls=int(parent[0]['verified_child_calls']),atol=float(effective[0]['atol']),dtol=float(effective[0]['dtol'])))
    if child_pc == 'lu' and not any(
            step['effective_pc']=='lu' and step['child_rank'] is not None and step['verified_child_calls']>0
            for field in result.values() for step in field):
        raise ValueError('Candidate had no actual serial LU child solves')
    return dict(generations=generations,steps=result)
