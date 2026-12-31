"""Paired W1 and balanced structural PC experiments. No scheduler calls."""
import math
import sys

import pack_study as pack
from pack_study import BASE, CONTROL, code_for, placement
from bipn_study import execute, compress_trace
from matrix_batch import ROOT, label, save
from matrix_plan import GRID, require
from summarize import rows

LAYOUT = 'P64T2'
METHODS = ['PackSolo', 'V', 'W1', 'W2', 'W4', 'VW1', 'VW2', 'VW4', 'VW1half']
ARMS = METHODS + ['Fixed', 'Adaptive', 'W1Adaptive', 'VW1Fixed', 'VW1Adaptive',
                  'VW2Adaptive', 'VW4Adaptive']


def settings(g, name):
    require(g in GRID and name in ARMS + ['Audit'], 'unknown wall arm')
    scale = .5 if name == 'VW1half' else 1.
    vel = scale if name.startswith('V') else 0.
    steps = int(name.split('W')[1][0]) if 'W' in name else 0
    return (.25*vel if g == '257' else 0., .5*vel if g == '34' else 0., steps,
            scale if steps else 0., name.endswith(('Fixed','Adaptive')), name.endswith('Adaptive'))


def profile(g, code, n, stage):
    name = code[4:]
    require(code_for(name) == code and (stage == 'audit') == (name == 'Audit'), 'invalid study profile')
    lump, defect, steps, weight, coarse, adaptive = settings(g, name)
    opts = pack.profile(g, BASE, n, 'smoke' if stage == 'audit' else stage)
    if lump:
        opts['-eon_schur_velocity_lump'] = str(lump)
    if defect:
        opts['-eon_schur_velocity_defect'] = str(defect)
    if steps:
        opts.update({'-eon_schur_wall_steps':str(steps), '-eon_schur_wall_omega':'0.4',
                     '-eon_schur_wall_weight':str(weight)})
    if coarse:
        opts.update({'-pc_plan_solid_modes':'coarse', '-eon_solid_coarse_type':'balanced',
                     '-eon_solid_coarse_modes':'geometry', '-eon_solid_coarse_rank':'8',
                     '-eon_solid_coarse_refresh':'periodic', '-eon_solid_coarse_period':'1',
                     '-eon_solid_coarse_packed':'true', '-eon_coarse_report':'true'})
    if adaptive:
        opts.update({'-eon_solid_coarse_adaptive':'true', '-eon_solid_coarse_defect_energy':'0.90',
                     '-eon_solid_coarse_defect_floor':'1e-7'})
    if name == 'Audit':
        opts.update({'-pc_trace_audit_interval':'19' if g=='34' else '13',
                     '-eon_pressure_error_report':'true', '-eon_joint_audit':'defect' if g=='34' else 'lump',
                     '-eon_full_schur_scale':'true', '-eon_full_schur_interval':'1',
                     '-full_schur_pc_asm_overlap':'2' if g=='34' else '1',
                     '-full_schur_sub_pc_type':'ilu', '-full_schur_sub_pc_factor_levels':'3',
                     '-full_schur_sub_pc_factor_mat_ordering_type':'rcm',
                     '-full_schur_ksp_gmres_restart':'128'})
    return opts


def tasks(g, rep):
    return pack.tasks(g, rep, ARMS)


def plan():
    items = [dict(trial=label(w), task=list(w), options=profile(g, w[2], w[3], w[1]))
             for g in GRID for rep in range(4) for w in tasks(g, rep)]
    require(len({r['trial'] for r in items}) == len(items) == len(ARMS)*8, 'invalid plan')
    return items


def evidence(g, lines, name, formal):
    lump, defect, steps, weight, coarse, adaptive = settings(g, name)
    if name == 'Audit' and g == '257':
        # The private replay evaluates two inverse weights per valid reference.
        valid = sum(int(r['valid']) for r in rows(lines, 'joint_reference'))
        replays = list(rows(lines, 'schur_lump'))
        require(len(replays)==2*valid and all(0 <= int(r['adjusted']) <= int(r['total'])
                and int(r['total']) > 0 for r in replays), 'missing private lump actions')
        lines = [line for line in lines if not line.startswith('schur_lump ')]
    rec = pack.evidence(lines, name, formal, (lump, defect, False, False, ''))
    walls = list(rows(lines, 'schur_wall'))
    require(bool(walls) == bool(steps) and all(int(w['nnz']) > 0 and int(w['steps']) == steps and
            float(w['omega']) == .4 and float(w['weight']) == weight for w in walls), 'wrong wall action')
    builds = list(rows(lines, 'solid_coarse'))
    require(bool(builds) == coarse, 'missing or unexpected structural coarse space')
    for r in builds:
        require(int(r['adaptive']) == adaptive and 0 <= int(r['rank']) <= 8 and
                (not int(r['rank']) or int(r['packed'])) and r['amg']=='none', 'wrong structural action')
        if adaptive:
            require(0 <= float(r['defect_coverage']) <= 1.000001 and
                    0 <= float(r['defect_max']) < math.inf and int(r['pool']) >= int(r['rank']),
                    'invalid defect diagnostic')
    ranks = [int(r['rank']) for r in builds]
    require(not coarse or any(ranks), 'unexercised coarse space')
    setup = sum(float(r[k]) for r in builds for k in ('basis_s','factor_s','pack_s'))
    rec.update(wall_steps=steps, wall_weight=weight, wall_builds=len(walls),
               wall_nnz=max([int(w['nnz']) for w in walls] or [0]),
               coarse_builds=len(builds), coarse_setup_s=setup, coarse_rank_max=max(ranks or [0]),
               coarse_rank_mean=sum(ranks)/max(1,len(ranks)), empty_spaces=ranks.count(0),
               defect_coverage=sum(float(r['defect_coverage']) for r in builds)/max(1,len(builds)),
               defect_max=max([float(r['defect_max']) for r in builds] or [0.]))
    return rec


def checker(g):
    return lambda lines, name, formal: evidence(g, lines, name, formal)


if __name__ == '__main__':
    if sys.argv[1:] == ['plan']:
        save(ROOT/'p0-plan.json', plan())
    else:
        require(len(sys.argv) == 3, 'expected plan or <grid> <round>')
        grid, rep = sys.argv[1], int(sys.argv[2])
        execute(grid, rep, plan, tasks, profile, checker(grid), (BASE, LAYOUT))
        if rep:
            for task in tasks(grid, rep):
                compress_trace(ROOT/'trials'/label(task)/'output'/'run.log')
