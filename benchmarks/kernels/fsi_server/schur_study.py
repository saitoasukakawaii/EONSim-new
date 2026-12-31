"""Matched PackSolo P0 trials. Never launch a scheduler from this file."""
import math
import sys

import pack_study as pack
from bipn_study import compress_trace, execute
from matrix_batch import ROOT, label, save
from matrix_plan import GRID, require
from pack_study import BASE, CONTROL, code_for, placement
from summarize import rows

# Columns are lump cap, defect cap, sweeps, adaptation, strict depth, SIMD, SpMV.
# A zero depth means the unmodified H4 protocol. Identical across meshes.
ARMS = []
SETTINGS = {}


def add(name, theta=0., omega=0., order=1, adaptive=False, history=0, simd=False, pairs=False):
    ARMS.append(name)
    SETTINGS[name] = (theta, omega, order, adaptive, history, simd, pairs)


add('PackSolo')
add('Lump25', .25)
add('Defect50', 0., .5)
add('Defect50x2', 0., .5, 2)
add('Joint1', .25, .5)
add('Joint2', .25, .5, 2)
add('Auto1', .25, .5, 1, True)
add('Auto2', .25, .5, 2, True)
add('Strict2', history=2)
add('Strict6', history=6)
add('Vms', simd=True)
add('Pairs', pairs=True)
add('Kernels', simd=True, pairs=True)
add('DefectFast', 0., .5, simd=True, pairs=True)
add('LumpFast', .25, simd=True, pairs=True)
add('AutoFast', .25, .5, 1, True, 0, True, True)
add('Auto2Fast', .25, .5, 2, True, 0, True, True)
add('AutoH2Fast', .25, .5, 1, True, 2, True, True)
add('AutoH6Fast', .25, .5, 1, True, 6, True, True)
add('Auto2H6Fast', .25, .5, 2, True, 6, True, True)


def profile(g, code, n, stage):
    name = code[4:]
    require(code == code_for(name) and name in SETTINGS, 'unknown Schur P0 arm')
    theta, omega, order, adaptive, history, simd, pairs = SETTINGS[name]
    opts = pack.profile(g, BASE, n, stage)
    if theta:
        opts['-eon_schur_velocity_lump'] = str(theta)
    if omega:
        opts['-eon_schur_velocity_defect'] = str(omega)
    if order == 2:
        opts['-eon_schur_velocity_order'] = '2'
    if adaptive:
        opts['-eon_schur_velocity_adaptive'] = 'true'
    if history:
        opts['-nonlinear_krylov_strict_history'] = str(history)
    if simd:
        opts['-fsi_direct_vms'] = 'true'
    if pairs:
        opts['-eon_outer_spmv_pairs'] = 'true'
    return opts


def tasks(g, rep):
    return pack.tasks(g, rep, ARMS)


def plan():
    result = [dict(trial=label(w), task=list(w), options=profile(g, w[2], w[3], w[1]))
              for g in GRID for rep in range(4) for w in tasks(g, rep)]
    require(len({r['trial'] for r in result}) == len(ARMS)*8, 'duplicate trial')
    return result


def evidence(lines, name, formal):
    theta, omega, order, adaptive, history, simd, pairs = SETTINGS[name]
    rec = pack.evidence(lines, name, formal, (theta, omega, False, False, ''))
    lump = list(rows(lines, 'schur_lump'))
    updates = list(rows(lines, 'schur_adaptive'))
    sweeps = list(rows(lines, 'schur_sweep'))
    require(len(updates) == (len(lump) if adaptive else 0), 'adaptive update count')
    for u, r in zip(updates, lump):
        f = int(r['adjusted'])/int(r['total'])
        t = f*f/(f*f+(1-f)*(1-f))
        require(math.isclose(float(u['theta']), theta*t, abs_tol=1.e-14) and
                math.isclose(float(u['omega']), omega*(1-t), abs_tol=1.e-14), 'wrong global blend')
    require(bool(sweeps) == bool(omega), 'missing or unexpected correction')
    expected = {float(u['omega']) for u in updates} if adaptive else {omega}
    for s in sweeps:
        w = float(s['omega'])
        require(int(s['order']) == order and int(s['sweeps']) == (order if w else 0)
                and 0 <= w <= omega and w in expected, 'wrong sparse correction')
    vms = list(rows(lines, 'vms_packets'))
    require(bool(vms) == simd and all(int(r['lanes']) == 4 and int(r['interior']) > 0
                                      for r in vms), 'SIMD interior path')
    packs = list(rows(lines, 'outer_pack'))
    require(all(int(r['paired']) == pairs for r in packs), 'AIJ pair mode')
    panels = max(int(r['initial_pairs']) for r in packs)
    require(bool(panels) == pairs, 'no paired panels on initial graph')
    strict = []
    for r in rows(lines, 'linear_residual'):
        tight = float(r['requested_rtol']) <= 1.e-9
        depth = history if history and tight else 4
        require(int(r['active_history']) == depth and 0 <= int(r['basis_used']) <= depth,
                'history changed outside strict corrections')
        if tight:
            strict.append(int(r['basis_used']))
    require(strict and (not formal or not history or max(strict) == history), 'strict history not exercised')
    rec.update(schur_order=order if omega else 0, sweeps=sum(int(s['sweeps']) for s in sweeps),
               mean_theta=sum(float(u['theta']) for u in updates)/len(updates) if adaptive else theta,
               mean_omega=sum(float(s['omega']) for s in sweeps)/len(sweeps) if sweeps else 0.,
               history_cap=history or 4, strict_used_max=max(strict), strict_used_mean=sum(strict)/len(strict),
               vms_cells=sum(int(r['interior']) for r in vms), initial_pairs=panels)
    return rec


if __name__ == '__main__':
    if sys.argv[1:] == ['plan']:
        save(ROOT/'p0-plan.json', plan())
    else:
        require(len(sys.argv) == 3, 'expected plan or <grid> <round>')
        grid, rep = sys.argv[1], int(sys.argv[2])
        execute(grid, rep, plan, tasks, profile, evidence, (BASE, 'P64T2'))
        # Verification and extraction are complete. Only this window's log is
        # compressed. The reference VTU and interface terms remain available.
        if rep:
            for task in tasks(grid, rep):
                compress_trace(ROOT/'trials'/label(task)/'output'/'run.log')
