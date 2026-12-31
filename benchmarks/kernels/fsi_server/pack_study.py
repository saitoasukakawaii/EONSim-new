"""Fixed PackSolo comparison. The batch script owns scheduling, never this module."""
import math
import sys

from bipn_study import execute as run_window
from matrix_batch import ROOT, label, save
from matrix_plan import GRID, require
from p0_study import M, split_profile
from summarize import rows

# Single-factor experiments followed by combined kernels.
# Keep the order explicit, including on Python 3.6.
ARMS = [
    'PackSolo', 'Opt', 'Lump25', 'Lump50', 'Lump100', 'Defect25', 'Defect50',
    'Fold', 'Spmv2', 'FoldSpmv', 'AleLight', 'AleAmg', 'AleSlim', 'AleFast',
    'FoldSlim', 'Joint', 'JointLump', 'JointDefect', 'FoldLight', 'JointLight',
]
BASE = REFERENCE = 'M0N4PackSolo'
CONTROL = 'M0N4Opt'


def placement(name):
    return 'P64' if name == 'Opt' else 'P64T2'


def code_for(name):
    return 'M0N4'+name


def settings(name):
    require(name in ARMS, 'unknown PackSolo variant')
    lump = int(name[4:])/100 if name.startswith('Lump') else .5 if name == 'JointLump' else 0.
    defect = int(name[6:])/100 if name.startswith('Defect') else .25 if name == 'JointDefect' else 0.
    fold = name.startswith(('Fold', 'Joint'))
    spmv = name in ('Spmv2', 'FoldSpmv') or name.startswith('Joint')
    ale = 'Slim' if name == 'FoldSlim' or name.startswith('Joint') else ''
    if name.startswith('Ale'):
        ale = name[3:]
    if name in ('FoldLight', 'JointLight'):
        ale = 'Light'
    return lump, defect, fold, spmv, ale


def profile(g, code, n, stage):
    name = code[4:]
    require(code == code_for(name) and stage in ('smoke', 'formal'), 'invalid profile')
    lump, defect, fold, spmv, ale = settings(name)
    opts = split_profile(g, CONTROL if name == 'Opt' else BASE, n, stage, placement(name))
    if lump:
        opts['-eon_schur_velocity_lump'] = str(lump)
    if defect:
        opts['-eon_schur_velocity_defect'] = str(defect)
    if fold:
        opts['-eon_icc_fold'] = 'true'
    if spmv:
        opts['-eon_outer_spmv_threads'] = '2'
    if ale and g == '34':
        if ale == 'Light':
            opts['-fieldsplit_mesh_sub_pc_factor_levels'] = '0'
        else:
            # Same BoomerAMG controls in the unpruned and pruned arms.
            opts = {k: v for k, v in opts.items() if not k.startswith('-fieldsplit_mesh_')}
            donor = split_profile('257', BASE, n, stage, placement(name))
            opts.update({k: v for k, v in donor.items() if k.startswith('-fieldsplit_mesh_')})
    if ale in ('Slim', 'Fast'):
        opts['-eon_ale_compact'] = 'true'
        if stage == 'smoke':
            opts['-eon_ale_verify'] = 'true'
    if ale == 'Fast' or (g == '257' and ale == 'Light'):
        opts.update({M+'truncfactor': '0.08', M+'P_max': '3', M+'grid_sweeps_coarse': '1'})
    if ale == 'Amg' and g == '257':
        # No duplicate of the 257 control. Isolate just the coarse sweep.
        opts[M+'grid_sweeps_coarse'] = '1'
    return opts


def tasks(g, rep, arms=ARMS):
    require(g in GRID and rep in range(4), 'invalid round')
    order = arms[:]
    if rep == 2:
        order.reverse()
    elif rep == 3:
        half = len(order)//2
        order = order[half:] + order[:half]
    for name in order:
        yield (g, 'formal' if rep else 'smoke', code_for(name), 200 if rep else 5, placement(name), rep)


def plan():
    items = [dict(trial=label(w), task=list(w), options=profile(g, w[2], w[3], w[1]))
             for g in GRID for rep in range(4) for w in tasks(g, rep)]
    require(len({item['trial'] for item in items}) == len(items) == len(ARMS)*8, 'plan cardinality')
    return items


def evidence(lines, name, formal, selected=None):
    lump, defect, fold, spmv, ale = selected or settings(name)
    gates = list(rows(lines, 'linear_residual'))
    packs = list(rows(lines, 'outer_pack'))
    require(gates and len(gates) == len(packs), 'missing linear trace')
    schur = list(rows(lines, 'schur_velocity'))
    require(bool(schur) == bool(lump or defect) and all(
        (float(r['lump']), float(r['defect'])) == (lump, defect) for r in schur), 'wrong Schur inverse')
    coverage = list(rows(lines, 'schur_lump'))
    require(bool(coverage) == bool(lump) and all(0 <= int(r['adjusted']) <= int(r['total']) and
            int(r['total']) > 0 for r in coverage), 'lump activation count')
    fraction = 100.*sum(int(r['adjusted']) for r in coverage)/max(1, sum(int(r['total']) for r in coverage))
    factors = list(rows(lines, 'eon_icc'))
    solid = [r for r in factors if int(r['solid'])]
    require(solid and {r['rank'] for r in solid} == {r['rank'] for r in factors} and
            all(int(r['fold']) == (fold and bool(int(r['solid']))) and
                0 <= float(r['probe_relative']) <= 1.e-11 for r in factors), 'ICC fold or parity')
    parallel = 0
    for g, p in zip(gates, packs):
        calls = int(p['spmv_parallel_calls'])
        wanted = int(g['ksp_iterations'])+int(p['residual_products']) if spmv else 0
        require(calls == wanted and int(p['spmv_team']) == (2 if calls else 1), 'SpMV fallback')
        parallel += calls
    require(bool(parallel) == spmv, 'inactive parallel SpMV')
    amg = list(rows(lines, 'ale_compact'))
    require(bool(amg) == (ale in ('Slim', 'Fast')), 'wrong ALE hierarchy')
    for i, r in enumerate(amg):
        require(int(r['generation']) == 1 or
                (i and int(r['generation']) == int(amg[i-1]['generation'])+1), 'ALE generation gap')
        require(0 < int(r['after']) <= int(r['before']) and
                (formal or 0 <= float(r['check']) <= 3.e-14), 'ALE pruning or action check')
    ratios = [float(d['predicted_norm'])/float(d['rhs_norm']) for d in gates
              if int(d['basis_used']) > 0 and float(d['rhs_norm']) > 0.]
    require(all(math.isfinite(r) and 0 <= r <= 1.000001 for r in ratios), 'bad H4 predictor residual')
    return dict(lump=lump, lump_active_pct=fraction, defect=defect, folded_factors=sum(int(r['fold']) for r in solid),
                icc_probe_max=max(float(r['probe_relative']) for r in factors),
                parallel_products=parallel, ale_setups=len(amg),
                ale_removed_pct=min([100.*(1.-float(r['after'])/float(r['before'])) for r in amg] or [0.]),
                projected_count=len(ratios), prediction_ratio=sum(ratios)/len(ratios) if ratios else 0.,
                strict_count=sum(float(d['requested_rtol']) <= 1.e-9 for d in gates),
                strict_its=sum(int(d['ksp_iterations']) for d in gates if float(d['requested_rtol']) <= 1.e-9))


if __name__ == '__main__':
    if sys.argv[1:] == ['plan']:
        save(ROOT/'p0-plan.json', plan())
    else:
        require(len(sys.argv) == 3, 'expected plan or <grid> <round>')
        run_window(sys.argv[1], int(sys.argv[2]), plan, tasks, profile, evidence, (BASE, 'P64T2'))
