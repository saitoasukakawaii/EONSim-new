"""Frozen post-2636 CPU comparisons. Each grid has its own reference."""
import sys
import math
import w1_study as w
import pack_study as pack
from pack_study import code_for, placement
from bipn_study import execute, compress_trace
from matrix_batch import ROOT, label, save
from matrix_plan import GRID, require
from summarize import rows

BASE = code_for('Base')
LAYOUT = 'P64T2'
ORIGIN = {'34':'V', '257':'W1'}
COMMON = ['Base','PackSolo','Assembly','Spmv','Tri','Kernels','Amg','Thin',
          'Periodic','Delayed','Drift','Strict','KernelDrift','Full']
ARMS = {'34':COMMON+['D40','D60','D25'], '257':COMMON+['Lump','Mild','Deep']}
M = '-fieldsplit_mesh_pc_hypre_boomeramg_'


def flags(name):
    kernels = name in ('Kernels','Full','KernelDrift')
    return (kernels or name=='Assembly', kernels or name=='Spmv', kernels or name=='Tri',
            name in ('Amg','Thin','Full','Deep'), name in ('Drift','Strict','KernelDrift','Full'))


def schedule(g, name):
    if name in ('Periodic','Delayed'):
        return (6 if g=='34' else 96,0.,0) if name=='Periodic' else (8 if g=='34' else 192,0.,0)
    if flags(name)[4]:
        return (4 if g=='34' else 64, .04 if name=='Strict' else .12, 12 if g=='34' else 384)
    return (0,0.,0)


def profile(g, code, n, stage):
    name = code[4:]
    require(g in GRID and stage in ('formal','smoke','audit') and code_for(name)==code
            and name in ARMS[g], 'P1 profile')
    source = 'PackSolo' if name=='PackSolo' else 'V' if name=='Lump' else ORIGIN[g]
    x = w.profile(g,code_for(source),n,'smoke' if stage=='audit' else stage)
    assembly,spmv,tri,amg,drift = flags(name)
    for on,key in [(assembly,'-fsi_coo_tiles'),(spmv,'-eon_outer_spmv_tiles'),(tri,'-eon_icc_pair_tiles')]:
        if on:
            x[key]='true'
    if name in ('D25','D40','D60'):
        x['-eon_schur_velocity_defect']=str(int(name[1:])/100.)
    if name=='Mild':
        x['-eon_schur_wall_weight']='0.5'
    if amg:
        if g=='34':
            # Isolate switching from ASM to the same BoomerAMG family.
            x={k:v for k,v in x.items() if not k.startswith('-fieldsplit_mesh_')}
            donor=w.profile('257',code_for('W1'),n,'smoke' if stage=='audit' else stage)
            x.update({k:v for k,v in donor.items() if k.startswith('-fieldsplit_mesh_')})
        if name=='Deep':
            x[M+'max_levels']='5'
        if name in ('Thin','Full'):
            x.update({'-eon_ale_compact':'true','-eon_ale_drop_budget':'0.015',M+'P_max':'3',
                      M+'truncfactor':'0.06'})
            if stage=='smoke':
                x['-eon_ale_verify']='true'
        elif name=='Amg' and g=='257':
            x.update({M+'P_max':'3',M+'truncfactor':'0.06'})
    period,tol,limit=schedule(g,name)
    if period:
        x.update({'-eon_pressure_refresh_interval':str(period),'-eon_refresh_report':'true'})
        if drift:
            x.update({'-eon_pressure_output_monitor':'true','-eon_pressure_refresh_tolerance':str(tol),
                      '-eon_pressure_max_age':str(limit)})
    if stage=='audit':
        opts=w.profile(g,code_for('Audit'),n,'audit')
        x.update({k:v for k,v in opts.items() if k.startswith(('-full_schur_','-eon_full_schur_',
                  '-pc_trace_audit_interval','-eon_pressure_error_report'))})
        x['-eon_pressure_live_audit']='true'
        x['-eon_outer_early_audit']='true'
    return x


def tasks(g, rep):
    return pack.tasks(g,rep,ARMS[g])


def plan():
    result=[dict(trial=label(v),task=list(v),options=profile(g,v[2],v[3],v[1]))
            for g in GRID for rep in range(4) for v in tasks(g,rep)]
    require(len(result)==len(set(v['trial'] for v in result))==8*len(COMMON)+24,'plan size')
    return result


def audit_plan():
    items=[]
    for g in GRID:
        for name in ARMS[g]:
            v=(g,'audit',code_for(name),200,LAYOUT,0)
            items.append(dict(trial=label(v),task=list(v),options=profile(g,v[2],200,'audit')))
    return items


def evidence(g, lines, name, formal, local=False):
    x=profile(g,code_for(name),200 if formal else 5,'formal' if formal else 'smoke')
    assembly,spmv,tri,amg,drift=flags(name)
    # This experiment allows a bounded change to a *private* ALE PC.
    # Validate that budget below, separately from legacy exact-zero pruning.
    base_lines=[l for l in lines if not l.startswith('ale_compact ')]
    rec=pack.evidence(base_lines,name,formal,(
        float(x.get('-eon_schur_velocity_lump',0)),float(x.get('-eon_schur_velocity_defect',0)),
        False,False,''))
    walls=list(rows(lines,'schur_wall'))
    expect_wall='-eon_schur_wall_steps' in x
    require(bool(walls)==expect_wall and all(int(z['steps'])==1 and int(z['nnz'])>0 and
            float(z['omega'])==.4 and float(z['weight'])==float(x['-eon_schur_wall_weight'])
            for z in walls),'wall control drift')
    plans=list(rows(lines,'fsi_coo_tiles'))
    require(bool(plans)==assembly and all(int(z['workers'])==2 and int(z['tile'])==256
            and int(z['runs'])>0 and int(z['map_bytes'])>0 and (local or int(z['cells'])==GRID[g][0])
            for z in plans),'assembly tiles')
    products=list(rows(lines,'outer_pack'))
    for z,k in zip(products,rows(lines,'linear_residual')):
        target=int(k['ksp_iterations'])+int(z['residual_products']) if spmv else 0
        require(int(z['tiles'])==spmv and int(z['tile_calls'])==target,'SpMV product coverage')
    panels=max(int(z['initial_tiles']) for z in products)
    require(not spmv or panels>0,'no coupled panels')
    factors=list(rows(lines,'eon_icc'))
    paired=[z for z in factors if int(z['pair_tiles'])]
    require(bool(paired)==tri and all(int(z['solid'])==int(z['packed'])==int(z['compact'])==1 and
             int(z['tile_pairs'])>0 for z in paired),'ICC paired fallback')
    budget=list(rows(lines,'ale_budget'))
    levels=list(rows(lines,'ale_compact'))
    thin=name in ('Thin','Full')
    require(bool(levels)==thin and len(budget)==len(levels),'ALE receipt')
    for i,(z,y) in enumerate(zip(levels,budget)):
        require(int(z['generation'])==1 or (i and int(z['generation'])==int(levels[i-1]['generation'])+1),
                'ALE generation')
        require(0<int(z['after'])<=int(z['before']) and float(y['budget'])==.015 and
                0<=float(y['worst'])<=.01500000001 and (formal or 0<=float(z['check'])<=.01500000001),
                'private ALE approximation exceeded its budget')
    events=list(rows(lines,'selective_refresh'))
    parents=[z for z in events if z['kind']=='parent']
    checks=[z for z in events if z['kind']!='parent']
    period,tol,limit=schedule(g,name)
    require(bool(parents)==bool(period) and all(int(z['solid_interval'])==int(z['ale_interval'])==
            int(z['velocity_interval'])==int(z['rank_limit'])==0 and
            (local or int(z['pressure_interval'])==period) for z in parents),'independent refresh')
    require([int(z['correction']) for z in events]==sorted({int(z['correction']) for z in events}),
            'refresh counter')
    for z in checks:
        forced=int(z['forced'])
        rebuild=z['kind']=='pressure'
        d=float(z['drift'])
        require(z['kind'] in ('pressure','retain') and int(z['output_monitor'])==drift and
                int(z['reuse_probe'])==(rebuild and drift and not forced) and
                all(math.isfinite(float(z[k])) and float(z[k])>=0 for k in
                    ('seconds','probe_s','numeric_s','pressure_pc_s')),'bad pressure event')
        if not local and not forced and abs(d-tol)>1e-9:
            require(rebuild==(not drift or d<0 or d>tol),'pressure decision')
    if formal and period and not local:
        require(checks,'pressure refresh interval not exercised')
    rec.update(wall_nnz=max([int(z['nnz']) for z in walls] or [0]),
        map_mib=max([int(z['map_bytes']) for z in plans] or [0])/1048576.,
        tile_panels=panels,tile_calls=sum(int(z['tile_calls']) for z in products),
        icc_pairs=sum(int(z['tile_pairs']) for z in paired),ale_setups=len(levels),
        ale_removed_pct=min([100*(1.-int(z['after'])/int(z['before'])) for z in levels] or [0.]),
        ale_worst=max([float(z['worst']) for z in budget] or [0.]),
        pressure_checks=len(checks),pressure_commits=sum(z['kind']=='pressure' for z in checks),
        probe_reuse=sum(int(z['reuse_probe']) for z in checks),
        forced=sum(int(z['forced']) for z in checks),refresh_parents=len(parents),
        max_drift=max([0.]+[float(z['drift']) for z in checks]))
    for key in ('probe_s','numeric_s','pressure_pc_s','inverse_s','seconds'):
        rec['refresh_'+key]=sum(float(z[key]) for z in checks)
    return rec


def checker(g):
    return lambda lines,name,formal:evidence(g,lines,name,formal)


if __name__=='__main__':
    if sys.argv[1:]==['plan']:
        save(ROOT/'p0-plan.json',plan())
        save(ROOT/'audit-plan.json',audit_plan())
    else:
        require(len(sys.argv)==3,'expected plan or grid round')
        grid,rep=sys.argv[1],int(sys.argv[2])
        execute(grid,rep,plan,tasks,profile,checker(grid),(BASE,LAYOUT))
        if rep:
            for task in tasks(grid,rep):
                compress_trace(ROOT/'trials'/label(task)/'output'/'run.log')
