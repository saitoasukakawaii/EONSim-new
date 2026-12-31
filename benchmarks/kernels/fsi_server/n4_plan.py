"""One build, independent grid/diagnostic jobs, one passive fan-in report."""
from matrix_plan import GRID, PLACEMENT, require, spec as original

JOBS = ['build','formal34','formal257','trace34','trace257','report']
HOURS = [2,5,14,2,3,2]
CORE = ['M0N0','M0N4','M0N4Opt','M0N4Reduce','M0N4MG','M0N4PC',
        'M5N4NoLower','M5N4Fuse','M5N4R6']
REGRESSION = ['M5N9R5NoLower','M5N9R5']
CORE += REGRESSION
HYBRID = ['M0N0','M0N4','M0N4Opt','M0N4MG','M0N4PC','M0N4Reduce']

def spec(g,c,n,stage):
    require(c in CORE+REGRESSION and 1<=n<=200,'invalid N4 trial')
    base = 'M5N9R5' if c in REGRESSION else 'M5N4R5' if c=='M5N4R6' else c[:4]
    opts=original(g,base,n,stage)
    if c.startswith('M5'):
        opts['-eon_fsi_accel']='1519' if c.endswith('NoLower') else '1535'
        if c=='M5N4R6':
            # H and P age independently of the exact 16-leaf tangent.
            periods=(4,8,16,24) if g=='34' else (32,64,128,192)
            for key,h in zip(('velocity_inverse','pressure','solid','ale'),periods):
                opts['-eon_'+key+'_refresh_interval']=str(h)
                opts['-eon_'+key+'_max_age']=str(3*h)
            for key in ('up','pu','pp'):
                opts['-eon_'+key+'_refresh_interval']=str(periods[0])
                opts['-eon_'+key+'_max_age']=str(3*periods[0])
    elif c not in ('M0N0','M0N4'):
        opts.update({'-eon_fsi_accel':'1283','-eon_outer_fixed_halo':'true',
                     '-eon_icc_balance':'true'})
        if c=='M0N4Reduce':
            opts['-eon_outer_single']='true'
        if c=='M0N4MG':
            # Mesh is ASM on the small case. Only change its pressure AMG.
            if g=='257':
                prefix='-fieldsplit_mesh_pc_hypre_boomeramg_'
                opts[prefix+'max_levels']='3'
                opts[prefix+'grid_sweeps_coarse']='1'
            else:
                opts['-fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_agg_nl']='2'
        if c=='M0N4PC':
            parent,probe,cap=(24,6,18) if g=='34' else (480,96,384)
            opts.update({'-nonlinear_pc_max_reuse':str(parent),
                '-nonlinear_pc_probe_interval':str(parent),
                '-eon_pressure_refresh_interval':str(probe),'-eon_pressure_max_age':str(cap),
                '-eon_pressure_refresh_tolerance':'0.03','-eon_refresh_report':'true'})
    if stage=='formal':
        opts.update({'-pc_outer_trace':'true','-eon_icc_timing':'true'})
    return opts

def pairs(g):
    return [(c,'P128') for c in CORE]+([(c,'P64T2') for c in HYBRID] if g=='257' else [])

def fixed(g):
    job=1+int(g=='257')
    # No shared reference writers: (grid,5), (grid,200), (grid,10 or 20).
    return ([(job,'smoke',c,5,p) for c,p in pairs(g)]+
            [(job+2,'short','M0N0',GRID[g][-2],'P128')]+
            [(job+2,'diagnostic',c,GRID[g][-2],p) for c,p in pairs(g)])

def schedule(job,records=()):
    work=[]
    for g in GRID:
        work.extend((g,stage,c,n,p,0) for j,stage,c,n,p in fixed(g) if j==job)
        if job==1+int(g=='257'):
            lineup=pairs(g)
            for rep in (1,2,3):
                first=(rep-1)*len(lineup)//3
                work.extend((g,'formal',c,200,p,rep) for c,p in lineup[first:]+lineup[:first])
    return work

def manifest():
    plan={}
    for g in GRID:
        row=[w for j in range(1,len(JOBS)-1) for w in schedule(j) if w[0]==g]
        require(len(row)==len(set(row)),'duplicate trial')
        for _,stage,c,n,p,rep in row:
            require(PLACEMENT[p][0]*PLACEMENT[p][1]==128,'partial node')
            spec(g,c,n,stage)
        plan[g]=dict(windows=row,profiles={c:spec(g,c,200,'formal') for c in CORE},
                     max_trials=len(row),max_steps=sum(w[3] for w in row))
    return dict(plan=plan,jobs=JOBS,hours=HOURS,grids=GRID,placements=PLACEMENT,
                rounds=3,max_window=200,wall_estimate_hours=[5,12],partition='debug',exclusive=True,
                dependencies='build -> independent formal34,formal257,trace34,trace257 -> report',
                acceptance=dict(linear=[1e-9,1e-12],nonlinear=[1e-6,1e-10],terminal='strict',
                  ranking='three successful 200-step trials, same grid/binary/protocol, no retries',
                  accuracy='same-window M0N0, full terminal fields and scalar histories'))
