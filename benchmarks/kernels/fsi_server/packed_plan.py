"""Paired native-kernel study. The scheduler only receives this static chain."""
from matrix_plan import GRID, HERE, PLACEMENT, require, unique, spec as profile

TARGET = ['M0N9','M3N9','M5N9R5']
CORE = ['M0N0']+[s for c in TARGET for s in (c+'Base',c)]
JOBS = ['build','smoke','screen34','screen257','formal34','formal257','diagnostic','report']
HOURS = [1,2,2,4,5,13,3,1]
PREVIOUS = '2546'
SWITCH = {'':511,'Base':0,'Auto':1023,'P0':63,'NoHist':510,'NoResidual':509,
          'NoPack':507,'NoHalo':503,'NoLower':495,'NoOwner':479,'NoProbe':447,
          'NoSmooth':383,'NoICC':255}
SWITCH={k:(v|1024 if v else 0) for k,v in SWITCH.items()}
SWITCH['NoCell']=511
SCREEN = CORE+['M5N9R5'+s for s in sorted(SWITCH) if s not in ('','Base')]


def spec(grid,code,steps,stage):
    if code=='M0N0':
        return profile(grid,code,steps,stage)
    base=next((c for c in TARGET if code.startswith(c)),None)
    require(base is not None,'unknown candidate')
    mode=code[len(base):]
    require(mode in SWITCH and (base==TARGET[2] or mode in ('Base','')),'unknown switch')
    flags=SWITCH[mode] if base==TARGET[2] else (1283 if not mode else 0)
    o=profile(grid,base,steps,stage)
    if flags:
        o['-eon_fsi_accel']=str(flags)
    return o


def fixed(g):
    short=GRID[g][-2]
    return ([(1,'smoke',c,5,'P128') for c in CORE+['M5N9R5Auto']]+
            [(2+int(g=='257'),'short',c,short,'P128') for c in SCREEN]+
            [(2+int(g=='257'),'parallel',c,short,'local') for c in TARGET]+
            [(6,'diagnostic',c,short,'P128') for c in CORE[1:]])


def schedule(job,records):
    trials=[]
    for g in GRID:
        for i,stage,c,n,p in fixed(g):
            if job==i:
                trials.append((g,stage,c,n,p,0))
        if job!=4+int(g=='257'):
            continue
        passed={(r['stage'],r['code']) for r in records if r['grid']==g and
                r['status']=='passed' and r['placement']=='P128'}
        chosen=[c for c in CORE if all((stage,c) in passed for stage in ('smoke','short'))]
        if 'M0N0' not in chosen:
            continue
        for rep in (1,2,3):
            # Establish the strict physical reference first. Rotate remaining pairs.
            # Never separate a paired baseline from its optimized trial.
            starts=[i for i,c in enumerate(chosen) if i==0 or c.endswith('Base')]
            j=starts[((rep-1)*2)%len(starts)]
            trials.extend((g,'formal',c,200,'P128',rep) for c in chosen[j:]+chosen[:j])
    return trials


def manifest():
    plan={}
    for g in GRID:
        windows=fixed(g)
        for _,stage,c,n,p in windows:
            spec(g,c,n,stage)
        plan[g]=dict(windows=windows,formal_max=len(CORE),max_trials=len(windows)+3*len(CORE),
                     max_steps=sum(w[3] for w in windows)+600*len(CORE),
                     profiles={c:spec(g,c,200,'formal') for c in SCREEN})
    return dict(jobs=JOBS,hours=HOURS,grids=GRID,placements=PLACEMENT,plan=plan,core=CORE,
                max_window=200,rounds=3,wall_estimate_hours=[5,15],disk_guard_gib=25,ram_guard_gib=20,
                previous=PREVIOUS,partition='debug',exclusive=True,dependencies='afterany, linear, no resubmission',
                acceptance=dict(linear=[1e-9,1e-12],nonlinear=[1e-6,1e-10],
                 terminal='strict request and gate',intermediate='original rhs, verified EW-II',
                 fields='all four native gates and constraints',sensitivity='Report relative L2, Linf and absolute error',
                 ranking='passed 200-step triplicates only, median MPI maximum rank wall by grid and protocol'))
