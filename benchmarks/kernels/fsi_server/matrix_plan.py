"""Frozen independent FSI windows. Python 3.6 on node01."""
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
GRID = {'34': (336428,299930,.002,12,20,60), '257': (2575978,2371026,.000125,480,10,40)}
N = [(4,0.,0.),(0,0.,0.),(0,.001,.01),(4,.0001,.001),(4,.001,.01),
     (4,.01,.05),(4,.01,.01),(4,.01,.01),(4,.001,.01),(6,.004,.01)]
PLACEMENT = {'P128':(128,1),'P64T2':(64,2),'P32T4':(32,4),'P64':(64,1),'local':(128,1)}
CORE = ['M0N0','M0N4','M1N0','M1N4','M5N0','M5N4']
JOBS = ['build','smoke','newton34','newton257','blocks34','blocks257',
        'parallel','medium','formal34','formal257','diagnostic','report']
HOURS = [1,2,1,2,1,3,2,5,4,12,3,1]
OBJECTS = 'velocity up us ua pu pp ps pa su sp solid sa au ap as ale velocity_inverse pressure'.split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(values):
    return list(dict.fromkeys(values))


def options(name):
    return dict(line.split() for line in (HERE/name).read_text().splitlines() if line.strip())


def refresh(grid, r):
    if r == 0:
        return {}
    if r == 1:
        return {k:v for k,v in options('native-split.opts').items()
                if k.endswith(('_refresh_interval','_refresh_tolerance','_max_age'))}
    # Correction counts. 2534 had 606 and 432 corrections respectively.
    # Deliberately much shorter than 480 for the large pressure block.
    periods = (4,3,9,9,3,3,5,9,6,5,9,10,9,9,10,10,2,3) if grid=='34' else (
        48,24,96,96,24,24,48,96,96,48,120,160,96,96,160,144,12,24)
    out = {}
    for key,p in zip(OBJECTS,periods):
        interval = max(1,p//2) if r==2 else 2*p if r==3 else max(1,p//3)
        stem = '-eon_'+key
        out[stem+'_refresh_interval'] = str(interval)
        if r >= 4:
            out[stem+'_max_age'] = str(2*p)
            out[stem+'_refresh_tolerance'] = str(.01 if key=='velocity_inverse' else
                                                    .02 if key in ('pressure','pp','pu','up') else .05)
    if r==5:
        out['-eon_load_refresh']='true'
        for field,age in zip(('velocity','pressure','solid','ale'),(1,1,2,3)):
            out['-eon_'+field+'_factor_lag']=str(age if grid=='34' else age*4)
    return out


def spec(grid,code,steps,stage):
    match = re.fullmatch(r'M([0-5])N([0-9])(?:R([0-5]))?(?:H([0246]))?(Std|Fast|Slow|ImLo|ImHi|Twice)?',code)
    require(match and 1<=steps<=200 and grid in GRID,'unknown profile or illegal window')
    m,n,r = [int(k or 0) for k in match.groups()[:3]]
    variant=match.group(5)
    h,eta,cap=N[n]
    if match.group(4) is not None:
        h=int(match.group(4))
    require((not r or m==5) and (n!=9 or h>0),'inconsistent profile')
    reuse=GRID[grid][3]
    if variant=='Fast':
        reuse=6 if grid=='34' else 96
    if variant=='Slow':
        reuse=24 if grid=='34' else 720
    o=options(grid+'-pressure-retained.opts')
    o.update({'-nonlinear_pc_max_reuse':str(reuse),'-nonlinear_pc_probe_interval':str(reuse),
              '-fsi_matnest':str(m),'-fsi_matnest_report':'true','-eon_outer_report':'true',
              '-nonlinear_correction_report':'true','-fsi_power_audit_step':str(steps)})
    if m in (3,4,5):
        o['-eon_refresh_report']='true'
    if m==5:
        o.update(refresh(grid,r))
        if variant=='Twice':
            o['-eon_nest_sweeps']='2'
    if variant in ('ImLo','ImHi'):
        o['-pc_trace_impedance']=str(float(o['-pc_trace_impedance'])*(.8 if variant=='ImLo' else 1.2))
    if not h:
        o={k:v for k,v in o.items() if not k.startswith('-nonlinear_krylov_')}
    else:
        o['-nonlinear_krylov_history']=str(h)
    if m in (2,4) or variant=='Std':
        for k in ('-eon_outer_spmv','-eon_outer_reuse','-eon_outer_stream','-nonlinear_krylov_spmm'):
            o.pop(k,None)
    if eta:
        o.update({'-nonlinear_inexact_newton':'true','-nonlinear_forcing_guard':'true',
                  '-nonlinear_forcing_initial':str(eta),'-nonlinear_forcing_max':str(cap),
                  '-nonlinear_forcing_gamma':'0.9','-nonlinear_forcing_alpha':'1.5',
                  '-nonlinear_forcing_staged':'true' if n>=6 else 'false'})
        if n>=7:
            o['-nonlinear_forcing_strategy']=str(n)
    if stage in ('diagnostic','smoke'):
        o['-fsi_matnest_check']='true'
    if stage=='diagnostic':
        o['-pc_outer_trace']='true'
        o['-eon_icc_timing']='true'
    return o


def fixed(g):
    short,med=GRID[g][-2:]
    smoke=unique(CORE+['M%dN0'%m for m in range(6)]+['M0N%d'%n for n in range(10)]+['M5N9R5'])
    newton=['M0N%d'%n for n in range(10)]+['M0N4H2','M0N4H6','M0N4Fast','M0N4Slow']
    blocks=['M%dN%d'%(m,n) for m in range(1,6) for n in (0,4)]
    blocks+=['M5N4R%d'%r for r in range(1,6)]+['M5N4'+v for v in ('Std','ImLo','ImHi','Twice')]
    return [(1,'smoke',c,5,'P128') for c in smoke]+[
        (2+(g=='257'),'short',c,short,'P128') for c in newton]+[
        (4+(g=='257'),'short',c,short,'P128') for c in blocks]+[
        (6,'parallel',c,short,p) for p in PLACEMENT
        for c in ('M0N0','M0N4','M5N4') if p!='P128']


def manifest():
    plan={}
    for g in GRID:
        windows=fixed(g)
        for _,stage,c,n,p in windows:
            spec(g,c,n,stage)
        plan[g]=dict(windows=windows,medium_max=18,formal_max=10,diagnostic_max=5,
                     max_trials=len(windows)+18+30+5,
                     max_steps=sum(w[3] for w in windows)+18*GRID[g][-1]+6000+5*GRID[g][-2],
                     profiles={c:spec(g,c,200,'formal') for c in unique([w[2] for w in windows]+
                               ['M5N%dR%d'%(n,r) for n in (7,8,9) for r in range(6)])})
    return dict(jobs=JOBS,hours=HOURS,grids=GRID,placements=PLACEMENT,plan=plan,core=CORE,
                max_window=200,rounds=3,wall_estimate_hours=[7,16],disk_guard_gib=25,ram_guard_gib=20,
                partition='debug',exclusive=True,dependencies='afterany, linear, no resubmission',
                acceptance=dict(linear=[1e-9,1e-12],nonlinear=[1e-6,1e-10],terminal='strict request and gate',
                 intermediate='original rhs, verified EW-II',fields='all four native gates and constraints',
                 sensitivity='No engineering equivalence thresholds. Relative L2, Linf and near-zero absolute error.',
                 ranking='independent 200-step triples by protocol and grid, median max-rank wall, exclude any failure'))
