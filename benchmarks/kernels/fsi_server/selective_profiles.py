"""Generate complete options for the selective Schur and domain decomposition study."""
from pathlib import Path
import argparse
from multigrid.profiles import profile


def profiles(size):
    ref = profile(size, 'ale', 'base')
    def opts(**extra):
        return dict(ref, **{'-'+k:str(v) for k,v in extra.items()})
    def schedule(p=0,tol=0.,rank=0,limit=0,s=0,a=0):
        return opts(eon_pressure_refresh_interval=p, eon_pressure_max_age=limit,
                    eon_pressure_refresh_tolerance=tol,eon_pressure_delta_rank=rank,
                    eon_solid_refresh_interval=s, eon_ale_refresh_interval=a,
                    eon_refresh_report='true')
    yield 'base', ref
    for threads in (2,4):
        yield 'omp'+str(threads),opts(eon_icc_threads=threads)
    for step in (12,24,48,96):
        yield 'probe'+str(step),schedule(step,.01,limit=192)
    for step in (48,96,144,240):
        yield 'split'+str(step),schedule(48,s=step,a=step)
    for n in (32,128,512):
        yield 'cut'+str(n),opts(fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_max_coarse_size=n)
        yield 'sor'+str(n),opts(fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_max_coarse_size=n,
            fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_relax_type_coarse='symmetric-SOR/Jacobi',
            fieldsplit_fluid_fieldsplit_pressure_pc_hypre_boomeramg_grid_sweeps_coarse=2)
    yield 'fixed', dict((k,'impedance' if k=='-pc_trace_response' else v) for k,v in ref.items()
                        if not k.startswith(('-trace_response_', '-pc_trace_samples','-pc_trace_blend',
                                             '-pc_trace_regions','-pc_trace_directional')))
    yield 'local', dict((k,v) for k,v in ref.items() if not k.startswith(('-trace_response_', '-pc_trace_impedance',
                        '-pc_trace_response','-pc_trace_samples','-pc_trace_blend','-pc_trace_regions','-pc_trace_directional')))
    for interval in (2,3,4,6,8,12,24,48,96,144,192,240,360,480):
        yield 'p'+str(interval), schedule(interval)
        yield 's'+str(interval), schedule(s=interval)
        yield 'a'+str(interval), schedule(a=interval)
        yield 'sa'+str(interval), schedule(s=interval,a=interval)
    for name,interval,tol,age in [('t5',3,.05,0),('t1',3,.01,0),('t10',6,.1,0),('t48',24,.01,192),
                                  ('tl',48,.015,240),('ts',6,.05,12)]:
        yield name,schedule(interval,tol,0,age)
    for k in (1,2,4,8):
        yield 'd'+str(k), schedule(3,rank=k)
        yield 'dt'+str(k),schedule(24,.01,k,192)
    yield 'joint',schedule(24,.01,0,192,s=144,a=96)
    yield 'all',schedule(4,.02,0,8,s=5,a=7)
    yield 'mix',schedule(6,.05,0,12,s=12,a=12)
    yield 'vslow', schedule(6,s=12,a=12)
    for field in ('pressure','ale','solid'):
        if field=='ale' and size=='34':
            continue
        for mode in ('restrict','hmg-fine','hmg-jacobi','multiplicative','basic','ilu0','icc0','icc1',
                     'hmis','agg2','p3','gaussian','sweeps2','schwarz1','schwarz2','schwarz3'):
            if field=='pressure' and mode.startswith('icc'):
                continue
            yield field+mode.replace('-',''),profile(size,field,mode)
        for overlap in (0,2):
            yield field+'overlap'+str(overlap),profile(size,field,'restrict',overlap)
    def coarse(rank=6,mode='geometry',form='balanced',**kw):
        return opts(pc_plan_solid_modes='coarse',eon_solid_coarse_type=form,
                    eon_solid_coarse_rank=rank,eon_solid_coarse_modes=mode,eon_coarse_report='true',**kw)
    for k in (4,6,8,12,16,24,32,48,64):
        for method in ('additive','post','balanced'):
            yield method+str(k),coarse(k,form=method)
        if 6<=k<=12:
            yield 'shared'+str(k),coarse(k,eon_trace_share_solid_basis='true')
    for kind in ('trace','pressure','history','rigid'):
        yield kind,coarse(6 if kind=='rigid' else 12,mode=kind)
    for policy in ('frozen','periodic','load','drift','growth','work'):
        yield policy,coarse(12,eon_solid_coarse_refresh=policy,eon_solid_coarse_period=2)
    for percent in (50,65,75,85,90,95,99):
        yield 'pod'+str(percent),coarse(12,mode='history',eon_solid_coarse_energy=percent/100.)
    for levels in (1,3):
        for amg in ('hypre','gamg'):
            yield amg+str(levels),coarse(6,eon_solid_coarse_amg=amg,
                                         fieldsplit_solid_sub_pc_factor_levels=levels)
    for variant in ('b1','b2','b3','b5','b6'):
        cfg = {k:v for k,v in ref.items() if not k.startswith('-fieldsplit_solid_')}
        cfg.update({'-pc_plan_solid_modes':'bddc','-fieldsplit_solid_pc_type':'shell',
                    '-fieldsplit_solid_inner_pc_bddc_use_faces':'true'})
        prefix='-fieldsplit_solid_inner_'
        if variant=='b2':
            for k,v in [('use_deluxe_scaling','true'),('adaptive_threshold','10'),
                        ('adaptive_nmin','1'),('deluxe_zerorows','true')]:
                cfg[prefix+'pc_bddc_'+k]=v
            cfg[prefix+'sub_schurs_mat_solver_type']='mumps'
            cfg[prefix+'sub_schurs_mat_mumps_icntl_14']='300'
        if variant=='b3':
            cfg[prefix+'pc_bddc_levels']='1'
        if variant in ('b5','b6'):
            cfg[prefix+'pc_bddc_coarse_pc_type']='gamg' if variant=='b5' else 'hypre'
        yield variant,cfg


def generate(target):
    target.mkdir(exist_ok=True,parents=True)
    for size in ('34','257'):
        for name,values in profiles(size):
            for diagnostic in ('','audit','detail'):
                if diagnostic and name.startswith(('pressurehmg','solid','ale')):
                    continue
                chosen = dict(values)
                chosen['-pc_outer_trace']='true'
                if diagnostic:
                    # The reference solve tightens rtol internally. Keep the
                    # adaptive fit at the same tolerance as the production run.
                    for line in Path(__file__).with_name(size+'-history.opts').read_text().splitlines():
                        if line.startswith('-trace_response_'):
                            key,value=line.split()
                            chosen[key]=value
                    chosen['-pc_trace_audit_interval']='17'
                if diagnostic=='detail':
                    chosen['-eon_pressure_error_report']='true'
                    chosen['-eon_full_schur_interval']='6'
                    # This auxiliary solve covers all nonpressure fields.
                    # ASM with the default ILU(0) failed the reference gate.
                    chosen.update({'-full_schur_pc_asm_overlap':'2' if size=='34' else '1',
                                   '-full_schur_sub_pc_type':'ilu','-full_schur_sub_pc_factor_levels':'3',
                                   '-full_schur_sub_pc_factor_mat_ordering_type':'rcm',
                                   '-full_schur_ksp_gmres_restart':'128'})
                path=target/(size+'-'+diagnostic+name+'.opts')
                path.write_text(''.join(k+' '+v+'\n' for k,v in chosen.items()))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target',type=Path)
    generate(parser.parse_args().target)
