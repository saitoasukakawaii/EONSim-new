"""Build complete --profile files. Each variant changes one block of the #214 profile."""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {'ale': 'mesh', 'pressure': 'fluid_fieldsplit_pressure', 'solid': 'solid'}
VARIANTS = ('base', 'schwarz1', 'schwarz2', 'schwarz3', 'node', 'basic', 'restrict',
            'multiplicative', 'icc0', 'icc1', 'hmis', 'ilu0', 'gaussian', 'agg2',
            'sweeps2', 'p3', 'hmg-jacobi', 'hmg-fresh', 'hmg-lu', 'boomer', 'hmg-fine')


def prefixed(prefix, settings):
    return {prefix+k: str(v) for k,v in settings.items()}


def boomer(field):
    opts = dict(pc_type='hypre',pc_hypre_type='boomeramg')
    amg = dict(coarsen_type='PMIS',interp_type='ext+i',P_max='4',
               agg_nl='3' if field=='pressure' else '1',no_CF='true')
    if field != 'pressure':
        amg.update(numfunctions='3',strong_threshold='0.5',max_levels='4',
                   relax_type_up='backward-l1-Gauss-Seidel',relax_type_down='l1-Gauss-Seidel',
                   relax_type_coarse='symmetric-SOR/Jacobi',grid_sweeps_coarse='2')
    opts.update(prefixed('pc_hypre_boomeramg_', amg))
    return opts


def hmg(field, variant, overlap):
    # Only the coarsening/interpolation stage of HMG uses the inner hypre PC.
    inner = {k:v for k,v in boomer(field).items()
             if 'relax_type' not in k and 'grid_sweeps' not in k and not k.endswith('no_CF')}
    inner['pc_hypre_boomeramg_max_levels'] = '4'
    opts = prefixed('hmg_inner_', inner)
    opts.update(pc_type='hmg',pc_hmg_reuse_interpolation='false' if variant=='hmg-fresh' else 'true',
                mg_levels_ksp_type='richardson',mg_levels_ksp_max_it='1',mg_levels_ksp_norm_type='none',
                mg_coarse_ksp_type='richardson',mg_coarse_ksp_max_it='2',
                mg_coarse_ksp_norm_type='none',mg_coarse_pc_type='jacobi')
    if variant == 'hmg-lu':
        opts.update(mg_coarse_ksp_type='preonly',mg_coarse_pc_type='lu',
                    mg_coarse_pc_factor_mat_solver_type='mumps')
        del opts['mg_coarse_ksp_max_it']
        del opts['mg_coarse_ksp_norm_type']
    asm = dict(pc_type='asm',pc_asm_overlap=str(overlap),
               pc_asm_type='basic' if variant=='basic' else 'restrict',
               sub_ksp_type='preonly',sub_pc_type='icc' if variant in ('icc0','icc1') else 'ilu',
               sub_pc_factor_levels='1' if variant=='icc1' else '0')
    if variant=='multiplicative':
        # Local multiplicative composition, global restricted additive exchange.
        asm.update(pc_asm_local_blocks='2',pc_asm_local_type='multiplicative')
    if variant in ('hmg-jacobi','hmg-fine'):
        opts['mg_levels_pc_type'] = 'jacobi'
        if variant == 'hmg-fine':
            asm.update(ksp_type='richardson',ksp_max_it='1',ksp_norm_type='none')
            opts.update(prefixed('mg_fine_',asm))
    else:
        opts.update(prefixed('mg_levels_',asm))
    return opts


def block(field, variant, overlap=1):
    if field not in FIELDS or variant not in VARIANTS or overlap not in (0,1,2):
        raise ValueError('invalid block configuration')
    hybrid = variant in ('basic','restrict','icc0','icc1','multiplicative') or variant.startswith('hmg-')
    if overlap != 1 and (not hybrid or variant == 'hmg-jacobi'):
        raise ValueError('overlap belongs to HMG ASM only')
    if field == 'pressure' and variant in ('node','icc0','icc1'):
        raise ValueError('node or ICC requires an appropriate vector operator')
    if hybrid:
        return hmg(field,variant,overlap)
    opts = boomer(field)
    stem = 'pc_hypre_boomeramg_'
    if variant.startswith('schwarz'):
        opts[stem+'smooth_type'] = 'Schwarz-smoothers'
        opts[stem+'smooth_num_levels'] = variant[-1]
    elif variant == 'node':
        # PETSc 3.23.7 reads this option as both a bool and an integer.
        opts[stem+'nodal_relaxation'] = '1'
    elif variant == 'hmis':
        opts[stem+'coarsen_type'] = 'HMIS'
    elif variant == 'ilu0':
        opts[stem+'smooth_type'] = 'ILU'
        opts[stem+'smooth_num_levels'] = '1'
        opts[stem+'ilu_level'] = '0'
    elif variant == 'gaussian':
        opts[stem+'relax_type_coarse'] = 'Gaussian-elimination'
        opts[stem+'grid_sweeps_coarse'] = '1'
    elif variant == 'agg2':
        opts[stem+'agg_nl'] = '2'
    elif variant == 'sweeps2':
        opts[stem+'grid_sweeps_down'] = opts[stem+'grid_sweeps_up'] = '2'
    elif variant == 'p3':
        opts[stem+'P_max'] = '3'
    return opts


def profile(size,field,variant,overlap=1):
    opts = {}
    for suffix in ('.opts','-drift.opts'):
        src = ROOT/(str(size)+suffix)
        opts.update(line.split() for line in src.read_text().splitlines() if line.strip())
    if variant == 'base':
        if overlap != 1:
            raise ValueError('baseline uses original overlap')
        return opts
    prefix = '-fieldsplit_'+FIELDS[field]+'_'
    # Merely overlaying new options leaves unused parameters behind.
    settings = block(field,variant,overlap)
    if field == 'pressure' and str(size) == '34':
        inner = 'hmg_inner_' if settings['pc_type'] == 'hmg' else ''
        settings[inner+'pc_hypre_boomeramg_agg_num_paths'] = '2'
        settings[inner+'pc_hypre_boomeramg_max_coarse_size'] = '32'
    opts = {k:v for k,v in opts.items() if not k.startswith(prefix)}
    opts.update(prefixed(prefix,settings))
    return opts


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('size',choices=('34','257'))
    p.add_argument('field',choices=sorted(FIELDS))
    p.add_argument('variant',choices=VARIANTS)
    p.add_argument('--overlap',type=int,default=1,choices=(0,1,2))
    args = p.parse_args()
    for k,v in sorted(profile(args.size,args.field,args.variant,args.overlap).items()):
        print(k,v)
