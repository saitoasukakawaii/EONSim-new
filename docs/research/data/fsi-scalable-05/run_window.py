"""Run one cold-start window against a frozen partition and retain the raw solver receipt."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[3]
sys.path.insert(0, str(HERE.parent / 'fsi-scalable-02'))
from paired_tube import compare, digest, physical, read_mesh, run, save
from arterial_ksp import options
from tube_checkpoint import checkpoint_receipt, last_two_cycles, verified_prefix
from resource_accounting import direct_memory_budget, resource_hours
from physics_telescope import COARSE_FIELDS, EXPERIMENT, coarse_receipt, measured_receipt, solver_flags as physics_telescope_flags
from scale_c import (HYBRID_SECONDS, SOLVE_SECONDS, equal_core_reference, hybrid_bindings,
                     prepare_partition, read_bindings, verify_baseline)
from tube_protocol import archived_case, audit_corrections, compare_trajectories, output_manifest, select, solver_options


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case', choices=('A', 'B', 'C'))
    cli.add_argument('steps', type=int, choices=(1, 4, 20, 32, 64, 100, 128, 224))
    cli.add_argument('profile')
    cli.add_argument('binary', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('--startup-period',action='store_true',help='B from the frozen zero-time initial condition to 1 s, eight equal phases')
    cli.add_argument('--reference', type=Path)
    cli.add_argument('--scaling-from',type=Path,help='32/128-rank cold C20 diagnostic anchored to a qualified C64 fixed window')
    cli.add_argument('--c-layout',choices=('128x1','64x2'),help='fresh equal-core C4/C20 window with measured preparation and binding')
    cli.add_argument('--hybrid-from',type=Path,help='qualified 128-by-1 C20 comparator for the 64-by-2 worker diagnostic')
    cli.add_argument('--save-checkpoint', action='store_true', help='write a checked native HDF5 generation for continuation')
    cli.add_argument('--resume-from',type=Path,help='continue the selected profile from its own qualified window')
    cli.add_argument('--prefix-pair',type=Path,help='independent iterative partner required for a direct prefix')
    cli.add_argument('--sample-rank-zero',action='store_true',help='sample user CPU stacks in rank zero at 49 Hz for the diagnostic')
    cli.add_argument('--coarse-cost-profile',action='store_true',help='separate measured 128x1 per-rank/generation costs')
    cli.add_argument('--profile-events',action='store_true',help='separate qualified C20 diagnostic with rank-wise PETSc event counters')
    cli.add_argument('--formal', action='store_true', help='omit componentwise and line-search diagnostics')
    cli.add_argument('--pc', choices=('physics','pressure-mg'), default='physics')
    cli.add_argument('--coarse-child-lu',action='store_true')
    cli.add_argument('--measured-coarse',action='store_true',help='inspect each actual physics GAMG coarse operator')
    cli.add_argument('--gamg-telescope',choices=(EXPERIMENT,))
    cli.add_argument('--gamg-baseline',type=Path,help='qualified cold 20-step physics window on the same case and partition')
    cli.add_argument('--owner', choices=('on','off'), default='on')
    cli.add_argument('--coarse-rows', type=int, default=64)
    cli.add_argument('--mg-scale', action='store_true')
    cli.add_argument('--solid-events',action='store_true',help='collect structural extraction, refresh, setup and apply costs')
    cli.add_argument('--solid-rtol',type=float,help='predeclared GMRES relative tolerance on the structure subproblem')
    cli.add_argument('--solid-iterative',action='store_true',help='use GMRES(40)/GAMG for the free structure block')
    cli.add_argument('--solid-block-return',action='store_true',help='finest free structural block correction after ordinary smoothing')
    cli.add_argument('--limit', type=int, required=True, help='Process-tree wall budget in seconds')
    cli.add_argument('--direct-rss-gib',type=int,choices=(140,180),default=140,
                     help='Process-tree RSS limit for a diagnostic C LU trajectory')
    args = cli.parse_args()
    if args.sample_rank_zero and not args.profile_events:
        cli.error('rank-zero sampling requires the separate event profile')
    if args.coarse_child_lu and not (args.measured_coarse and args.c_layout=='128x1'):
        cli.error('serial child factors require measured coarse on the 128x1 layout')
    if args.coarse_cost_profile and not (args.profile_events and args.measured_coarse and args.c_layout=='128x1'):
        cli.error('coarse cost profiling requires measured-coarse, --profile-events and the 128x1 layout')
    if args.profile_events and (args.case!='C' or args.steps not in ((4,20) if args.coarse_cost_profile else (20,)) or args.profile!='fixed-1e-6'
            or args.pc!='physics' or args.formal or args.resume_from or not args.reference):
        cli.error('event profiling uses a separate cold C20 physics window and its existing independent reference')
    if args.startup_period and (args.case!='B' or args.steps not in (32,64,128) or args.profile not in ('lu','fixed-1e-6')
            or args.pc!='physics' or args.resume_from or args.save_checkpoint or args.formal or args.gamg_telescope
            or args.measured_coarse or args.c_layout or args.scaling_from or args.hybrid_from):
        cli.error('startup-period requires a cold B32/64/128 fixed or independent LU trajectory')
    if args.steps in (64,128) and not args.startup_period:
        cli.error('64 and 128 steps are declared for the one-second startup-period study')
    dt=1/args.steps if args.startup_period else 1/32
    interval=args.steps//8 if args.startup_period else 4
    if args.direct_rss_gib!=140 and (args.case!='C' or args.profile!='lu' or args.formal or args.steps<20):
        cli.error('the 180 GiB envelope is declared only for independent C20+ direct reference jobs')
    if args.measured_coarse and (args.gamg_telescope or args.gamg_baseline or args.pc!='physics'
            or args.profile!='fixed-1e-6' or args.resume_from or args.steps not in (1,4,20)):
        cli.error('measured coarse uses a cold fixed-1e-6 physics window')
    if args.gamg_telescope or args.gamg_baseline:
        if (not args.gamg_baseline or not args.gamg_telescope or args.scaling_from or args.hybrid_from or args.steps not in (1,4,20)
                or args.pc!='physics' or args.profile!='fixed-1e-6' or args.resume_from):
            cli.error('single-rank GAMG Telescope requires the declared cold physics layout, fixed-1e-6 and its qualified baseline')
    if (args.prefix_pair and not args.resume_from) or (args.resume_from and args.formal):
        cli.error('a restart is a separately timed continuation; --prefix-pair requires --resume-from')
    if args.solid_rtol is not None and (not args.solid_iterative or not 0<args.solid_rtol<1):
        cli.error('invalid iterative structural tolerance')
    if (args.solid_iterative or args.solid_events) and not args.solid_block_return:
        cli.error('solid options require --solid-block-return')
    if args.solid_block_return and not (args.pc=='pressure-mg' and args.case in ('B','C')
            and args.steps in (4,20) and args.profile=='fixed-1e-6' and args.reference
            and not args.formal and not args.resume_from and args.coarse_rows==64
            and args.owner==('on' if args.case=='B' else 'off') and args.mg_scale==(args.case=='B')):
        cli.error('solid-block return requires the qualified frozen recipe: B --owner on --mg-scale, C --owner off')
    if args.coarse_rows<=0 or ((args.pc!='pressure-mg' or args.profile=='lu') and
            (args.mg_scale or args.owner!='on' or args.coarse_rows!=64 or
             (args.pc=='pressure-mg' and args.profile=='lu'))):
        cli.error('owner, Telescope and internal scaling require a pressure-mg candidate')
    archived,origin,origin_sha = archived_case(args.case)
    part = Path(origin['command'][origin['command'].index('-partition') + 1])
    ranks = {'A': 4, 'B': 32, 'C': 64}[args.case]
    if args.c_layout:
        ranks,threads=map(int,args.c_layout.split('x'))
        if (args.case!='C' or args.steps not in (4,20) or args.profile!='fixed-1e-6' or args.pc!='physics'
                or not args.reference or args.scaling_from or args.hybrid_from or args.resume_from or args.gamg_telescope
                or resource_hours(ranks,os.getenv('SLURM_JOB_CPUS_PER_NODE'),None)['allocated_cpus']!=ranks*threads):
            cli.error('equal-core screening requires cold C4/C20 physics, current C64 LU and 128 allocated cores')
    hybrid=bool(args.hybrid_from) or args.c_layout=='64x2'
    if args.scaling_from:
        ranks=int(os.environ['SLURM_NTASKS'])
        if (args.case!='C' or args.steps!=20 or ranks not in SOLVE_SECONDS or not args.reference or args.formal
                or args.resume_from or args.limit!=SOLVE_SECONDS[ranks]):
            cli.error('strong scaling uses cold diagnostic C20, its C64 LU reference and the fixed 32/128-rank budget')
    if args.hybrid_from and (args.scaling_from or args.case!='C' or args.steps!=20 or args.profile!='fixed-1e-6'
            or args.pc!='physics' or args.formal or args.resume_from or not args.reference or args.limit!=HYBRID_SECONDS
            or os.getenv('SLURM_NTASKS')!='64' or os.getenv('SLURM_CPUS_PER_TASK')!='2'
            or resource_hours(64,os.getenv('SLURM_JOB_CPUS_PER_NODE'),None)['allocated_cpus']!=128):
        cli.error('hybrid requires cold C20, a qualified C64 pair and the declared 64-by-2 diagnostic allocation')
    affinity = sorted(os.sched_getaffinity(0))
    if not os.getenv('SLURM_JOB_ID') or len(affinity) != ranks*(2 if hybrid else 1) or os.getenv('PETSC_OPTIONS'):
        cli.error('CPU allocation or PETSC_OPTIONS differs from the requested layout')
    binary = args.binary.resolve(strict=True)
    source = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=SOURCE, text=True).strip()
    build = json.loads((binary.parent / 'build-receipt.json').read_text())
    compiled_paths = ['src', 'include', 'cmake', 'CMakeLists.txt']
    source_diff = subprocess.run(['git','diff','--quiet',build['source'],source,'--',*compiled_paths],
                                 cwd=SOURCE).returncode
    if build['binary'] != digest(binary) or source_diff:
        cli.error('build receipt differs from executable or checkout')
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    policy = select('CALIBRATED-v2', args.profile)
    row = dict(case=args.case, steps=args.steps, profile=args.profile, policy=policy,
               source=source, compiled_source=build['source'], binary=build['binary'], job=os.environ['SLURM_JOB_ID'],
               ranks=ranks, affinity=affinity, formal=args.formal,
               allocation=os.getenv('SLURM_JOB_CPUS_PER_NODE'),
               limit_seconds=args.limit, rss_limit=args.direct_rss_gib*2**30,
               archive_receipt=origin_sha, qualification='open')
    row['preconditioner'] = dict(pc='lu' if args.profile=='lu' else args.pc)
    if args.reference:
        row['reference_directory']=str(args.reference.resolve())
    if args.gamg_telescope:
        row['preconditioner']['gamg_telescope']=args.gamg_telescope
    if args.measured_coarse:
        row['preconditioner']['coarse_policy']='measured_single_owner'
        if args.coarse_child_lu: row['preconditioner']['child_pc']='lu'
    if args.pc=='pressure-mg':
        row['preconditioner'].update(owner=args.owner,coarse_rows=args.coarse_rows,mg_scale=args.mg_scale)
    try:
        if args.case=='C' and (args.profile=='lu' or (args.solid_block_return and not args.solid_iterative)):
            row['memory_preflight']=direct_memory_budget(row['rss_limit'])
        for name in ('case.json', 'fluid.msh', 'solid.msh'):
            if digest(archived/name) != origin['inputs'][name]:
                raise ValueError('Frozen input changed: ' + name)
            shutil.copyfile(archived/name, out/name)
        archive_ranks=64 if args.scaling_from or args.c_layout else ranks
        pieces = {name: digest(part/name) for name in
                  ['manifest.yaml', *(f'rank_{i}.h5' for i in range(archive_ranks))]}
        if any(origin['partition'].get(name) != sha for name, sha in pieces.items()):
            raise ValueError('Frozen partition differs from the archived receipt')
        row['partition'] = pieces
        config = json.loads((out/'case.json').read_text())
        if args.startup_period:
            row['study']='startup_0_to_1s'
            config['fsi'].update(dt=dt,output_interval=interval)
        if args.startup_period or args.steps != config['fsi']['steps']:
            config['fsi'].update(steps=args.steps, checkpoint_interval=args.steps)
            save(out/'case.json', config)
        row['inputs'] = {name: digest(out/name) for name in ('case.json', 'fluid.msh', 'solid.msh')}
        scaling_base=args.scaling_from
        if args.hybrid_from:
            row['pure_mpi_comparison']=equal_core_reference(args.hybrid_from.resolve(strict=True),
                args.reference.resolve(strict=True),row)
            scaling_base=Path(row['pure_mpi_comparison']['baseline_directory'])
        if scaling_base:
            row['scaling']=verify_baseline(scaling_base.resolve(strict=True),
                args.reference.resolve(strict=True),row,pieces)
        if args.c_layout:
            prep_env=dict(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_DYNAMIC='FALSE')
            os.environ.update(prep_env)
        if args.scaling_from or args.c_layout:
            part,row['partition']=prepare_partition(out,binary,ranks,row)
        if args.c_layout:
            row['partition_preparation']['thread_environment']=prep_env
        start=0
        generation=None
        if args.resume_from:
            previous,segments,generation=verified_prefix(args.resume_from.resolve(strict=True),row,out,
                args.prefix_pair.resolve(strict=True) if args.prefix_pair else None)
            start=previous['steps']
            if args.case=='C' and args.steps in (32,100,224) and start!={32:20,100:32,224:100}[args.steps]:
                raise ValueError('C continuation must extend the qualified preceding milestone')
            row.update(prefix_segments=segments, prefix_T_job=sum(s['T_job'] for s in segments),
                       prefix_receipt=segments[-1]['window_sha256'], restart_generation=str(generation))
            if args.prefix_pair:
                row['prefix_pair_receipt']=digest(args.prefix_pair/'window.json')
                row['prefix_pair_directory']=str(args.prefix_pair.resolve())
        row.update(start_step=start, segment_steps=args.steps-start)
        recipe = [] if args.profile == 'lu' else options('inner-mgs')
        if args.gamg_telescope:
            baseline=args.gamg_baseline.resolve(strict=True)
            base=json.loads((baseline/'window.json').read_text())
            if (base['case']!=args.case or base['steps']!=20 or base.get('start_step',0)!=0 or
                    base['qualification']!='independent_pair_passed' or base.get('preconditioner',{'pc':'physics'})!={'pc':'physics'} or
                    any(base[k]!=row[k] for k in ('ranks','binary','compiled_source','policy','partition','archive_receipt')) or
                    base['log_sha256']!=digest(baseline/'solve.log') or
                    any(base['inputs'][k]!=row['inputs'][k] for k in ('fluid.msh','solid.msh'))):
                raise ValueError('The single-owner coarse baseline does not match the qualified cold 20-step physics trajectory')
            row['gamg_baseline']=dict(directory=str(baseline),window_sha256=digest(baseline/'window.json'),
                fields=coarse_receipt((baseline/'solve.log').read_text(),ranks,20,False,base['linear']['effective_options']))
            recipe.extend(physics_telescope_flags(ranks))
        if args.pc=='pressure-mg':
            sys.path.insert(0,str(SOURCE/'tests'))
            from verify_fsi_multigrid import flags
            recipe = flags('mono_pressure_auto',ports=True,coarse_rows_per_rank=args.coarse_rows)
            recipe[recipe.index('-ksp_max_it')+1] = '500'
            prefix = '-rcr_bulk_monolithic_mg_'
            recipe += [prefix+'braess_local_fields',str(args.owner=='on').lower(),
                       prefix+'field_scaling',str(args.mg_scale).lower()]
            if args.solid_block_return:
                recipe+=[prefix+'solid_block_return','true']
                row['preconditioner']['solid_block_return']=True
                if args.solid_iterative:
                    recipe += [prefix+'solid_iterative','true']
                    if args.solid_rtol is not None:
                        recipe += [prefix+'solid_rtol',str(args.solid_rtol)]
                    row['preconditioner']['solid_solver']='gmres_gamg'
            recipe = [v for v in recipe if v not in ('-solver_report','-linear_report')]
            if args.formal:
                recipe = [v for v in recipe if v not in ('-pc_plan_report','-rcr_port_report')]
            else:
                recipe += [prefix+'report','true']
        if args.measured_coarse:
            recipe.extend(['-pc_plan_measured_coarse','true'])
            if args.coarse_child_lu: recipe.extend(['-pc_plan_coarse_child_lu','true'])
        policy_flags = solver_options(policy, diagnostics=not args.formal)
        # The same outer option must never appear twice in a campaign command.
        for key in ('-ksp_rtol', '-ksp_atol', '-ksp_type', '-ksp_norm_type', '-ksp_pc_side'):
            if key in recipe and key in policy_flags:
                pos = recipe.index(key)
                del recipe[pos:pos+2]
        check_bindings=bool(args.c_layout) or (args.case=='C' and args.steps==20 and not args.formal and not args.resume_from)
        cmd = ['/opt/software/openmpi-4.1.8-gcc-11.5.0/bin/mpiexec', '--map-by', 'ppr:32:socket:PE=2' if hybrid else 'core',
               '--bind-to', 'core', *(['--report-bindings'] if check_bindings else []),
               '-n', str(ranks), *(['bash',str(HERE/'hybrid_rank.sh')] if hybrid else []), str(binary), '-case', 'case.json',
               '-partition', str(part), *recipe, *policy_flags]
        if args.solid_events:
            cmd+=['-rcr_bulk_monolithic_mg_profile_levels','true','-log_view',':'+str(out/'solid-events.csv')+':ascii_csv']
        if args.profile_events:
            if args.coarse_cost_profile:
                cmd+=['-pc_plan_coarse_cost_profile','true']
            if args.sample_rank_zero:
                index=cmd.index(str(binary))
                cmd[index:index]=['bash',str(HERE.parent/'fsi-scalable-06'/'sample_rank.sh'),str(out/'rank0.perf')]
            cmd+=['-fsi_assembly_report','true','-log_view',':'+str(out/'events.csv')+':ascii_csv']
            for coarse_prefix in COARSE_FIELDS:
                cmd.extend(['-'+coarse_prefix.removesuffix('mg_coarse_')+'pc_mg_log','true'])
        save_checkpoint = args.save_checkpoint or (args.case=='C' and args.steps>=20 and not args.formal)
        if save_checkpoint:
            cmd += ['-checkpoint',str(out/'checkpoint')]
        if generation:
            cmd += ['-restart',str(generation)]
        if not args.formal:
            cmd.extend(['-snes_monitor', '-snes_linesearch_monitor'])
        row['thread_environment'] = dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
        if args.c_layout=='128x1':
            cmd.extend(['-fsi_threads','1'])
        if hybrid:
            cmd.extend(['-fsi_threads','2'])
            row['thread_environment'].update(OMP_NUM_THREADS='2',OMP_DYNAMIC='FALSE',OMP_PLACES='cores',
                OMP_PROC_BIND='close',OMP_DISPLAY_AFFINITY='TRUE')
        os.environ.update(row['thread_environment'])
        run(out, cmd, row, args.limit, row['rss_limit'],trace_rss=args.direct_rss_gib==180)
        if hybrid:
            topology=subprocess.check_output(['lscpu','-p=CPU,CORE,SOCKET'],text=True)
            row['hybrid_bindings']=hybrid_bindings((out/'solve.log').read_text(),topology)
        elif check_bindings:
            row['rank_bindings']=read_bindings((out/'solve.log').read_text(),ranks)
        if args.c_layout:
            topology=subprocess.check_output(['lscpu','-p=CPU,CORE,SOCKET,NODE'],text=True)
            row['cpu_topology']=[list(map(int,line.split(','))) for line in topology.splitlines()
                                 if line and not line.startswith('#')]
            if hybrid:
                by_cpu={cpu:node for cpu,core,socket,node in row['cpu_topology']}
                row['numa_by_rank']={rank:sorted({by_cpu[cpu] for cpu in workers.values()})
                                     for rank,workers in row['hybrid_bindings']['worker_cpu_by_rank'].items()}
            else:
                by_core={(socket,core):node for cpu,core,socket,node in row['cpu_topology']}
                row['numa_by_rank']={rank:[by_core[socket,core]]
                                     for rank,(socket,core,hwt) in row['rank_bindings'].items()}
        row['linear'] = audit_corrections(out, args.steps, ranks, policy,start)
        if args.solid_block_return:
            from tube_protocol import records
            setups=records((out/'solve.log').read_text().splitlines(),'mg_solid_block ')
            if (not setups or any(int(v['rows'])<=0 or int(v['nnz'])<=0 for v in setups)
                    or row['linear']['effective_options'].get('-rcr_bulk_monolithic_mg_solid_block_return')!='true'):
                raise ValueError('Missing actual free structural block setup or effective option')
            if any(v.get('solver','mumps')!=('gmres_gamg' if args.solid_iterative else 'mumps') for v in setups):
                raise ValueError('Unexpected structural block solver')
            if args.solid_rtol is not None and any(float(v['rtol'])!=args.solid_rtol for v in setups):
                raise ValueError('Actual structural tolerance differs from declaration')
            row['solid_blocks']=setups
            if args.solid_events:
                sys.path.insert(0,str(HERE.parent/'fsi-scalable-08'))
                from solid_events import audit_events
                row['solid_events']=audit_events(out/'solid-events.csv',ranks)
                row['solid_events_sha256']=digest(out/'solid-events.csv')
        if args.measured_coarse:
            row['measured_coarse']=measured_receipt((out/'solve.log').read_text(),ranks,args.steps,'lu' if args.coarse_child_lu else 'jacobi')
        if args.gamg_telescope:
            row['gamg_coarse_fields']=coarse_receipt((out/'solve.log').read_text(),ranks,args.steps,True,
                row['linear']['effective_options'])
        if save_checkpoint:
            row['checkpoint'] = checkpoint_receipt(out/'checkpoint',args.steps,ranks)
        row['outputs'] = output_manifest(out, args.steps, ranks,start,dt=dt,interval=interval)
        row['qualification'] = 'linear_window_only'
        if args.steps >= 4:
            meshes = [read_mesh(out/(name+'.msh')) for name in ('fluid','solid')]
            state = physical(out, 'eon', meshes, args.steps, ranks,start_step=start,dt=dt,interval=interval)
            checks = compare(state, state)
            if not all(0 <= v <= 1 for v in checks.values()):
                raise ValueError('Frozen per-run physical budget failed')
            row['physical'] = checks
            if args.steps==224:
                row['periodic']=last_two_cycles(out,meshes,ranks,start,state)
            row['qualification'] = 'awaiting_independent_crosscheck'
            if args.reference:
                ref = args.reference.resolve(strict=True)
                prev = json.loads((ref/'window.json').read_text())
                if args.case=='C':
                    from resource_accounting import verify_direct_memory_receipt
                    verify_direct_memory_receipt(prev)
                ref_ranks=64 if args.scaling_from or args.c_layout else ranks
                expected_partition=pieces if args.scaling_from or args.c_layout else row['partition']
                if (prev['qualification'] != 'awaiting_independent_crosscheck' or prev.get('start_step',0)!=start or
                        prev['profile'] != 'lu' or args.profile == 'lu' or
                        prev['ranks']!=ref_ranks or prev['partition']!=expected_partition or
                        any(prev[k] != row[k] for k in ('inputs', 'binary', 'compiled_source')) or
                        prev['log_sha256'] != digest(ref/'solve.log')):
                    raise ValueError('Invalid or incompatible independent LU reference candidate')
                if start and prev['prefix_receipt']!=previous['reference_receipt']:
                    raise ValueError('Resumed algorithms do not extend the same independently qualified pair')
                audit_corrections(ref, args.steps, ref_ranks, select('CALIBRATED-v2','lu'),start)
                snapshot = output_manifest(ref,args.steps,ref_ranks,start,dt=dt,interval=interval)
                if 'outputs' in prev and snapshot!=prev['outputs']:
                    raise ValueError('Reference outputs changed since its run')
                row['reference_outputs'] = snapshot
                row['comparison'] = compare_trajectories(out, ref, args.steps, meshes,
                                                          ranks=(ranks,ref_ranks), policy=policy, starts=(start,start),dt=dt,interval=interval)
                row['reference_receipt'] = digest(ref/'window.json')
                row['qualification'] = 'independent_pair_passed'
                if args.scaling_from:
                    speedup=row['scaling']['baseline_seconds']/row['T_job']
                    row['scaling_result']=dict(diagnostic_samples=1,relative_to_64=speedup,
                        relative_parallel_efficiency=speedup*64/ranks,
                        partition_seconds=row['partition_preparation']['T_job'])
                if args.hybrid_from:
                    pure_seconds=row['pure_mpi_comparison']['T_job']
                    row['equal_core_result']=dict(diagnostic_samples=1,pure_128_seconds=pure_seconds,
                        hybrid_64_by_2_seconds=row['T_job'],relative_to_pure_128=pure_seconds/row['T_job'],
                        active_physical_core_hours=128*row['T_job']/3600)
        if args.profile_events:
            import csv
            with (out/'events.csv').open() as f:
                event_ranks={int(r['Rank']) for r in csv.DictReader(f) if r.get('Rank','').isdigit()}
            if event_ranks!=set(range(ranks)):
                raise ValueError('Incomplete rank-wise PETSc event data')
            row['event_profile']=dict(file='events.csv',sha256=digest(out/'events.csv'),
                interpretation='Inclusive per-event statistics. Times and reductions may be nested.')
            if args.coarse_cost_profile:
                sys.path.insert(0,str(HERE.parent/'fsi-scalable-07'))
                from coarse_cost import audit_cost
                row['coarse_cost']=audit_cost(out,ranks,row['linear']['ksp_iterations'])
            if args.sample_rank_zero:
                perf=out/'rank0.perf'
                if not perf.is_file() or not perf.stat().st_size:
                    raise ValueError('Missing rank-zero CPU samples')
                row['event_profile']['rank0_cpu_samples']=dict(bytes=perf.stat().st_size,sha256=digest(perf),
                    frequency_hz=49,event='cpu-clock:u',stack='fp')
        if args.c_layout:
            prep=row['partition_preparation']['T_job']
            row.update(layout=args.c_layout,T_prepare=prep,T_total=prep+row['T_job'],
                       total_allocated_core_hours=128*(prep+row['T_job'])/3600,
                       total_active_rank_hours=(prep+ranks*row['T_job'])/3600)
        row['covered_steps']=args.steps
        row['cumulative_T_job']=row.get('prefix_T_job',0)+row['T_job']
    except Exception as error:
        row.update(qualification='failed', error=str(error))
        raise
    finally:
        if (out/'solve.log').is_file():
            log = (out/'solve.log').read_text(errors='replace')
            row['accepted_steps'] = list(map(int, re.findall(r'^fsi_step=(\d+)', log, re.M)))
            row.update(resource_hours(ranks,row['allocation'],row.get('T_job')))
        save(out/'window.json', row)


if __name__ == '__main__':
    main()
