"""Velocity metadata and verified local ILU Schur solves, against direct fields."""
import argparse,json,math,re,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
import study_rigid_tube as tube
from verify_schur import compare, compare_physics, fields, generate, physical_records


def check_local_ilu(text,ranks,fsi,sweep=False,override=False):
    def rows(prefix):
        return [dict(re.findall(r'(\w+)=([^\s]+)',s)) for s in text.splitlines() if s.startswith(prefix+' ')]
    reports=rows('solver_report')
    assert len(reports)==3 and all(r['ksp']=='fgmres' and r['pc']=='fieldsplit' and
        int(r['ranks'])==ranks and r['krylov_predict']=='1' and int(r['snes_reason'])>0 and
        int(r['ksp_reason'])>0 and int(r['true_residual_checks'])>=int(r['linear_completed']) and
        int(r['pc_refreshes'])+int(r['pc_reuses'])==int(r['linear_completed']) for r in reports),reports
    nodes={r['prefix']:r['pc'] for r in rows('solver_node')}
    prefix='fieldsplit_flow_' if fsi else ''
    assert nodes[prefix+'fieldsplit_pressure_']=='gamg',nodes
    local='ilu' if ranks==1 else 'bjacobi'
    assert nodes[prefix+'fieldsplit_velocity_']==local,nodes
    if fsi:
        assert nodes['fieldsplit_mesh_']==local,nodes
        structure='asm' if sweep and ranks>1 and not override else local
        assert nodes['fieldsplit_structure_']==structure,nodes
        if sweep and ranks>1:
            children=[r for r in rows('solver_node') if r['prefix']=='fieldsplit_structure_sub_']
            assert {int(r['rank']) for r in children}==set(range(ranks)),children
            assert all(r['ksp']=='preonly' and r['pc']==('lu' if override else 'ilu') for r in children),children
    residuals=rows('linear_residual')
    assert residuals and len(residuals)==sum(int(r['linear_completed']) for r in reports)
    assert 'linear_residual_unavailable' not in text
    for row in residuals:
        norm,rhs=float(row['norm']),float(row['rhs_norm'])
        assert math.isfinite(rhs) and rhs>=0 and 0<=norm<=max(1e-13,1e-9*rhs),row
    return sum(int(r['recycle_projections']) for r in reports)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',required=True);p.add_argument('--mpiexec',required=True)
    p.add_argument('--work',type=Path,required=True);a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True)
    tube.generate(a.work/'mesh',sectors=12,radial=2,axial=4,radius=1,length=2)
    cfg=tube.case_config();cfg['mesh']=str((a.work/'mesh/fluid.msh').resolve())
    cfg['fluid'].update(mode='transient',dt=.02,steps=3)
    cfg['fluid']['boundaries'][1].update(value=0,pressure_time=dict(amplitude=.02,period=2*math.pi/4))
    cfg['time']=dict(scheme='bdf2')
    case=a.work/'case.json';case.write_text(json.dumps(cfg,indent=2)+'\n')
    def run(label,cmd,error=None):
        (a.work/(label+'-command.json')).write_text(json.dumps(list(map(str,cmd)),indent=2)+'\n')
        r=subprocess.run(list(map(str,cmd)),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
        (a.work/(label+'.log')).write_text(r.stdout)
        if error is None:
            assert r.returncode==0 and 'status=success' in r.stdout,r.stdout
        else:
            assert r.returncode!=0 and error in r.stdout and 'status=success' not in r.stdout,r.stdout
        return r.stdout
    direct=a.work/'direct';direct.mkdir(exist_ok=True)
    run('direct',[a.executable,'-case',case,'-output',direct/'solution.vtu'])
    reference=tube.fields(direct,1);results=[]
    for ranks in (1,2,4):
        directory=a.work/f'vector{ranks}';directory.mkdir(exist_ok=True);parts=directory/'parts'
        run(f'prepare{ranks}',[a.executable,'-case',case,'-prepare',parts,'-parts',ranks])
        mpi=[a.mpiexec,'-n',ranks] if ranks>1 else []
        text=run(f'vector{ranks}',mpi+[a.executable,'-case',case,'-partition',parts,
            '-output',directory/'solution.vtu','-schur_pc','-schur_velocity_block3','-snes_lag_jacobian','-2','-solver_report'])
        actual=tube.fields(directory,ranks);assert reference.keys()==actual.keys()
        difference=max(abs(v-w) for n in reference for v,w in zip(reference[n],actual[n]))
        assert math.isfinite(difference) and difference<2e-9,difference
        rows=[dict(re.findall(r'(\w+)=([^\s]+)',s)) for s in text.splitlines() if s.startswith('solver_report ')]
        assert len(rows)==3 and all(int(r['snes_reason'])>0 and int(r['ksp_reason'])>0 for r in rows)
        flows=re.findall(r'^net_outward_flow=([^\s]+)',text,re.M)
        assert flows and all(math.isfinite(float(v)) and abs(float(v))<1e-10 for v in flows)
        results.append(dict(ranks=ranks,maximum_field_difference=difference))
    run('requires-schur',[a.mpiexec,'-n','2',a.executable,'-case',case,'-partition',a.work/'vector2/parts',
        '-output',a.work/'rejected.vtu','-schur_velocity_block3'],error='Schur velocity block3 requires -schur_pc')
    invalid=[a.executable,'-case',case,'-output',a.work/'invalid.vtu','-schur_local_ilu']
    run('local_ilu-requires-schur',invalid,error='-schur_local_ilu requires -schur_pc')
    run('local_ilu-requires-guard',invalid+['-schur_pc','-nonlinear_true_residual','false'],
        error='True residual verification requires')
    run('local_ilu-requires-unscaled',invalid+['-schur_pc','-ksp_diagonal_scale'],
        error='True residual verification requires')
    run('sweep-requires-fsi',invalid+['-schur_pc','-schur_fsi_sweep'],error='-schur_fsi_sweep requires')
    run('sweep-requires-schur',invalid+['-schur_fsi_sweep'],error='-schur_fsi_sweep requires -schur_pc')
    run('sweep-requires-local',[a.executable,'-case',case,'-output',a.work/'invalid.vtu',
        '-schur_pc','-schur_fsi_sweep'],error='-schur_fsi_sweep requires -schur_pc -schur_local_ilu')
    # A stationary, unloaded rigid body has zero startup residual. Reject the
    # incompatible topology before PETSc skips the unused Schur factorization.
    rigid=a.work/'zero-rigid.json'
    rigid.write_text(json.dumps(dict(mesh=str(ROOT/'cases/fsi/cube.msh'),output=str(a.work/'invalid.vtu'),
        fsi=dict(body='rigid',dt=.02,steps=1,mass=2.,damping=.3,stiffness=5.,pressure=0.))))
    run('sweep-requires-elastic',[a.executable,'-case',rigid,'-schur_pc','-schur_local_ilu','-schur_fsi_sweep'],
        error='requires -schur_local_ilu and elastic FSI fields')
    assert not (a.work/'invalid.vtu').exists()
    flags=['-schur_pc','-schur_local_ilu','-nonlinear_krylov_predict','-nonlinear_adaptive_pc',
           '-solver_report','-linear_report','-ksp_rtol','1e-9','-ksp_atol','1e-13','-ksp_max_it','350']
    local_ilu=[];sweeps=[]
    for ranks in (1,2,4):
        mpi=[a.mpiexec,'-n',ranks] if ranks>1 else []
        out=a.work/f'local_ilu-fluid{ranks}.vtu'
        text=run(out.stem,mpi+[a.executable,'-case',case,'-partition',a.work/f'vector{ranks}/parts',
            '-output',out,*flags])
        item=dict(ranks=ranks,fluid_projections=check_local_ilu(text,ranks,False),
                  fluid=compare(fields(direct/'solution.vtu',1),fields(out,ranks)))
        if ranks==1:
            fsi=generate(a.work/'domains',3)
            config=json.loads(fsi.read_text())
            config['fsi']['steps']=3
            fsi.write_text(json.dumps(config))
            base=a.work/'fsi-direct.vtu'
            history=physical_records(run('fsi-direct',[a.executable,'-case',fsi,'-output',base]))
        parts=a.work/f'domains/parts{ranks}'
        run(f'fsi-prepare{ranks}',[a.executable,'-case',fsi,'-prepare',parts,'-parts',ranks])
        out=a.work/f'local_ilu-fsi{ranks}.vtu'
        text=run(out.stem,mpi+[a.executable,'-case',fsi,'-partition',parts,'-output',out,'-fsi_coo',*flags])
        compare_physics(history,physical_records(text))
        item.update(fsi_projections=check_local_ilu(text,ranks,True),fsi=compare(fields(base,1),fields(out,ranks)),
                    solid=compare(fields(base.with_stem('fsi-direct_solid'),1),
                                  fields(out.with_stem(out.stem+'_solid'),ranks)))
        local_ilu.append(item)
        for override in ([False,True] if ranks==2 else [False]):
            # Verify that explicit parent and local sub-PC choices both win.
            extra=(['-fieldsplit_structure_pc_type','bjacobi','-fieldsplit_structure_sub_pc_type','lu',
                    '-fieldsplit_structure_sub_pc_factor_mat_solver_type','petsc'] if override else [])
            out=a.work/f'sweep-fsi{ranks}-{int(override)}.vtu'
            text=run(out.stem,mpi+[a.executable,'-case',fsi,'-partition',parts,'-output',out,'-fsi_coo',*flags,
                                  '-schur_fsi_sweep','-solver_rank_report',*extra])
            check_local_ilu(text,ranks,True,sweep=True,override=override)
            compare_physics(history,physical_records(text))
            sweeps.append(dict(ranks=ranks,override=override,fluid=compare(fields(base,1),fields(out,ranks)),
                               solid=compare(fields(base.with_stem('fsi-direct_solid'),1),
                                             fields(out.with_stem(out.stem+'_solid'),ranks))))
    assert len(local_ilu)==3 and sum(row['fsi_projections']+row['fluid_projections'] for row in local_ilu)>0,local_ilu
    (a.work/'summary.json').write_text(json.dumps(dict(passed=True,results=results,local_ilu=local_ilu,sweeps=sweeps,scope='Three transient steps; not long-cycle accuracy or performance qualification'),indent=2)+'\n')
    print(json.dumps(results))

if __name__=='__main__':main()
