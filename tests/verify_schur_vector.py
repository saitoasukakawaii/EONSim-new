"""Velocity metadata and verified fast Schur solves, against direct fields."""
import argparse,json,math,re,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
import study_rigid_tube as tube
from verify_schur import compare, compare_physics, fields, generate, physical_records


def check_fast(text,ranks,fsi):
    def rows(prefix):
        return [dict(re.findall(r'(\w+)=([^\s]+)',s)) for s in text.splitlines() if s.startswith(prefix+' ')]
    reports=rows('solver_report')
    assert len(reports)==3 and all(r['ksp']=='fgmres' and r['pc']=='fieldsplit' and
        int(r['ranks'])==ranks and r['krylov_predict']=='1' and int(r['snes_reason'])>0 and
        int(r['ksp_reason'])>0 and int(r['true_residual_checks'])>=int(r['linear_completed']) and
        int(r['pc_refreshes'])+int(r['pc_reuses'])==int(r['linear_completed']) for r in reports),reports
    nodes={r['prefix'] for r in rows('solver_node') if r['pc']=='hypre'}
    prefix='fieldsplit_flow_' if fsi else ''
    expected={prefix+'fieldsplit_velocity_',prefix+'fieldsplit_pressure_'}
    if fsi: expected.update(('fieldsplit_mesh_','fieldsplit_structure_'))
    assert expected<=nodes,nodes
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
    def run(label,cmd,error=None,probe=False):
        (a.work/(label+'-command.json')).write_text(json.dumps(list(map(str,cmd)),indent=2)+'\n')
        r=subprocess.run(list(map(str,cmd)),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
        (a.work/(label+'.log')).write_text(r.stdout)
        if probe and r.returncode and '-schur_fast requires PETSc configured with hypre' in r.stdout:
            return None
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
    invalid=[a.executable,'-case',case,'-output',a.work/'invalid.vtu','-schur_fast']
    run('fast-requires-schur',invalid,error='-schur_fast requires -schur_pc')
    run('fast-requires-guard',invalid+['-schur_pc','-nonlinear_true_residual','false'],
        error='True residual verification requires')
    run('fast-requires-unscaled',invalid+['-schur_pc','-ksp_diagonal_scale'],
        error='True residual verification requires')
    assert not (a.work/'invalid.vtu').exists()
    flags=['-schur_pc','-schur_fast','-nonlinear_krylov_predict','-nonlinear_adaptive_pc',
           '-solver_report','-linear_report','-ksp_rtol','1e-9','-ksp_atol','1e-13','-ksp_max_it','350']
    fast=[]
    for ranks in (1,2,4):
        mpi=[a.mpiexec,'-n',ranks] if ranks>1 else []
        out=a.work/f'fast-fluid{ranks}.vtu'
        text=run(out.stem,mpi+[a.executable,'-case',case,'-partition',a.work/f'vector{ranks}/parts',
            '-output',out,*flags],probe=ranks==1)
        if text is None:
            print('Fast Schur unavailable in this PETSc build, checked the missing hypre diagnostic')
            break
        item=dict(ranks=ranks,fluid_projections=check_fast(text,ranks,False),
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
        out=a.work/f'fast-fsi{ranks}.vtu'
        text=run(out.stem,mpi+[a.executable,'-case',fsi,'-partition',parts,'-output',out,'-fsi_coo',*flags])
        compare_physics(history,physical_records(text))
        item.update(fsi_projections=check_fast(text,ranks,True),fsi=compare(fields(base,1),fields(out,ranks)),
                    solid=compare(fields(base.with_stem('fsi-direct_solid'),1),
                                  fields(out.with_stem(out.stem+'_solid'),ranks)))
        fast.append(item)
    if fast:
        assert len(fast)==3 and sum(row['fsi_projections']+row['fluid_projections'] for row in fast)>0,fast
    (a.work/'summary.json').write_text(json.dumps(dict(passed=True,results=results,fast=fast,scope='Three transient steps; not long-cycle accuracy or performance qualification'),indent=2)+'\n')
    print(json.dumps(results))

if __name__=='__main__':main()
