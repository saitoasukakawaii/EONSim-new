"""Actual transient fields and restart with fresh versus retained LU preconditioning."""
import argparse,json,math,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
import study_rigid_tube as tube

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--work',type=Path,required=True)
    a=p.parse_args();a.work=a.work.resolve();a.work.mkdir(parents=True,exist_ok=True)
    # Every invocation owns fresh checkpoints. Preserve earlier attempts without
    # mixing different binaries' generations at the same accepted step.
    run_work=Path(tempfile.mkdtemp(prefix='run-',dir=a.work))
    (a.work/'current.json').write_text(json.dumps(dict(run_directory=run_work.name))+'\n')
    a.work=run_work
    tube.generate(a.work/'mesh',sectors=6,radial=1,axial=2,radius=1,length=2)
    cfg=tube.case_config();cfg['mesh']=str(a.work/'mesh/fluid.msh')
    cfg['fluid'].update(mode='transient',dt=1/32,steps=8,checkpoint_interval=1)
    cfg['fluid']['boundaries'][1].update(value=0,pressure_time=dict(amplitude=.02,period=math.pi/2))
    # Binary-exact physical increments isolate BDF2 coefficient changes from
    # an incidental final-time subtraction in this factor-count check.
    cfg['time']=dict(scheme='bdf2');cfg['time_control']=dict(step_sizes=[1/64,1/64,1/32,1/32,5/128,5/128,5/128,5/128])
    case=a.work/'case.json';case.write_text(json.dumps(cfg,indent=2)+'\n')
    def run(label,command):
        command=list(map(str,command));(a.work/(label+'-command.json')).write_text(json.dumps(command,indent=2)+'\n')
        child=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=90)
        text=child.stdout
        (a.work/(label+'.log')).write_text(text)
        assert child.returncode==0 and 'status=success' in text,text[-4000:]
        return text
    def compare(left,right):
        assert left.keys()==right.keys();delta=max(abs(x-y) for n in left for x,y in zip(left[n],right[n]))
        assert math.isfinite(delta) and delta<2e-9,delta;return delta
    def rows(text,prefix):return [dict(re.findall(r'(\w+)=([^\s]+)',s)) for s in text.splitlines() if s.startswith(prefix)]
    def factorizations(path,expected):
        events=[line.split() for line in path.read_text().splitlines() if line.lstrip().startswith('MatLUFactorNum ')]
        assert len(events)==1 and int(events[0][1])==expected and float(events[0][2])==1,events
    adaptive=['-nonlinear_adaptive_pc','-nonlinear_pc_max_reuse',4,
              '-ksp_type','fgmres','-ksp_norm_type','unpreconditioned',
              '-ksp_rtol','1e-11','-ksp_atol','1e-14','-nonlinear_true_residual']
    results=[];serial=None
    for ranks in [1,2,4]:
        part=a.work/f'parts{ranks}';run(f'prepare{ranks}',[a.executable,'-case',case,'-prepare',part,'-parts',ranks])
        mpi=[a.mpiexec,'-n',ranks] if ranks>1 else []
        base=mpi+[a.executable,'-case',case,'-partition',part,'-pc_factor_mat_solver_type','mumps','-solver_report']
        directories={name:a.work/f'r{ranks}-{name}' for name in ['direct','cached','restart']}
        for d in directories.values():d.mkdir(exist_ok=True)
        direct=directories['direct'];cached=directories['cached'];restart=directories['restart']
        run(f'r{ranks}-direct',base+['-output',direct/'solution.vtu','-checkpoint',direct/'checkpoint'])
        profile=a.work/f'r{ranks}-cached-profile.txt'
        text=run(f'r{ranks}-cached',base+['-output',cached/'solution.vtu','-checkpoint',cached/'checkpoint']+adaptive+['-log_view',':'+str(profile)])
        reports=rows(text,'solver_report ')
        assert len(reports)==8
        assert all(r['ksp']=='fgmres' and r['pc']=='lu' and int(r['snes_reason'])>0 and int(r['ksp_reason'])>0 for r in reports)
        # BE startup and five distinct BDF2 coefficient transitions. A later
        # mandatory rebuild may also come from numerical drift or iteration growth.
        assert all(int(r['pc_context_refreshes'])==1 for r in reports[1:6]),reports
        assert any(int(r['pc_refreshes'])==0 and int(r['pc_reuses'])>0 for r in reports[6:]),reports
        factors=sum(int(r['pc_refreshes']) for r in reports)
        assert 6<=factors<sum(int(r['pc_refreshes'])+int(r['pc_reuses']) for r in reports)
        factorizations(profile,factors)
        reference=tube.fields(direct,ranks);actual=tube.fields(cached,ranks)
        if serial is None:serial=reference
        result=dict(ranks=ranks,cached_vs_direct=compare(reference,actual),direct_vs_serial=compare(serial,reference))
        # A fresh LU commonly takes just one FGMRES iteration. Exercise the
        # separate reuse policy without setting any Krylov or guard options.
        optimized=a.work/f'r{ranks}-lu'
        optimized.mkdir()
        lu_profile=a.work/f'r{ranks}-lu-profile.txt'
        lu=run(f'r{ranks}-lu',base+['-nonlinear_lu_reuse','-output',optimized/'solution.vtu',
                                    '-checkpoint',optimized/'checkpoint','-log_view',':'+str(lu_profile)])
        reports=rows(lu,'solver_report ')
        assert len(reports)==8 and all(r['lu_reuse']=='1' and r['ksp']=='fgmres' and r['pc']=='lu'
            and int(r['true_residual_checks'])>=int(r['pc_refreshes'])+int(r['pc_reuses'])
            for r in reports),reports
        assert all(int(r['pc_context_refreshes'])==1 for r in reports[1:6]),reports
        assert sum(int(r['pc_reuses']) for r in reports)>0
        factorizations(lu_profile,sum(int(r['pc_refreshes']) for r in reports))
        result['lu_vs_direct']=compare(reference,tube.fields(optimized,ranks))
        if ranks==1:
            for flag,value in [('-ksp_type','preonly'),('-nonlinear_true_residual','false'),
                               ('-pc_type','jacobi')]:
                failed=optimized/(flag+'.vtu')
                child=subprocess.run(base+['-nonlinear_lu_reuse',flag,value,'-output',failed],
                                     stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=30)
                assert child.returncode!=0 and '-nonlinear_lu_reuse requires' in child.stdout,child.stdout
                assert not failed.exists() and 'status=success' not in child.stdout
        run(f'r{ranks}-split',base+['-output',restart/'solution.vtu','-checkpoint',restart/'checkpoint','-stop_after',3]+adaptive)
        marker,generation=(restart/'checkpoint/current').read_text().split()
        assert marker=='EONSim_checkpoint_v3'
        resumed=run(f'r{ranks}-resume',base+['-output',restart/'solution.vtu','-restart',restart/'checkpoint'/generation]+adaptive)
        first=rows(resumed,'solver_report ')[0]
        assert int(first['pc_refreshes'])>=1 and int(first['pc_context_refreshes'])==0
        result['restart_vs_uninterrupted']=compare(actual,tube.fields(restart,ranks))
        result['numeric_factors']=factors
        results.append(result)
    (a.work/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results))


if __name__=='__main__':main()
