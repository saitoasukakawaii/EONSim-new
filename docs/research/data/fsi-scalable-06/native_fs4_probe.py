"""Observe the native FS4 restarted GMRES residual, including the coupled boundary action."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fsi-scalable-05'))


def assess(row,log_text,lines,old_ratio):
    samples=row['restarts']
    for line in log_text.splitlines():
        tokens=line.split()
        if tokens and tokens[0]=='fs4_probe':
            if len(tokens)!=9 or tokens[-1]!='F':
                raise ValueError('Unexpected GMRES preconditioning or probe fields')
            restart,iterations=map(int,tokens[1:3])
            initial,estimate,true,rtol,atol=[float(v.replace('D','E')) for v in tokens[3:8]]
            if not all(math.isfinite(v) and v>=0 for v in (initial,estimate,true,rtol,atol)) or initial==0:
                raise ValueError('Invalid native FS4 residual')
            samples.append(dict(restart=restart,iterations=iterations,initial=initial,estimate=estimate,
                                true_norm=true,relative_tolerance=rtol,absolute_tolerance=atol,limit=max(atol,rtol*initial)))
    if [r['restart'] for r in samples]!=list(range(1,21)) or samples[-1]['iterations']!=17020:
        raise ValueError('Native FS4 did not reproduce the original 20 restart cycles')
    final=samples[-1]

    if any(r['iterations']!=851*r['restart'] or r['initial']!=final['initial']
           or r['limit']!=final['limit'] for r in samples):
        raise ValueError('Changed native FS4 restart or tolerance')
    # Original histor.dat gives 2-3 significant digits. Accept only the
    # half-unit rounding interval of its actual printed mantissa.
    import re

    ratios=re.findall(r'^\s*FS\s+\d+-\d+s?\s+\S+\s+[!\[]\s*-?\d+\s+\S+\s+\S+\s+([^\s!\]]+)[!\]]',lines,re.M)
    from decimal import Decimal
    printed=Decimal(ratios[3])
    half_unit=.5*10**printed.as_tuple().exponent
    observed=final['estimate']/final['initial']
    row.update(observed_estimate_ratio=observed, observed_true_ratio=final['true_norm']/final['initial'],
               historical_printed=ratios[3], control_scaled_linear_ratio=old_ratio,
               control_print_half_unit=half_unit,
               rounding_interval=[float(printed)-half_unit,float(printed)+half_unit])
    if float(printed)!=old_ratio or abs(final['estimate']/final['initial']-old_ratio)>half_unit:
        raise ValueError('Observed FS4 endpoint differs from the native control')
    row['qualification']='endpoint_reproduced'


def replay_595(archive,stage):
    """Replay the archived collector. A reproduced endpoint rejection exits nonzero."""
    import csv
    import hashlib
    import tarfile
    sha=hashlib.sha256(archive.read_bytes()).hexdigest()
    if sha!='d60f179187e1cbc26243d430f7d1f434259572472ae67b8bdc7b7131921ed0a6':
        raise ValueError('Changed archived job 595 evidence')
    with tarfile.open(archive,'r:gz') as bundle:
        def read(name):
            return bundle.extractfile('svfsi-FS4-595/'+name).read()
        run=json.loads(read('run.json'))
        captured=json.loads(read('captured-endpoints-no-qualification.json'))
        log=read('solve.log')
        accounting=csv.DictReader(read('accounting.tsv').decode().splitlines(),delimiter='|')
        account,=[r for r in accounting if r['JobID']=='595']
    if hashlib.sha256(log).hexdigest()!=run['log_sha256']:
        raise ValueError('Archived solve log identity mismatch')
    stage.mkdir(parents=True,exist_ok=False)
    row=dict(job='595',scope='archived endpoint observation',archive_sha256=sha,
             log_sha256=run['log_sha256'],restarts=[],solver_exit_code=run['exit_code'],
             slurm_state=account['State'],slurm_exit_code=account['ExitCode'],
             historical_collector_exit_code=1)
    try:
        try:
            assess(row,log.decode(),'\n'.join(captured['control_early_history']),
                   float(captured['original_endpoint_printed']))
        finally:
            samples=captured['samples']
            row['independent_samples_match']=(len(row['restarts'])==len(samples)==20 and
                all(all(saved[k]==v for k,v in actual.items())
                    for saved,actual in zip(samples,row['restarts'])))
            if not row['independent_samples_match']:
                raise ValueError('Archived independent restart samples differ')
        row['collector_exit_code']=0
    except Exception as error:
        row.update(qualification='rejected',rejection_reason=str(error),collector_exit_code=1)
        raise
    finally:
        (stage/'fs4-probe.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',type=Path)
    cli.add_argument('--replay-595',type=Path,metavar='ARCHIVE')
    args=cli.parse_args()
    if args.replay_595:
        replay_595(args.replay_595,args.stage)
        return
    from native_mesh import digest,run,save
    if not os.getenv('SLURM_JOB_ID') or len(os.sched_getaffinity(0))!=32:
        cli.error('requires the original 32-rank Slurm layout')
    src=Path.home()/'software/svFSI/svFSI'
    build=src/'build/svFSI-build'
    original=src/'Code/Source/svFSILS/GMRES.f'
    lib=build/'lib/lib_simvascular_svfsils.a'
    if (digest(original)!='9dd4ccbddf18bb2c3d5a5d7920c737e6d2fc8595e236abbf3bec2ba5d9f92206'
            or digest(lib)!='c31f311c8ecfe67893cc9134778742582e61dee3046c461c2bcea95fead70332'):
        raise ValueError('Different native GMRES or FSILS library')
    baseline=Path.home()/'workspace/fsi-scalable-05-runs/native-MS-467'
    old=json.loads((baseline/'native-mesh.json').read_text())
    stage=args.stage.resolve()
    stage.mkdir(parents=True,exist_ok=False)
    for name,sha in old['inputs'].items():
        if digest(baseline/name)!=sha:
            raise ValueError('Changed native input '+name)
        shutil.copyfile(baseline/name,stage/name)
    app=build/'Source/svFSI'
    link=shlex.split((app/'CMakeFiles/svFSI.dir/link.txt').read_text())
    output=link.index('-o')+1
    link[output]=str(stage/'control')
    subprocess.run(link,cwd=app,check=True)
    if digest(stage/'control')!=old['source_binary_sha256']:
        raise ValueError('Original relink differs from native control')
    head,body=original.read_text().split('      SUBROUTINE GMRESV(',1)
    body,tail=body.split('      END SUBROUTINE GMRESV',1)
    def replace(before,after):
        nonlocal body
        if body.count(before)!=1:
            raise ValueError('Unexpected pinned GMRESV layout')
        body=body.replace(before,after)
    replace('      flag = .FALSE.', """      INTEGER, SAVE :: fs_probes=0
      INTEGER fs_ierr
      REAL(KIND=LSRP), ALLOCATABLE :: probe_action(:,:)
      REAL(KIND=LSRP) probe_norm
      IF (dof.EQ.4) fs_probes=fs_probes+1
      IF (dof.EQ.4.AND.fs_probes.EQ.4)
     &    ALLOCATE(probe_action(dof,lhs%nNo))
      flag = .FALSE.""")
    replace('         IF (ls%suc) EXIT', """         IF (ALLOCATED(probe_action)) THEN
            CALL FSILS_SPARMULVV(lhs,lhs%rowPtr,lhs%colPtr,dof,
     &                             Val,X,probe_action)
            CALL ADDBCMUL(lhs,BCOP_TYPE_ADD,dof,X,probe_action)
            probe_action=R-probe_action
            probe_norm=FSILS_NORMV(dof,mynNo,lhs%commu,probe_action)
            IF (lhs%commu%task.EQ.0) WRITE(*,*) 'fs4_probe',
     &         l,ls%itr,ls%iNorm,ls%fNorm,probe_norm,ls%relTol,
     &         ls%absTol,flag
         END IF
         IF (ls%suc) EXIT""")
    replace('      R = X', """      IF (ALLOCATED(probe_action)) THEN
         CALL MPI_BARRIER(lhs%commu%comm,fs_ierr)
         CALL MPI_FINALIZE(fs_ierr)
         STOP
      END IF
      R = X""")
    modified=stage/'GMRES.f'
    modified.write_text(head+'      SUBROUTINE GMRESV('+body+'      END SUBROUTINE GMRESV'+tail)
    flags_file,=(build/'Source/svFSILS/CMakeFiles').glob('*.dir/flags.make')
    flags=[arg for line in flags_file.read_text().splitlines() if line.startswith('Fortran_')
           for arg in shlex.split(line.split('=',1)[1])]
    compile_cmd=['/opt/software/gcc-11.3.0/bin/gfortran',*flags,'-I'+str(original.parent),
                 '-c',str(modified),'-o',str(stage/'GMRES.o')]
    subprocess.run(compile_cmd,cwd=app,check=True)
    link[output]=str(stage/'svFSI-observe')
    link.insert(1,str(stage/'GMRES.o'))
    subprocess.run(link,cwd=app,check=True)
    command=old['command'].copy()
    command[-2]=str(stage/'svFSI-observe')
    threads=dict(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    os.environ.update(threads)
    row=dict(thread_environment=threads,control_receipt=digest(baseline/'native-mesh.json'),job=os.environ['SLURM_JOB_ID'],scope='FS4 observer stopped before FS4 return, no accepted window',
             original_binary=old['source_binary_sha256'],original_source=digest(original),original_library=digest(lib),
             observer_binary=digest(stage/'svFSI-observe'),observer_source=digest(modified),inputs=old['inputs'],
             compile=compile_cmd,link=link)
    row.update(restarts=[],qualification='pending',slurm_state='pending_accounting',slurm_exit_code=None)
    try:
        run(stage,command,row,360,8*2**30)
        assess(row,(stage/'solve.log').read_text(),(baseline/'32-procs/histor.dat').read_text(),
               old['native']['FS'][3]['scaled_linear_ratio'])
        row['collector_exit_code']=0
    except Exception as error:
        row.update(qualification='rejected',rejection_reason=str(error),collector_exit_code=1)
        raise
    finally:
        row['solver_exit_code']=row.get('exit_code')
        save(stage/'fs4-probe.json',row)


if __name__=='__main__':
    main()
