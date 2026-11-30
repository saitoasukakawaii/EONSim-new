"""Compare original and restart-observer GMRES on identical native FS4 shards."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import numpy as np
from native_fs4_capture import HERE, LIB, REV, FORTRAN, checked_replace, digest, flags, native_paths, run, save


def observer(gmres,output):
    if digest(gmres)!='9dd4ccbddf18bb2c3d5a5d7920c737e6d2fc8595e236abbf3bec2ba5d9f92206':
        raise ValueError('Changed original GMRES')
    header,body=gmres.read_text().split('      SUBROUTINE GMRESV(',1)
    body,tail=body.split('      END SUBROUTINE GMRESV',1)
    body=checked_replace(body,'      flag = .FALSE.',"""      REAL(KIND=LSRP), ALLOCATABLE :: obs(:,:)
      REAL(KIND=LSRP) obsNorm
      ALLOCATE(obs(dof,lhs%nNo))
      flag = .FALSE.""")
    body=checked_replace(body,'         IF (ls%suc) EXIT',"""         CALL FSILS_SPARMULVV(lhs,lhs%rowPtr,lhs%colPtr,dof,
     &                         Val,X,obs)
         CALL ADDBCMUL(lhs,BCOP_TYPE_ADD,dof,X,obs)
         obs=R-obs
         obsNorm=FSILS_NORMV(dof,mynNo,lhs%commu,obs)
         IF (lhs%commu%task.EQ.0) WRITE(*,*) 'fs4_probe',
     &      l,ls%itr,ls%iNorm,ls%fNorm,obsNorm,ls%relTol,
     &      ls%absTol,flag
         IF (ls%suc) EXIT""")
    output.write_text(header+'      SUBROUTINE GMRESV('+body+'      END SUBROUTINE GMRESV'+tail)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('capture',type=Path)
    cli.add_argument('sha256')
    cli.add_argument('output',type=Path)
    args=cli.parse_args()
    if not os.getenv('SLURM_JOB_ID') or len(os.sched_getaffinity(0))!=32:
        cli.error('requires 32 original-layout ranks')
    folder=args.capture.resolve(strict=True)
    capfile=folder/'capture-fs4.json'
    cap=json.loads(capfile.read_text())
    if (digest(capfile)!=args.sha256 or cap['qualification']!='captured_only'
            or cap['revision']!=REV or cap['library']!=LIB or cap['exit_code']!=0):
        raise ValueError('Ineligible FS4 capture')
    for name,sha in cap['artifacts'].items():
        if digest(folder/name)!=sha:
            raise ValueError('Changed original equation or saved return '+name)
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    source,base,app,lib=native_paths()
    src=source/'Code/Source/svFSILS'
    fsflags,=(base/'Source/svFSILS/CMakeFiles').glob('*.dir/flags.make')
    fflags=flags(fsflags)
    link=[x for x in shlex.split((app/'CMakeFiles/svFSI.dir/link.txt').read_text()) if not x.endswith('.o')]
    row=dict(job=os.environ['SLURM_JOB_ID'],revision=REV,library=LIB,capture_sha256=args.sha256,
             script=digest(Path(__file__)),affinity=sorted(os.sched_getaffinity(0)),arms={},
             scope='same captured native equation, original and restart observer',qualification='open')
    try:
        driver=HERE/'native_fs4_replay.f'
        compile_driver=[FORTRAN,*fflags,'-I'+str(src),'-c',str(driver),'-o',str(out/'main.o')]
        subprocess.run(compile_driver,cwd=out,check=True)
        row.update(driver_sha256=digest(driver),compile_driver=compile_driver)
        observer(src/'GMRES.f',out/'GMRES.f')
        compile_observer=[FORTRAN,*fflags,'-I'+str(src),'-c',str(out/'GMRES.f'),'-o',str(out/'GMRES.o')]
        subprocess.run(compile_observer,cwd=out,check=True)
        row.update(observed_gmres=digest(out/'GMRES.f'),compile_observer=compile_observer)
        os.environ.update(cap['threads'])
        for name in ('original','observer'):
            stage=out/name
            stage.mkdir()
            cmd=link.copy()
            cmd[cmd.index('-o')+1]=str(stage/'replay')
            cmd[1:1]=[str(out/'main.o')]+([str(out/'GMRES.o')] if name=='observer' else [])
            subprocess.run(cmd,cwd=app,check=True)
            arm=dict(link=cmd,binary=digest(stage/'replay'),threads=cap['threads'])
            row['arms'][name]=arm
            run(stage,[*cap['command'][:-2],str(stage/'replay'),str(folder)],arm,360,8*2**30)
            log=(stage/'solve.log').read_text().splitlines()
            rcr,=[line.split()[1:] for line in log if line.split()[:1]==['fs4_rcr']]
            port_ranks,action_norm=int(rcr[0]),float(rcr[1])
            if port_ranks<1 or not math.isfinite(action_norm) or action_norm<=0:
                raise ValueError('Missing coupled Neumann native action')
            arm.update(active_face_rank_pairs=port_ranks,rcr_action_owner_norm=action_norm)
            checks,=[line.split()[1:] for line in log if line.split()[:1]==['fs4_return']]
            arm['maximum_discrepancies_vs_capture']=list(map(float,checks))
            if len(checks)!=7 or not all(math.isfinite(v) and v>=0 for v in arm['maximum_discrepancies_vs_capture']):
                raise ValueError('Incomplete native return comparison')
            if name=='observer':
                samples=[line.split()[1:] for line in log if line.split()[:1]==['fs4_probe']]
                if ([int(v[0]) for v in samples]!=list(range(1,21))
                        or any(len(v)!=8 or v[-1]!='F' or int(v[1])!=851*int(v[0]) for v in samples)
                        or not all(math.isfinite(float(x)) and float(x)>=0 for v in samples for x in v[2:7])):
                    raise ValueError('Incomplete native restart observations')
                arm['samples']=samples
            arm['returns']={f'fs4-{r:03}.paired':digest(stage/f'fs4-{r:03}.paired') for r in range(32)}
        row['bitwise_equal_count']=sum(row['arms']['original']['returns'][k]==v
                                      for k,v in row['arms']['observer']['returns'].items())
        for rank in range(32):
            n=np.fromfile(folder/f'fs4-{rank:03}.raw','<i4',count=1).item()
            for name in row['arms']:
                path=out/name/f'fs4-{rank:03}.paired'
                with path.open('rb') as stream:
                    ints=np.fromfile(stream,'<i4',count=2)
                    vals=np.fromfile(stream,'<f8')
                if (len(ints)!=2 or ints[0]<=0 or len(vals)!=4+12*n or not np.isfinite(vals).all()):
                    raise ValueError('Invalid paired native vector or norm')
                if name=='observer' and not math.isclose(float(row['arms'][name]['samples'][-1][4]),
                        vals[3],rel_tol=64*np.finfo(float).eps,abs_tol=0.):
                    raise ValueError('Restart observer and independently recomputed owner norm differ')
        same=all(max(arm['maximum_discrepancies_vs_capture'])==0 for arm in row['arms'].values())
        row['qualification']='same_equation_exact_returns' if same and row['bitwise_equal_count']==32 else 'different_returns'
        if row['qualification']=='different_returns':
            raise ValueError('Native captured or paired return differs')
    except Exception as exc:
        row['failure']=str(exc)
        if row['qualification']=='open':
            row['qualification']='failed'
        raise
    finally:
        save(out/'pair.json',row)


if __name__=='__main__':
    main()
