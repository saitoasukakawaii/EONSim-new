"""Capture the fourth native FS GMRES call before scaling, at solver entry, and after normal return."""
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
from native_mesh import digest,run,save

REV='7bdb74cdd517310d6bf32c0bb7d42072aeac8658'
LIB='c31f311c8ecfe67893cc9134778742582e61dee3046c461c2bcea95fead70332'
FORTRAN='/opt/software/gcc-11.3.0/bin/gfortran'


def checked_replace(text,anchor,new):
    if text.count(anchor)!=1:
        raise ValueError('Unexpected pinned native source anchor '+anchor)
    return text.replace(anchor,new)


def native_paths():
    source=Path.home()/'software/svFSI/svFSI'
    base=source/'build/svFSI-build'
    app=base/'Source/svFSI'
    lib=base/'lib/lib_simvascular_svfsils.a'
    if digest(lib)!=LIB or subprocess.check_output(['git','rev-parse','HEAD'],cwd=source,text=True).strip()!=REV:
        raise ValueError('Changed native library or checkout')
    return source,base,app,lib


def flags(path):
    return [v for line in path.read_text().splitlines() if line.startswith('Fortran_')
            for v in shlex.split(line.split('=',1)[1])]


DECL="""
      INTEGER(KIND=IKIND), SAVE :: fsCount=0
      INTEGER(KIND=IKIND) fsUnit, fsCode, fsFace
      CHARACTER(LEN=80) fsName
"""
RAW="""
         IF (dof.EQ.4) fsCount=fsCount+1
         IF (dof.EQ.4.AND.fsCount.EQ.4) THEN
            IF (lhs%commu%task.EQ.0) THEN
               OPEN(NEWUNIT=fsUnit,FILE='rcr-at-fs4.txt',STATUS='NEW')
               WRITE(fsUnit,*) 'clock',cTS,time,dt
               WRITE(fsUnit,*) 'dimensions',cplBC%nFa,cplBC%nX,
     2              cplBC%nXp,cplBC%schm
               IF (ALLOCATED(cplBC%xo)) WRITE(fsUnit,*) 'xo',cplBC%xo
               IF (ALLOCATED(cplBC%xn)) WRITE(fsUnit,*) 'xn',cplBC%xn
               IF (ALLOCATED(cplBC%xp)) WRITE(fsUnit,*) 'xp',cplBC%xp
               DO fsFace=1,cplBC%nFa
                  ASSOCIATE(f=>cplBC%fa(fsFace))
                  WRITE(fsUnit,*) 'port',fsFace,TRIM(f%name)
                  WRITE(fsUnit,*) 'state',f%Qo,f%Qn,f%Po,f%Pn,f%y
                  WRITE(fsUnit,*) 'rcr',f%RCR%Rp,f%RCR%C,f%RCR%Rd,
     2                 f%RCR%Pd,f%RCR%Xo
                  END ASSOCIATE
               END DO
               CLOSE(fsUnit)
            END IF
            WRITE(fsName,'("fs4-",I3.3,".raw")') lhs%commu%task
            OPEN(NEWUNIT=fsUnit,FILE=fsName,ACCESS='STREAM',
     2         FORM='UNFORMATTED',STATUS='NEW')
            WRITE(fsUnit) tnNo,gtnNo,lhs%nnz,lhs%mynNo,dof,lhs%nFaces
            WRITE(fsUnit) ltg,lhs%map,rowPtr,colPtr,incL,res,R,Val
            CLOSE(fsUnit)
         END IF
"""
RETURNED="""
         IF (dof.EQ.4.AND.fsCount.EQ.4) THEN
            WRITE(fsName,'("fs4-",I3.3,".returned")') lhs%commu%task
            OPEN(NEWUNIT=fsUnit,FILE=fsName,ACCESS='STREAM',
     2         FORM='UNFORMATTED',STATUS='NEW')
            WRITE(fsUnit) lEq%FSILS%RI%itr,lEq%FSILS%RI%suc,
     2        lEq%FSILS%RI%iNorm,lEq%FSILS%RI%fNorm,lEq%FSILS%RI%dB,R
            CLOSE(fsUnit)
            CALL MPI_BARRIER(lhs%commu%comm,fsCode)
            CALL MPI_FINALIZE(fsCode)
            STOP
         END IF
"""
INNER_DECL="""
      INTEGER(KIND=LSIP), SAVE :: fsCount=0
      INTEGER(KIND=LSIP) fsUnit, fsI
      CHARACTER(LEN=80) fsName
      REAL(KIND=LSRP), ALLOCATABLE :: fsAction(:,:)
"""
SCALED="""
               IF (dof.EQ.4) fsCount=fsCount+1
               IF (dof.EQ.4.AND.fsCount.EQ.4) THEN
                  WRITE(fsName,'("fs4-",I3.3,".scaled")')
     &                 lhs%commu%task
                  OPEN(NEWUNIT=fsUnit,FILE=fsName,ACCESS='STREAM',
     &                 FORM='UNFORMATTED',STATUS='NEW')
                  WRITE(fsUnit) lhs%shnNo,lhs%nReq,prec,ls%RI%mItr,
     &                 ls%RI%sD,ls%RI%relTol,ls%RI%absTol
                  WRITE(fsUnit) lhs%map,lhs%rowPtr,lhs%colPtr,
     &                 lhs%diagPtr,Val,R,Wc
                  IF (prec.EQ.PRECOND_RCS) WRITE(fsUnit) Wr
                  DO fsI=1,lhs%nReq
                     WRITE(fsUnit) lhs%cS(fsI)%iP,lhs%cS(fsI)%n,
     &                    lhs%cS(fsI)%ptr
                  END DO
                  DO fsI=1,lhs%nFaces
                     ASSOCIATE(f=>lhs%face(fsI))
                     WRITE(fsUnit) f%foC,f%incFlag,f%coupledFlag,
     &                    f%sharedFlag,f%nNo,f%dof,f%bGrp,f%res
                     WRITE(fsUnit) ALLOCATED(f%glob)
                     IF (ALLOCATED(f%glob)) WRITE(fsUnit) f%glob,f%val
                     IF (f%coupledFlag) WRITE(fsUnit) f%valM
                     END ASSOCIATE
                  END DO
                  CLOSE(fsUnit)
               END IF
"""
ACTION="""
               IF (dof.EQ.4.AND.fsCount.EQ.4) THEN
                  ALLOCATE(fsAction(dof,lhs%nNo))
                  fsAction=0._LSRP
                  CALL ADDBCMUL(lhs,BCOP_TYPE_ADD,dof,R,fsAction)
                  WRITE(fsName,'("fs4-",I3.3,".action")')
     &                 lhs%commu%task
                  OPEN(NEWUNIT=fsUnit,FILE=fsName,ACCESS='STREAM',
     &                 FORM='UNFORMATTED',STATUS='NEW')
                  WRITE(fsUnit) R,fsAction
                  CLOSE(fsUnit)
                  DEALLOCATE(fsAction)
               END IF
"""


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',type=Path)
    args=cli.parse_args()
    if not os.getenv('SLURM_JOB_ID') or len(os.sched_getaffinity(0))!=32:
        cli.error('requires the original 32-core job layout')
    source,base,app,lib=native_paths()
    baseline=Path.home()/'workspace/fsi-scalable-05-runs/native-MS-467'
    prior=baseline/'native-mesh.json'
    if digest(prior)!='939adde84bfadb9e7bc513287f38ae689cb7e33a1c3a251797b24871b8ee265c':
        raise ValueError('Changed native reference receipt')
    old=json.loads(prior.read_text())
    out=args.stage.resolve()
    out.mkdir(parents=True,exist_ok=False)
    row=dict(job=os.environ['SLURM_JOB_ID'],affinity=sorted(os.sched_getaffinity(0)),revision=REV,
             library=LIB,baseline_receipt=digest(prior),inputs=old['inputs'],driver=digest(Path(__file__)),
             scope='FS4 capture through native FSILS return',qualification='open')
    try:
        for name,sha in old['inputs'].items():
            if digest(baseline/name)!=sha:
                raise ValueError('Changed native input '+name)
            shutil.copyfile(baseline/name,out/name)
        target=app/'CMakeFiles/svFSI.dir'
        link=shlex.split((target/'link.txt').read_text())
        link[link.index('-o')+1]=str(out/'svFSI-original')
        subprocess.run(link,cwd=app,check=True)
        if digest(out/'svFSI-original')!=old['source_binary_sha256']:
            raise ValueError('Original relink differs')
        ls=source/'Code/Source/svFSI/LS.f'
        solve=source/'Code/Source/svFSILS/SOLVE.f'
        if digest(ls)!='a899d50de4b0398a936c9e1ea20e886f37e4aaffafc8f782f034e4efb05910af':
            raise ValueError('Changed application solver entry')
        if digest(solve)!='1510ff0b6ab93293666ff469c570cad00fc9f092cb6451b4554a7fa0f543370b':
            raise ValueError('Changed FSILS wrapper')
        anchor='      REAL(KIND=RKIND), INTENT(IN) :: res(nFacesLS)\n'
        call='         CALL FSILS_SOLVE(lhs, lEq%FSILS, dof, R, Val,\n     2      lEq%ls%PREC_Type, incL=incL, res=res)\n'
        text=checked_replace(ls.read_text(),anchor,anchor+DECL)
        (out/'LS.f').write_text(checked_replace(text,call,RAW+call+RETURNED))
        anchor='      nNo    = lhs%nNo'
        call='               CALL GMRESV(lhs, ls%RI, dof, Val, R)'
        text=checked_replace(solve.read_text(),anchor,INNER_DECL+anchor)
        (out/'SOLVE.f').write_text(checked_replace(text,call,SCALED+call+'\n'+ACTION))
        fsflags,=(base/'Source/svFSILS/CMakeFiles').glob('*.dir/flags.make')
        cmds=[]
        for name,options in [('LS',flags(target/'flags.make')),('SOLVE',flags(fsflags))]:
            cmd=[FORTRAN,*options,'-I'+str(solve.parent),'-c',str(out/(name+'.f')),'-o',str(out/(name+'.o'))]
            subprocess.run(cmd,cwd=app,check=True)
            cmds.append(cmd)
        link[link.index('CMakeFiles/svFSI.dir/LS.f.o')]=str(out/'LS.o')
        link.insert(1,str(out/'SOLVE.o'))
        link[link.index('-o')+1]=str(out/'svFSI-capture')
        subprocess.run(link,cwd=app,check=True)
        cmd=old['command'].copy()
        cmd[-2]=str(out/'svFSI-capture')
        threads=dict(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        os.environ.update(threads)
        row.update(threads=threads,original_binary=old['source_binary_sha256'],capture_binary=digest(out/'svFSI-capture'),
                   native_gmres=digest(solve.parent/'GMRES.f'),compile=cmds,link=link,
                   capture_sources={name:digest(out/name) for name in ('LS.f','SOLVE.f')})
        run(out,cmd,row,480,8*2**30)
        files={f'fs4-{r:03}.{ext}' for r in range(32) for ext in ('raw','scaled','returned','action')}
        if files!={p.name for p in out.glob('fs4-*') if p.is_file()}:
            raise ValueError('Incomplete per-rank native return or equation')
        lines=[s.split() for s in (out/'rcr-at-fs4.txt').read_text().splitlines()]
        physical={s[0]:s[1:] for s in lines}
        if int(physical['dimensions'][0])!=1 or int(physical['dimensions'][1])!=1:
            raise ValueError('Unexpected native RCR circuit size')
        for key in ('clock','xo','xn','xp','state','rcr'):
            if not physical[key] or not all(math.isfinite(float(x.replace('D','E'))) for x in physical[key]):
                raise ValueError('Invalid native RCR state '+key)
        row.update(artifacts={name:digest(out/name) for name in sorted(files|{'rcr-at-fs4.txt'})},
                   rcr_physical_state=physical,qualification='captured_only')
    except Exception as exc:
        row.update(qualification='failed',failure=str(exc))
        raise
    finally:
        save(out/'capture-fs4.json',row)


if __name__=='__main__':
    main()
