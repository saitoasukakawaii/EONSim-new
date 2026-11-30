! Replay the exact scaled FS4 system, checking the original unscaled numbering.
      PROGRAM REPLAY_FS4
      INCLUDE "FSILS_STD.h"
      TYPE(FSILS_commuType) commu
      TYPE(FSILS_lhsType) lhs
      TYPE(FSILS_subLsType) ls
      INTEGER code,rank,u,n,gn,nz,owned,dof,nf,sh,nreq,prec
      INTEGER i,j,peer,nshared,iteration,ports,allports
      INTEGER, ALLOCATABLE :: ids(:),map(:),ptr(:),col(:),ip(:),inc(:)
      LOGICAL available,success
      REAL(KIND=LSRP), ALLOCATABLE :: val(:,:),r(:,:),rhs(:,:),wc(:,:),
     &  wr(:,:),action(:,:),res(:),saved(:,:),saved_action(:,:),
     &  expected(:,:),sparse(:,:)
      REAL(KIND=LSRP) ini,fin,db,diff(7),maxima(7),FSILS_NORMV,rnorm
      CHARACTER(1024) folder
      CHARACTER(7) stem
      CALL MPI_INIT(code)
      CALL FSILS_COMMU_CREATE(commu,MPI_COMM_WORLD)
      rank=commu%task
      IF (commu%nTasks.NE.32) CALL MPI_ABORT(commu%comm,1,code)
      CALL GET_COMMAND_ARGUMENT(1,folder)
      WRITE(stem,'("fs4-",I3.3)') rank
      OPEN(NEWUNIT=u,FILE=TRIM(folder)//'/'//stem//'.raw',
     &     FORM='unformatted',ACCESS='stream',STATUS='old')
      READ(u) n,gn,nz,owned,dof,nf
      IF (dof.NE.4.OR.n.LE.0) CALL MPI_ABORT(commu%comm,2,code)
      ALLOCATE(ids(n),map(n),ptr(n+1),col(nz),inc(nf),res(nf))
      READ(u) ids,map,ptr,col,inc,res
      CLOSE(u)
      CALL FSILS_LHS_CREATE(lhs,commu,gn,n,nz,ids,ptr,col,nf)
      IF (ANY(map.NE.lhs%map).OR.owned.NE.lhs%mynNo)
     & CALL MPI_ABORT(commu%comm,3,code)
      OPEN(NEWUNIT=u,FILE=TRIM(folder)//'/'//stem//'.scaled',
     &     FORM='unformatted',ACCESS='stream',STATUS='old')
      READ(u) sh,nreq,prec,ls%mItr,ls%sD,ls%relTol,ls%absTol
      IF (sh.NE.lhs%shnNo.OR.nreq.NE.lhs%nReq)
     & CALL MPI_ABORT(commu%comm,4,code)
      ALLOCATE(ip(MAX(nz,2*n)),val(dof*dof,nz),r(dof,n),rhs(dof,n))
      ALLOCATE(wc(dof,n),action(dof,n),sparse(dof,n),expected(dof,n))
      ALLOCATE(saved(dof,n),saved_action(dof,n))
      READ(u) ip(1:n)
      IF (ANY(ip(1:n).NE.map)) CALL MPI_ABORT(commu%comm,5,code)
      READ(u) ip(1:2*n)
      IF (ANY(RESHAPE(ip(1:2*n),[2,n]).NE.lhs%rowPtr))
     & CALL MPI_ABORT(commu%comm,6,code)
      READ(u) ip(1:nz)
      IF (ANY(ip(1:nz).NE.lhs%colPtr)) CALL MPI_ABORT(commu%comm,7,code)
      READ(u) ip(1:n)
      IF (ANY(ip(1:n).NE.lhs%diagPtr)) CALL MPI_ABORT(commu%comm,8,code)
      READ(u) val,rhs,wc
      IF (prec.EQ.PRECOND_RCS) THEN
         ALLOCATE(wr(dof,n))
         READ(u) wr
      END IF
      DO i=1,nreq
         READ(u) peer,nshared
         IF (lhs%cS(i)%iP.NE.peer.OR.lhs%cS(i)%n.NE.nshared)
     &      CALL MPI_ABORT(commu%comm,9,code)
         READ(u) ip(1:nshared)
         IF (ANY(ip(1:nshared).NE.lhs%cS(i)%ptr))
     &      CALL MPI_ABORT(commu%comm,10,code)
      END DO
      DO i=1,nf
         ASSOCIATE(f=>lhs%face(i))
         READ(u) f%foC,f%incFlag,f%coupledFlag,f%sharedFlag,
     &           f%nNo,f%dof,f%bGrp,f%res,available
         IF (f%incFlag.NEQV.(inc(i).NE.0))
     &      CALL MPI_ABORT(commu%comm,11,code)
         IF (f%coupledFlag.AND.f%res.NE.res(i))
     &      CALL MPI_ABORT(commu%comm,12,code)
         IF (available) THEN
            ALLOCATE(f%glob(f%nNo),f%val(f%dof,f%nNo))
            READ(u) f%glob,f%val
         END IF
         IF (f%coupledFlag) THEN
            ALLOCATE(f%valM(f%dof,f%nNo))
            READ(u) f%valM
         END IF
         END ASSOCIATE
      END DO
      CLOSE(u)
      ports=0
      DO i=1,nf
         ASSOCIATE(f=>lhs%face(i))
         IF (f%incFlag.AND.f%coupledFlag.AND.f%bGrp.EQ.BC_TYPE_Neu
     &       .AND.f%res.NE.0._LSRP.AND.f%nNo.GT.0) ports=ports+1
         END ASSOCIATE
      END DO
      CALL MPI_ALLREDUCE(ports,allports,1,mpint,MPI_SUM,commu%comm,code)
      IF (allports.LT.1) CALL MPI_ABORT(commu%comm,13,code)
      r=rhs
      CALL GMRESV(lhs,ls,dof,val,r)
      action=0._LSRP
      CALL ADDBCMUL(lhs,BCOP_TYPE_ADD,dof,r,action)
      CALL FSILS_SPARMULVV(lhs,lhs%rowPtr,lhs%colPtr,dof,val,r,sparse)
      CALL ADDBCMUL(lhs,BCOP_TYPE_ADD,dof,r,sparse)
      sparse=rhs-sparse
      ini=FSILS_NORMV(dof,lhs%mynNo,commu,action)
      IF (rank.EQ.0) WRITE(*,*) 'fs4_rcr',allports,ini
      IF (.NOT.(ini.GT.0._LSRP)) CALL MPI_ABORT(commu%comm,14,code)
      rnorm=FSILS_NORMV(dof,lhs%mynNo,commu,sparse)
      OPEN(NEWUNIT=u,FILE=TRIM(folder)//'/'//stem//'.action',
     &     FORM='unformatted',ACCESS='stream',STATUS='old')
      READ(u) saved,saved_action
      CLOSE(u)
      OPEN(NEWUNIT=u,FILE=TRIM(folder)//'/'//stem//'.returned',
     &     FORM='unformatted',ACCESS='stream',STATUS='old')
      READ(u) iteration,success,ini,fin,db,expected
      CLOSE(u)
      diff(1)=MAXVAL(ABS(r-saved))
      diff(2)=MAXVAL(ABS(action-saved_action))
      r=wc*r
      diff(3)=MAXVAL(ABS(r(:,map)-expected))
      diff(4)=ABS(ini-ls%iNorm)
      diff(5)=ABS(fin-ls%fNorm)
      diff(6)=ABS(db-ls%dB)
      diff(7)=ABS(iteration-ls%itr)
      IF (success.NEQV.ls%suc) diff(7)=MAX(1._LSRP,diff(7))
      OPEN(NEWUNIT=u,FILE=stem//'.paired',FORM='unformatted',
     &     ACCESS='stream',STATUS='new')
      WRITE(u) ls%itr,ls%suc,ls%iNorm,ls%fNorm,ls%dB,rnorm,
     &         r(:,map),action,sparse
      CLOSE(u)
      CALL MPI_ALLREDUCE(diff,maxima,7,mpreal,MPI_MAX,commu%comm,code)
      IF (rank.EQ.0) WRITE(*,*) 'fs4_return',maxima
      CALL MPI_FINALIZE(code)
      END PROGRAM
