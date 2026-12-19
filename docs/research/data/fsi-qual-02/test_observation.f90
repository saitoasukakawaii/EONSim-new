! A two-node local block on each rank, with one shared node for two ranks.
! Run the same driver against pristine and observed native libraries in fresh
! directories. Compare each rank's native-*.bin byte for byte across builds.
program test_observation
  use commod, only: lhs, ltg, rowPtr, colPtr, dof, R, Val, tnNo, gtnNo, nFacesLS, &
      FSILS_commuType, eqType, phys_mesh, phys_fsi, FSILS_COMMU_CREATE, FSILS_LHS_CREATE, &
      FSILS_BC_CREATE, FSILS_LS_CREATE, FSILS_LS_FREE, LS_TYPE_CG, LS_TYPE_GMRES, &
      PRECOND_RCS, PRECOND_FSILS, BC_TYPE_Dir, BC_TYPE_Neu, cTS, cEq, time, dt
  use mpi
  use iso_fortran_env, only: real64
  implicit none
  type(FSILS_commuType) :: comm
  type(eqType) :: eqn
  integer :: ierr, rank, np, round, kind, a, b, i, j, k, unit
  integer :: inc(2), solver, maxit
  real(real64) :: res(2), tol, global_a, global_b
  character(80) :: filename
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  if (np > 2) error stop 'use one or two ranks'
  call FSILS_COMMU_CREATE(comm,MPI_COMM_WORLD)
  tnNo=2
  gtnNo=np+1
  nFacesLS=2
  allocate(ltg(2),rowPtr(3),colPtr(4))
  ltg=[rank+2,rank+1]
  ! Raw block rows stay in this order after the native FSILS permutation.
  rowPtr=[1,3,5]
  colPtr=[1,2,1,2]
  call FSILS_LHS_CREATE(lhs,comm,gtnNo,tnNo,4,ltg,rowPtr,colPtr,nFacesLS)
  if (rank==0) then
     call FSILS_BC_CREATE(lhs,1,1,1,BC_TYPE_Dir,[2],reshape([0d0],[1,1]))
  else
     call FSILS_BC_CREATE(lhs,1,0,1,BC_TYPE_Dir,[integer::])
  end if
  call FSILS_BC_CREATE(lhs,2,1,3,BC_TYPE_Neu,[rank+1],reshape([0.2d0,0.1d0,-0.3d0],[3,1]))
  eqn%assmTLS=.false.
  eqn%useTLS=.false.
  write(filename,'("native-",i3.3,".bin")') rank
  open(newunit=unit,file=filename,access='stream',form='unformatted',status='replace')
  dt=0.03125_real64
  do round=1,5
     cTS=(round+1)/2
     time=cTS*dt
     do kind=1,2
        cEq=merge(2,1,kind==1)
        eqn%itr=mod(round-1,2)+1
        if (kind==1) then
           eqn%phys=phys_mesh
           dof=3
           inc=[1,0]
           res=0d0
           solver=LS_TYPE_CG
           eqn%ls%PREC_Type=PRECOND_RCS
           ! Exercise both return flags. MS3 has only one CG iteration.
           maxit=merge(1,2000,round==3)
           tol=1d-10
        else
           eqn%phys=phys_fsi
           dof=4
           inc=[1,1]
           res=[0d0,0.625d0]
           solver=LS_TYPE_GMRES
           eqn%ls%PREC_Type=merge(PRECOND_RCS,PRECOND_FSILS,round==2)
           ! FS2 exercises the additional RCS row-weight record. Use the
           ! coupled Neumann term on the native diagonal-scaling solves.
           if (round==2) inc(2)=0
           maxit=20
           tol=1d-3
        end if
        call FSILS_LS_CREATE(eqn%FSILS,solver,relTol=tol,absTol=1d-23,maxItr=maxit,dimKry=12)
        call LSALLOC(eqn)
        do a=1,2
           global_a=real(ltg(a),real64)
           do i=1,dof
              R(i,a)=(global_a+i*0.3d0+round)*0.7d0
           end do
           do k=rowPtr(a),rowPtr(a+1)-1
              b=colPtr(k)
              global_b=real(ltg(b),real64)
              do i=1,dof
                 do j=1,dof
                    if (a==b.and.i==j) then
                       Val((i-1)*dof+j,k)=5d0+global_a+i*0.31d0
                    else
                       Val((i-1)*dof+j,k)=0.04d0*(i+j+global_a+global_b)
                       if (kind==2) Val((i-1)*dof+j,k)=Val((i-1)*dof+j,k)+0.02d0*i
                    end if
                 end do
              end do
           end do
        end do
        call LSSOLVE(eqn,inc,res)
        if (eqn%FSILS%RI%suc .neqv. (kind/=1.or.round/=3)) error stop 'unexpected native solver status'
        write(unit) eqn%FSILS%RI%itr,merge(1,0,eqn%FSILS%RI%suc),eqn%FSILS%RI%iNorm,eqn%FSILS%RI%fNorm, R,Val
        call FSILS_LS_FREE(eqn%FSILS)
     end do
  end do
  close(unit)
  call MPI_Finalize(ierr)
  print *, 'endpoint: 5 mesh and 5 coupled returns, rank',rank
end program test_observation
