! Exercise the owner projection against an independently registered partition.
program check_projection
  use iso_fortran_env, only: int64, real64
  use mpi
  use ms_projection, only: mesh_rhs
  implicit none
  integer :: rank, ierr, n, gn, owned, round, unit, failures, total
  integer, allocatable :: ids(:), perm(:)
  real(real64), allocatable :: rhs(:,:), expected(:,:)
  character(len=32) :: name

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  write(name,'("map-",i3.3,".bin")') rank
  open(newunit=unit,file=name,access='stream',form='unformatted',status='old')
  read(unit) n,gn,owned
  allocate(ids(n),perm(n),rhs(3,n),expected(3,n))
  read(unit) ids,perm
  failures=0
  do round=1,2
     read(unit) rhs,expected
     call mesh_rhs(ids,perm,owned,gn,MPI_COMM_WORLD,rhs)
     failures=failures+count(transfer(rhs,0_int64,3*n)/=transfer(expected,0_int64,3*n))
  end do
  close(unit)
  call MPI_Allreduce(failures,total,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
  if(rank==0) print *, 'projection_word_mismatches',total
  if(total/=0) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
  call MPI_Finalize(ierr)
end program
