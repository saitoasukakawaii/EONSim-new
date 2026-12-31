#include "eonsim/vem_flow3d_petsc.hpp"
#include "eonsim/linear_system.hpp"
#include <petscsf.h>
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::flow3d {
namespace {
void validate(MPI_Comm comm,int n,const std::vector<Entry>& matrix,const std::vector<Term>& rhs,
              const std::vector<int>& requested,double tolerance) {
    const auto id=[n](int i){return i>=0&&i<n;};
    const auto limit=static_cast<std::size_t>(std::numeric_limits<PetscInt>::max());
    int max_n=0,any=0;
    double max_tol=0;
    if(MPI_Allreduce(&n,&max_n,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||
       MPI_Allreduce(&tolerance,&max_tol,1,MPI_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("VEM PETSc parameter reduction failed");
    int bad=n<0||n!=max_n||!(tolerance>0)||!std::isfinite(tolerance)||tolerance!=max_tol||
        requested.size()>limit||rhs.size()>limit||
        !std::all_of(requested.begin(),requested.end(),id)||
        !std::all_of(matrix.begin(),matrix.end(),[&](const Entry& a) {
            return id(a.row)&&id(a.col)&&std::isfinite(a.value);
        })||!std::all_of(rhs.begin(),rhs.end(),[&](const Term& b) {
            return id(b.row)&&std::isfinite(b.value);
        });
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Invalid distributed PETSc flow system");
}

void assemble(Mat A,Vec b,const std::vector<Entry>& matrix,const std::vector<Term>& rhs) {
    // The COO graph includes the off-rank rows touched by local cells. PETSc
    // may reorder the index arrays, but expects values in the original order.
    // Give ranks with no local contributions valid zero-count buffers.
    const auto storage=std::max<std::size_t>(1,matrix.size());
    std::vector<PetscInt> rows(storage),cols(storage);
    std::vector<PetscScalar> values(storage);
    for(std::size_t k=0;k<matrix.size();++k) {
        rows[k]=matrix[k].row;
        cols[k]=matrix[k].col;
        values[k]=matrix[k].value;
    }
    EONSIM_PETSC(MatSetPreallocationCOO(A,static_cast<PetscCount>(matrix.size()),rows.data(),cols.data()));
    EONSIM_PETSC(MatSetValuesCOO(A,values.data(),ADD_VALUES));
    EONSIM_PETSC(VecSet(b,0.));
    rows.resize(rhs.size());
    values.resize(rhs.size());
    for(std::size_t k=0;k<rhs.size();++k) {
        rows[k]=rhs[k].row;
        values[k]=rhs[k].value;
    }
    if(!rhs.empty())
        EONSIM_PETSC(VecSetValues(b,static_cast<PetscInt>(rhs.size()),rows.data(),values.data(),ADD_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(b));
    EONSIM_PETSC(VecAssemblyEnd(b));
}

void scatter(Vec x,const std::vector<int>& requested,std::vector<double>& out) {
    const auto count=static_cast<PetscInt>(requested.size());
    std::vector<PetscInt> ids(requested.begin(),requested.end());
    out.resize(requested.size());
    PetscScalar empty=0.;
    PetscOwner<IS,ISDestroy> from;
    PetscOwner<Vec,VecDestroy> local;
    PetscOwner<VecScatter,VecScatterDestroy> plan;
    // Ranks with zero requests still supply owned values to other ranks.
    EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,count,ids.data(),PETSC_COPY_VALUES,from.put()));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,count,count?out.data():&empty,local.put()));
    EONSIM_PETSC(VecScatterCreate(x,from.get(),local.get(),nullptr,plan.put()));
    EONSIM_PETSC(VecScatterBegin(plan.get(),x,local.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecScatterEnd(plan.get(),x,local.get(),INSERT_VALUES,SCATTER_FORWARD));
}
} // namespace

Update petsc_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                   const std::vector<Term>& rhs,const std::vector<int>& requested,double tolerance) {
    validate(comm,n,matrix,rhs,requested,tolerance);
    if(n==0) return {};
    PetscOwner<Mat,MatDestroy> A;
    PetscOwner<Vec,VecDestroy> b,x,r;
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(MatCreate(comm,A.put()));
    EONSIM_PETSC(MatSetSizes(A.get(),PETSC_DECIDE,PETSC_DECIDE,n,n));
    EONSIM_PETSC(MatSetType(A.get(),MATAIJ));
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,n,b.put()));
    assemble(A.get(),b.get(),matrix,rhs);
    EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
    EONSIM_PETSC(VecDuplicate(b.get(),r.put()));
    EONSIM_PETSC(VecSet(x.get(),0.));
    PetscReal minimum=0;
    EONSIM_PETSC(MatGetRowMaxAbs(A.get(),r.get(),nullptr));
    EONSIM_PETSC(VecMin(r.get(),nullptr,&minimum));
    if(!(minimum>0)) throw LinearSolveFailure("Empty VEM PETSc matrix row");
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),A.get(),A.get()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPGMRES));
    EONSIM_PETSC(KSPGMRESSetRestart(ksp.get(),std::min(120,n)));
    EONSIM_PETSC(KSPGMRESSetOrthogonalization(ksp.get(),KSPGMRESModifiedGramSchmidtOrthogonalization));
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(KSPSetTolerances(ksp.get(),0.,0.25*tolerance,PETSC_DEFAULT,3600));
    EONSIM_PETSC(KSPSetFromOptions(ksp.get()));
    EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
    KSPConvergedReason reason;
    PetscInt iterations=0;
    EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
    EONSIM_PETSC(KSPGetIterationNumber(ksp.get(),&iterations));
    if(reason<=0||iterations>std::numeric_limits<int>::max())
        throw LinearSolveFailure("VEM distributed PETSc KSP failed");
    Update result{};
    result.iterations=static_cast<int>(iterations);
    EONSIM_PETSC(MatMult(A.get(),x.get(),r.get()));
    EONSIM_PETSC(VecAYPX(r.get(),-1.,b.get()));
    EONSIM_PETSC(VecNorm(r.get(),NORM_2,&result.residual));
    if(!std::isfinite(result.residual)||result.residual>tolerance)
        throw LinearSolveFailure("VEM distributed PETSc true residual exceeded tolerance");
    scatter(x.get(),requested,result.values);
    return result;
}
} // namespace eonsim::flow3d
