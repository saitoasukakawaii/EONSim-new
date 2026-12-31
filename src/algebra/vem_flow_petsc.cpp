#include "eonsim/vem_flow_driver.hpp"
#include "eonsim/linear_system.hpp"
#include <cmath>
#include <limits>

namespace eonsim::vem_flow {

Vector petsc_solve(std::size_t size,const std::vector<Triplet>& entries,const Vector& rhs) {
    if(!size || size>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()) || rhs.size()!=size)
        throw std::runtime_error("Invalid VEM flow linear system size");
    const PetscInt n=static_cast<PetscInt>(size);
    std::vector<PetscInt> nnz(size);
    for(const auto& t:entries) {
        if(t.row>=size || t.col>=size || !std::isfinite(t.value))
            throw std::runtime_error("Invalid VEM flow matrix entry");
        // Cell contributions may overlap. Bound the reservation by row width.
        if(nnz[t.row]<n) ++nnz[t.row];
    }
    Vector load(rhs), result(size);
    PetscOwner<Mat,MatDestroy> mat;
    PetscOwner<Vec,VecDestroy> b,x;
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,0,nnz.data(),mat.put()));
    for(const auto& t:entries) {
        const PetscInt i=static_cast<PetscInt>(t.row),j=static_cast<PetscInt>(t.col);
        EONSIM_PETSC(MatSetValues(mat.get(),1,&i,1,&j,&t.value,ADD_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(mat.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(mat.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,load.data(),b.put()));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,result.data(),x.put()));
    EONSIM_PETSC(KSPCreate(PETSC_COMM_SELF,ksp.put()));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),mat.get(),mat.get()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPPREONLY));
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    EONSIM_PETSC(PCSetType(pc,PCLU));
    // Velocity first, then pressure. A pressure-first permutation can put
    // a structural zero on the first pivot of PETSc's sequential AIJ LU.
    EONSIM_PETSC(PCFactorSetMatOrderingType(pc,MATORDERINGNATURAL));
    EONSIM_PETSC(KSPSetTolerances(ksp.get(),1e-12,1e-14,PETSC_DEFAULT,PETSC_DEFAULT));
    EONSIM_PETSC(KSPSetFromOptions(ksp.get()));
    EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
    KSPConvergedReason reason;
    EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
    if(reason<=0) throw LinearSolveFailure("VEM flow KSP failed");
    // Check the unpreconditioned system, including a possible -ksp_type override.
    Vector residual(rhs);
    for(const auto& t:entries) residual[t.row]-=t.value*result[t.col];
    double norm=0,scale=0;
    for(std::size_t i=0;i<size;++i) {
        norm=std::hypot(norm,residual[i]);
        scale=std::hypot(scale,rhs[i]);
    }
    if(!std::isfinite(norm) || !std::isfinite(scale) || norm>1e-12+1e-10*scale)
        throw LinearSolveFailure("VEM flow linear true residual too large");
    return result;
}
} // namespace eonsim::vem_flow
