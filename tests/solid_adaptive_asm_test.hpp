#pragma once
#include "../src/algebra/preconditioner/pc_internal.hpp"
#include "../src/algebra/preconditioner/packed_icc.hpp"
#include "../src/algebra/preconditioner/solid_coarse.hpp"

namespace eonsim::pc_detail::solid_coarse {
// A two-dimensional grid retains nonzero incomplete-factor error even
// with ICC(3) on one rank. The second setup refreshes only the ASM factors.
inline void check_adaptive_asm(MPI_Comm comm) {
    constexpr PetscInt width=12,n=width*width;
    Matrix a;
    PetscOwner<KSP,KSPDestroy> ksp;
    Vector rhs,packed_action,literal;
    PcBlock block;
    block.name="solid";
    block.global=n;
    block.solid_modes=7;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,n,n,5,nullptr,5,nullptr,a.put()));
    PetscInt end=0;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&block.begin,&end));
    for(PetscInt i=block.begin;i<end;++i) {
        const PetscInt x=i%width,y=i/width;
        std::array<double,6> q{};
        q[i%3]=1.;
        block.root_rows.push_back(i);
        block.solid_candidates.push_back(q);
        block.solid_interface.push_back(y==0);
        block.velocity_reference_coordinates.push_back({double(x/3),double(y),0.});
        EONSIM_PETSC(MatSetValue(a.get(),i,i,4.1,INSERT_VALUES));
        if(x) EONSIM_PETSC(MatSetValue(a.get(),i,i-1,-1.,INSERT_VALUES));
        if(x+1<width) EONSIM_PETSC(MatSetValue(a.get(),i,i+1,-1.,INSERT_VALUES));
        if(y) EONSIM_PETSC(MatSetValue(a.get(),i,i-width,-1.,INSERT_VALUES));
        if(y+1<width) EONSIM_PETSC(MatSetValue(a.get(),i,i+width,-1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatCreateVecs(a.get(),rhs.put(),packed_action.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),literal.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    EONSIM_PETSC(packed_icc::register_solver());
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"fieldsplit_solid_"));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    configure(comm,ksp.get(),pc,block,false);
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    for(int step=0;step<2;++step) {
        if(step) EONSIM_PETSC(MatShift(a.get(),.3));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
        EONSIM_PETSC(KSPSetUp(ksp.get()));
        EONSIM_PETSC(PCApply(pc,rhs.get(),packed_action.get()));
        auto* s=borrow(ksp.get());
        common_check(comm,s&&s->generation==step+1&&s->builds==1&&s->fused&&s->dim>0&&
                     s->defect_max>0.&&s->defect_coverage>=.90,"ASM-ICC adaptive setup or reuse failed");
        // Reapply the literal two-projection action with the same local
        // solver and the same (possibly frozen) S Z and S^T Z.
        s->fused=false;
        EONSIM_PETSC(PCApply(pc,rhs.get(),literal.get()));
        s->fused=true;
        EONSIM_PETSC(VecAXPY(literal.get(),-1.,packed_action.get()));
        double error=0.;
        EONSIM_PETSC(VecNorm(literal.get(),NORM_2,&error));
        common_check(comm,error<1.e-10,"packed adaptive ASM-ICC disagrees with two projections");
    }
}
} // namespace eonsim::pc_detail::solid_coarse
