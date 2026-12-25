#pragma once
#include "../src/algebra/preconditioner/pc_internal.hpp"
#include <algorithm>
#include <cmath>

namespace eonsim::pc_detail {
#include "../src/algebra/preconditioner/full_schur_reference.hpp"

inline void check_full_schur_reference(MPI_Comm comm) {
    // Interleaved pressure p={1,4}. A spans all four remaining unknowns
    // with cross-field interactions. Distinct B and C, disparate units.
    using Matrix=FullSchurReference::Matrix;
    using Vector=FullSchurReference::Vector;
    Matrix root,before,d;
    PetscOwner<IS,ISDestroy> pressure;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,6,6,6,nullptr,6,nullptr,root.put()));
    const double unscaled[6][6]={
        {4,4,1,0,3,-1}, {2,3,-1,5,2,3}, {-2,1,5,1,5,0},
        {1,7,0,6,-10,2}, {1,4,2,3,-5,-4}, {0,9,-1,1,-12,7}};
    const double units[]={1.,1.,4.,.125,1.,16.};
    std::vector<PetscInt> rows;
    PetscInt begin,end;
    EONSIM_PETSC(MatGetOwnershipRange(root.get(),&begin,&end));
    for(PetscInt i=begin;i<end;++i) {
        if(i==1||i==4) rows.push_back(i);
        for(PetscInt j=0;j<6;++j)
            EONSIM_PETSC(MatSetValue(root.get(),i,j,units[i]*unscaled[i][j]*units[j],INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(root.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(root.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatDuplicate(root.get(),MAT_COPY_VALUES,before.put()));
    EONSIM_PETSC(ISCreateGeneral(comm,rows.size(),rows.data(),PETSC_COPY_VALUES,pressure.put()));
    EONSIM_PETSC(MatCreateSubMatrix(root.get(),pressure.get(),pressure.get(),MAT_INITIAL_MATRIX,d.put()));
    Vector q,original,exact,approx,two;
    EONSIM_PETSC(MatCreateVecs(d.get(),q.put(),exact.put()));
    // q=(1,-2), x=(1,-2,3,4)/units, Cx=(31,-10), Dq=(-1,14).
    // Consequently Sq=(-32,24), ||Sq||=40.
    EONSIM_PETSC(VecGetOwnershipRange(q.get(),&begin,&end));
    for(PetscInt i=begin;i<end;++i) {
        EONSIM_PETSC(VecSetValue(q.get(),i,i?-2.:1.,INSERT_VALUES));
        EONSIM_PETSC(VecSetValue(exact.get(),i,i?24.:-32.,INSERT_VALUES));
    }
    for(auto v:{q.get(),exact.get()}) {
        EONSIM_PETSC(VecAssemblyBegin(v));
        EONSIM_PETSC(VecAssemblyEnd(v));
    }
    for(auto* v:{&original,&approx,&two}) EONSIM_PETSC(VecDuplicate(q.get(),v->put()));
    EONSIM_PETSC(VecCopy(q.get(),original.get()));
    EONSIM_PETSC(VecCopy(exact.get(),approx.get()));
    EONSIM_PETSC(VecScale(approx.get(),1.25));
    EONSIM_PETSC(VecCopy(exact.get(),two.get()));
    EONSIM_PETSC(VecScale(two.get(),.5));

    auto evaluate=[&](bool scaled) {
        return FullSchurReference::evaluate(comm,root.get(),pressure.get(),d.get(),q.get(),
                                            approx.get(),exact.get(),two.get(),scaled);
    };
    for(bool scaled:{false,true}) {
        const auto result=evaluate(scaled);
        common_check(comm,result.valid&&result.true_rel<1.e-8&&std::abs(result.reference-40.)<1.e-8&&
                     std::abs(result.schur_rel-.25)<1.e-9&&result.target_gap_rel<1.e-9&&
                     std::abs(result.two_solve_gap_rel-.5)<1.e-9,"incorrect full pressure Schur action");
    }

    // A projected convergence reason alone must not certify the action.
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-full_schur_ksp_atol","1e9"));
    const auto invalid=evaluate(true);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-full_schur_ksp_atol"));
    common_check(comm,!invalid.valid&&invalid.reason>0&&invalid.true_rel>.99&&invalid.schur_rel<0.,
                 "unverified full Schur response was reported");
    const auto recovery=evaluate(true);
    PetscBool unchanged=PETSC_FALSE,same=PETSC_FALSE;
    EONSIM_PETSC(MatEqual(root.get(),before.get(),&unchanged));
    EONSIM_PETSC(VecEqual(q.get(),original.get(),&same));
    common_check(comm,recovery.valid&&unchanged&&same,"full pressure probe modified J or q");

    FullSchurReference audit;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_full_schur_interval","2"));
    audit.begin(comm,root.get());
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_full_schur_interval"));
    common_check(comm,audit.select(comm,"holdout",false,q.get()),"missing initial holdout");
    audit.begin(comm,root.get());
    common_check(comm,!audit.select(comm,"residual",true,q.get()),"incorrect full Schur cadence");
    audit.begin(comm,root.get());
    common_check(comm,!audit.select(comm,"holdout",true,q.get())&&audit.select(comm,"residual",true,q.get()),
                 "full Schur audit ignored the previous pressure RHS");
}
} // namespace eonsim::pc_detail
