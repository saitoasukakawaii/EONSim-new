#pragma once
#include "../src/algebra/linear/outer_fgmres.hpp"

inline void verify_outer_fgmres(MPI_Comm comm) {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && __has_include(<petsc/private/kspimpl.h>)
    using namespace eonsim;
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<Vec,VecDestroy> rhs,x,r;
    const PetscInt n=113;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,n,n,3,nullptr,3,nullptr,a.put()));
    PetscInt lo,hi;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&lo,&hi));
    for(PetscInt i=lo;i<hi;++i) {
        const PetscInt idx[]={i,(i+n-1)%n,(i+1)%n};
        const double val[]={2.5+i*.01,-.85,-.4};
        EONSIM_PETSC(MatSetValues(a.get(),1,&i,3,idx,val,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),r.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    auto set=[](const char* name,const char* value){ EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,value)); };
    set("-eon_outer","true");
    for(int q:{1,2,4,3}) {
        set("-eon_outer_batch",std::to_string(q).c_str());
        set("-eon_outer_adaptive","true");
        set("-eon_outer_single","true");
        set("-eon_outer_spmv","true");
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        KSP k=solver.get();
        EONSIM_PETSC(KSPSetType(k,KSPFGMRES));
        EONSIM_PETSC(KSPSetPCSide(k,PC_RIGHT));
        EONSIM_PETSC(KSPGMRESSetRestart(k,9));
        EONSIM_PETSC(KSPSetOperators(k,a.get(),a.get()));
        PC pc;
        EONSIM_PETSC(KSPGetPC(k,&pc));
        EONSIM_PETSC(PCSetType(pc,PCJACOBI));
        if(q==3) {
            bool rejected=false;
            try { nonlinear_detail::configure_outer_fgmres(k,true); }
            catch(const std::runtime_error&) { rejected=true; }
            if(!rejected) throw std::runtime_error("Unsupported Arnoldi batch accepted");
            continue;
        }
        EONSIM_PETSC(KSPSetDiagonalScale(k,PETSC_TRUE));
        bool refused=false;
        try { nonlinear_detail::configure_outer_fgmres(k,true); }
        catch(const std::runtime_error&) { refused=true; }
        if(!refused) throw std::runtime_error("Outer FGMRES accepted scaled equations");
        EONSIM_PETSC(KSPSetDiagonalScale(k,PETSC_FALSE));
        nonlinear_detail::configure_outer_fgmres(k,true);
        for(int trial=0;trial<3;++trial) {
            EONSIM_PETSC(KSPSetTolerances(k,1.e-10,1.e-13,1.e6,trial==2?3:90));
            EONSIM_PETSC(VecSet(x.get(),.1*trial));
            EONSIM_PETSC(KSPSetInitialGuessNonzero(k,trial?PETSC_TRUE:PETSC_FALSE));
            EONSIM_PETSC(KSPSolve(k,rhs.get(),x.get()));
            EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
            EONSIM_PETSC(VecAXPY(r.get(),-1.,rhs.get()));
            PetscReal residual;
            EONSIM_PETSC(VecNorm(r.get(),NORM_2,&residual));
            KSPConvergedReason reason;
            PetscInt its=0;
            EONSIM_PETSC(KSPGetConvergedReason(k,&reason));
            EONSIM_PETSC(KSPGetIterationNumber(k,&its));
            if(trial==2?(reason!=KSP_DIVERGED_ITS||its!=3):(reason<=0||!(residual<1.1e-9)||its<=9))
                throw std::runtime_error("Outer FGMRES residual, restart or budget error");
        }
        PetscOwner<Mat,MatDestroy> eye;
        EONSIM_PETSC(MatDuplicate(a.get(),MAT_DO_NOT_COPY_VALUES,eye.put()));
        EONSIM_PETSC(MatZeroEntries(eye.get()));
        EONSIM_PETSC(MatShift(eye.get(),1.));
        EONSIM_PETSC(KSPSetOperators(k,eye.get(),eye.get()));
        EONSIM_PETSC(KSPSetTolerances(k,1.e-10,1.e-13,1.e6,9));
        EONSIM_PETSC(KSPSetInitialGuessNonzero(k,PETSC_FALSE));
        EONSIM_PETSC(KSPSolve(k,rhs.get(),x.get()));
        PetscInt cost=0;
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetIterationNumber(k,&cost));
        EONSIM_PETSC(KSPGetConvergedReason(k,&reason));
        EONSIM_PETSC(VecAXPY(x.get(),-1.,rhs.get()));
        PetscReal err;
        EONSIM_PETSC(VecNorm(x.get(),NORM_2,&err));
        if(reason<=0||cost!=q||!(err<1.e-12))
            throw std::runtime_error("Dependent Arnoldi panel lost a valid prefix or exceeded its budget");
    }
    for(const auto* name:{"-eon_outer","-eon_outer_batch","-eon_outer_spmv","-eon_outer_single","-eon_outer_adaptive"})
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
#endif
}
