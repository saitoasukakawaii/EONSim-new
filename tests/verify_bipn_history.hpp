#pragma once
#include "../src/algebra/linear/linear_policy.hpp"
#include <algorithm>
#include <cmath>

namespace eonsim::nonlinear_detail {
// Each stored correction is supported on four interleaved physical fields.
// The target has a separate coefficient on the requested subset, so unsplit
// H4 cannot recover it. The cyclic off-diagonal crosses MPI partitions.
inline void verify_bipn_history(MPI_Comm comm) {
    int rank=0,size=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    const int active=std::min(size,3); // Include a rank with no rows in MPI4.
    AlgebraLayout layout;
    layout.global=16;
    layout.begin=16*std::min(rank,active)/active;
    layout.owned=16*std::min(rank+1,active)/active-layout.begin;
    constexpr const char* fields[]={"velocity","pressure","structure","mesh"};
    for(auto name:fields) layout.fields[name]={};
    PetscOwner<Mat,MatDestroy> a;
    const auto n=layout.owned;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,16,16,n,nullptr,16-n,nullptr,a.put()));
    for(PetscInt i=layout.begin;i<layout.begin+n;++i) {
        layout.fields[fields[i%4]].push_back(i);
        EONSIM_PETSC(MatSetValue(a.get(),i,i,2.+i*.125,INSERT_VALUES));
        EONSIM_PETSC(MatSetValue(a.get(),i,(i+1)%16,-.25,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<Vec,VecDestroy> x,b,target;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),b.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),target.put()));
    auto fill=[&](Vec v,const auto& value) {
        PetscScalar* data=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(v,&data));
        for(PetscInt i=0;i<n;++i) data[i]=value(layout.begin+i);
        EONSIM_PETSC(VecRestoreArrayWrite(v,&data));
    };
    constexpr const char* flags[]={"-nonlinear_krylov_predict","-nonlinear_krylov_batched",
                                   "-nonlinear_krylov_spmm","-nonlinear_krylov_gram"};
    for(auto name:flags) EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,"true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history","4"));
    for(int mode:{1,2,3,4}) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_bipn_history",std::to_string(mode).c_str()));
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetType(ksp.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
        LinearPolicy policy;
        policy.initialize(comm,ksp.get(),x.get(),true,true,&layout);
        auto& slot=policy.recent[0];
        policy.ordinal=0;
        slot.count=4;
        for(int i=0;i<4;++i) {
            EONSIM_PETSC(VecDuplicate(x.get(),slot.corrections[i].put()));
            fill(slot.corrections[i].get(),[&](PetscInt g){return g/4==i?1.:0.;});
        }
        const int extra=mode==1?1:mode==3?4:2;
        for(bool dependent:{false,true}) {
            // Compact out a middle history column, then use the later
            // masked directions after the Gram solve falls back to QR.
            if(dependent) {
                EONSIM_PETSC(VecCopy(slot.corrections[0].get(),slot.corrections[1].get()));
                EONSIM_PETSC(MatShift(a.get(),.25));
            }
            fill(target.get(),[&](PetscInt g) {
                if(dependent&&g/4==1) return 0.;
                const bool mask=mode==4?g%4>=2:g%4==1;
                return 1.+g/4+(mask&&g/4<extra?5.:0.);
            });
            EONSIM_PETSC(MatMult(a.get(),target.get(),b.get()));
            policy.before(ksp.get(),b.get(),x.get());
            EONSIM_PETSC(VecAXPY(x.get(),-1.,target.get()));
            PetscReal error=0;
            EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
            const int count=dependent?2:1;
            if(!(error<1.e-10)||policy.projections!=count||policy.depth_used!=4||
               policy.history_calls[3+extra]!=count||policy.bipn_columns!=count*extra||
               (dependent&&policy.gram_fallbacks!=1))
                throw std::runtime_error("BIPN masked H4 lost an independent direction or missed the QR fallback");
        }
    }
    for(auto name:flags) EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_history"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_bipn_history"));
}
}
