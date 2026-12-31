#pragma once
#include "pc_internal.hpp"
#include <cstring>
#include <algorithm>
#include <cmath>
#include <vector>
#include <memory>

// Preserve FieldSplit's reusable submatrix and the KSP operator. Remove only
// actual stored zeros left by assembly, constraints or cancellation.
// Restrict pruning to the private matrix used to build the AMG hierarchy.
namespace eonsim::pc_detail::ale_compact {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_HAVE_HYPRE)
struct State {
    PetscOwner<PC,PCDestroy> base;
    PetscBool verify=PETSC_FALSE;
    PetscInt generation=0;
    PetscReal budget=0.;
};

// Spend at most budget*abs(diagonal) of row 1-norm on weak edges of the
// private AMG matrix. Read only the original assembled matrix. Re-evaluate
// selection at every setup, including ranks with no owned ALE unknowns.
inline PetscErrorCode prune(Mat p,Mat copy,PetscReal budget,PetscReal* worst) {
    PetscFunctionBeginUser;
    PetscInt begin,end;
    PetscCall(MatGetOwnershipRange(p,&begin,&end));
    std::vector<std::pair<PetscReal,PetscInt>> edges;
    std::vector<PetscInt> columns;
    std::vector<PetscScalar> zeros;
    PetscReal local=0.;
    for(PetscInt i=begin;i<end;++i) {
        PetscInt n;
        const PetscInt* c;
        const PetscScalar* v;
        PetscCall(MatGetRow(p,i,&n,&c,&v));
        PetscReal diag=0.;
        edges.clear();
        for(PetscInt j=0;j<n;++j) {
            const PetscReal a=PetscAbsScalar(v[j]);
            if(c[j]==i) diag=a;
            else if(a>0.) edges.emplace_back(a,c[j]);
        }
        PetscCall(MatRestoreRow(p,i,&n,&c,&v));
        if(!diag) continue;
        std::sort(edges.begin(),edges.end());
        PetscReal used=0.;
        columns.clear();
        for(const auto& entry:edges) {
            if(used+entry.first>budget*diag) break;
            used+=entry.first;
            columns.push_back(entry.second);
        }
        if(columns.empty()) continue;
        zeros.assign(columns.size(),0.);
        PetscCall(MatSetValues(copy,1,&i,static_cast<PetscInt>(columns.size()),columns.data(),
                               zeros.data(),INSERT_VALUES));
        local=std::max(local,used/diag);
    }
    PetscCall(MatAssemblyBegin(copy,MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(copy,MAT_FINAL_ASSEMBLY));
    PetscCallMPI(MPI_Allreduce(&local,worst,1,MPIU_REAL,MPI_MAX,PetscObjectComm((PetscObject)p)));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode setup(PC shell) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(shell,&s));
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(shell));
    Mat p=nullptr;
    PetscCall(PCGetOperators(shell,nullptr,&p));
    PetscOwner<Mat,MatDestroy> copy;
    PetscCall(MatDuplicate(p,MAT_COPY_VALUES,copy.put()));
    PetscReal worst=0.;
    if(s->budget>0.) PetscCall(prune(p,copy.get(),s->budget,&worst));
    PetscCall(MatEliminateZeros(copy.get(),PETSC_TRUE));
    MatInfo old_info{},new_info{};
    PetscCall(MatGetInfo(p,MAT_GLOBAL_SUM,&old_info));
    PetscCall(MatGetInfo(copy.get(),MAT_GLOBAL_SUM,&new_info));
    PetscReal diff=-1.;
    if(s->verify) {
        PetscOwner<Vec,VecDestroy> x,y,z;
        PetscCall(MatCreateVecs(p,x.put(),y.put()));
        PetscCall(VecDuplicate(y.get(),z.put()));
        PetscInt first=0,last=0;
        PetscCall(VecGetOwnershipRange(x.get(),&first,&last));
        PetscScalar* v=nullptr;
        PetscCall(VecGetArray(x.get(),&v));
        for(PetscInt i=first;i<last;++i) v[i-first]=((i%251)*43%251-125)/128.;
        PetscCall(VecRestoreArray(x.get(),&v));
        PetscCall(MatMult(p,x.get(),y.get()));
        PetscCall(MatMult(copy.get(),x.get(),z.get()));
        PetscReal norm=0.;
        PetscCall(VecNorm(y.get(),NORM_INFINITY,&norm));
        PetscCall(VecAXPY(z.get(),-1.,y.get()));
        PetscCall(VecNorm(z.get(),NORM_INFINITY,&diff));
        if(s->budget>0.) {
            PetscReal scale,xnorm;
            PetscCall(MatGetDiagonal(p,z.get()));
            PetscCall(VecNorm(z.get(),NORM_INFINITY,&scale));
            PetscCall(VecNorm(x.get(),NORM_INFINITY,&xnorm));
            diff/=1.+scale*xnorm;
        } else diff/=1.+norm;
        PetscCheck(!PetscIsInfOrNanReal(norm)&&diff>=0.&&diff<=s->budget+128*PETSC_MACHINE_EPSILON,
                   comm,PETSC_ERR_PLIB,"ALE pruning exceeded matrix action budget");
    }
    // A removed edge may become nonzero on a later numeric refresh. Never
    // repopulate a compressed matrix assuming SAME_NONZERO_PATTERN.
    auto amg=s->base.get();
    if(s->generation) PetscCall(PCReset(amg));
    PetscCall(PCSetOperators(amg,copy.get(),copy.get()));
    PetscCall(PCSetUp(amg));
    ++s->generation;
    if(s->budget>0.) PetscCall(PetscPrintf(comm,"ale_budget budget=%.12g worst=%.12g\n",
        (double)s->budget,(double)worst));
    PetscCall(PetscPrintf(comm,"ale_compact generation=%" PetscInt_FMT " before=%.0f after=%.0f check=%.12g\n",
        s->generation,old_info.nz_used,new_info.nz_used,(double)diff));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode apply(PC shell,Vec x,Vec y) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(shell,&s));
    PetscCall(PCApply(s->base.get(),x,y));
    PCFailedReason failed;
    PetscCall(PCGetFailedReason(s->base.get(),&failed));
    PetscCall(PCSetFailedReason(shell,failed));
    PetscFunctionReturn(PETSC_SUCCESS);
}
#endif

inline void bind(MPI_Comm comm,KSP mesh,bool compact) {
    PetscBool enabled=PETSC_FALSE,verify=PETSC_FALSE;
    int ok=!PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_compact",&enabled,nullptr);
    ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_verify",&verify,nullptr);
    PetscReal budget=0.,lo=0.,hi=0.;
    ok&=!PetscOptionsGetReal(nullptr,nullptr,"-eon_ale_drop_budget",&budget,nullptr);
    ok&=std::isfinite(budget)&&budget>=0.&&budget<=.1&&(budget==0.||enabled);
    EONSIM_PETSC(MPI_Allreduce(&budget,&lo,1,MPIU_REAL,MPI_MIN,comm));
    EONSIM_PETSC(MPI_Allreduce(&budget,&hi,1,MPIU_REAL,MPI_MAX,comm));
    ok&=lo==hi;
    int mask=ok?1<<((int)enabled+2*(int)verify):0,all=0;
    if(MPI_Allreduce(&mask,&all,1,MPI_INT,MPI_BAND,comm)!=MPI_SUCCESS)
        throw std::runtime_error("ALE setup vote failed");
    if(!all||(!enabled&&verify)) throw std::runtime_error("invalid or inconsistent ALE compact controls");
    if(!enabled) return;
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_HAVE_HYPRE)
    PC base=nullptr;
    Mat a=nullptr,p=nullptr;
    PetscBool hypre=PETSC_FALSE,scaled=PETSC_FALSE,reuse=PETSC_FALSE;
    const char *prefix=nullptr,*kind=nullptr;
    KSPType type=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(mesh,&prefix));
    EONSIM_PETSC(KSPGetType(mesh,&type));
    EONSIM_PETSC(KSPGetPC(mesh,&base));
    EONSIM_PETSC(KSPGetOperators(mesh,&a,&p));
    EONSIM_PETSC(KSPGetDiagonalScale(mesh,&scaled));
    EONSIM_PETSC(PCGetReusePreconditioner(base,&reuse));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(base),PCHYPRE,&hypre));
    common_check(comm,compact&&hypre&&type&&!std::strcmp(type,KSPPREONLY)&&!scaled&&!reuse&&a==p,
                 "ALE compression requires compact trace and unscaled mesh PREONLY/HYPRE with matching operators");
    EONSIM_PETSC(PCHYPREGetType(base,&kind));
    common_check(comm,kind&&!std::strcmp(kind,"boomeramg"),"ALE compression requires BoomerAMG");
    auto s=std::make_unique<State>();
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(base)));
    *s->base.put()=base;
    s->verify=verify;
    s->budget=budget;
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetOptionsPrefix(shell.get(),prefix));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),a,p));
    EONSIM_PETSC(PCShellSetName(shell.get(),"ALE compressed BoomerAMG"));
    EONSIM_PETSC(PCShellSetContext(shell.get(),s.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell.get(),[](PC pc)->PetscErrorCode {
        State* state=nullptr;
        PetscCall(PCShellGetContext(pc,&state));
        delete state;
        return PETSC_SUCCESS;
    }));
    s.release();
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(KSPSetPC(mesh,shell.get()));
#else
    (void)mesh; (void)compact;
    throw std::runtime_error("ALE compression requires PETSc >=3.23 with HYPRE");
#endif
}
} // namespace eonsim::pc_detail::ale_compact
