#include "eonsim/linear_system.hpp"

namespace {
enum class Fault { none, ksp_reason, pc_failure };
struct Probe {
    Fault fault;
    bool empty_owner;
    PetscInt expected_rows;
    KSP inner=nullptr;
    Vec delta=nullptr;
    int solves=0, injections=0, additions=0;
    bool healthy=false, correct_ownership=false;
};
Probe* active=nullptr;
}

extern "C" {
PetscErrorCode __real_KSPSolve(KSP,Vec,Vec);
PetscErrorCode __real_KSPGetConvergedReason(KSP,KSPConvergedReason*);
PetscErrorCode __real_VecAXPY(Vec,PetscScalar,Vec);

PetscErrorCode __wrap_KSPSolve(KSP ksp,Vec rhs,Vec delta) {
    PetscFunctionBeginUser;
    PetscCall(__real_KSPSolve(ksp,rhs,delta));
    if(!active) PetscFunctionReturn(PETSC_SUCCESS);
    PetscBool gmres,gamg;
    PC pc;
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPGMRES,&gmres));
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCGAMG,&gamg));
    PetscInt n,local;
    PetscCall(VecGetSize(delta,&n));
    if(!gmres||!gamg||n!=active->expected_rows) PetscFunctionReturn(PETSC_SUCCESS);

    PetscCall(VecGetLocalSize(delta,&local));
    active->correct_ownership=(local==0)==active->empty_owner;
    PCFailedReason failure;
    KSPConvergedReason reason;
    PetscCall(PCGetFailedReason(pc,&failure));
    PetscCall(__real_KSPGetConvergedReason(ksp,&reason));
    active->healthy=reason>0&&failure==PC_NOERROR;
    active->inner=ksp;
    active->delta=delta;
    ++active->solves;
    if(active->empty_owner&&active->fault==Fault::pc_failure) {
        // The production getter will now observe the actual rank-local flag.
        PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
        ++active->injections;
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __wrap_KSPGetConvergedReason(KSP ksp,KSPConvergedReason* reason) {
    PetscFunctionBeginUser;
    PetscCall(__real_KSPGetConvergedReason(ksp,reason));
    if(active&&active->inner==ksp&&active->empty_owner&&active->fault==Fault::ksp_reason) {
        *reason=KSP_DIVERGED_ITS;
        ++active->injections;
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __wrap_VecAXPY(Vec destination,PetscScalar alpha,Vec source) {
    if(active&&source==active->delta&&alpha==1.) ++active->additions;
    return __real_VecAXPY(destination,alpha,source);
}
}

bool verify_solid_status(MPI_Comm comm,PC outer,Vec rhs,Vec solution,PetscInt expected_rows) {
    int rank,size;
    EONSIM_PETSC(MPI_Comm_rank(comm,&rank));
    EONSIM_PETSC(MPI_Comm_size(comm,&size));
    bool valid=true;
    EONSIM_PETSC(VecSet(rhs,1.));
    for(auto fault:{Fault::none,Fault::ksp_reason,Fault::pc_failure}) {
        Probe probe{fault,rank==size-1,expected_rows};
        EONSIM_PETSC(PCSetFailedReason(outer,PC_NOERROR));
        active=&probe;
        const auto error=PCApply(outer,rhs,solution);
        active=nullptr;
        EONSIM_PETSC(error);
        PCFailedReason outer_reason;
        EONSIM_PETSC(PCGetFailedReason(outer,&outer_reason));
        const bool failed=fault!=Fault::none;
        valid=valid&&probe.solves==1&&probe.healthy&&probe.correct_ownership&&
            probe.injections==int(failed&&probe.empty_owner)&&probe.additions==int(!failed)&&
            outer_reason==(failed?PC_SUBPC_ERROR:PC_NOERROR);
    }
    return valid;
}
