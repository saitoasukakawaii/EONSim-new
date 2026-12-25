#include "krylov_convergence.hpp"
#include "../nonlinear/snes_callbacks.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>

namespace eonsim::nonlinear_detail {
PetscErrorCode guarded_krylov_convergence(KSP ksp,PetscInt iteration,PetscReal norm,
                                        KSPConvergedReason* reason,void* pointer)
{
    auto& guard=*static_cast<KrylovConvergence*>(pointer);
    if(!guard.callbacks||!guard.callbacks->current||!guard.original) return PETSC_ERR_ARG_WRONGSTATE;
    auto& context=*guard.callbacks->current;
    guard.verified=nullptr;
    if(!context.action_error.empty()) {
        // Both supported Krylov methods invoke this after their reductions.
        *reason=KSP_DIVERGED_BREAKDOWN;
        return PETSC_SUCCESS;
    }
    KSPConvergedReason proposed=KSP_CONVERGED_ITERATING;
    PetscCall(guard.original(ksp,iteration,norm,&proposed,guard.original_context));
    if(!guard.verify_residual||proposed<=0) {
        *reason=proposed;
        return PETSC_SUCCESS;
    }
    // Flexible GMRES's recurrence can underestimate ||b-Ax|| when scaled or
    // inexact PCs generate nearly dependent directions. Verify only proposed
    // convergence, using the same configured test and the exact current A.
    // Rejecting a false convergence continues the existing Krylov cycle; its
    // ordinary restart rebuilds b-Ax. Never reset the iteration budget, change
    // tolerances, mutate PETSc internals, or re-enter KSPSolve from a callback.
    // Do not publish the proposed reason yet: public KSPBuildSolution returns
    // the old restart solution once ksp's reason is no longer ITERATING.
    const auto start=std::chrono::steady_clock::now();
    if(!guard.residual.get()) {
        Vec solution=nullptr;
        PetscCall(KSPGetSolution(ksp,&solution));
        PetscCall(VecDuplicate(solution,guard.solution_work.put()));
        PetscCall(VecDuplicate(solution,guard.residual.put()));
    }
    Vec residual=nullptr; PetscReal actual=0;
    Mat exact=nullptr;
    if(guard.memoize) {
        Vec iterate=nullptr,b=nullptr;
        PetscCall(KSPBuildSolution(ksp,guard.solution_work.get(),&iterate));
        PetscCall(KSPGetOperators(ksp,&exact,nullptr));
        PetscCall(KSPGetRhs(ksp,&b));
        residual=guard.residual.get();
        PetscCall(MatMult(exact,iterate,residual));
        PetscCall(VecAYPX(residual,-1.,b));
        if(iterate!=guard.solution_work.get()) PetscCall(VecCopy(iterate,guard.solution_work.get()));
        if(!guard.rhs_copy.get()) PetscCall(VecDuplicate(b,guard.rhs_copy.put()));
        PetscCall(VecCopy(b,guard.rhs_copy.get()));
    } else PetscCall(KSPBuildResidual(ksp,guard.solution_work.get(),guard.residual.get(),&residual));
    PetscCall(VecNorm(residual,NORM_2,&actual));
    ++context.true_residual_checks;
    if(!context.action_error.empty()) *reason=KSP_DIVERGED_BREAKDOWN;
    else if(guard.rhs_gate) {
        Vec b; PetscReal rhs=0,rtol=0,atol=0;
        PetscCall(KSPGetRhs(ksp,&b));
        PetscCall(VecNorm(b,NORM_2,&rhs));
        PetscCall(KSPGetTolerances(ksp,&rtol,&atol,nullptr,nullptr));
        const double limit=std::max(atol,rtol*rhs);
        if(!std::isfinite(actual)||!std::isfinite(rhs)||!std::isfinite(limit)) *reason=KSP_DIVERGED_NANORINF;
        else if(actual<=limit) *reason=proposed;
        else *reason=KSP_CONVERGED_ITERATING;
    } else PetscCall(guard.original(ksp,iteration,actual,reason,guard.original_context));
    if(*reason<=0) ++context.true_residual_rejections;
    if(exact&&*reason>0) {
        guard.verified=exact;
        PetscCall(MatGetState(exact,&guard.generation));
        guard.verified_norm=actual;
    }
    context.true_residual_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return PETSC_SUCCESS;
}

PetscErrorCode destroy_krylov_convergence(void* pointer)
{
    auto* guard=static_cast<KrylovConvergence*>(pointer);
    const auto error=guard->original_destroy?guard->original_destroy(guard->original_context):PETSC_SUCCESS;
    guard->original_destroy=nullptr;
    delete guard;
    return error;
}
}
