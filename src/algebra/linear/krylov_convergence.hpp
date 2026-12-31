#pragma once
// KSP owns the guard and the transferred original convergence-test context exactly once.
#include "eonsim/linear_system.hpp"

namespace eonsim::nonlinear_detail {
struct ActiveContext;

struct KrylovConvergence {
    ActiveContext* callbacks=nullptr;
    bool verify_residual=false;
    bool rhs_gate=false;
    PetscOwner<Vec,VecDestroy> solution_work,residual,rhs_copy;
    Mat verified=nullptr;
    PetscObjectState generation=0;
    PetscReal verified_norm=0;
    bool memoize=false;
    PetscErrorCode (*original)(KSP,PetscInt,PetscReal,KSPConvergedReason*,void*)=nullptr;
    void* original_context=nullptr;
    PetscErrorCode (*original_destroy)(void*)=nullptr;
    ~KrylovConvergence() { if(original_destroy) (void)original_destroy(original_context); }
};

PetscErrorCode guarded_krylov_convergence(KSP ksp,PetscInt iteration,PetscReal norm,
                                        KSPConvergedReason* reason,void* pointer);
PetscErrorCode destroy_krylov_convergence(void* pointer);
}
