#pragma once
// KSP callback bookkeeping borrows its SNES and policies from the enclosing workspace.
#include "../nonlinear/field_acceptance.hpp"
#include <chrono>
#include <optional>

namespace eonsim::nonlinear_detail {
struct AdaptivePcState;
struct ActiveContext;
struct LinearPolicy;

struct LinearDiagnostics {
    // Non-native Krylov drivers may expose an unfinished iterate in the
    // convergence callback. Check their committed correction before SNES uses it.
    ActiveContext* postsolve_gate=nullptr;
    PetscOwner<Vec,VecDestroy> final_residual;
    PetscBool refine_krylov=PETSC_FALSE;
    PetscInt correction_iterations=0;
    std::optional<FieldAcceptance> fields;
    PetscOwner<Vec,VecDestroy> residual;
    std::chrono::steady_clock::time_point begin;
    double solve_seconds=0,diagnostic_seconds=0;
    PetscInt started=0,completed=0;
    bool enabled=false;
    PetscBool correction_report=PETSC_FALSE;
    ActiveContext* active=nullptr;
    double cycle_start=0,cycle_assembly=0,linear_start=0,linear_finish=0;
    bool monitor_installed=false;
    SolveProgress* progress=nullptr; // Borrowed only while the enclosing nonlinear solve is active.
    std::string protocol_hash;
    PetscBool capture_only=PETSC_FALSE; // Direct-solve capture identity, no iterative residual gate.
    std::string evidence_prefix;
    PetscInt operator_step=0;
    PetscOwner<Vec,VecDestroy> initial_guess;
    SNES snes=nullptr; // Borrowed from the enclosing workspace.
    PetscInt step=0,attempt=1,pc_attempt=1,newton=0;
    PetscReal actual_rtol=0,actual_atol=0;
    PetscBool nonzero=PETSC_FALSE,componentwise=PETSC_FALSE;
    PetscInt lu_refinement_steps=0;
    PetscReal lu_rtol=0,lu_atol=0;
    bool lu_rejected=false;
    PetscErrorCode (*prior_precheck)(SNESLineSearch,Vec,Vec,PetscBool*,void*)=nullptr;
    void* prior_precheck_data=nullptr;
    AdaptivePcState* adaptive_pc=nullptr;
    LinearPolicy* policy=nullptr;
    std::string policy_error;
    int collective_pc_failure=0;
    void reset();
};

PetscErrorCode check_refined_step(SNESLineSearch search,Vec state,Vec step,PetscBool* changed,void* pointer);
PetscErrorCode linear_begin(KSP ksp,Vec b,Vec x,void* pointer);
PetscErrorCode linear_end(KSP ksp,Vec b,Vec x,void* pointer);
PetscErrorCode linear_complete(KSP ksp,Vec b,Vec x,void* pointer);
}
