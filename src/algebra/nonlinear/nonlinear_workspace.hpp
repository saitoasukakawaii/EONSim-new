#pragma once
// The private workspace owns solver state; its last-declared SNES is destroyed before borrowed callback/PC storage.
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/pc_plan.hpp"
#include "field_acceptance.hpp"
#include "fsi_nest.hpp"
#include "snes_callbacks.hpp"
#include "../linear/linear_callbacks.hpp"
#include "../linear/linear_policy.hpp"
#include "../linear/gpu_solver.hpp"
#include "../preconditioner/adaptive_pc.hpp"
#include <cstdint>

namespace eonsim::nonlinear_detail {
struct PetscOptionsSnapshot {
    std::string text;
    std::uint64_t coarse_generation;
    bool operator==(const PetscOptionsSnapshot& other) const {
        return coarse_generation==other.coarse_generation&&text==other.text;
    }
    bool operator!=(const PetscOptionsSnapshot& other) const { return !(*this==other); }
};

PetscOptionsSnapshot petsc_options_snapshot();
bool requires_exact_multigrid_action(KSP solver);
void bind_exact_multigrid_action(KSP solver,Mat exact);
bool same_solver_config(const SolverConfig& a,const SolverConfig& b);
}

namespace eonsim {
struct NonlinearSystem::Workspace {
    SolverConfig config;
    std::vector<PetscInt> constraint_rows;
    nonlinear_detail::PetscOptionsSnapshot options{};
    nonlinear_detail::FieldAcceptance acceptance;
    nonlinear_detail::LinearDiagnostics diagnostics;
    nonlinear_detail::AdaptivePcState adaptive_pc;
    nonlinear_detail::LinearPolicy linear_policy;
    gpu::Options gpu_options;
    PcBlock plan;
    nonlinear_detail::FsiNest nest;
    PcSchurUpdates pc_updates; // Must outlive the SNES/KSP/PC holding its USER matrices.
    nonlinear_detail::ActiveContext callbacks;
    PetscBool block=PETSC_FALSE,schur=PETSC_FALSE,report=PETSC_FALSE,rank_report=PETSC_FALSE;
    bool semantic=false,pc_configured=false,reusable=false;
    // Collective option policy only. Numeric tangents remain solve-local.
    bool allow_initial_reuse=false;
    bool matrix_free=false;
    bool outer_configured=false;
    bool verify_true_residual=false;
    PetscInt assembled_pc_interval=1;
    // Capacity survives successful solves. The per-solve Context invalidates
    // the frozen point before binding the shell to the next Newton problem.
    std::vector<double> operator_state,direction;
    PetscOwner<Vec,VecDestroy> direction_ghost;
    PetscOwner<Mat,MatDestroy> action_matrix;
    PetscReal initial_lambda=1;
    PetscOwner<SNES,SNESDestroy> snes; // Destroy first, before callback/PC refresh storage.

    Workspace(MPI_Comm comm,const AlgebraLayout& layout,const SolverConfig& settings,
              const std::vector<PetscInt>& constraints);
    void initialize(MPI_Comm comm,const AlgebraLayout& l,Vec r,Mat j,bool use_matrix_free,bool diagonal_pc);
};
}
