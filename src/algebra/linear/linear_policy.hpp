#pragma once
// Inexact forcing and bounded correction recycling use the current operator; no physical history is retained.
#include "eonsim/nonlinear_system.hpp"
#include "history_product.hpp"
#include "eonsim/krylov_space.hpp"
#include <memory>

namespace eonsim::nonlinear_detail {
struct LinearPolicy : KrylovSpace {
    PetscInt accel=0;
    static constexpr PetscInt max_columns=8;
    std::array<PetscInt,max_columns> history_calls{};
    // Dimensionless residual ratios, independent of mesh and physical units.
    PetscBool early=PETSC_FALSE;
    double early_low=.075,early_high=.35,stagnation=.9,terminal_ratio=.02;
    double stage_close=.002,stage_slow=.25,stage_target=2.e-7,stage_cap=1.e-4;
    double history_good=.35,history_poor=.8,history_reject=.97,safeguard_floor=.1;
    double budget_min=1.e-4,budget_max=1.e-2,budget_fraction=.25,history_tighten=.25;
    double budget_low=8,budget_high=12;
    bool inexact=false;
    PetscBool guarded=PETSC_FALSE,staged=PETSC_FALSE;
    bool strict=false,used_guess=false;
    const char* tightening="fixed";
    double first_rhs=0;
    // Opt-in policies. Cost samples survive only accepted consecutive solves.
    PetscInt strategy=0,depth_used=0;
    bool terminal_guard=false,pc_changed=false;
    double loose_budget=.001,linear_cost=0,assembly_cost=0,setup_cost=0;
    double prediction_ratio=1;
    PetscInt iteration_cost=0;
    std::array<int,4> depth_target{{4,4,4,4}};
    void adapt_guess(KSP ksp,Vec x,bool accepted);
    void finish_cost(MPI_Comm comm,double assembly,double setup);
    PetscInt capacity=0,deflation_capacity=0,forcing_solves=0,projections=0;
    double initial_eta=.1,maximum_eta=.5,gamma=.9,alpha=1.5;
    double base_rtol=0,base_atol=0,base_dtol=0,requested_rtol=0,previous_rhs=0,previous_eta=0;
    PetscInt maximum_iterations=0;
    double seconds=0;
    std::vector<PetscOwner<Vec,VecDestroy>> basis;
    PetscOwner<Vec,VecDestroy> residual,candidate;
    // One retained correction. Operator images are rebuilt in residual at use.
    PetscInt predict_newton=0,writing_step=0,stored_step=0;
    PetscReal prediction_rhs=-1,prediction_residual=-1; // -1 means unevaluated.
    bool can_predict=false,selected=false;
    PetscInt history_depth=1;
    bool keep_previous=false,have_pair=false;
    PetscOwner<Vec,VecDestroy> previous_step_direction,older_direction,older_image;
    // Only algebraic starting directions. Recompute images under the current
    // Jacobian and never mix Newton ordinals on later steps.
    static constexpr PetscInt max_history=6,max_ordinals=4;
    PetscInt prediction_depth=2,prediction_ordinals=2,strict_depth=0;
    PetscInt active_depth() const {
        return strict_depth&&requested_rtol<=base_rtol?strict_depth:prediction_depth;
    }
    // Owned rows in unpermuted PETSc order. 0=u, 1=p (including RCR),
    // 2=solid (including the common interface), 3=ALE interior.
    std::vector<unsigned char> bipn_fields;
    PetscInt bipn_history=0,bipn_extensions=0,bipn_columns=0;
    std::vector<PetscInt> split_offsets;
    std::array<PetscOwner<Vec,VecDestroy>,4> split_directions;
    bool batched_prediction=false,gram_prediction=false;
    PetscInt gram_batches=0,gram_fallbacks=0,spmm_calls=0,spmm_fallbacks=0;
    std::unique_ptr<HistoryProduct> spmm_prediction;
    using Recent=CorrectionHistory<max_history>;
    void project(KSP ksp,Vec b,Vec x,PetscReal rhs,const PetscOwner<Vec,VecDestroy>* history,
                 PetscInt count,double rank_tolerance);
    void project_batched(KSP ksp,Vec b,Vec x,const Recent& slot);
    std::array<Recent,max_ordinals> recent;
    bool krylov_predict=false;
    PetscInt ordinal=-1;
    std::vector<double> previous_time,previous_prescribed;
    std::optional<std::array<double,5>> previous_context;
    void begin_prediction(MPI_Comm comm,const NonlinearAssemblyPhases& phases,const std::vector<double>& prescribed);
    void invalidate_prediction();
    void accept_guess(KSP ksp,Mat a,Vec b,Vec x,PetscReal rhs,bool have_direction);
    bool active() const;
    void initialize(MPI_Comm comm,KSP ksp,Vec prototype,bool eligible,bool prediction_eligible,
                    const AlgebraLayout* layout=nullptr);
    void reset_forcing(KSP ksp);
    void begin_solve(KSP ksp);
    void before(KSP ksp,Vec b,Vec x);
    void after(KSP ksp,Vec b,Vec x);
};
}
