#pragma once
// All references in Context are borrowed for one solve; callbacks drain communication before propagating errors.
#include "field_acceptance.hpp"

namespace eonsim { struct PcSchurUpdates; }

namespace eonsim::nonlinear_detail {
struct AdaptivePcState;
struct FsiNest;
struct LinearPolicy;

struct Context {
    MPI_Comm comm;
    const AlgebraLayout& layout;
    const std::vector<PetscInt>& constraints;
    const std::vector<double>& prescribed;
    const std::function<void(const std::vector<double>&,Vec,Mat)>& assemble;
    FieldAcceptance& acceptance;
    Vec scratch;
    std::vector<double>& values;
    std::vector<PetscScalar>* coo_values;
    const std::vector<PetscInt>* residual_coo_rows;
    std::vector<PetscScalar>* residual_coo_values;
    std::vector<PetscObjectId>& residual_coo_vectors;
    std::vector<double>& operator_state;
    std::vector<double>& direction;
    std::string error;
    bool recoverable=false;
    PetscInt domain_rejections=0;
    double assembly_seconds=0,ghost_seconds=0;
    double jacobian_seconds=0,residual_seconds=0;
    SolveProgress* progress=nullptr;
    double ghost_overlap_seconds=0;
    PetscInt ghost_exchanges=0;
    const NonlinearAssemblyPhases* phases=nullptr;
    double callback_seconds=0,failure_sync_seconds=0,assembly_finalize_seconds=0,constraint_seconds=0;
    PcSchurUpdates* pc_updates=nullptr;
    AdaptivePcState* adaptive_pc=nullptr;
    FsiNest* nest=nullptr;
    LinearPolicy* forcing=nullptr;
    double refresh_seconds=0;
    bool defer_root=false;
    PetscInt jacobian_assemblies=0,jacobian_callbacks=0,initial_jacobian_reuses=0,user_schur_updates=0;
    Vec initial_trial=nullptr;
    Mat initial_jacobian=nullptr;
    bool matrix_free=false;
    Mat blocked_action=nullptr; // Separate exact operator. Physical assembly always targets AIJ P.
    Vec direction_ghost=nullptr;
    Vec pc_diagonal=nullptr;
    bool symmetric_pc_constraints=false;
    PetscInt diagonal_updates=0;
    PetscInt assembled_pc_interval=1,matrix_free_actions=0,assembled_pc_reuses=0;
    PetscInt matrix_free_preparations=0,matrix_free_overlapped_actions=0;
    double matrix_free_seconds=0,matrix_free_overlap_seconds=0,matrix_free_ghost_seconds=0;
    PetscInt true_residual_checks=0,true_residual_rejections=0;
    double true_residual_seconds=0;
    std::string action_error={}; // Fatal and sticky until this solve exits.
    void prepare_direction();
    void apply_direction(Vec input,Vec output);
    void remember_initial_jacobian(Vec x,Mat j);
    bool consume_initial_jacobian(Vec x,Mat j);
    void refresh_user_schur(Mat j);
    void prepare_preconditioner(SNES snes,Mat j,bool user_current=false);
    void apply_constraints(Vec r,Mat j);
    void evaluate(Vec x, Vec r, Mat j, bool constrain,bool publish_residual=true);
};
struct ActiveContext { Context* current=nullptr; };

void local_values(Vec x,std::vector<double>& values);
void prepare_residual_coo(Vec vector,const std::vector<PetscInt>& rows,
                          std::vector<PetscObjectId>& prepared);
PetscErrorCode matrix_free_multiply(Mat matrix,Vec input,Vec output);
PetscErrorCode function(SNES snes,Vec x,Vec r,void* pointer);
PetscErrorCode jacobian(SNES snes,Vec x,Mat j,Mat p,void* pointer);
PetscErrorCode convergence(SNES snes,PetscInt iteration,PetscReal xnorm,PetscReal stepnorm,
                          PetscReal fnorm,SNESConvergedReason* reason,void* pointer);
}
