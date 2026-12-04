#pragma once
#include "eonsim/linear_system.hpp"

namespace eonsim::nonlinear_detail {
// The Jacobian and residual stay current. Only the application of P may use
// bounded old numerical factors, with a collective drift/age/iteration policy.
// Setting SNES's PC lag in its Jacobian callback avoids relying on KSP's
// presolve/setup ordering (which changed in PETSc 3.26).
struct AdaptivePcState {
    bool enabled=false,ready=false,force=true,pending=false,pending_rebuild=false,failed_reuse=false;
    PetscInt maximum_reuse=4,age=0,reference_iterations=0;
    PetscInt rebuilds=0,reuses=0,drift_rebuilds=0,age_rebuilds=0,iteration_rebuilds=0,context_rebuilds=0;
    double change_tolerance=.1,iteration_growth=1.5,monitor_seconds=0;
    bool iteration_trigger=false,context_trigger=false;
    std::vector<double> time_context,reference_diagonal,reference_row_sum;
    PetscOwner<Vec,VecDestroy> diagonal,row_sum;
    void initialize(MPI_Comm comm,Mat matrix,bool eligible,KSP solver);
    void begin_solve(const std::vector<double>& context);
    bool decide(Mat matrix);
    PetscErrorCode complete(KSP solver);
};
} // namespace eonsim::nonlinear_detail
