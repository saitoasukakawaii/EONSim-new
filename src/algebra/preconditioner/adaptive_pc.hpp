#pragma once
// Only P factors may be reused; current residual/Jacobian and collective policy remain independent.
#include "eonsim/linear_system.hpp"
#include <functional>

namespace eonsim::nonlinear_detail {
struct AdaptivePcState {
    bool enabled=false,ready=false,force=true,pending=false,pending_rebuild=false,failed_reuse=false;
    bool retain_history=false,reset_history=true;
    bool lu_reuse=false;
    PetscInt maximum_reuse=4,probe_interval=1,age=0,reference_iterations=0;
    PetscInt rebuilds=0,reuses=0,drift_rebuilds=0,age_rebuilds=0,iteration_rebuilds=0,context_rebuilds=0;
    PetscInt matrix_probes=0,deferred_probes=0;
    double change_tolerance=.1,iteration_growth=1.5,monitor_seconds=0;
    bool iteration_trigger=false,context_trigger=false;
    std::vector<double> time_context,reference_diagonal,reference_row_sum;
    // Host AIJ owns its coefficient memory. Cache only column locations, never
    // borrowed CSR pointers or matrix values used in a subsequent probe.
    bool cpu_aij=false,distributed_aij=false;
    PetscObjectId diagonal_id=0;
    PetscObjectState diagonal_graph=-1;
    std::vector<PetscInt> diagonal_slots;
    std::vector<double> current_diagonal,current_row_sum;
    PetscOwner<Vec,VecDestroy> diagonal,row_sum;
    void initialize(MPI_Comm comm,Mat matrix,bool eligible,KSP solver,bool verified_lu=false);
    void begin_solve(const std::vector<double>& context);
    bool decide(Mat matrix,const std::function<void()>& before_probe={});
    PetscErrorCode complete(KSP solver);
};
}
