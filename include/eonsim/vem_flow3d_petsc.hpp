#pragma once
#include "eonsim/vem_flow3d_mpi.hpp"
#include <memory>

namespace eonsim::flow3d {
/// Collective PETSc backend for solve(). Requires PETSc initialized with real
/// double scalars. The original distributed residual must meet the absolute
/// tolerance even when -ksp_type or -pc_type overrides the GMRES/none defaults.
Update petsc_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                   const std::vector<Term>& rhs,const std::vector<int>& requested,
                   double tolerance);

/// Collective FGMRES on a MatShell Jacobian. The COO preconditioner supplies
/// a symmetric positive definite primal block (velocity and wall, IDs below
/// primal) and both divergence couplings. Remaining IDs are pressure. The
/// pressure gauge must already be fixed if needed. Only the shell action is
/// used for the absolute residual test. Same local Action contract as MPI.
Update petsc_fieldsplit_solve(MPI_Comm comm,int n,int primal,const Action& action,
                             const std::vector<Entry>& preconditioner,
                             const std::vector<Term>& rhs,const std::vector<int>& requested,
                             double tolerance);

/// Jacobi uses only the SELFP diagonal. GMRES applies the assembled SELFP
/// with left Jacobi, relative tolerance 1e-2 and at most 12 inner iterations.
enum class PressurePC { jacobi, gmres };

struct FieldSplitStats {
    long long pressure_iterations=0; ///< Cumulative inner GMRES work on successful solves.
};

/// Reuse KSP, Mat, COO and halo plans over successive linearizations. Copies
/// share one session. Use collectively and sequentially on one communicator,
/// and release all copies before PetscFinalize. Actions are borrowed only
/// for the duration of each solve. A graph change on any rank rebuilds all.
/// Use the same pressure mode on all ranks. Optional statistics accumulate
/// separately from the outer flexible GMRES iterations in Update.
std::function<decltype(petsc_fieldsplit_solve)> make_petsc_fieldsplit_solver(
    PressurePC pressure=PressurePC::jacobi,std::shared_ptr<FieldSplitStats> stats={});
} // namespace eonsim::flow3d
