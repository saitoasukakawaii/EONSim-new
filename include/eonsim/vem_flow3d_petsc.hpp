#pragma once
#include "eonsim/vem_flow3d_mpi.hpp"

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

/// Reuse KSP, Mat, COO and halo plans over successive linearizations. Copies
/// share one session. Use collectively and sequentially on one communicator,
/// and release all copies before PetscFinalize. Actions are borrowed only
/// for the duration of each solve. A graph change on any rank rebuilds all.
std::function<decltype(petsc_fieldsplit_solve)> make_petsc_fieldsplit_solver();
} // namespace eonsim::flow3d
