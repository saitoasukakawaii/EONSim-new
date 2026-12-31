#pragma once
#include "eonsim/vem_flow3d_mpi.hpp"

namespace eonsim::flow3d {
/// Collective PETSc backend for solve(). Requires PETSc initialized with real
/// double scalars. The original distributed residual must meet the absolute
/// tolerance even when -ksp_type or -pc_type overrides the GMRES/none defaults.
Update petsc_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                   const std::vector<Term>& rhs,const std::vector<int>& requested,
                   double tolerance);
} // namespace eonsim::flow3d
