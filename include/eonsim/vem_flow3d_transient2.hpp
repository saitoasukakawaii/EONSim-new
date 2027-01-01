#pragma once
#include "eonsim/vem_flow3d_stokes2.hpp"

namespace eonsim::flow3d {
/// Collective backend. The operator acts on requested slots. The assembled
/// preconditioner contains inertia, viscous/elastic terms and the symmetric
/// divergence coupling. Rows [0,primal) are fluid and wall velocities.
/// Cell pressure means and optional outlet pressure occupy [primal,n).
/// Never retain the action after return.
using BlockSolver2=std::function<Update(MPI_Comm,int,int,const Action&,
    const std::vector<Entry>&,const std::vector<Term>&,const Face&,double)>;

/// P2/P1 backward Euler or variable-step BDF2 with a prescribed ALE map or a clamped solid vessel.
/// With bdf2, BE starts the history. An optional step_sizes schedule
/// specifies all accepted intervals in place of dt. No history is advanced
/// by trial residuals, line search or shape derivatives.
/// Uses symmetric strain, direct projected advection and balanced mesh flux.
/// Initial data must have discretely solenoidal interpolated traces. Both
/// initial and accepted states use zero internal divergence moments.
/// For a vessel start from rest, prescribe only the open caps (clamped rims
/// take precedence), and retain the pressure constant. The fluid boundary is
/// piecewise planar. An optional RCR outlet frees the maximum-z cap
/// interior, keeps the absolute pressure and adds one pressure unknown
/// after all cell means. Its signed power enters energy_residual, while
/// energy_rate still reports only 3D fluid and wall energy.
/// The default backend is distributed matrix-free GMRES.
QuadraticResult solve_quadratic_transient(MPI_Comm comm,const Problem& problem,
                                          const BlockSolver2& linear={});
} // namespace eonsim::flow3d
