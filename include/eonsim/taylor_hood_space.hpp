#pragma once
/** @file Actual P2 vector/P1 scalar product space on existing triangle entities. */
#include "eonsim/linear_system.hpp"
#include "eonsim/scalar_p2_space.hpp"
#include "eonsim/stokes2d_config.hpp"

namespace eonsim {
struct TaylorHoodSpace2D {
    AlgebraLayout layout;
    std::vector<std::array<LocalId,2>> velocity_local; ///< P2 entity -> mixed owned+ghost slots.
    std::vector<LocalId> pressure_local; ///< Mesh vertex -> mixed owned+ghost slot.
    std::vector<std::array<PetscInt,12>> velocity_cells;
    std::vector<std::array<PetscInt,3>> pressure_cells;
};
/** Rank-contiguous product numbering; vertex and edge identities are retained.
 * Only per-rank ownership counts are exchanged. The form graph is built later
 * from physical velocity, divergence and gradient blocks, not mesh adjacency.
 */
TaylorHoodSpace2D make_taylor_hood_space(MPI_Comm comm,const MeshPartition& mesh,
                                       const ScalarP2Space& velocity,StokesVelocityBasis basis);
/// Recover point values from nodal or hierarchical coefficients. Ghost values
/// must already have been synchronized by the solver.
std::vector<std::array<double,2>> sample_stokes_velocity(const MeshPartition& mesh,
    const ScalarP2Space& velocity,const TaylorHoodSpace2D& space,
    const std::vector<double>& coefficients,StokesVelocityBasis basis);
/// Evaluate P1 pressure at P2 output points; edge samples are not pressure DoFs.
std::vector<double> sample_stokes_pressure(const MeshPartition& mesh,const ScalarP2Space& velocity,
    const TaylorHoodSpace2D& space,const std::vector<double>& coefficients);
} // namespace eonsim
