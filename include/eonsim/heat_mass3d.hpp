#pragma once
#include "eonsim/heat_mass3d_config.hpp"
#include "eonsim/mesh.hpp"
#include <mpi.h>

namespace eonsim {
struct SolverConfig;
/** Collective on comm with identical coefficients and controls. Uses the
 * first-order general3d partition, one owned/ghost pair (T,C) per vertex.
 * Only a successful coupled solve advances the backward Euler state.
 * Inspect assembles the first constrained system without solving or writing.
 */
void solve_heat_mass3d(MPI_Comm comm,const MeshPartition& mesh,const HeatMass3DConfig& config,
                       const SolverConfig& solver,const std::filesystem::path& output,bool inspect=false);
} // namespace eonsim
