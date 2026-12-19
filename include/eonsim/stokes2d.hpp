#pragma once
/** @file Steady P2/P1 Stokes with a pressure-only constant nullspace. */
#include "eonsim/mesh.hpp"
#include "eonsim/scalar_p2_space.hpp"
#include <mpi.h>
namespace eonsim {
struct Config;
void solve_stokes2d(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& velocity,
                    const Config& config);
} // namespace eonsim
