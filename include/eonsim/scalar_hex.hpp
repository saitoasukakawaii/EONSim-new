#pragma once
/** @file Actual Q2/Q3 Hex diffusion with assembled or tensor execution. */
#include "eonsim/scalar3d_config.hpp"
#include "eonsim/scalar_hex_space.hpp"
#include <iostream>
#include <mpi.h>
namespace eonsim {
struct SolverConfig;
void solve_scalar_hex(MPI_Comm,const MeshPartition&,const ScalarHexSpace&,const Scalar3DConfig&,
                      const SolverConfig&,const std::filesystem::path&,bool inspect=false,
                      std::ostream& receipt=std::cout);
}
