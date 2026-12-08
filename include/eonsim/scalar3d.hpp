#pragma once
#include "eonsim/scalar3d_config.hpp"
#include "eonsim/mesh.hpp"
#include <mpi.h>

namespace eonsim {
struct SolverConfig;
/** Static diffusion on one conforming general3d component. Geometry, point
 * data and local contributions are validated collectively before PETSc
 * insertion. Output uses physical vertex fields and actual volume cell types.
 */
void solve_scalar3d(MPI_Comm communicator,const MeshPartition& mesh,
                    const Scalar3DConfig& config,const SolverConfig& solver,
                    const std::filesystem::path& output,bool inspect=false);
} // namespace eonsim
