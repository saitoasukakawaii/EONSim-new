#pragma once
#include "eonsim/mesh.hpp"
#include <mpi.h>

namespace eonsim {
// For an unpartitioned mesh also supply the complete exterior triangulation.
bool validate_tet4_faces(const std::vector<Tet4>& elements,std::size_t owned,
                         const std::vector<BoundaryTriangle>* boundary_faces,bool fluid);

// Partition input is rank-local. The legacy fallback must run separately,
// after all ranks have successfully opened and checked their partition.
void validate_fluid_tet4_partition(MPI_Comm comm,const MeshPartition& mesh);
}
