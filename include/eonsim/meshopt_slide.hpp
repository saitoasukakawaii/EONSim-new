#pragma once
#include "eonsim/meshopt.hpp"

namespace eonsim::meshopt {
/// One explicit exterior physical patch, certified coplanar on root.
/// The patch perimeter, feature junctions and material interfaces are locked.
/// Solve a frozen-reference SPD coordinate PDE with homogeneous normal
/// displacement and tangential unknowns. No CAD curved-surface projection.
/// root is complete only on rank 0; local is the native owned/ghost partition.
/// eligible is the global number of sliding nodes, not the number moved.
Result optimize_planar_slide(MPI_Comm comm,const MeshPartition& root,
    const MeshPartition& local,const Options& options,int physical_tag,GlobalId& eligible);
}
