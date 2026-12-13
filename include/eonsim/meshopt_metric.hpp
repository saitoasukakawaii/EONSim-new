#pragma once
#include "eonsim/meshopt.hpp"
#include <filesystem>

namespace eonsim::meshopt {
/// EONMETRIC 1: full nodal coordinates, original cell IDs, tags, vertex
/// identities, and row-major SPD tensors. EONMETRIC 2 uses the same header
/// sections but adds explicit vertex count (4 or 6) after the cell tag.
/// The root validates the entire deck
/// against the original mesh. Only owned-cell tensors are scattered to ranks.
std::vector<Space3::Tensor<double>> load_cell_metric_deck(MPI_Comm,
    const std::filesystem::path&,const MeshPartition& root_mesh,const MeshPartition& local_mesh);
}
