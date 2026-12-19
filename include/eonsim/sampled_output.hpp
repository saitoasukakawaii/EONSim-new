#pragma once
/** Physical field samples, independent of their algebraic basis coefficients. */
#include "eonsim/vtu.hpp"

namespace eonsim {
struct SampledCell {
    GlobalId global_id=0;
    int physical_tag=0;
    unsigned char vtk_type=0;
    std::vector<LocalId> nodes;
};
struct IntegerPointField {
    std::string name;
    int components=1;
    std::vector<GlobalId> values;
};
struct SampledGrid {
    std::vector<Node> points; ///< global_id is sample_id, not necessarily an imported mesh vertex ID.
    std::vector<int> owners;
    std::vector<SampledCell> cells;
    std::vector<IntegerPointField> integer_fields; ///< Exact entity IDs and other integer identities.
};

/// Local Tet4 physical samples and exact node identities, for use inside a collective output stage.
SampledGrid sample_tet_grid(const MeshPartition&);

/** Collective snapshot of already sampled accepted physical fields.
 * Validates the same field schema on all ranks, including empty pieces. Writes
 * complete generation-specific pieces before atomically replacing the stable
 * .pvtu entry point (or .vtu in serial). A failed write leaves the previously
 * published entry and its pieces unchanged; orphan generations are not indexed.
 * Supports configured ASCII/appended-binary VTU. High-order HDF5 is not implied.
 * No global field or mesh gather; each input cell must have a unique producer.
 */
void write_sampled_fields(MPI_Comm comm,const std::filesystem::path& path,
                          const SampledGrid& grid,const std::vector<PointField>& fields);
} // namespace eonsim
