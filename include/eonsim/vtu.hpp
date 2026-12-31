#pragma once
/** @file
 * @brief 本地 VTU 结果与 PVTU 汇总索引。 */

#include "eonsim/mesh.hpp"
#include <mpi.h>
#include <stdexcept>

namespace eonsim {
inline unsigned char vtk_volume_type(int vertices) {
    switch(vertices) {
    case 4:return 10;
    case 5:return 14;
    case 6:return 13;
    case 8:return 12;
    default:throw std::runtime_error("Unsupported VTK volume connectivity");
    }
}
struct VtuOptions {
    bool binary=false;
    bool boundary=true;
    bool compact_boundary=true;
    bool hdf5=false; ///< Shared MPI-IO HDF5 payload and atomically published XDMF.
};
/// Set once on the main thread before output. Binary uses raw appended little-endian
/// arrays with UInt64 byte-count headers; compact boundary pieces keep stable IDs.
/// HDF5 requires a parallel HDF5 build and a borrowed communicator that outlives output.
void configure_vtu_output(const VtuOptions& options,MPI_Comm communicator=MPI_COMM_NULL);
bool hdf5_output_enabled() noexcept;
/// Actual visualization entry point (.xdmf for shared HDF5, otherwise .vtu/.pvtu).
std::filesystem::path output_dataset_path(const std::filesystem::path& path,int ranks);
/// Rank-zero publication of PVD or <stem>.series.xdmf, with no field gathering.
/// entries contain time and visualization entry-point filenames, not HDF5 payload names.
void write_output_time_series(const std::filesystem::path& path,
                             const std::vector<std::pair<double,std::string>>& entries);

struct PointField {
    std::string name;
    int components=1;
    std::vector<double> values;
};
/// One tuple per local volume cell in mesh order. Tensors are full row-major 3x3.
struct CellField {
    std::string name;
    int components=1; ///< 1 for a scalar, 3 for a vector or 9 for a tensor.
    std::vector<double> values;
};
/// VTU writes local point fields without communication. HDF5 is collective on
/// the configured communicator and writes each owned node and cell once.
void write_fields(const std::filesystem::path& path, const MeshPartition& mesh,
                  const std::vector<PointField>& fields);
/// Collective on comm for parallel ASCII/binary VTU. All ranks use the same
/// output path, options and field schema. Stage and close the pieces and indices
/// before replacing the usual filenames, rolling back on publication errors.
void write_parallel_vtu(MPI_Comm comm,const std::filesystem::path& path,
                        const MeshPartition& mesh,const std::vector<PointField>& fields);
/// ASCII/binary VTU only. All ranks supply the same field names and widths,
/// including ranks with no cells. Boundary pieces receive only point fields.
void write_fields(const std::filesystem::path& path, const MeshPartition& mesh,
                  const std::vector<PointField>& fields, const std::vector<CellField>& cell_fields);
/// Rank zero after successful piece writes. Uses field metadata only.
void write_field_index(const std::filesystem::path& path, int ranks,
                       const std::vector<PointField>& fields, const std::vector<CellField>& cell_fields={});
// Writes volume solution and, when enabled, a companion *_boundary.vtu with physical tags.
void write_vtu(const std::filesystem::path& path, const MeshPartition& mesh,
               const std::vector<double>& values, const std::vector<double>& exact);
/// 全部 rank 写完本地 VTU 后，由 rank 0 调用；仅写文件引用，不收集网格或场。
void write_pvtu(const std::filesystem::path& path, int ranks);
} // namespace eonsim
