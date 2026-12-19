#pragma once
/** @file Conforming nodal Q2/Q3 field entities on the existing Hex8 geometry. */
#include "eonsim/mesh.hpp"
#include <tuple>

namespace eonsim {
/** Exact topology/parametric identity. Positive reduced Q1 integer weights are
 * paired with sorted imported vertex IDs. They transform edge/face coordinates
 * under all compatible orientation changes without coordinate matching.
 * Cell-interior keys additionally retain the imported cell ID.
 */
struct HexDofKey {
    unsigned char dimension=0;
    GlobalId cell=0;
    std::array<GlobalId,8> vertices{};
    std::array<unsigned char,8> weights{};
    auto tuple() const {return std::tie(dimension,cell,vertices,weights);}
    bool operator<(const HexDofKey& other) const {return tuple()<other.tuple();}
    bool operator==(const HexDofKey& other) const {return tuple()==other.tuple();}
};
HexDofKey make_hex_dof_key(const std::array<GlobalId,8>& vertices,GlobalId cell,int degree,
                          const std::array<int,3>& node);
/// Lexicographic field ordering, x fastest, independent of Gmsh corner order.
int hex_tensor_index(int n,int i,int j,int k);
/// Tensor nodes on one face, in its fixed reference-cell plane.
std::vector<int> hex_face_dofs(int degree,int face);
struct ScalarHexSpace {
    int degree=2;
    GlobalId global=0,begin=0;
    std::size_t owned=0;
    std::vector<HexDofKey> entities;
    std::vector<GlobalId> entity_ids,algebra_ids;
    std::vector<Point> points;
    std::vector<int> owners;
    std::vector<std::vector<int>> boundary_tags;
    std::vector<std::vector<LocalId>> cells,boundaries;
};
/** Offline preparation only; no solve-time global mesh or field replication.
 * Local cell/face order is inherited from the existing partition.
 */
ScalarHexSpace prepare_scalar_hex_space(const MeshPartition& global,
    const std::vector<int>& cell_owners,const MeshPartition& local,int degree);
/// Append/read scalar_hex_qp in the existing rank file; retain geometry metadata.
void save_scalar_hex_space(const std::filesystem::path& directory,const MeshPartition& mesh,
                           const ScalarHexSpace& space);
ScalarHexSpace read_scalar_hex_space(const std::filesystem::path& directory,const MeshPartition& mesh,
                                     int expected_degree);
} // namespace eonsim
