#pragma once
/** @file Format-independent first-order mesh input; no ownership or FE DoFs. */
#include "eonsim/mesh.hpp"
namespace eonsim {
enum class CellType { point1=15, line2=1, tri3=2, quad4=3, tet4=4, hex8=5, prism6=6, pyramid5=7 };
int cell_dimension(CellType type);
int cell_vertices(CellType type);
struct ImportElement {
    GlobalId source_id=0;
    CellType type=CellType::point1;
    int entity_tag=0;
    std::vector<int> physical_tags;
    std::vector<LocalId> nodes;
};
/** Coordinates have three components; topology dimension is independent.
 * Connectivity indexes nodes, never external tags. Element vertex ordering is
 * Gmsh's first-order reference ordering. Periodic/parametric/partitioned input
 * and higher-order geometry are explicitly rejected by this reader.
 */
struct MeshImportData {
    std::vector<Node> nodes;
    std::vector<ImportElement> elements;
    std::map<std::pair<int,int>,std::string> physical_names;
    int topological_dimension=0;
    int coordinate_dimension=3;
};
MeshImportData read_gmsh(const std::filesystem::path& path);
/// Retain the native affine representation and partition fingerprint.
MeshPartition build_tet4(const MeshImportData& input,bool fluid=false);
/// Validate a complete Tet4 mesh or the vertex stars of its first owned
/// nodes. Return whether the mesh satisfies the additional flow constraints.
/// Supply the exterior triangles only when checking the complete mesh.
bool validate_tet4_faces(const std::vector<Tet4>& elements,std::size_t owned,
                         const std::vector<BoundaryTriangle>* boundary_faces,bool fluid);
/// Build an oriented conforming volume mesh from already parsed Gmsh entities.
MeshPartition build_general3d(const MeshImportData& input,bool allow_disjoint=false);
}
