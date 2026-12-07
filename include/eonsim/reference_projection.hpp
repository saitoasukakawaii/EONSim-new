#pragma once
/** @file Fixed material trace interpolation on geometrically compatible Tri3 refinements.
 * Pure geometry: no communicator, algebra backend, state mutation or I/O.
 */
#include "eonsim/mesh.hpp"
#include <optional>

namespace eonsim {
struct ReferenceTriangle {
    GlobalId id=0;
    std::array<GlobalId,3> nodes{};
    std::array<Point,3> points{};
    Point normal{};
    double area=0;
};
/// Owned boundary triangles, with outward normals derived from their volume cells.
std::vector<ReferenceTriangle> reference_triangles(const MeshPartition&,int tag);
/// Barycentric coordinates, or no value when the point is outside the closed triangle.
std::optional<std::array<double,3>> reference_coordinates(
    const ReferenceTriangle&,const Point&,double absolute_tolerance);
/// True only if the whole slave triangle is a nondegenerate, oppositely oriented refinement.
bool reference_contains(const ReferenceTriangle& master,const ReferenceTriangle& slave,double tolerance);
/// Intersection area in the master plane; shared edges have zero area.
double reference_overlap_area(const ReferenceTriangle&,const ReferenceTriangle&,const ReferenceTriangle& master);
/// Offline complete-mesh construction. Rejects uncovered, overlapping or crossing refinements.
void build_reference_projection(MeshPartition&,int slave_tag,int master_tag,double tolerance);
/// Checks local row uniqueness, affine reproduction, finite convex weights and donor closure.
void validate_reference_projection(const MeshPartition&,double tolerance);
}
