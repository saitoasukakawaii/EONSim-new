#pragma once
#include "eonsim/meshopt_hex.hpp"
#include <iosfwd>

namespace eonsim::meshopt {
/// EONHEX v1: lossless serial Q2/Q3 geometry and exact native topology identity.
/// The validated Hex8 topology and its conforming tensor space are authoritative.
/// Geometry is not projected back to Q1 on read. Reject incorrect entity keys,
/// cell/face tags and ordered connectivity, missing/extra records and any
/// curved map whose positive Jacobian cannot be certified on the closed cube.
/// This is a native geometry sidecar, not a high-order Gmsh file reader.
std::vector<Point> read_hex_geometry(std::istream&,const MeshPartition&,const ScalarHexSpace&);
void write_hex_geometry(std::ostream&,const MeshPartition&,const ScalarHexSpace&,
                        const std::vector<Point>&);
}
