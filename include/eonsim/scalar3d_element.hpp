#pragma once
/** @file First-order volume/trace geometry and scalar basis; no MPI, PETSc or I/O. */
#include "eonsim/mesh.hpp"

namespace eonsim {
struct CellTopology3D {
    int vertices=0,faces=0;
    std::array<Point,8> reference{};
    std::array<std::array<int,4>,6> face_nodes{}; ///< Outward cyclic ordering for positive geometry.
    std::array<int,6> face_vertices{};
};
const CellTopology3D& cell_topology3d(int vertices);

struct Scalar3DBasis {
    int dofs=0;
    std::array<double,8> value{};
    std::array<Point,8> gradient{};
};
/// Tet reference r,s,t>=0,r+s+t<=1; Prism r,s>=0,r+s<=1,0<=t<=1; Hex [0,1]^3.
Scalar3DBasis tabulate_scalar3d(int vertices,const Point& reference);
struct Scalar3DPoint {
    Point position{};
    double weight=0;
    std::array<double,8> value{};
    std::array<Point,8> gradient{};
};
struct Scalar3DTracePoint : Scalar3DPoint { Point normal{}; };
struct Scalar3DQuadrature {
    int dofs=0;
    std::array<Scalar3DPoint,64> points{};
};
struct Scalar3DTraceQuadrature {
    int dofs=0;
    std::array<Scalar3DTracePoint,16> points{};
};
/** Validate finite coordinates and certify positive Jacobian on the closed
 * reference cell using bounded interval subdivision. Unresolved near-singular
 * maps are rejected; finite quadrature samples alone are not a certificate.
 */
void validate_scalar3d_geometry(const std::array<Point,8>& coordinates,int vertices);
/// Gauss-4 tensor/Duffy integration with physical gradients at each point.
Scalar3DQuadrature make_scalar3d_quadrature(const std::array<Point,8>& coordinates,int vertices);
/// Restriction of the actual adjacent cell basis, including physical gradients.
Scalar3DTraceQuadrature make_scalar3d_trace_quadrature(const std::array<Point,8>& coordinates,
                                                     int vertices,int local_face);
} // namespace eonsim
