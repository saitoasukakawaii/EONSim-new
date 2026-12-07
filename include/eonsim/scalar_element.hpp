#pragma once
/** @file Supported two-dimensional nodal H1 elements and fixed quadrature data.
 * Geometry and field degree are independent: a straight Tri3 also supports P2.
 * All operations are local; no MPI, PETSc, dynamic allocation or I/O.
 */
#include "eonsim/mesh.hpp"
#include <array>

namespace eonsim {

/// Supported (geometry vertices, field degree): (3,1), (3,2), (4,1).
struct ScalarElementSpec {
    int vertices=3;
    int degree=1;
};

int scalar_dof_count(ScalarElementSpec spec);

struct ScalarBasis2D {
    int dofs=0;
    std::array<double,6> value{};
    std::array<std::array<double,2>,6> gradient{};
};

/// Reference derivatives on triangle (0,0),(1,0),(0,1) or square [0,1]^2.
/// Finite reference coordinates outside the cell remain valid for tabulation.
ScalarBasis2D tabulate_scalar_basis(ScalarElementSpec spec,double r,double s);

struct ScalarTraceBasis {
    int dofs=0;
    std::array<double,3> value{};
};

/// Local trace order: endpoint 0, endpoint 1, then the P2 midpoint if present.
ScalarTraceBasis tabulate_scalar_trace(ScalarElementSpec spec,double t);

struct ScalarVolumePoint {
    Point position{};
    double weight=0;
    std::array<double,6> value{};
    std::array<std::array<double,2>,6> gradient{}; ///< Physical XY derivatives.
};

struct ScalarCellQuadrature {
    int dofs=0;
    std::array<ScalarVolumePoint,16> points{};
};

/// Preserve the existing Gauss-4 tensor/Duffy rule and point order.
/// Q1 mappings are checked at all four corners, not only at Gauss points.
ScalarCellQuadrature make_scalar_cell_quadrature(const std::array<Point,4>& coordinates,
                                                ScalarElementSpec spec);

struct ScalarBoundaryPoint {
    Point position{};
    double weight=0;
    std::array<double,6> value{};
};

struct ScalarBoundaryQuadrature {
    int dofs=0;
    double length=0;
    std::array<double,2> normal{}; ///< Right normal of the oriented XY edge.
    std::array<ScalarBoundaryPoint,4> points{};
};

/// Four Gauss points on a straight oriented edge; reject degenerate geometry.
ScalarBoundaryQuadrature make_scalar_boundary_quadrature(const std::array<Point,2>& coordinates,
                                                        ScalarElementSpec spec);

} // namespace eonsim
