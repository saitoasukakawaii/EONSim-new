#pragma once

#include "eonsim/valve/types.hpp"

namespace eonsim::valve {

struct IBResult {
    double area = 0;  // Current area of the immersed surface.
    double slip = 0;  // Area-weighted RMS of the normal relative velocity.
    double power = 0; // Nonnegative penalty dissipation only.
    double constraint_power = 0; // Physical work of all normal multiplier modes.
    double moment_power = 0; // Dissipation from compliant linear modes only.
    // Relative flow through the material surface, not the gap between patches.
    double flux = 0;      // Signed integral of (u-v).n with Tri3 winding.
    std::vector<double> coverage; // Intersection area fraction on each Tri3 for the clipped rule.
    // Signed integrals against each original Tri3 basis function. Sum
    // contributions across host cells and ranks before taking magnitudes.
    std::vector<double> normal_moments;
    double max_face_flux() const;
    double max_linear_moment() const;
    double abs_flux = 0;  // Integral of |(u-v).n| without cancellation.
};

// Optional mixed normal constraint. By default each multiplier is a constant traction
// over its group of consistently oriented triangles. An empty group map gives
// one multiplier per face. A coarser space can use one per connected patch.
// Groups must have linearly independent traces after essential constraints.
// Entries of residual receive the signed relative flux in each group.
struct IBMultiplier {
    const std::vector<double>& lambda;
    std::vector<double>& residual;
    const std::vector<int>& groups;
    // Linear option requires ungrouped faces. Three consecutive coefficients
    // per Tri3 multiply 1, sqrt(6)*(B0-B1), sqrt(2)*(B0+B1-2*B2). The
    // first equation keeps exact mean flux. Only the two higher moments
    // may have nonnegative compliance (velocity per unit traction).
    bool linear=false;
    double compliance=0.;
};

// One local candidate per quadrature point, in face and quadrature order.
// Local Tet4 cells follow increasing global ID. INT_MAX denotes no local host.
std::vector<int> candidate_hosts(const Points& grid,const Tets& cells,
                                 const std::vector<int>& global_cells,const Points& x,
                                 const Faces& faces,int subdivisions);

// Variational penalty or augmented multiplier on a moving Tri3 surface.
// u and v are physical velocities. grid is the current mesh, not its velocity.
// Adds into pre-sized, separate residual vectors. Rows and columns use fluid
// nodes first, then shell nodes, then optional scalar multiplier rows.
// velocity differentiates w.r.t. (u,v,lambda) at fixed coordinates, geometry
// w.r.t. (grid,x) at fixed velocities, multipliers and host cells.
// Reassemble after motion: a point on a shared face uses the first incident tet
// in input order and its one-sided gradient. A missing quadrature host throws.
// The caller must discard partial assembly on failure.
// Positive subdivisions use a degree-two rule on equal subtriangles.
// Zero integrates over the actual intersections with the local tetrahedra.
// Pass a non-null empty owned_points for a partition using this clipped rule.
// The caller must then reduce and check per-face area coverage collectively.
IBResult immersed(const Points& grid, const Tets& tets, const Points& u,
                  const Points& x, const Faces& faces, const Points& v,
                  double beta_n, double beta_t, Points& fluid_R, Points& shell_R,
                  const Add& velocity = {}, const Add& geometry = {},
                  int subdivisions = 1, const IBMultiplier* multiplier = nullptr,
                  const std::vector<unsigned char>* owned_points = nullptr);

} // namespace eonsim::valve
