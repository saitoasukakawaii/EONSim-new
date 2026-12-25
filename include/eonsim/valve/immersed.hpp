#pragma once

#include "eonsim/valve/types.hpp"

namespace eonsim::valve {

struct IBResult {
    double area = 0;  // Current area of the immersed surface.
    double slip = 0;  // Area-weighted RMS of the normal relative velocity.
    double power = 0; // Nonnegative penalty work rate u.Rf + v.Rs.
    // Relative flow through the material surface, not the gap between patches.
    double flux = 0;      // Signed integral of (u-v).n with Tri3 winding.
    double abs_flux = 0;  // Integral of |(u-v).n| without cancellation.
};

// Variational penalty on a moving Tri3 surface in the current ALE Tet4 mesh.
// u and v are physical velocities. grid is the current mesh, not its velocity.
// Adds into pre-sized, separate residual vectors. Rows and columns use fluid
// nodes first, then shell nodes. velocity differentiates w.r.t. (u,v) at fixed
// coordinates, geometry w.r.t. (grid,x) at fixed velocities and host cells.
// Reassemble after motion: a point on a shared face uses the first incident tet
// in input order and its one-sided gradient. A missing quadrature host throws.
// The caller must discard partial assembly on failure.
// Each face uses a degree-two rule on subdivisions^2 equal subtriangles.
IBResult immersed(const Points& grid, const Tets& tets, const Points& u,
                  const Points& x, const Faces& faces, const Points& v,
                  double beta_n, double beta_t, Points& fluid_R, Points& shell_R,
                  const Add& velocity = {}, const Add& geometry = {},
                  int subdivisions = 1);

} // namespace eonsim::valve
