#pragma once
/** @file Local P2/P1 symmetric-gradient Stokes kernels; no MPI/PETSc or I/O. */
#include "eonsim/scalar_element.hpp"
#include "eonsim/stokes2d_config.hpp"

namespace eonsim {
struct Stokes2DPoint {
    Point position{};
    double weight=0;
    std::array<double,6> velocity{};
    std::array<std::array<double,2>,6> gradient{};
    std::array<double,3> pressure{};
};
using Stokes2DQuadrature=std::array<Stokes2DPoint,16>;
/// Vertex/vertex/vertex/edge01/edge12/edge20 order in both representations.
Stokes2DQuadrature make_stokes2d_quadrature(const std::array<Point,4>& vertices,
                                          StokesVelocityBasis basis);
struct Stokes2DElement {
    std::array<double,144> velocity{}; ///< Row-major 12x12, interleaved x/y.
    std::array<double,36> divergence{}; ///< Row-major 3x12: -integral(q*div(u)).
    std::array<double,9> pressure_mass{}; ///< P1 mass divided by viscosity, for PC only.
    std::array<double,12> load{};
};
/** Assemble 2*mu*eps(u):eps(v), -q*div(u), and the vector force.
 * Pressure-pressure is exactly absent from the physical operator. The returned
 * pressure mass is a separate preconditioning approximation.
 */
Stokes2DElement stokes2d_element(const Stokes2DQuadrature& quadrature,double viscosity,
                               const std::array<std::array<double,2>,16>& force);
} // namespace eonsim
