#pragma once
/** @file Steady Taylor--Hood input, independent of the application Config. */
#include <array>
#include <string>
#include <vector>

namespace eonsim {
enum class StokesVelocityBasis { nodal, hierarchical };
struct Stokes2DPolynomial {
    std::array<double,6> polynomial{}; ///< 1,x,y,x*x,x*y,y*y, in physical coordinates.
    double evaluate(double x,double y) const {
        const auto& p=polynomial;
        return p[0]+p[1]*x+p[2]*y+p[3]*x*x+p[4]*x*y+p[5]*y*y;
    }
};
struct Stokes2DBoundary {
    std::string region; ///< Unique physical edge name or numeric tag.
    std::array<Stokes2DPolynomial,2> value{}; ///< Complete physical velocity trace.
};
/** Constant positive viscosity; all exterior velocity traces prescribed.
 * Pressure is represented by P1 vertex coefficients and normalized to physical
 * integral zero. No pressure stabilization or extra edge pressure is added.
 * manufactured is empty, patch or trigonometric; manufactured data replace
 * source and all exterior velocity values, never the assembled equations.
 */
struct Stokes2DConfig {
    double viscosity=1.;
    StokesVelocityBasis velocity_basis=StokesVelocityBasis::nodal;
    std::string manufactured;
    std::array<Stokes2DPolynomial,2> source{};
    std::vector<Stokes2DBoundary> boundaries;
};
} // namespace eonsim
