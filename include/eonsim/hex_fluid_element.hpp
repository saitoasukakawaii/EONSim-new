#pragma once
/** @file Fixed-mesh, equal-order Hex8 velocity/pressure element. */
#include "eonsim/fluid_element.hpp"

namespace eonsim {
using Hex8Flow=FluidLayout<Hex8Topology>;

/// Gmsh order. Keep only fixed coordinates and volume per cell, not a quadrature cache.
struct HexFluidGeometry {
    std::array<Point,8> coordinates{};
    double volume=0;
    /// Volume average of J^{-T}J^{-1} on the [0,1]^3 reference cell.
    std::array<Point,3> metric{};
};
/// Rejects folded, nonfinite and uncertifiable trilinear geometry on the closed unit cube.
HexFluidGeometry make_hex_fluid_geometry(const std::array<Point,8>& coordinates);

/** Q1/Q1 weak residual and row-major derivative in nodal [ux,uy,uz,p] order.
 * The velocity derivative is (state-previous)/dt for dt>0 and zero for steady
 * flow. Geometry, previous, and the SUPG/PSPG parameter are fixed during Newton.
 * With compute_tangent=false the tangent stays zero. No state is committed.
 */
FluidElementResult<Hex8Topology> hex_fluid_element(const HexFluidGeometry& geometry,
    const FluidParameters& parameters,const Hex8Flow::State<double>& state,
    const Hex8Flow::State<double>& previous,bool compute_tangent=true);
} // namespace eonsim
