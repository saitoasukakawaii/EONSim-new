#pragma once
/** @file Fixed-mesh Hex8 convenience entry points for the common volume operator. */
#include "eonsim/fluid_element.hpp"

namespace eonsim {
using Hex8Flow=FluidLayout<Hex8Topology>;
using HexFluidGeometry=VolumeGeometry<Hex8Topology>;

/// Gmsh order. The shared FE geometry certifies the closed reference cell.
HexFluidGeometry make_hex_fluid_geometry(const std::array<Point,8>& coordinates);

/// Zero mesh velocity. For ALE use volume_fluid_element<Hex8Topology>.
FluidElementResult<Hex8Topology> hex_fluid_element(const HexFluidGeometry& geometry,
    const FluidParameters& parameters,const Hex8Flow::State<double>& state,
    const Hex8Flow::State<double>& previous,bool compute_tangent=true);
} // namespace eonsim
