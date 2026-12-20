#include "eonsim/hex_fluid_element.hpp"

namespace eonsim {
HexFluidGeometry make_hex_fluid_geometry(const std::array<Point,8>& coordinates) {
    return make_volume_geometry<Hex8Topology>(coordinates);
}

FluidElementResult<Hex8Topology> hex_fluid_element(const HexFluidGeometry& geometry,
    const FluidParameters& p,const Hex8Flow::State<double>& state,
    const Hex8Flow::State<double>& previous,bool compute_tangent)
{
    return volume_fluid_element<Hex8Topology>(geometry,p,state,previous,{},compute_tangent);
}
} // namespace eonsim
