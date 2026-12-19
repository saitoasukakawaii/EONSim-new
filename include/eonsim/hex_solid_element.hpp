#pragma once
/** @file Hex8 solid API, using the shared continuum integration rule. */
#include "eonsim/solid_integrand.hpp"

namespace eonsim {
using HexSolidGeometry=SolidGeometry<Hex8Topology>;
using HexSolidLayout=NodalLayout<Hex8Topology,3>;
using HexSolidElement=SolidElementResult<Hex8Topology>;
} // namespace eonsim
