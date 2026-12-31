#pragma once
#include "eonsim/valve/types.hpp"
#include <string>

namespace eonsim::valve {

/// Write one accepted time level to <prefix>_volume_000000.vtk and
/// <prefix>_leaflets_000000.vtk, using the zero-padded step and VTK legacy
/// ASCII. Existing paths are rejected. The parent directory must exist.
/// Grid and leaflet points are current positions. Velocity and displacement
/// use shared grid numbering. Pressure covers the leading fluid nodes only;
/// pressure_valid=0 marks the zero padding on exterior wall nodes. Cell
/// domain is 1 for fluid and 2 for wall. Supply one leaflet ID per face.
/// Call from a single writer with the complete frame.
void write_frame(const std::string& prefix, int step, double time,
                 const Points& grid, const Tets& fluid, const Tets& wall,
                 const Points& velocity, const std::vector<double>& pressure,
                 const Points& displacement, const Points& x, const Faces& faces,
                 const Points& v, const std::vector<int>& leaflet);

} // namespace eonsim::valve
