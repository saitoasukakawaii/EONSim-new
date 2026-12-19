#pragma once
/** @file
 * @brief 给定网格运动的 ALE 验证：均匀流与匀速剪切壁面。 */
#include "eonsim/fluid.hpp"
namespace eonsim {
struct AleResult { MeshPartition current_mesh; std::vector<PointField> fields; double velocity_error=0,mesh_error=0,min_volume=0; };
/** Collective prescribed motion on conforming Tet4, Pyramid5, Prism6 and Hex8 cells.
 * Both cases pin pressure at the origin. Uniform flow also moves an interior
 * anchor at (0.5,0.5,0.5). Fluid and mesh histories advance only after the
 * fluid solve and endpoint geometry pass. This entry has no FSI feedback.
 */
AleResult solve_ale(MPI_Comm comm,const MeshPartition& reference,const Config& config);
}
