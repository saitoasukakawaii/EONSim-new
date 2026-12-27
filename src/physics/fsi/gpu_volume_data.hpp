#pragma once
#include "eonsim/fluid_element.hpp"
#include <type_traits>

namespace eonsim::fsi_detail {
// Only flat, passive cell data crosses the device boundary. Mesh validity
// and time-map checks are shared with the CPU element before packing.
struct VolumeInput {
    Tet4Geometry geometry;
    FluidParameters fluid;
    double regular_metric_dt,svfsi_grad_div_dt;
    bool residual_vms;
    Tet4Flow::State<double> state,old;
    Tet4Topology::Nodal<Point> velocity;
    Tet4Topology::Nodal<double> mesh_dt;
};
using VolumeResidual=Tet4Flow::State<double>;
using VolumeTangent=std::array<Tet4Ale::State<double>,Tet4Flow::dofs>;
struct VolumeResult {
    const VolumeResidual* residual;
    const VolumeTangent* tangent;
};
static_assert(std::is_trivially_copyable_v<VolumeInput>);
static_assert(sizeof(VolumeTangent)==16*28*sizeof(double));
} // namespace eonsim::fsi_detail
