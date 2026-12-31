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
// The quadrature table is shared on device. Per-cell transfers contain
// only nodal values and fixed coefficients, even for the 64-point rule.
struct MappedVolumeInput {
    FluidParameters fluid;
    double metric_dt,grad_div_dt;
    bool vms;
    int nodes,rule_start,rule_size,residual_start,tangent_start;
    std::array<Point,8> x,old_velocity,old_mesh;
    std::array<double,8> inverse_mesh_dt;
    std::array<double,56> state;
};
struct VolumeResult {
    const VolumeResidual* residual=nullptr;
    const VolumeTangent* tangent=nullptr;
    const double* mapped_residual=nullptr;
    const double* mapped_tangent=nullptr;
};
static_assert(std::is_trivially_copyable_v<MappedVolumeInput>);
static_assert(std::is_trivially_copyable_v<VolumeInput>);
static_assert(sizeof(VolumeTangent)==16*28*sizeof(double));
} // namespace eonsim::fsi_detail
