#pragma once
/** @file Equal-order incompressible flow with SUPG/PSPG and optional grad-div. */
#include "eonsim/volume_fe.hpp"
#include <type_traits>

namespace eonsim {
struct FluidParameters {
    double density = 1, viscosity = 1, dt = 0, tau = 0;
    bool convection = false;
    double grad_div_viscosity = 0; ///< Uniform coefficient of (div v, div u), in Pa s.
};
template<class Element> struct FluidElementResult {
    using Layout=FluidLayout<Element>;
    typename Layout::template State<double> residual{};
    typename Layout::template Matrix<double> tangent{};
};
using FluidElement=FluidElementResult<Tet4Topology>;

namespace fluid_detail {
template<class T> struct ResidualOnly {
    typename FluidLayout<T>::template State<double> residual{};
};

/// The assembly callback selects its mode before visiting any cells. Both
/// modes use the same geometry and weak form. Only the Newton mode stores K.
template<class T,bool Tangent> struct VolumeKernel {
    using State=typename FluidLayout<T>::template State<double>;
    using Result=std::conditional_t<Tangent,FluidElementResult<T>,ResidualOnly<T>>;
    static Result evaluate(const VolumeGeometry<T>& geometry,const FluidParameters& parameters,
                           const State& state,const State& previous,
                           const std::array<Point,T::nodes>& mesh_velocity);
};
} // namespace fluid_detail

/** Current geometry, nodal [ux,uy,uz,p] in SI units, positive compressive pressure.
 * The integrator supplies previous and the effective dt. dt=0 omits inertia.
 * Transport uses u-mesh_velocity. The analytic derivative holds the current
 * geometry, mesh velocity, reference state and stabilization parameters fixed.
 * Residual-only evaluation leaves the row-major tangent zero. No history mutation.
 */
template<class T>
FluidElementResult<T> volume_fluid_element(const VolumeGeometry<T>& geometry,
    const FluidParameters& parameters,const typename FluidLayout<T>::template State<double>& state,
    const typename FluidLayout<T>::template State<double>& previous,
    const std::array<Point,T::nodes>& mesh_velocity,bool compute_tangent=true);

/// Compatibility entry point for callers supplying affine Tet4 geometry.
FluidElement fluid_element(const Tet4Geometry& geometry,const FluidParameters& parameters,
    const Tet4Flow::State<double>& state,const Tet4Flow::State<double>& previous,
    const Tet4Topology::Nodal<Point>& mesh_velocity,bool compute_tangent=true);
} // namespace eonsim
