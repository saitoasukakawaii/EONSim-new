#pragma once
/** @file Equal-order incompressible flow with SUPG/PSPG and optional grad-div. */
#include "eonsim/volume_fe.hpp"
#include "eonsim/rheology.hpp"
#include <map>
#include <type_traits>

namespace eonsim {
struct FluidParameters {
    double density = 1, viscosity = 1, dt = 0, tau = 0;
    bool convection = false;
    double grad_div_viscosity = 0; ///< Uniform coefficient of (div v, div u), in Pa s.
    /// Borrowed CPU-only material. Keep the law alive and immutable while
    /// using the element, including cached actions. Null selects viscosity.
    const Rheology* rheology=nullptr;
};
template<class Element> struct FluidElementResult {
    using Layout=FluidLayout<Element>;
    typename Layout::template State<double> residual{};
    typename Layout::template Matrix<double> tangent{};
};
using FluidElement=FluidElementResult<Tet4Topology>;

namespace fluid_detail {
/// Analytic flow columns at fixed current geometry, mesh speed and stabilization.
/// mass is the time derivative coefficient rho/dt (zero for steady flow).
/// Geometry, stabilization and coupled boundary derivatives belong to the caller.
void affine_tangent(FluidElement& result,const Tet4Geometry& geometry,const FluidParameters& p,
                    const Tet4Flow::State<double>& state,const Tet4Flow::State<double>& previous,
                    const Tet4Topology::Nodal<Point>& mesh_velocity,double mass);

/// Only the standalone fixed-grid driver owns these tables. All fields here
/// depend on the map alone, never on material, tau, stage or Newton iterate.
template<class T> struct FixedVolumeRule {
    struct Sample {
        double weight;
        const double* value; ///< Points into the topology's static reference rule.
        std::array<Point,T::nodes> gradient;
        std::array<VolumeMatrix,T::nodes> viscous;
    };
    using ReferenceRule=std::decay_t<decltype(fe_detail::reference_rule<T>())>;
    std::array<Sample,std::tuple_size_v<ReferenceRule>> points;
    explicit FixedVolumeRule(const VolumeGeometry<T>& geometry) {
        static_assert(!T::affine);
        std::size_t i=0;
        for_each_volume_point<T>(geometry,[&](const auto& q) {
            auto& point=points[i++];
            point.weight=q.weight;
            point.value=q.reference->basis.value.data();
            std::copy_n(q.gradient.begin(),T::nodes,point.gradient.begin());
            point.viscous=viscous_operators<T>(geometry,q);
        });
    }
};

/// Called after each cell's own geometry validation. Both map_volume_basis
/// and viscous_operators use exactly these differences. Never round the key:
/// distinct warps, however small, must retain their own physical gradients.
template<class T> class FixedVolumeTable {
    using Key=std::array<Point,T::nodes-1>;
    using Entries=std::map<Key,FixedVolumeRule<T>>;
    Entries entries_; // node addresses remain stable on insertion
public:
    static constexpr std::size_t entry_bytes=sizeof(typename Entries::value_type);
    std::size_t size() const { return entries_.size(); }
    const FixedVolumeRule<T>* acquire(const VolumeGeometry<T>& geometry,std::size_t& remaining) {
        if(entries_.empty()&&remaining<entry_bytes)return nullptr;
        Key key;
        const auto& x=geometry.coordinates;
        for(int a=1;a<T::nodes;++a)for(int i=0;i<3;++i)key[a-1][i]=x[a][i]-x[0][i];
        const auto pos=entries_.lower_bound(key);
        if(pos!=entries_.end()&&pos->first==key)return &pos->second;
        if(remaining<entry_bytes)return nullptr;
        const auto entry=entries_.try_emplace(pos,key,geometry);
        remaining-=entry_bytes;
        return &entry->second;
    }
};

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
                           const std::array<Point,T::nodes>& mesh_velocity,
                           const FixedVolumeRule<T>* fixed=nullptr);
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
