#pragma once
/** @file Local scalar diffusion/mass/reaction and natural/Robin boundary contributions.
 * Callers evaluate forcing/material data and own global assembly and history.
 * These routines never allocate, communicate or commit an accepted state.
 */
#include "eonsim/scalar_element.hpp"
#include "eonsim/scalar_material.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace eonsim {

struct ScalarLocalSystem {
    explicit ScalarLocalSystem(int count);
    int dofs;
    bool load_only=false; ///< Leave matrix untouched when its assembled value is already cached.
    std::array<double,36> matrix{}; ///< Packed row-major dofs by dofs.
    std::array<double,6> rhs{};
};

// The assembly driver dispatches once per cell or trace. The public point
// functions below use the same arithmetic for isolated quadrature evaluations.
namespace scalar_point {
template<class Work>
inline void with_volume_size(int dofs,Work&& work) {
    switch(dofs) {
    case 3: return work(std::integral_constant<int,3>{});
    case 4: return work(std::integral_constant<int,4>{});
    case 6: return work(std::integral_constant<int,6>{});
    default:throw std::runtime_error("Unsupported scalar volume system size");
    }
}

template<class Work>
inline void with_trace_size(int dofs,Work&& work) {
    switch(dofs) {
    case 2: return work(std::integral_constant<int,2>{});
    case 3: return work(std::integral_constant<int,3>{});
    default:throw std::runtime_error("Unsupported scalar boundary system size");
    }
}

inline void finite(double value,const char* message) {
    if(!std::isfinite(value))throw std::runtime_error(message);
}

inline double diffusion_product(double diffusivity,const std::array<double,2>& left,
                         const std::array<double,2>& right) {
    return diffusivity*(left[0]*right[0]+left[1]*right[1]);
}

inline double diffusion_product(const ScalarDiffusion2D& diffusivity,const std::array<double,2>& left,
                         const std::array<double,2>& right) {
    const double x=diffusivity.xx()*right[0]+diffusivity.xy()*right[1];
    const double y=diffusivity.xy()*right[0]+diffusivity.yy()*right[1];
    return left[0]*x+left[1]*y;
}

template<int Dofs,bool Mirror,class Diffusivity>
void volume(ScalarLocalSystem& system,const ScalarVolumePoint& point,
            const Diffusivity& diffusivity,double mass_coefficient,double source,const double* reference,
            double reaction_coefficient) {
    static_assert(Dofs==3 || Dofs==4 || Dofs==6);
    if(reference&&mass_coefficient!=0)for(int j=0;j<Dofs;++j) {
        source+=mass_coefficient*point.value[j]*reference[j];
    }
    finite(source,"Non-finite scalar effective source");
    for(int i=0;i<Dofs;++i)system.rhs[i]+=point.weight*point.value[i]*source;
    if(system.load_only)return;
    for(int i=0;i<Dofs;++i) {
        for(int j=i;j<Dofs;++j) {
            double mass=0;
            if(mass_coefficient!=0) {
                // Retain each existing path's multiplication association.
                if constexpr(Dofs==6)mass=mass_coefficient*point.value[i]*point.value[j];
                else mass=mass_coefficient*(point.value[i]*point.value[j]);
            }
            // Keep zero-reaction arithmetic identical to the historical path.
            // The independent sink has no reference-field contribution.
            if(reaction_coefficient!=0)mass+=reaction_coefficient*point.value[i]*point.value[j];
            const double entry=point.weight*(diffusion_product(diffusivity,point.gradient[i],point.gradient[j])+mass);
            system.matrix[Dofs*i+j]+=entry;
            if constexpr(Mirror)if(i!=j)system.matrix[Dofs*j+i]+=entry;
        }
    }
}

template<int Dofs>
void boundary(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,double load,double robin) {
    static_assert(Dofs==2 || Dofs==3);
    finite(load,"Non-finite scalar boundary load");
    finite(robin,"Non-finite Robin coefficient");
    finite(point.weight,"Non-finite scalar boundary operator weight");
    for(int i=0;i<Dofs;++i) {
        system.rhs[i]+=point.weight*point.value[i]*load;
        if(system.load_only)continue;
        // P1/Q1 historically visits every entry; P2 generates symmetric pairs.
        // Keep both orders to preserve the existing scalar solve arithmetic.
        for(int j=(Dofs==2?0:i);j<Dofs;++j) {
            const double entry=point.weight*robin*point.value[i]*point.value[j];
            system.matrix[Dofs*i+j]+=entry;
            if constexpr(Dofs==3)if(i!=j)system.matrix[Dofs*j+i]+=entry;
        }
    }
}

template<int Dofs,bool Mirror=true,class Diffusivity>
inline void add_volume(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                       const Diffusivity& k,double mass,double source,const double* reference,double reaction) {
    finite(mass,"Non-finite scalar mass coefficient");
    finite(reaction,"Non-finite scalar reaction coefficient");
    finite(source,"Non-finite scalar source");
    finite(point.weight,"Non-finite scalar operator weight");
    if constexpr(std::is_same_v<Diffusivity,ScalarDiffusion2D>) {
        // Affine data can be isotropic at just one point in a cell.
        if(k.is_isotropic())
            return volume<Dofs,Mirror>(system,point,k.xx(),mass,source,reference,reaction);
    } else {
        finite(k,"Non-finite scalar diffusivity");
    }
    volume<Dofs,Mirror>(system,point,k,mass,source,reference,reaction);
}

/// The assembly workspace starts each cell with a zero matrix. Accumulate
/// its upper triangle in quadrature order and mirror it only once per cell.
/// The public single-point entry points still update both halves immediately.
template<int Dofs>
inline void finish_volume(ScalarLocalSystem& system) {
    if(system.load_only)return;
    for(int i=0;i<Dofs;++i)for(int j=i+1;j<Dofs;++j)
        system.matrix[Dofs*j+i]=system.matrix[Dofs*i+j];
}
} // namespace scalar_point

/// Add w[k grad(N_i).grad(N_j)+(m+r) N_i N_j] and w N_i f.
/// A non-null reference adds m sum_j(N_j reference_j) to f before integration.
/// Reaction r contributes only to the matrix, never to the history load.
/// A null reference leaves the RHS unchanged while retaining the mass matrix.
/// Points come from validated quadrature data; cached basis arrays are not
/// rescanned in this update path. Dynamic scalar inputs must be finite.
void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             double diffusivity,double mass_coefficient,double source,
                             const double* reference=nullptr,double reaction_coefficient=0);

/// Add w[grad(N_i).K.grad(N_j)+(m+r) N_i N_j] with a prepared SPD material.
/// Isotropic K dispatches to the scalar overload, preserving its arithmetic.
void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             const ScalarDiffusion2D& diffusivity,double mass_coefficient,
                             double source,const double* reference=nullptr,double reaction_coefficient=0);

/// Add w alpha N_i N_j and w N_i g for k grad(u).n + alpha u = g.
void add_scalar_boundary_point(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,
                               double load,double robin_coefficient);

} // namespace eonsim
