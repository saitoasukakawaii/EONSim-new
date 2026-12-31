#pragma once
/** @file First-order 3D integration, in physical units. No MPI or algebra backend.
 * A volume is validated once when prepared. Mapped integrations reuse the static
 * reference tables and evaluate one physical point at a time, without allocating
 * a 64-point cache per cell. The affine path uses exact simplex moments. */
#include "eonsim/quadrature.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/tet4.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace eonsim {
using VolumeMatrix=std::array<Point,3>;
template<class T> struct MappedGeometry {
    std::array<Point,T::nodes> coordinates{};
    double volume=0;
    VolumeMatrix metric{};  ///< Mean inverse metric with a unit equilateral triangle for Prism6.
};
template<class T>
using VolumeGeometry=std::conditional_t<T::affine,Tet4Geometry,MappedGeometry<T>>;

namespace fe_detail {
struct ReferencePoint {
    Scalar3DBasis basis;
    double weight=0;
    // Mixed reference second derivatives (s,t), (t,r), (r,s).
    std::array<std::array<double,8>,3> mixed{};
};
// Full first-order tensor rules are also available for the moving FSI
// configuration. The collapsed pyramid needs three axial points for mass
// because det(J) already contributes two powers of (1-t).
template<class T,bool Compact=false> const auto& reference_rule() {
    static_assert(T::nodes==5 || T::nodes==6 || T::nodes==8,"Unsupported mapped volume");
    static const auto rule=[] {
        constexpr int side=Compact?2:4;
        constexpr int axial=Compact&&T::nodes==5?3:side;
        constexpr int base=Compact&&T::nodes==6?3:side*side;
        std::array<ReferencePoint,base*axial> points{};
        const auto& corners=cell_topology3d(T::nodes).reference;
        using Line=GaussLegendre<side>;
        using Height=GaussLegendre<axial>;
        for(int i=0;i<base;++i)for(int k=0;k<axial;++k) {
            Point xi;
            auto& q=points[axial*i+k];
            if constexpr(T::nodes==6) {
                // Symmetric orbits keep even rational integrands invariant under
                // triangle renumbering. The reference triangle has area 1/2.
                const auto& tri=SimplexGauss<Tri3Topology,base>::points[i];
                xi={tri.shape[1],tri.shape[2],Height::points[k]};
                q.weight=.5*tri.weight*Height::weights[k];
                q.mixed[0]={1,0,-1,-1,0,1};
                q.mixed[1]={1,-1,0,-1,1,0};
            } else {
                xi={Line::points[i/side],Line::points[i%side],Height::points[k]};
                q.weight=Line::weights[i/side]*Line::weights[i%side]*Height::weights[k];
            }
            if constexpr(T::nodes==5) {
                // On the collapsed cube the first four basis functions are
                // the bottom Hex traces. The apex function is exactly t.
                const double r=xi[0],s=xi[1],z=1-xi[2];
                q.mixed[0]={1-r,r,-r,r-1,0};
                q.mixed[1]={1-s,s-1,-s,s,0};
                q.mixed[2]={z,-z,z,-z,0};
            } else if constexpr(T::nodes==8) {
                for(int t=0;t<3;++t)for(int a=0;a<8;++a) {
                    const auto& c=corners[a];
                    const double sign=c[(t+1)%3]==c[(t+2)%3]?1.:-1.;
                    q.mixed[t][a]=sign*(c[t]?xi[t]:1-xi[t]);
                }
            }
            q.basis=tabulate_scalar3d(T::nodes,xi);
        }
        return points;
    }();
    return rule;
}
struct MappedPoint : Scalar3DPoint {
    VolumeMatrix inverse;
    const ReferencePoint* reference;
};
struct AffinePoint {
    double weight;
    std::array<double,4> value;
    const std::array<Point,4>& gradient;
};
} // namespace fe_detail

/// q.weight includes the physical Jacobian. References to q expire on return.
template<class T,class Work>
inline void for_each_volume_point(const VolumeGeometry<T>& geometry,Work&& work) {
    if constexpr(T::affine) {
        for(const auto& q:FluidQuadrature::points)
            work(fe_detail::AffinePoint{q.weight*geometry.volume,q.shape,geometry.gradients});
    } else {
        for(const auto& ref:fe_detail::reference_rule<T>()) {
            fe_detail::MappedPoint q;
            q.reference=&ref;
            const double det=map_volume_basis(geometry.coordinates,T::nodes,ref.basis,q,nullptr,&q.inverse);
            q.weight=ref.weight*det;
            if(!(q.weight>0) || !std::isfinite(q.weight))throw std::runtime_error("Invalid volume weight");
            work(q);
        }
    }
}

/// Use only for integrands depending on gradients alone, with cellwise coefficients.
template<class T,class Work>
inline void for_each_gradient_point(const VolumeGeometry<T>& g,Work&& work) {
    if constexpr(T::affine)
        work(fe_detail::AffinePoint{g.volume,{.25,.25,.25,.25},g.gradients});
    else for_each_volume_point<T>(g,work);
}

template<class T> void validate_volume_geometry(const std::array<Point,T::nodes>& x) {
    if constexpr(T::affine)(void)tet4_geometry(x);
    else {
        std::array<Point,8> padded{};
        std::copy(x.begin(),x.end(),padded.begin());
        validate_scalar3d_geometry(padded,T::nodes);
    }
}

template<class T>
VolumeGeometry<T> make_volume_geometry(const std::array<Point,T::nodes>& x) {
    if constexpr(T::affine)return tet4_geometry(x);
    else {
        validate_volume_geometry<T>(x);
        MappedGeometry<T> g;
        g.coordinates=x;
        for_each_volume_point<T>(g,[&](const auto& q) {
            g.volume+=q.weight;
            if constexpr(std::is_same_v<T,Prism6Topology>) {
                // A cyclic vertex permutation exchanges grad(r), grad(s)
                // and grad(1-r-s). Include all three equally. The factor 1/2
                // gives the in-plane identity on a unit equilateral triangle.
                const auto& r=q.inverse[0];
                const auto& s=q.inverse[1];
                const auto& t=q.inverse[2];
                for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                    g.metric[i][j]+=q.weight*(.5*(r[i]*r[j]+s[i]*s[j]+(r[i]+s[i])*(r[j]+s[j]))
                                               +t[i]*t[j]);
            } else {
                for(const auto& row:q.inverse)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                    g.metric[i][j]+=q.weight*row[i]*row[j];
            }
        });
        if(!(g.volume>0) || !std::isfinite(g.volume))throw std::runtime_error("Invalid mapped cell volume");
        for(auto& row:g.metric)for(double& value:row) {
            value/=g.volume;
            if(!std::isfinite(value))throw std::runtime_error("Invalid inverse mapping metric");
        }
        return g;
    }
}

/// Columns are div(2 eps(N_a e_k)). For a nonaffine map, subtract the
/// curvature of x(xi) before contracting each pair of inverse-Jacobian rows.
template<class T,class Q> inline auto viscous_operators(const VolumeGeometry<T>& g,const Q& q) {
    std::array<VolumeMatrix,T::nodes> op{};
    if constexpr(!T::affine) {
        const auto& inv=q.inverse;
        constexpr int pairs=T::nodes==6?2:3;
        for(int t=0;t<pairs;++t) {
            const auto& mixed=q.reference->mixed[t];
            const int r=(t+1)%3,s=(t+2)%3;
            Point curvature{};
            for(int a=1;a<T::nodes;++a)for(int i=0;i<3;++i)
                curvature[i]+=mixed[a]*(g.coordinates[a][i]-g.coordinates[0][i]);
            const double trace=2*volume_dot(inv[r],inv[s]);
            VolumeMatrix basis;
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                basis[i][k]=inv[r][i]*inv[s][k]+inv[s][i]*inv[r][k]+(i==k?trace:0.);
            for(int a=0;a<T::nodes;++a) {
                const double factor=mixed[a]-volume_dot(q.gradient[a],curvature);
                for(int i=0;i<3;++i)for(int k=0;k<3;++k)op[a][i][k]+=factor*basis[i][k];
            }
        }
    }
    return op;
}

/// Fixed during Newton. Preserve the calibrated affine length while resolving
/// each physical direction of a mapped element with its inverse-map metric.
template<class T> double volume_inverse_time(const VolumeGeometry<T>& g,const Point& u,
                                             double density,double viscosity,bool convection) {
    double adv=0,visc=0;
    if constexpr(T::affine) {
        const double h=std::cbrt(T::jacobian_scale*g.volume);
        if(convection)adv=2*density*std::sqrt(volume_dot(u,u))/h;
        visc=4*viscosity/(h*h);
    } else {
        const auto& G=g.metric;
        double transport=0;
        if(convection)for(int i=0;i<3;++i)for(int j=0;j<3;++j)transport+=u[i]*G[i][j]*u[j];
        adv=2*density*std::sqrt(std::max(0.,transport));
        visc=4*viscosity*(G[0][0]+G[1][1]+G[2][2]);
    }
    return std::hypot(adv,visc);
}
} // namespace eonsim
