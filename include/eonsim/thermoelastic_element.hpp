#pragma once
/** @file Small-strain, isotropic thermoelasticity on first-order 3D cells. */
#include "eonsim/solid_element.hpp"
#include "eonsim/thermoelastic_material.hpp"
#include "eonsim/volume_fe.hpp"
#include <array>
#include <cmath>
#include <stdexcept>

namespace eonsim {

template<class T> struct ThermoelasticElement {
    using Layout=NodalLayout<T,4>;
    typename Layout::template State<double> residual{};
    typename Layout::template Matrix<double> tangent{};
    Space3::Tensor<double> stress{}; ///< Volume-mean Cauchy stress (Pa), row-major.
    Point heat_flux{}; ///< Volume-mean Fourier flux vector (W/m²).
};

/** Quasistatic equilibrium and heat balance. Each node holds [ux,uy,uz,T-Tref]
 * in metres and kelvin. dt=0 gives the steady equations and ignores previous.
 * For dt>0, backward Euler couples the volumetric strain rate back to heat.
 * Geometry and accepted history are read-only. No boundary forces or heat
 * exchange terms are included. A skipped row-major tangent remains zero.
 */
template<class T>
ThermoelasticElement<T> thermoelastic_element(const VolumeGeometry<T>& g,
    const ThermoelasticMaterial& material,double reference_temperature,double dt,
    const std::array<double,4*T::nodes>& state,const std::array<double,4*T::nodes>& previous,
    bool compute_tangent=true)
{
    using L=NodalLayout<T,4>;
    const auto& m=material;
    if(!(m.young>0 && m.poisson>-1 && m.poisson<.5 && m.conductivity>0 &&
         m.heat_capacity>0 && reference_temperature>0 && dt>=0) ||
       !std::isfinite(m.young+m.conductivity+m.heat_capacity+reference_temperature+dt) ||
       !std::isfinite(m.expansion) || !std::isfinite(m.source))
        throw std::runtime_error("Invalid thermoelastic material, reference temperature or time step");
    const double mu=m.young/(2*(1+m.poisson));
    const double lambda=2*mu*m.poisson/(1-2*m.poisson);
    const double beta=m.young*m.expansion/(1-2*m.poisson);
    const double storage=dt>0?m.heat_capacity/dt:0.;
    const double feedback=dt>0?beta*reference_temperature/dt:0.;

    ThermoelasticElement<T> e;
    // Shape products in the heat capacity require degree two even on Tet4.
    for_each_volume_point<T>(g,[&](const auto& q) {
        Space3::Tensor<double> grad{},sigma{};
        Point flux{};
        double theta=0,delta_theta=0,delta_div=0;
        for(int a=0;a<T::nodes;++a) {
            const int t=L::dof(a,3);
            theta+=q.value[a]*state[t];
            if(dt>0) delta_theta+=q.value[a]*(state[t]-previous[t]);
            for(int i=0;i<3;++i) {
                flux[i]-=m.conductivity*q.gradient[a][i]*(state[t]-state[3]);
                // Subtract the common translation before differentiating.
                const int u=L::dof(a,i);
                const double d=state[u]-state[i];
                for(int j=0;j<3;++j) grad[3*i+j]+=d*q.gradient[a][j];
                if(dt>0) delta_div+=(d-(previous[u]-previous[i]))*q.gradient[a][i];
            }
        }
        const double isotropic=lambda*(grad[0]+grad[4]+grad[8])-beta*theta;
        for(int i=0;i<3;++i) {
            e.heat_flux[i]+=q.weight*flux[i];
            for(int j=0;j<3;++j) {
                sigma[3*i+j]=mu*(grad[3*i+j]+grad[3*j+i])+(i==j?isotropic:0.);
                e.stress[3*i+j]+=q.weight*sigma[3*i+j];
            }
        }
        const double heat=storage*delta_theta+feedback*delta_div-m.source;
        for(int a=0;a<T::nodes;++a) {
            const int ta=L::dof(a,3);
            e.residual[ta]+=q.weight*(q.value[a]*heat-volume_dot(q.gradient[a],flux));
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
                e.residual[L::dof(a,i)]+=q.weight*q.gradient[a][j]*sigma[3*i+j];
            if(!compute_tangent) continue;
            for(int b=0;b<T::nodes;++b) {
                const int tb=L::dof(b,3);
                e.tangent[L::matrix(ta,tb)]+=q.weight*(storage*q.value[a]*q.value[b]+
                    m.conductivity*volume_dot(q.gradient[a],q.gradient[b]));
                for(int i=0;i<3;++i) {
                    const int ua=L::dof(a,i);
                    // The two blocks satisfy K_Tu = -(Tref/dt) K_uT^T in transient mode.
                    const double coupling=q.weight*q.gradient[a][i]*q.value[b];
                    e.tangent[L::matrix(ua,tb)]-=beta*coupling;
                    e.tangent[L::matrix(tb,ua)]+=feedback*coupling;
                    for(int j=0;j<3;++j)
                        e.tangent[L::matrix(ua,L::dof(b,j))]+=q.weight*
                            linear_elastic_stiffness(q.gradient[a],q.gradient[b],i,j,lambda,mu);
                }
            }
        }
    });
    for(double& v:e.stress) v/=g.volume;
    for(double& v:e.heat_flux) v/=g.volume;
    const auto check=[](const auto& values) {
        for(double v:values) if(!std::isfinite(v)) throw std::runtime_error("Nonfinite thermoelastic element");
    };
    check(e.residual);
    check(e.stress);
    check(e.heat_flux);
    if(compute_tangent) check(e.tangent);
    return e;
}
} // namespace eonsim
