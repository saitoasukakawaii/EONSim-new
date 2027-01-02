#pragma once
#include "eonsim/fluid_residual.hpp"
#include "eonsim/quadrature.hpp"

// Shared by the CPU element, its history/action derivatives, and CUDA.
// Data supplies only the material and the two physical metric times.
namespace eonsim::fsi_detail {
// For the compact ALE action and the AVX2 VMS kernels, dμ = slope (G+Gᵀ):dG.
// At zero shear the stress tangent still contains μ(0) (dG+dGᵀ).
struct ViscosityLinearization { double mu,slope; };
inline ViscosityLinearization linearize_viscosity(const FluidParameters& p,
                                                 const fluid_detail::Matrix<double>& grad) {
    const double rate=fluid_detail::shear_rate(grad);
    const auto law=apparent_viscosity(p.rheology,p.viscosity,rate);
    return {law.mu,rate>0.?law.first/rate:0.};
}

// svFSI GETGNN(TET4) takes vertex four as origin. CHECKIEN may exchange
// the first two vertices; this leaves the three gradient dyads unchanged.
// div(u) and the test gradient are constant on Tet4, so the original
// four quadrature contributions use the mean of tauC(q) in fluid_residual.
template<class S,class Mu>
EONSIM_HOST_DEVICE S svfsi_grad_div(const SimplexGeometry<Tet4Topology,S>& geometry,
    const Tet4Topology::Nodal<Space3::Vector<S>>& relative,double h,double density,const Mu& viscosity)
{
    S trace{},square{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        S gij{};
        for(int a=0;a<3;++a) add_product(gij,geometry.gradients[a][i],geometry.gradients[a][j]);
        if(i==j) trace+=gij;
        add_product(square,gij,gij);
    }
    const auto nu=viscosity/density;
    const S base=4./(h*h)+36.*nu*nu*square;
    using std::sqrt;
    S mean{};
    constexpr auto points=FluidQuadrature::points;
    for(const auto& point:points) {
        Space3::Vector<S> transport{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) transport[i]+=point.shape[a]*relative[a][i];
        S advection{};
        for(int a=0;a<3;++a) {
            S projection{};
            for(int i=0;i<3;++i) add_product(projection,geometry.gradients[a][i],transport[i]);
            add_product(advection,projection,projection);
        }
        mean+=point.weight*density*sqrt(base+advection)/trace;
    }
    return mean;
}
// Integral mean of the quadratic relative transport speed on an affine P1 cell.
// The four barycentric gradient dyads give the same metric under any vertex order.
// Both coefficients remain functions of the current fluid and ALE Newton unknowns.
template<class S> struct RegularMetric {
    S inverse_tau,trace;
};

template<class S,class RelativeVelocity,class Data,class Mu>
EONSIM_HOST_DEVICE RegularMetric<S> regular_metric(const Data& data,const SimplexGeometry<Tet4Topology,S>& geometry,
    const RelativeVelocity& relative,const S* sum,const Mu& viscosity,double* cached_metric=nullptr) {
#ifdef __CUDA_ARCH__
    const double scale=cbrt(.25);
#else
    static const double scale=std::cbrt(.25);
#endif
    S trace{},square{},advection{};
    for(int i=0;i<Space3::dimension;++i) for(int j=i;j<Space3::dimension;++j) {
        S metric{};
        S transport=sum[i]*sum[j];
        for(int a=0;a<Tet4Topology::nodes;++a) {
            add_product(metric,geometry.gradients[a][i],geometry.gradients[a][j]);
            add_product(transport,relative(a,i),relative(a,j));
        }
        metric=scale*metric;
        if(cached_metric) cached_metric[3*i+j]=cached_metric[3*j+i]=primal(metric);
        const double multiplicity=i==j?1.:2.;
        if(i==j) trace+=metric;
        square+=multiplicity*metric*metric;
        advection+=multiplicity*metric*transport/20.;
    }
    const double frequency=2/data.regular_metric_dt;
    const auto nu=viscosity/data.fluid.density;
    using std::sqrt;
    return {data.fluid.density*sqrt(frequency*frequency+advection+36*nu*nu*square),trace};
}

// P1 ALE: the viscous divergence vanishes inside each affine element.
// Use the first three reference coordinates (the fourth node is the origin).
// tau_M, tau_C, tau_B and the subgrid velocity are differentiated at each point.
template<class S,class OldState,class Data,class Mu>
EONSIM_HOST_DEVICE auto residual_vms_impl(const Data& data,const SimplexGeometry<Tet4Topology,S>& geometry,
                           const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
                           const OldState& old,const fluid_detail::AffineGradients<S>& gradients,const Mu& mu) {
    using std::sqrt;
    const auto& G=geometry.gradients;
    const auto& p=data.fluid;
    const double rho=p.density,freq=2./data.regular_metric_dt;
    const auto& [grad,dp]=gradients;
    const auto nu=mu/rho;
    S K[3][3]{},div{},trace{},square{};
    for(int i=0;i<3;++i) {
        for(int j=0;j<3;++j){
            for(int a=0;a<3;++a) K[i][j]+=G[a][i]*G[a][j];
            square+=K[i][j]*K[i][j];
        }
        div+=grad[i][i];trace+=K[i][i];
    }
    Tet4Flow::State<S> r{};
    for(int q=0;q<4;++q) {
        double N[4]; S u[3]{},m[3]{},pressure{},advection{},up[3]{},tauB2{};
        for(int a=0;a<4;++a) {
            N[a]=(5.+(a==q?3.:-1.)*sqrt(5.))/20.;
            pressure+=N[a]*fluid[Tet4Flow::dof(a,3)];
            for(int i=0;i<3;++i){
                const int row=Tet4Flow::dof(a,i);
                u[i]+=N[a]*(fluid[row]-mesh_velocity[a][i]);
                m[i]+=(N[a]*rho/p.dt)*(fluid[row]-old[row]);
            }
        }
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            advection+=u[i]*K[i][j]*u[j];
            m[i]+=rho*u[j]*grad[i][j];
        }
        const S inv=rho*sqrt(freq*freq+advection+36.*nu*nu*square);
        const S tc=inv/trace;
        for(int i=0;i<3;++i)up[i]=-(m[i]+dp[i])/inv;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) tauB2+=up[i]*K[i][j]*up[j];
        const S tb=primal(tauB2)>1.e-24?rho/sqrt(tauB2):S{};
        S stress[3][3]{};
        for(int i=0;i<3;++i) {
            S du{};
            for(int j=0;j<3;++j) du+=grad[i][j]*up[j];
            m[i]+=rho*du;
            for(int j=0;j<3;++j){
                stress[i][j]=mu*(grad[i][j]+grad[j][i])-rho*up[i]*u[j];
                stress[i][j]+=(tb*du-rho*up[i])*up[j];
                if(i==j) stress[i][j]+=tc*div-pressure;
            }
        }
        const S w=geometry.volume*.25;
        for(int a=0;a<4;++a){
            S cont=N[a]*div;
            for(int i=0;i<3;++i) {
                S force=N[a]*m[i];
                for(int j=0;j<3;++j)force+=G[a][j]*stress[i][j];
                r[Tet4Flow::dof(a,i)]+=w*force;
                cont-=G[a][i]*up[i];
            }
            r[Tet4Flow::dof(a,3)]+=w*cont;
        }
    }
    return r;
}

// Keep constant viscosity passive for wide AD. Shear uses the physical fluid
// velocity. Only advection uses u - w.
template<class S,class OldState,class Data>
EONSIM_HOST_DEVICE auto residual_vms(const Data& data,const SimplexGeometry<Tet4Topology,S>& geometry,
                           const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
                           const OldState& old) {
    const auto gradients=fluid_detail::affine_gradients(geometry,fluid);
    if(data.fluid.rheology.model==ViscosityModel::constant)
        return residual_vms_impl(data,geometry,fluid,mesh_velocity,old,gradients,data.fluid.viscosity);
    const auto mu=fluid_detail::effective_viscosity(data.fluid,gradients.velocity);
    return residual_vms_impl(data,geometry,fluid,mesh_velocity,old,gradients,mu);
}

template<class S,class OldState,class Data>
EONSIM_HOST_DEVICE auto regular_residual(const Data& data,const SimplexGeometry<Tet4Topology,S>& geometry,
                           const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
                           double* evaluated_tau,const OldState& old) {
    Tet4Topology::Nodal<Space3::Vector<S>> relative{};
    Space3::Vector<S> sum{};
    if(data.fluid.convection) for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
        relative[a][i]=fluid[Tet4Flow::dof(a,i)]-mesh_velocity[a][i];
        sum[i]+=relative[a][i];
    }
    const auto evaluate=[&](const auto& mu,const S* evaluated_mu) {
        const auto value=regular_metric(data,geometry,[&](int a,int i)->const S& {return relative[a][i];},sum.data(),mu);
        const S tau=1/value.inverse_tau;
        const S grad_div=data.svfsi_grad_div_dt>0?
            svfsi_grad_div(geometry,relative,data.svfsi_grad_div_dt,data.fluid.density,mu):
            value.inverse_tau/value.trace;
        if(evaluated_tau) *evaluated_tau=primal(tau);
        return fluid_residual(geometry,data.fluid,fluid,old,mesh_velocity,tau,grad_div,evaluated_mu);
    };
    if(data.fluid.rheology.model==ViscosityModel::constant) return evaluate(data.fluid.viscosity,nullptr);
    const auto mu=fluid_detail::effective_viscosity(data.fluid,fluid_detail::affine_gradients(geometry,fluid).velocity);
    return evaluate(mu,&mu);
}
} // namespace eonsim::fsi_detail
