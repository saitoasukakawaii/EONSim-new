#pragma once
/** @file Common weak-form terms for volume quadrature and active affine moments. */
#include "eonsim/fluid_element.hpp"
#include "eonsim/dual.hpp"
#include <cmath>
#include <vector>
#include <stdexcept>

namespace eonsim {
inline void validate_fluid_coefficients(const FluidParameters& p,double tau,double grad_div) {
    if(p.rheology.model!=ViscosityModel::constant)validate_rheology(p.rheology,p.viscosity);
    if(!(p.density>0&&p.viscosity>0&&p.dt>=0&&tau>=0&&grad_div>=0)||
       !std::isfinite(p.density+p.viscosity+p.dt+tau+grad_div))
        throw std::runtime_error("Invalid fluid material/time/stabilization");
}

namespace fluid_detail {
template<class S> using Vector=std::array<S,3>;
template<class S> using Matrix=std::array<Vector<S>,3>;

// Physical strain, never the gradient of the ALE transport velocity.
template<class S>
EONSIM_HOST_DEVICE S shear_rate(const Matrix<S>& grad) {
    S square{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
        const S strain=grad[i][j]+grad[j][i];
        add_product(square,strain,strain);
    }
    using std::sqrt;
    return primal(square)==0 ? S(0) : sqrt(0.5*square);
}

template<class S>
EONSIM_HOST_DEVICE S effective_viscosity(const FluidParameters& p,const Matrix<S>& grad) {
    if(p.rheology.model==ViscosityModel::constant)return p.viscosity;
#ifdef __CUDA_ARCH__
    return S(NAN); // Host dispatch rejects unsupported device laws.
#else
    const S g=shear_rate(grad);
    const auto law=apparent_viscosity(p.rheology,p.viscosity,primal(g));
    return law.mu+law.first*(g-primal(g));
#endif
}

// Only for a stabilization time scale frozen over a nonlinear solve.
// Average the apparent viscosity in the accepted physical configuration.
template<class T,class Velocity>
double lagged_viscosity(const FluidParameters& p,const VolumeGeometry<T>& geometry,Velocity velocity) {
    if(p.rheology.model==ViscosityModel::constant)return p.viscosity;
    const auto sample=[&](const auto& G) {
        Matrix<double> grad{};
        for(int b=1;b<T::nodes;++b)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            grad[i][j]+=(velocity(b,i)-velocity(0,i))*G[b][j];
        return effective_viscosity(p,grad);
    };
    if constexpr(T::affine)return sample(geometry.gradients);
    else {
        double sum=0;
        for_each_volume_point<T>(geometry,[&](const auto& q){sum+=q.weight*sample(q.gradient);});
        return sum/geometry.volume;
    }
}

template<class T,class Nodes>
double lagged_ale_viscosity(const FluidParameters& p,const std::array<Point,T::nodes>& reference,
                             const Nodes& nodes,const std::vector<double>& accepted,int stride) {
    if(p.rheology.model==ViscosityModel::constant)return p.viscosity;
    auto current=reference;
    for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)
        current[a][i]+=accepted[stride*nodes[a]+4+i];
    return lagged_viscosity<T>(p,make_volume_geometry<T>(current),
        [&](int a,int i){return accepted[stride*nodes[a]+i];});
}

// H[i][k][j] = d_j d_k u_i. The strong stabilization residual needs
// div(mu S) = mu div(S) + S grad(mu), with S = grad(u) + grad(u)^T.
// Differentiating grad(mu) for Newton also needs the second scalar derivative.
template<class S>
Vector<S> viscous_divergence(const FluidParameters& p,const Matrix<S>& grad,
                             const std::array<Matrix<S>,3>& H) {
    const S g=shear_rate(grad);
    const auto law=apparent_viscosity(p.rheology,p.viscosity,primal(g));
    const S mu=law.mu+law.first*(g-primal(g));
    Vector<S> dmu{},result{};
    if(primal(g)>0) {
        const S slope=law.first+law.second*(g-primal(g));
        for(int j=0;j<3;++j) {
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                dmu[j]+=(grad[i][k]+grad[k][i])*H[i][k][j];
            dmu[j]=slope*(dmu[j]/g);
        }
    }
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        result[i]+=mu*(H[i][j][j]+H[j][i][j])+(grad[i][j]+grad[j][i])*dmu[j];
    return result;
}

template<class S> struct AffineGradients {
    Matrix<S> velocity{};
    Vector<S> pressure{};
};

// Sum grad(N_a) = 0. Difference before multiplying so a uniform velocity
// or pressure contributes exactly zero, also for active geometry and state.
template<class S>
EONSIM_HOST_DEVICE AffineGradients<S> affine_gradients(const SimplexGeometry<Tet4Topology,S>& g,const Tet4Flow::State<S>& x) {
    AffineGradients<S> grad;
    for(int a=1;a<Tet4Topology::nodes;++a) {
        const S dp=x[Tet4Flow::dof(a,Tet4Flow::pressure)]-x[Tet4Flow::dof(0,Tet4Flow::pressure)];
        for(int j=0;j<3;++j)add_product(grad.pressure[j],dp,g.gradients[a][j]);
        for(int i=0;i<3;++i) {
            const S du=x[Tet4Flow::dof(a,i)]-x[Tet4Flow::dof(0,i)];
            for(int j=0;j<3;++j)add_product(grad.velocity[i][j],du,g.gradients[a][j]);
        }
    }
    return grad;
}

// An active zero coefficient can still have nonzero d(tau)/d(history).
EONSIM_HOST_DEVICE inline bool use_supg(const FluidParameters& p,double tau) { return p.convection&&tau>0; }
template<int Width> EONSIM_HOST_DEVICE bool use_supg(const FluidParameters& p,const Dual<Width>&) { return p.convection; }

/// Transport is rho*(u-w). Start from the time derivative supplied by the integrator.
template<class S>
EONSIM_HOST_DEVICE void add_convection(Vector<S>& inertia,const Vector<S>& transport,const Matrix<S>& grad) {
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)add_product(inertia[i],transport[j],grad[i][j]);
}

// Arguments are point values or their cell averages when the test gradients
// are constant. The SUPG argument is the product moment <R_m (x) rho(u-w)>,
// not the product of two averages. Keep the weight active for ALE tangents.
template<class S> struct WeightedFlux {
    Matrix<S> momentum{};
    Vector<S> continuity{};
};
template<class S,class C>
EONSIM_HOST_DEVICE WeightedFlux<S> weak_flux(const FluidParameters& p,const S& weight,const Matrix<S>& grad,
    const S& pressure,const S& divergence,const Matrix<S>& supg,const Vector<S>& strong,
    const C& tau,const C& grad_div,const S* evaluated_mu=nullptr)
{
    WeightedFlux<S> flux;
    const S viscous=p.rheology.model==ViscosityModel::constant ? weight*p.viscosity :
        weight*(evaluated_mu ? *evaluated_mu : effective_viscosity(p,grad));
    const S normal=weight*(grad_div*divergence-pressure);
    const S stabilization=weight*tau;
    for(int i=0;i<3;++i) {
        for(int j=0;j<3;++j) {
            flux.momentum[i][j]=viscous*(grad[i][j]+grad[j][i]);
            if(use_supg(p,tau))add_product(flux.momentum[i][j],stabilization,supg[i][j]);
        }
        flux.momentum[i][i]+=normal;
        flux.continuity[i]=stabilization*strong[i];
    }
    return flux;
}

template<class S>
EONSIM_HOST_DEVICE void add_test(S* row,const S& weight,const Vector<S>& tested_inertia,const S& tested_divergence,
              const Vector<S>& gradient,const WeightedFlux<S>& flux)
{
    for(int i=0;i<3;++i) {
        add_product(row[i],weight,tested_inertia[i]);
        for(int j=0;j<3;++j)add_product(row[i],gradient[j],flux.momentum[i][j]);
    }
    add_product(row[3],weight,tested_divergence);
    for(int j=0;j<3;++j)add_product(row[3],gradient[j],flux.continuity[j]);
}
} // namespace fluid_detail

/** Exact affine P1 integration for the monolithic FSI forward derivatives.
 * Velocity gradients are constant, and the viscous divergence vanishes.
 * Integrating the quadratic product moments avoids repeated wide Dual arithmetic.
 */
template<class Scalar,class Coefficient,class OldState>
EONSIM_HOST_DEVICE Tet4Flow::State<Scalar> fluid_residual(const SimplexGeometry<Tet4Topology,Scalar>& g,const FluidParameters& p,
    const Tet4Flow::State<Scalar>& x,const OldState& old,
    const Tet4Topology::Nodal<Space3::Vector<Scalar>>& w,const Coefficient& tau,const Coefficient& grad_div,
    const Scalar* evaluated_mu=nullptr)
{
    using Vector=fluid_detail::Vector<Scalar>;
    using Matrix=fluid_detail::Matrix<Scalar>;
#ifndef __CUDA_ARCH__
    validate_fluid_coefficients(p,primal(tau),primal(grad_div));
#else
    // The host adapter validates material and time. Detect an invalid
    // current-metric coefficient before it can be masked by a zero flux.
    if(!(primal(tau)>=0&&primal(grad_div)>=0&&isfinite(p.density+p.viscosity+p.dt+primal(tau)+primal(grad_div)))) {
        Tet4Flow::State<Scalar> invalid{};
        invalid[0]=NAN;
        return invalid;
    }
#endif
    Tet4Flow::State<Scalar> result{};
    const auto [grad,gradp]=fluid_detail::affine_gradients(g,x);
    const Scalar divergence=grad[0][0]+grad[1][1]+grad[2][2];
    const double mass=p.dt>0?p.density/p.dt:0;
    constexpr double mean_shape=Tet4Topology::mean_weight;
    constexpr double off_diagonal_mass=Tet4Topology::mass_weight(0,1);
    Tet4Topology::Nodal<Vector> transport{},momentum{};
    Vector sum{};
    Scalar pressure{};
    for(int a=0;a<Tet4Topology::nodes;++a) {
        pressure+=mean_shape*x[Tet4Flow::dof(a,Tet4Flow::pressure)];
        for(int i=0;i<3;++i) {
            const int row=Tet4Flow::dof(a,i);
            if(p.convection)transport[a][i]=p.density*(x[row]-w[a][i]);
            momentum[a][i]=mass*(x[row]-old[row]);
        }
        if(p.convection)fluid_detail::add_convection(momentum[a],transport[a],grad);
        for(int i=0;i<3;++i)sum[i]+=momentum[a][i];
    }

    Vector strong{};
    for(int i=0;i<3;++i)strong[i]=mean_shape*sum[i]+gradp[i];
    Matrix supg{};
    // Replace each nodal inertia by its exact test moment <N_a inertia>.
    for(int a=0;a<Tet4Topology::nodes;++a)for(int i=0;i<3;++i) {
        momentum[a][i]=off_diagonal_mass*(sum[i]+momentum[a][i]);
        if(fluid_detail::use_supg(p,tau)) {
            const Scalar tested_strong=momentum[a][i]+mean_shape*gradp[i];
            for(int j=0;j<3;++j)add_product(supg[i][j],transport[a][j],tested_strong);
        }
    }
    const auto flux=fluid_detail::weak_flux(p,g.volume,grad,pressure,divergence,supg,strong,tau,grad_div,evaluated_mu);
    const Scalar tested_divergence=mean_shape*divergence;
    for(int a=0;a<Tet4Topology::nodes;++a)
        fluid_detail::add_test(result.data()+Tet4Flow::dof(a),g.volume,momentum[a],
                               tested_divergence,g.gradients[a],flux);
    return result;
}

template<class Scalar>
EONSIM_HOST_DEVICE Tet4Flow::State<Scalar> fluid_residual(const SimplexGeometry<Tet4Topology,Scalar>& g,const FluidParameters& p,
    const Tet4Flow::State<Scalar>& x,const Tet4Flow::State<double>& old,
    const Tet4Topology::Nodal<Space3::Vector<Scalar>>& w)
{
    return fluid_residual(g,p,x,old,w,p.tau,p.grad_div_viscosity);
}
} // namespace eonsim
