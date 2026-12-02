#include "eonsim/time_step.hpp"
#include "eonsim/hyperelastic.hpp"
#include <cmath>
#include <stdexcept>
namespace eonsim {
namespace {
HyperelasticResponse neo_hookean_response(const Space3::Tensor<double>& F,double E,double nu,
    bool use_m94,bool compute_tangent)
{
    if(!(E>0 && nu>-1 && nu<.5) || !std::isfinite(E+nu)) throw std::runtime_error("Invalid Neo-Hookean material");
    for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
    const double mu=E/(2*(1+nu)),lambda=E*nu/((1+nu)*(1-2*nu));
    HyperelasticResponse r;
    r.jacobian=F[Space3::index(0,0)]*(F[Space3::index(1,1)]*F[Space3::index(2,2)]-F[Space3::index(1,2)]*F[Space3::index(2,1)])-F[Space3::index(0,1)]*(F[Space3::index(1,0)]*F[Space3::index(2,2)]-F[Space3::index(1,2)]*F[Space3::index(2,0)])+F[Space3::index(0,2)]*(F[Space3::index(1,0)]*F[Space3::index(2,1)]-F[Space3::index(1,1)]*F[Space3::index(2,0)]);
    if(!(r.jacobian>0) || !std::isfinite(r.jacobian)) throw StepRejected("Nonpositive solid deformation Jacobian");
    Space3::Tensor<double> inverse_transpose;
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J)
        inverse_transpose[Space3::index(i,J)]=(F[Space3::index((i+1)%Space3::dimension,(J+1)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+2)%Space3::dimension)]
            -F[Space3::index((i+1)%Space3::dimension,(J+2)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+1)%Space3::dimension)])/r.jacobian;
    const double logJ=std::log(r.jacobian);
    double invariant=0; for(double v:F) invariant+=v*v;

    double shear=mu,inverse_weight=lambda*logJ-mu,volume_tangent=lambda,cross_tangent=0;
    r.energy=.5*mu*(invariant-Space3::dimension)-mu*logJ+.5*lambda*logJ*logJ;
    if(use_m94) {
        constexpr double exponent=-2.0/Space3::dimension;
        const double bulk=E/(3*(1-2*nu));
        const double isochoric_scale=std::exp(exponent*logJ);
        shear=mu*isochoric_scale;
        const double mean_stress=shear*invariant/Space3::dimension;
        inverse_weight=bulk*(r.jacobian-1)-mean_stress;
        volume_tangent=bulk*r.jacobian-exponent*mean_stress;
        cross_tangent=exponent*shear;
        r.energy=.5*mu*(isochoric_scale*invariant-Space3::dimension)+bulk*(r.jacobian-1-logJ);
    }
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J) {
        const auto row=Space3::index(i,J);
        r.first_piola[row]=shear*F[row]+inverse_weight*inverse_transpose[row];
        if(compute_tangent) for(int k=0;k<Space3::dimension;++k) for(int L=0;L<Space3::dimension;++L) {
            const auto column=Space3::index(k,L);
            const auto entry=Space3::derivative(i,J,k,L);
            r.tangent[entry]=(i==k&&J==L?shear:0)+volume_tangent*inverse_transpose[row]*inverse_transpose[column]
                -inverse_weight*inverse_transpose[Space3::index(i,L)]*inverse_transpose[Space3::index(k,J)];
            // d(J^(-2/3)) and d(tr(F^T F)) give the two cross terms.
            if(use_m94) r.tangent[entry]+=cross_tangent*(F[row]*inverse_transpose[column]+inverse_transpose[row]*F[column]);
        }
    }
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) for(int J=0;J<Space3::dimension;++J)
        r.cauchy[Space3::index(i,j)]+=r.first_piola[Space3::index(i,J)]*F[Space3::index(j,J)]/r.jacobian;
    return r;
}
}

HyperelasticResponse neo_hookean(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    return neo_hookean_response(F,E,nu,false,compute_tangent);
}

HyperelasticResponse nhk_m94(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    return neo_hookean_response(F,E,nu,true,compute_tangent);
}
}
