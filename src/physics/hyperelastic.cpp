#include "eonsim/time_step.hpp"
#include "eonsim/hyperelastic.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace eonsim {
namespace {
double determinant(const Space3::Tensor<double>& a) {
    return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);
}

HyperelasticResponse neo_hookean_response(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>* gradient,bool compute_tangent)
{
    if(!(E>0 && nu>-1 && nu<.5) || !std::isfinite(E+nu)) throw std::runtime_error("Invalid Neo-Hookean material");
    for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
    const double mu=E/(2*(1+nu)),lambda=E*nu/((1+nu)*(1-2*nu));
    HyperelasticResponse r;
    const bool small_gradient=gradient&&std::all_of(gradient->begin(),gradient->end(),
        [](double value){return std::abs(value)<.5;});
    double nonlinear_volume=0,volume_change=0;
    if(small_gradient) {
        const auto& h=*gradient;
        // det(I+H)-1 = tr(H) + sum of principal 2x2 minors of H + det(H).
        nonlinear_volume=(h[0]*h[4]-h[1]*h[3])+(h[0]*h[8]-h[2]*h[6])+
            (h[4]*h[8]-h[5]*h[7])+determinant(h);
        volume_change=h[0]+h[4]+h[8]+nonlinear_volume;
        r.jacobian=1+volume_change;
    } else {
        r.jacobian=determinant(F);
        volume_change=r.jacobian-1;
    }
    if(!(r.jacobian>0) || !std::isfinite(r.jacobian)) throw StepRejected("Nonpositive solid deformation Jacobian");
    Space3::Tensor<double> inverse_transpose;
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J)
        inverse_transpose[Space3::index(i,J)]=(F[Space3::index((i+1)%Space3::dimension,(J+1)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+2)%Space3::dimension)]
            -F[Space3::index((i+1)%Space3::dimension,(J+2)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+1)%Space3::dimension)])/r.jacobian;
    const double logJ=small_gradient?std::log1p(volume_change):std::log(r.jacobian);
    double invariant=0; for(double v:F) invariant+=v*v;

    double shear=mu,inverse_weight=lambda*logJ-mu,volume_tangent=lambda,cross_tangent=0;
    r.energy=.5*mu*(invariant-Space3::dimension)-mu*logJ+.5*lambda*logJ*logJ;
    Space3::Tensor<double> stress_factor{};
    if(gradient) {
        constexpr double exponent=-2.0/Space3::dimension;
        const double bulk=E/(3*(1-2*nu));
        const double isochoric_scale=std::exp(exponent*logJ);
        shear=mu*isochoric_scale;
        const double mean_stress=shear*invariant/Space3::dimension;
        const double pressure=bulk*volume_change;
        inverse_weight=pressure-mean_stress;
        volume_tangent=bulk*r.jacobian-exponent*mean_stress;
        cross_tangent=exponent*shear;
        r.energy=.5*mu*(isochoric_scale*invariant-Space3::dimension)+bulk*(volume_change-logJ);
        if(small_gradient) {
            const auto& h=*gradient;
            double trace=0,squared_gradient=0;
            for(double value:h) squared_gradient+=value*value;
            // C-I = H + H^T + H^T H. Multiply dev(C-I) by F^-T to avoid
            // subtracting the two nearly equal stress terms of order mu.
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                stress_factor[3*i+j]=h[3*i+j]+h[3*j+i];
                for(int k=0;k<3;++k) stress_factor[3*i+j]+=h[3*k+i]*h[3*k+j];
                if(i==j) trace+=stress_factor[3*i+j];
            }
            for(double& value:stress_factor) value*=shear;
            for(int i=0;i<3;++i) stress_factor[4*i]+=pressure-shear*trace/3;
            const double v=volume_change;
            double power_remainder=std::expm1(-exponent*logJ)+exponent*v;
            double dilation_remainder=v-logJ;
            if(std::abs(v)<1e-4) {
                // Cancel the constant and linear terms analytically near J=1.
                power_remainder=v*v*(-1./9+v*(4./81+v*(-7./243+v*14./729)));
                dilation_remainder=v*v*(.5+v*(-1./3+v*(.25+v*(-.2+v/6))));
            }
            r.energy=.5*shear*(squared_gradient-2*nonlinear_volume-3*power_remainder)+bulk*dilation_remainder;
        }
    }
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J) {
        const auto row=Space3::index(i,J);
        if(small_gradient) {
            for(int k=0;k<Space3::dimension;++k)
                r.first_piola[row]+=inverse_transpose[Space3::index(i,k)]*stress_factor[Space3::index(k,J)];
        } else r.first_piola[row]=shear*F[row]+inverse_weight*inverse_transpose[row];
        if(compute_tangent) for(int k=0;k<Space3::dimension;++k) for(int L=0;L<Space3::dimension;++L) {
            const auto column=Space3::index(k,L);
            const auto entry=Space3::derivative(i,J,k,L);
            r.tangent[entry]=(i==k&&J==L?shear:0)+volume_tangent*inverse_transpose[row]*inverse_transpose[column]
                -inverse_weight*inverse_transpose[Space3::index(i,L)]*inverse_transpose[Space3::index(k,J)];
            // d(J^(-2/3)) and d(tr(F^T F)) give the two cross terms.
            if(gradient) r.tangent[entry]+=cross_tangent*(F[row]*inverse_transpose[column]+inverse_transpose[row]*F[column]);
        }
    }
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) for(int J=0;J<Space3::dimension;++J)
        r.cauchy[Space3::index(i,j)]+=r.first_piola[Space3::index(i,J)]*F[Space3::index(j,J)]/r.jacobian;
    return r;
}
}

HyperelasticResponse neo_hookean(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    return neo_hookean_response(F,E,nu,nullptr,compute_tangent);
}

HyperelasticResponse nhk_m94(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    auto gradient=F;
    for(int i=0;i<Space3::dimension;++i) gradient[Space3::index(i,i)]-=1;
    return neo_hookean_response(F,E,nu,&gradient,compute_tangent);
}

HyperelasticResponse nhk_m94_from_displacement_gradient(const Space3::Tensor<double>& gradient,double E,
    double nu,bool compute_tangent)
{
    auto F=gradient;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    return neo_hookean_response(F,E,nu,&gradient,compute_tangent);
}
}
