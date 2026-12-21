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

struct Kinematics {
    Space3::Tensor<double> inverse_transpose;
    double jacobian=0, nonlinear_volume=0, volume_change=0, logJ=0, invariant=0;
    bool small_gradient=false;
};
Kinematics kinematics(const Space3::Tensor<double>& F,const Space3::Tensor<double>* gradient,double E,double nu) {
    if(!(E>0 && nu>-1 && nu<.5) || !std::isfinite(E+nu)) throw std::runtime_error("Invalid Neo-Hookean material");
    for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
    Kinematics r;
    r.small_gradient=gradient&&std::all_of(gradient->begin(),gradient->end(),
        [](double value){return std::abs(value)<.5;});
    auto& nonlinear_volume=r.nonlinear_volume;
    auto& volume_change=r.volume_change;
    if(r.small_gradient) {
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
    auto& inverse_transpose=r.inverse_transpose;
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J)
        inverse_transpose[Space3::index(i,J)]=(F[Space3::index((i+1)%Space3::dimension,(J+1)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+2)%Space3::dimension)]
            -F[Space3::index((i+1)%Space3::dimension,(J+2)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+1)%Space3::dimension)])/r.jacobian;
    r.logJ=r.small_gradient?std::log1p(volume_change):std::log(r.jacobian);
    for(double v:F) r.invariant+=v*v;

    return r;
}

struct SplitWeights {
    double bulk, pressure, isochoric_scale, shear, inverse_weight, volume_tangent, cross_tangent;
};
M94TangentFactors tangent_factors(const Space3::Tensor<double>& inverse_transpose,Space3::Tensor<double> F,
    double shear,double volume_tangent,double inverse_weight,double cross_tangent)
{
    for(auto& value:F) value*=cross_tangent;
    return {inverse_transpose,F,shear,volume_tangent,inverse_weight};
}
SolidPiola evaluate_piola(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>* gradient,HyperelasticResponse* response,bool compute_tangent,
    M94TangentFactors* factors,SolidLaw law);

SplitWeights split_weights(const Kinematics& k,double young,double poisson,double mu,SolidLaw law) {
    constexpr double exponent=-2./Space3::dimension;
    const double bulk=young/(3*(1-2*poisson)), scale=std::exp(exponent*k.logJ);
    const double shear=mu*scale, mean=shear*k.invariant/Space3::dimension;
    // For dilation energy U(J), pressure is J U'(J), and the tangent is
    // J d(pressure)/dJ. Keep J-1 from H when J itself rounds to unity.
    const double J=k.jacobian, v=k.volume_change;
    double pressure,tangent;
    switch(law) {
    case SolidLaw::nhk_m94: pressure=bulk*v; tangent=bulk*J; break;
    case SolidLaw::nhk_st91: pressure=.5*bulk*v*(J+1); tangent=bulk*J*J; break;
    case SolidLaw::nhk_quad: pressure=bulk*J*v; tangent=bulk*J*(2*J-1); break;
    default: throw std::invalid_argument("Expected a split Neo-Hookean solid law");
    }
    return {bulk,pressure,scale,shear,pressure-mean,tangent-exponent*mean,exponent*shear};
}

HyperelasticResponse neo_hookean_response(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>* gradient,bool compute_tangent,SolidLaw law)
{
    HyperelasticResponse response;
    const auto piola=evaluate_piola(F,E,nu,gradient,&response,compute_tangent,nullptr,law);
    response.energy=piola.energy;
    response.first_piola=piola.first_piola;
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) for(int J=0;J<Space3::dimension;++J)
        response.cauchy[Space3::index(i,j)]+=piola.first_piola[Space3::index(i,J)]*F[Space3::index(j,J)]/response.jacobian;
    return response;
}

SolidPiola evaluate_piola(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>* gradient,HyperelasticResponse* response,bool compute_tangent,
    M94TangentFactors* factors,SolidLaw law)
{
    auto H=F;
    for(int i=0;i<3;++i) H[4*i]-=1;
    const auto kinematics_data=kinematics(F,gradient?gradient:&H,E,nu);
    const auto& inverse_transpose=kinematics_data.inverse_transpose;
    const auto logJ=kinematics_data.logJ,invariant=kinematics_data.invariant;
    const auto volume_change=kinematics_data.volume_change,nonlinear_volume=kinematics_data.nonlinear_volume;
    const bool small_gradient=kinematics_data.small_gradient;
    const double mu=E/(2*(1+nu)),lambda=E*nu/((1+nu)*(1-2*nu));
    SolidPiola r;
    if(response) response->jacobian=kinematics_data.jacobian;
    double shear=mu,inverse_weight=lambda*logJ-mu,volume_tangent=lambda,cross_tangent=0;
    r.energy=.5*mu*(invariant-Space3::dimension)-mu*logJ+.5*lambda*logJ*logJ;
    Space3::Tensor<double> stress_factor{};
    if(!gradient && small_gradient) {
        // tr(H) - log J = (J-1 - log J) - (J-1 - tr(H)).
        const double v=volume_change;
        const double remainder=std::abs(v)<1e-4
            ? v*v*(.5+v*(-1./3+v*(.25+v*(-.2+v/6)))) : v-logJ;
        double norm2=0;
        for(double h:H) norm2+=h*h;
        r.energy=mu*(.5*norm2-nonlinear_volume+remainder)+.5*lambda*logJ*logJ;
        // P = F^{-T} [mu (F^T F - I) + lambda log(J) I].
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            double strain=H[3*i+j]+H[3*j+i];
            for(int k=0;k<3;++k) strain+=H[3*k+i]*H[3*k+j];
            stress_factor[3*i+j]=mu*strain+(i==j?lambda*logJ:0);
        }
    }
    if(gradient) {
        constexpr double exponent=-2.0/Space3::dimension;
        const auto w=split_weights(kinematics_data,E,nu,mu,law);
        const auto pressure=w.pressure;
        const auto dilation_energy=[&](double remainder) {
            if(law==SolidLaw::nhk_st91) return .5*w.bulk*(remainder+.5*volume_change*volume_change);
            if(law==SolidLaw::nhk_quad) return .5*w.bulk*volume_change*volume_change;
            return w.bulk*remainder;
        };
        shear=w.shear; inverse_weight=w.inverse_weight; volume_tangent=w.volume_tangent; cross_tangent=w.cross_tangent;
        if(!small_gradient) {
            r.energy=.5*mu*(w.isochoric_scale*invariant-Space3::dimension)+dilation_energy(volume_change-logJ);
        } else {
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
            r.energy=.5*shear*(squared_gradient-2*nonlinear_volume-3*power_remainder)+dilation_energy(dilation_remainder);
        }
    }
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J) {
        const auto row=Space3::index(i,J);
        if(small_gradient) {
            for(int k=0;k<Space3::dimension;++k)
                r.first_piola[row]+=inverse_transpose[Space3::index(i,k)]*stress_factor[Space3::index(k,J)];
        } else r.first_piola[row]=shear*F[row]+inverse_weight*inverse_transpose[row];
        if(response && compute_tangent) for(int k=0;k<Space3::dimension;++k) for(int L=0;L<Space3::dimension;++L) {
            const auto column=Space3::index(k,L);
            const auto entry=Space3::derivative(i,J,k,L);
            response->tangent[entry]=(i==k&&J==L?shear:0)+volume_tangent*inverse_transpose[row]*inverse_transpose[column]
                -inverse_weight*inverse_transpose[Space3::index(i,L)]*inverse_transpose[Space3::index(k,J)];
            // d(J^(-2/3)) and d(tr(F^T F)) give the two cross terms.
            if(gradient) response->tangent[entry]+=cross_tangent*(F[row]*inverse_transpose[column]+inverse_transpose[row]*F[column]);
        }
    }
    if(factors) *factors=tangent_factors(inverse_transpose,F,shear,volume_tangent,inverse_weight,cross_tangent);
    return r;
}
}

HyperelasticResponse neo_hookean(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    return neo_hookean_response(F,E,nu,nullptr,compute_tangent,SolidLaw::neo_hookean);
}

SolidPiola neo_hookean_piola(const Space3::Tensor<double>& H,double young,double poisson,
    SolidLaw law,M94TangentFactors* factors)
{
    if(law!=SolidLaw::neo_hookean && !is_split_nhk(law))
        throw std::invalid_argument("Expected a Neo-Hookean solid law");
    auto F=H;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    return evaluate_piola(F,young,poisson,is_split_nhk(law)?&H:nullptr,nullptr,false,factors,law);
}

M94TangentFactors nhk_m94_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson) {
    return split_nhk_tangent_factors(H,young,poisson,SolidLaw::nhk_m94);
}

M94TangentFactors split_nhk_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson,SolidLaw law) {
    auto F=H;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    const auto k=kinematics(F,&H,young,poisson);
    const auto w=split_weights(k,young,poisson,young/(2*(1+poisson)),law);
    return tangent_factors(k.inverse_transpose,F,w.shear,w.volume_tangent,w.inverse_weight,w.cross_tangent);
}

static HyperelasticResponse split_nhk(const Space3::Tensor<double>& F,double E,double nu,SolidLaw law,bool compute_tangent)
{
    auto gradient=F;
    for(int i=0;i<Space3::dimension;++i) gradient[Space3::index(i,i)]-=1;
    return neo_hookean_response(F,E,nu,&gradient,compute_tangent,law);
}
HyperelasticResponse nhk_m94(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent) {
    return split_nhk(F,E,nu,SolidLaw::nhk_m94,compute_tangent);
}
HyperelasticResponse nhk_st91(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent) {
    return split_nhk(F,E,nu,SolidLaw::nhk_st91,compute_tangent);
}
HyperelasticResponse nhk_quad(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent) {
    return split_nhk(F,E,nu,SolidLaw::nhk_quad,compute_tangent);
}

HyperelasticResponse nhk_m94_from_displacement_gradient(const Space3::Tensor<double>& gradient,double E,
    double nu,bool compute_tangent)
{
    return split_nhk_from_displacement_gradient(gradient,E,nu,SolidLaw::nhk_m94,compute_tangent);
}

HyperelasticResponse split_nhk_from_displacement_gradient(const Space3::Tensor<double>& gradient,double E,
    double nu,SolidLaw law,bool compute_tangent)
{
    auto F=gradient;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    return neo_hookean_response(F,E,nu,&gradient,compute_tangent,law);
}
}
