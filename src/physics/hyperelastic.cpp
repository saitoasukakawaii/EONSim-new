#include "eonsim/dual.hpp"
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

// det(I+A) = 1 + tr(A) + the principal minors of orders two and three.
double nonlinear_determinant(const Space3::Tensor<double>& a) {
    return (a[0]*a[4]-a[1]*a[3])+(a[0]*a[8]-a[2]*a[6])+
        (a[4]*a[8]-a[5]*a[7])+determinant(a);
}

bool small_gradient(const Space3::Tensor<double>& h) {
    return std::all_of(h.begin(),h.end(),[](double value){return std::abs(value)<.5;});
}
double small_volume_change(const Space3::Tensor<double>& h) {
    return h[0]+h[4]+h[8]+nonlinear_determinant(h);
}

struct Kinematics {
    Space3::Tensor<double> inverse_transpose;
    double jacobian=0, volume_change=0, logJ=0, invariant=0;
    bool small_gradient=false;
};
Kinematics kinematics(const Space3::Tensor<double>& F,const Space3::Tensor<double>& gradient,double E,double nu) {
    if(!(E>0 && nu>-1 && nu<.5) || !std::isfinite(E+nu)) throw std::runtime_error("Invalid hyperelastic Young modulus or Poisson ratio");
    for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
    Kinematics r;
    r.small_gradient=small_gradient(gradient);
    auto& volume_change=r.volume_change;
    if(r.small_gradient) {
        volume_change=small_volume_change(gradient);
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
    const Space3::Tensor<double>& gradient,HyperelasticResponse* response,bool compute_tangent,
    M94TangentFactors* factors,SolidLaw law,const double* fixed_pressure=nullptr);

SolidLaw split_matrix_law(VolumeLaw volume) {
    switch(volume) {
    case VolumeLaw::quad: return SolidLaw::nhk_quad;
    case VolumeLaw::m94: return SolidLaw::nhk_m94;
    case VolumeLaw::st91: return SolidLaw::nhk_st91;
    }
    throw std::invalid_argument("Invalid solid volume law");
}

// Keep the pure dilation derivatives separate. The optimized nHK factors
// also contain the derivative of the isochoric projection.
struct Dilation {
    double pressure,tangent; // J U'(J), d(J U'(J))/d(log J)
};
Dilation dilation(const Kinematics& k,double bulk,SolidLaw law) {
    const double J=k.jacobian,v=k.volume_change;
    switch(law) {
    case SolidLaw::nhk_m94: return {bulk*v,bulk*J};
    case SolidLaw::nhk_st91: return {.5*bulk*v*(J+1),bulk*J*J};
    case SolidLaw::nhk_quad: return {bulk*J*v,bulk*J*(2*J-1)};
    default: throw std::invalid_argument("Expected a split Neo-Hookean solid law");
    }
}
double log_remainder(double v,double logJ) {
    return std::abs(v)<1e-4?v*v*(.5+v*(-1./3+v*(.25+v*(-.2+v/6)))):v-logJ;
}
// For A=C-I or Cbar-I the distortional term tr(A)-log(det(I+A)) is
// quadratic near rotations, even when H is large. Recover it from minors
// so that neither tr(C)-3 nor a difference of first-order terms is needed.
double trace_log_difference(const Space3::Tensor<double>& a,double direct) {
    if(!std::all_of(a.begin(),a.end(),[](double v){return std::abs(v)<.25;})) return direct;
    const double nonlinear=nonlinear_determinant(a);
    const double v=a[0]+a[4]+a[8]+nonlinear;
    return log_remainder(v,std::log1p(v))-nonlinear;
}
double dilation_energy(double v,double logJ,double bulk,SolidLaw law) {
    if(law==SolidLaw::nhk_quad) return .5*bulk*v*v;
    const double remainder=log_remainder(v,logJ);
    if(law==SolidLaw::nhk_st91) return .5*bulk*(remainder+.5*v*v);
    return bulk*remainder;
}

SplitWeights split_weights(const Kinematics& k,double young,double poisson,double mu,SolidLaw law,
                           const double* fixed_pressure=nullptr) {
    constexpr double exponent=-2./Space3::dimension;
    const double bulk=young/(3*(1-2*poisson)), scale=std::exp(exponent*k.logJ);
    const double shear=mu*scale, mean=shear*k.invariant/Space3::dimension;
    // For -p*(J-1), both J*U'(J) and its log-J derivative equal -p*J.
    // Do not form and then subtract the large pointwise bulk stiffness.
    const auto d=fixed_pressure?Dilation{-*fixed_pressure*k.jacobian,-*fixed_pressure*k.jacobian}
                               :dilation(k,bulk,law);
    return {bulk,d.pressure,scale,shear,d.pressure-mean,d.tangent-exponent*mean,exponent*shear};
}

HyperelasticResponse neo_hookean_response(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>& gradient,bool compute_tangent,SolidLaw law,
    const double* fixed_pressure=nullptr)
{
    HyperelasticResponse response;
    const auto piola=evaluate_piola(F,E,nu,gradient,&response,compute_tangent,nullptr,law,fixed_pressure);
    response.energy=piola.energy;
    response.first_piola=piola.first_piola;
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) for(int J=0;J<Space3::dimension;++J)
        response.cauchy[Space3::index(i,j)]+=piola.first_piola[Space3::index(i,J)]*F[Space3::index(j,J)]/response.jacobian;
    return response;
}

SolidPiola evaluate_piola(const Space3::Tensor<double>& F,double E,double nu,
    const Space3::Tensor<double>& gradient,HyperelasticResponse* response,bool compute_tangent,
    M94TangentFactors* factors,SolidLaw law,const double* fixed_pressure)
{
    const auto k=kinematics(F,gradient,E,nu);
    const auto& inverse_transpose=k.inverse_transpose;
    const bool split=is_split_nhk(law);
    const double mu=E/(2*(1+nu)),lambda=E*nu/((1+nu)*(1-2*nu));
    SolidPiola r;
    if(response) response->jacobian=k.jacobian;
    double shear=mu,inverse_weight=lambda*k.logJ-mu,volume_tangent=lambda,cross_tangent=0;
    double scale=1,pressure=lambda*k.logJ,volume_energy=.5*lambda*k.logJ*k.logJ;
    if(split) {
        const auto w=split_weights(k,E,nu,mu,law,fixed_pressure);
        scale=w.isochoric_scale;
        pressure=w.pressure;
        volume_energy=fixed_pressure?-*fixed_pressure*k.volume_change:dilation_energy(k.volume_change,k.logJ,w.bulk,law);
        shear=w.shear; inverse_weight=w.inverse_weight; volume_tangent=w.volume_tangent; cross_tangent=w.cross_tangent;
    }

    Space3::Tensor<double> strain{},stress_factor{};
    if(k.small_gradient) {
        // Compute C-I directly from H, retaining strains lost in (I+H)-I.
        const auto& h=gradient;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            const int ij=3*i+j;
            strain[ij]=h[ij]+h[3*j+i];
            for(int t=0;t<3;++t) strain[ij]+=h[3*t+i]*h[3*t+j];
            stress_factor[ij]=shear*strain[ij];
        }
        if(split) {
            pressure-=shear*(strain[0]+strain[4]+strain[8])/3;
            const double offset=std::expm1((-2./3)*k.logJ);
            for(double& v:strain) v*=scale;
            for(int i=0;i<3;++i) strain[4*i]+=offset;
        }
        for(int i=0;i<3;++i) stress_factor[4*i]+=pressure;
    } else {
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            double c=0;
            for(int t=0;t<3;++t) c+=F[3*t+i]*F[3*t+j];
            strain[3*i+j]=scale*c-(i==j?1.:0.);
        }
    }
    // det(C)=J^2, det(Cbar)=1. Away from rotations the direct invariants
    // avoid magnifying roundoff in minors of highly distorted tensors.
    const double direct=scale*k.invariant-3-(split?0.:2*k.logJ);
    r.energy=.5*mu*trace_log_difference(strain,direct)+volume_energy;
    for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J) {
        const auto row=Space3::index(i,J);
        if(k.small_gradient) {
            for(int k=0;k<Space3::dimension;++k)
                r.first_piola[row]+=inverse_transpose[Space3::index(i,k)]*stress_factor[Space3::index(k,J)];
        } else r.first_piola[row]=shear*F[row]+inverse_weight*inverse_transpose[row];
        if(response && compute_tangent) for(int k=0;k<Space3::dimension;++k) for(int L=0;L<Space3::dimension;++L) {
            const auto column=Space3::index(k,L);
            const auto entry=Space3::derivative(i,J,k,L);
            response->tangent[entry]=(i==k&&J==L?shear:0)+volume_tangent*inverse_transpose[row]*inverse_transpose[column]
                -inverse_weight*inverse_transpose[Space3::index(i,L)]*inverse_transpose[Space3::index(k,J)];
            // d(J^(-2/3)) and d(tr(F^T F)) give the two cross terms.
            if(split) response->tangent[entry]+=cross_tangent*(F[row]*inverse_transpose[column]+inverse_transpose[row]*F[column]);
        }
    }
    if(factors) *factors=tangent_factors(inverse_transpose,F,shear,volume_tangent,inverse_weight,cross_tangent);
    return r;
}
}

CondensedVolume condensed_volume(double v,double bulk,SolidLaw law,const SolidCoefficients& p) {
    if(!has_split_volume(law)||!(bulk>0&&std::isfinite(bulk)))
        throw std::invalid_argument("Expected split material and finite positive bulk modulus");
    const double J=1+v;
    if(!(J>0&&std::isfinite(J))) throw StepRejected("Invalid mean volume ratio");
    const auto volume=is_split_nhk(law)?law:split_matrix_law(p.volume);
    // Use v directly near the identity. In particular U'' for M94 and
    // ST91 is evaluated at the current mean J, not frozen at K.
    CondensedVolume r{dilation_energy(v,std::log1p(v),bulk,volume),-bulk*v,bulk};
    if(volume==SolidLaw::nhk_m94) {
        r.pressure=-bulk*(v/J);
        r.curvature=bulk/J/J;
    } else if(volume==SolidLaw::nhk_st91) {
        r.pressure=-.5*bulk*v*(1+1/J);
        r.curvature=.5*bulk*(1+1/J/J);
    }
    if(!(std::isfinite(r.energy)&&std::isfinite(r.pressure)&&
         r.curvature>0&&std::isfinite(r.curvature)))
        throw StepRejected("Nonfinite condensed volume response");
    return r;
}

double deformation_volume_change(const Space3::Tensor<double>& h) {
    if(small_gradient(h)) return small_volume_change(h);
    auto f=h;
    for(int i=0;i<3;++i) f[4*i]+=1;
    return determinant(f)-1;
}

HyperelasticResponse mixed_nhk_from_displacement_gradient(const Space3::Tensor<double>& h,double E,
    double nu,double pressure,bool compute_tangent) {
    if(!std::isfinite(pressure)) throw StepRejected("Nonfinite solid pressure");
    auto f=h;
    for(int i=0;i<3;++i) f[4*i]+=1;
    return neo_hookean_response(f,E,nu,h,compute_tangent,SolidLaw::nhk_quad,&pressure);
}

HyperelasticResponse neo_hookean(const Space3::Tensor<double>& F,double E,double nu,bool compute_tangent)
{
    auto h=F;
    for(int i=0;i<3;++i) h[4*i]-=1.;
    return neo_hookean_response(F,E,nu,h,compute_tangent,SolidLaw::neo_hookean);
}

HyperelasticResponse neo_hookean_from_displacement_gradient(const Space3::Tensor<double>& h,double E,
    double nu,bool compute_tangent)
{
    auto F=h;
    for(int i=0;i<3;++i) F[4*i]+=1.;
    return neo_hookean_response(F,E,nu,h,compute_tangent,SolidLaw::neo_hookean);
}

SolidPiola neo_hookean_piola(const Space3::Tensor<double>& H,double young,double poisson,
    SolidLaw law,M94TangentFactors* factors)
{
    if(law!=SolidLaw::neo_hookean && !is_split_nhk(law))
        throw std::invalid_argument("Expected a Neo-Hookean solid law");
    auto F=H;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    return evaluate_piola(F,young,poisson,H,nullptr,false,factors,law);
}

M94TangentFactors nhk_m94_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson) {
    return split_nhk_tangent_factors(H,young,poisson,SolidLaw::nhk_m94);
}

M94TangentFactors split_nhk_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson,SolidLaw law) {
    auto F=H;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    const auto k=kinematics(F,H,young,poisson);
    const auto w=split_weights(k,young,poisson,young/(2*(1+poisson)),law);
    return tangent_factors(k.inverse_transpose,F,w.shear,w.volume_tangent,w.inverse_weight,w.cross_tangent);
}

static HyperelasticResponse split_nhk(const Space3::Tensor<double>& F,double E,double nu,SolidLaw law,bool compute_tangent)
{
    auto gradient=F;
    for(int i=0;i<Space3::dimension;++i) gradient[Space3::index(i,i)]-=1;
    return neo_hookean_response(F,E,nu,gradient,compute_tangent,law);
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
    if(!is_split_nhk(law)) throw std::invalid_argument("Expected a split Neo-Hookean solid law");
    auto F=gradient;
    for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
    return neo_hookean_response(F,E,nu,gradient,compute_tangent,law);
}

namespace {
using Tensor=Space3::Tensor<double>;
using Direction=std::array<double,3>;

// The stress is differentiated in nine lanes for assembly, one for an
// exact action and zero for residuals. No differencing of trial states.
inline double lift(double value,double,double) { return value; }
template<int N> Dual<N> lift(double value,double slope,const Dual<N>& x) {
    Dual<N> result(value);
    for(int i=0;i<N;++i) result.derivative[i]=slope*x.derivative[i];
    return result;
}
template<class S> S exponential(const S& x) {
    const double value=std::exp(primal(x));
    return lift(value,value,x);
}
template<class S> S exponential_minus_one(const S& x) {
    return lift(std::expm1(primal(x)),std::exp(primal(x)),x);
}
template<class S> using Matrix=std::array<S,9>;
template<class S> S trace(const Matrix<S>& x) { return x[0]+x[4]+x[8]; }
template<class S> S contract(const Matrix<S>& x,const Tensor& y) {
    S r{};
    for(int i=0;i<9;++i) r+=x[i]*y[i];
    return r;
}
Tensor symmetric_product(const Direction& f,const Direction& s) {
    Tensor r{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) r[3*i+j]=.5*(f[i]*s[j]+s[i]*f[j]);
    return r;
}
template<class S> void add_scaled(Matrix<S>& a,const S& factor,const Tensor& b) {
    for(int i=0;i<9;++i) a[i]+=factor*b[i];
}

// Derivatives of W with respect to the *unprojected* tensor in each
// term. The common projection below acts only on the isochoric terms.
template<class S>
void tissue_stress(SolidLaw law,const SolidCoefficients& p,const Matrix<S>& strain,
    const Matrix<S>& bar,const S& tr_bar,double mu,double& energy,
    S& isotropic,Matrix<S>& iso,Matrix<S>& full)
{
    const bool modified=law==SolidLaw::hgo_ma || law==SolidLaw::ho_ma;
    const auto& x=modified?strain:bar;
    auto& fibers=modified?full:iso;
    const auto& f=p.fiber;
    const auto& s=p.sheet;
    if(law==SolidLaw::mooney_rivlin) {
        // B = Cbar-I, I2bar-3 = 2 tr(B) + (tr(B)^2 - B:B)/2.
        double norm=0;
        for(int i=0;i<9;++i) {
            norm+=primal(bar[i])*primal(bar[i]);
            iso[i]=-2*p.c2*bar[i];
        }
        isotropic=2*(p.c1+p.c2*(2+tr_bar));
        const double t=primal(tr_bar);
        energy+=(p.c1+2*p.c2)*t+.5*p.c2*(t*t-norm);
    } else if(law==SolidLaw::hgo || law==SolidLaw::hgo_ma) {
        isotropic=mu;
        energy+=.5*mu*primal(tr_bar);
        const auto family=[&](const Direction& u,double a,double b) {
            auto d=symmetric_product(u,u);
            for(double& v:d) v*=1-3*p.kappa;
            for(int i=0;i<3;++i) d[4*i]+=p.kappa;
            const S e=contract(x,d);
            const S q=b*e*e;
            energy+=.5*a/b*std::expm1(primal(q));
            add_scaled(fibers,2*a*e*exponential(q),d);
        };
        family(f,p.a4,p.b4);
        family(s,p.a6,p.b6);
    } else if(law==SolidLaw::guccione) {
        const Direction n{f[1]*s[2]-f[2]*s[1],f[2]*s[0]-f[0]*s[2],f[0]*s[1]-f[1]*s[0]};
        S q{};
        const auto component=[&](const Direction& u,const Direction& v,double weight) {
            const auto d=symmetric_product(u,v);
            const S e=.5*contract(bar,d);
            q+=weight*e*e;
            add_scaled(iso,weight*e,d);
        };
        component(f,f,p.bf); component(s,s,p.bs); component(n,n,p.bs);
        component(s,n,2*p.bs); component(f,s,2*p.bfs); component(f,n,2*p.bfs);
        energy+=.5*p.c*std::expm1(primal(q));
        const S scale=p.c*exponential(q);
        for(S& entry:iso) entry=entry*scale;
    } else if(law==SolidLaw::ho || law==SolidLaw::ho_ma) {
        isotropic=p.a*exponential(p.b*tr_bar);
        energy+=.5*p.a/p.b*std::expm1(p.b*primal(tr_bar));
        const auto family=[&](const Direction& u,double a,double b) {
            const auto d=symmetric_product(u,u);
            const S e=contract(x,d);
            const S q=b*e*e;
            // In compression g=exp(k e)/(1+exp(k e)) can underflow while
            // exp(q) overflows. Form g exp(q) with exponent e (b e + k).
            // FMA preserves the difference when the exponents nearly cancel.
            const bool compressed=primal(e)<0;
            const S z=exponential((compressed?p.k:-p.k)*e);
            const S exponent=compressed?e*lift(std::fma(b,primal(e),p.k),b,e):q;
            const S gated_exp=exponential(exponent)/(1.+z);
            const S gated_expm1=-gated_exp*exponential_minus_one(-q);
            // g'=k(1-g)g. Keep both factors differentiable for the exact
            // tangent, and evaluate 1-g directly even for saturated tension.
            const S complement=(compressed?S(1.):z)/(1.+z);
            energy+=.5*a/b*primal(gated_expm1);
            add_scaled(fibers,a*(2*e*gated_exp+p.k*complement*(gated_expm1/b)),d);
        };
        family(f,p.a4f,p.b4f); family(s,p.a4s,p.b4s);
        const auto d=symmetric_product(f,s);
        const S e=contract(x,d);
        const S q=p.bfs*e*e;
        energy+=.5*p.afs/p.bfs*std::expm1(primal(q));
        add_scaled(fibers,2*p.afs*e*exponential(q),d);
    } else throw std::invalid_argument("Expected a passive hyperelastic material");
}

template<class S> Matrix<S> passive_piola(const Matrix<S>& h,const Kinematics& k,
    double young,double nu,SolidLaw law,const SolidCoefficients& p,double& energy,
    const double* fixed_pressure=nullptr)
{
    const double mu=young/(2*(1+nu)),bulk=young/(3*(1-2*nu));
    Matrix<S> F=h,strain{},inverse{},full{},projected{};
    for(int i=0;i<3;++i) F[4*i]+=1.;
    // k contains a cancellation-free J-1 and log(J). Lift their exact
    // directional derivatives from d(log J) = F^-T : dH.
    const S logJ=lift(k.logJ,1.,contract(h,k.inverse_transpose));
    const S J=lift(k.jacobian,k.jacobian,logJ);
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const int r=3*i+j;
        const int a=3*((i+1)%3),b=3*((i+2)%3),u=(j+1)%3,v=(j+2)%3;
        inverse[r]=(F[a+u]*F[b+v]-F[a+v]*F[b+u])/J;
        if(k.small_gradient) {
            strain[r]=h[r]+h[3*j+i];
            for(int t=0;t<3;++t) strain[r]+=h[3*t+i]*h[3*t+j];
        } else {
            for(int t=0;t<3;++t) strain[r]+=F[3*t+i]*F[3*t+j];
            if(i==j) strain[r]-=1.;
        }
    }
    S pressure{};
    if(law==SolidLaw::stvk || law==SolidLaw::modified_stvk) {
        for(int i=0;i<9;++i) {
            full[i]=mu*strain[i];
            energy+=.25*mu*primal(strain[i])*primal(strain[i]);
        }
        if(law==SolidLaw::stvk) {
            const double lambda=young*nu/((1+nu)*(1-2*nu));
            const S t=.5*trace(strain);
            for(int i=0;i<3;++i) full[4*i]+=lambda*t;
            energy+=.5*lambda*primal(t)*primal(t);
        } else {
            pressure=bulk*logJ;
            energy+=.5*bulk*k.logJ*k.logJ;
        }
    } else {
        if(fixed_pressure) {
            // -p cof(F) = F^(-T) (-p J). Keep J differentiable at
            // fixed pressure, even for the one-direction action.
            pressure=(-*fixed_pressure)*J;
            energy-=*fixed_pressure*k.volume_change;
        } else {
            const auto volume=split_matrix_law(p.volume);
            const auto d=dilation(k,bulk,volume);
            pressure=lift(d.pressure,d.tangent,logJ);
            energy+=dilation_energy(k.volume_change,k.logJ,bulk,volume);
        }
        const S scale=exponential((-2./3)*logJ);
        Matrix<S> bar{},iso{};
        for(int i=0;i<9;++i) bar[i]=scale*strain[i];
        for(int i=0;i<3;++i) bar[4*i]+=exponential_minus_one((-2./3)*logJ);
        S tr_bar=trace(bar);
        // det(I+B)=1 for B=Cbar-I. Recover the trace from the quadratic
        // minors and determinant near rotations, even for large rotations
        // where grad(d) is not small. Its differential remains tr(dB).
        Tensor b{};
        for(int i=0;i<9;++i) b[i]=primal(bar[i]);
        if(std::all_of(b.begin(),b.end(),[](double value){return std::abs(value)<.5;})) {
            tr_bar=lift(-nonlinear_determinant(b),1.,tr_bar);
        }
        S isotropic{};
        tissue_stress(law,p,strain,bar,tr_bar,mu,energy,isotropic,iso,full);
        // dev(Cbar Sbar): discard the spherical constant before subtracting
        // the mean to preserve stresses at sub-roundoff strains.
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            projected[3*i+j]=isotropic*bar[3*i+j]+iso[3*i+j];
            for(int t=0;t<3;++t) projected[3*i+j]+=bar[3*i+t]*iso[3*t+j];
        }
        pressure-=trace(projected)/3.;
    }
    Matrix<S> result{};
    for(int i=0;i<3;++i) projected[4*i]+=pressure;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        for(int t=0;t<3;++t)
            result[3*i+j]+=F[3*i+t]*full[3*t+j]+inverse[3*i+t]*projected[3*t+j];
    if(!std::isfinite(energy)) throw StepRejected("Nonfinite solid strain energy");
    for(const S& entry:result) if(!std::isfinite(primal(entry))) throw StepRejected("Nonfinite solid Piola stress");
    return result;
}

Kinematics passive_kinematics(const Tensor& h,Tensor& F,double young,double nu,SolidLaw law,const SolidCoefficients& p) {
    if(!is_passive_solid(law)) throw std::invalid_argument("Expected StVK, modified StVK, MR, HGO, Guccione or HO");
    validate_solid_coefficients(law,p);
    F=h;
    for(int i=0;i<3;++i) F[4*i]+=1.;
    return kinematics(F,h,young,nu);
}
}

static HyperelasticResponse passive_response(const Tensor& h,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,bool tangent,const double* fixed_pressure) {
    Tensor F;
    const auto k=passive_kinematics(h,F,young,nu,law,p);
    HyperelasticResponse r;
    r.jacobian=k.jacobian;
    if(tangent) {
        Matrix<Dual<9>> seeded{};
        for(int i=0;i<9;++i) { seeded[i].value=h[i]; seeded[i].derivative[i]=1.; }
        const auto stress=passive_piola(seeded,k,young,nu,law,p,r.energy,fixed_pressure);
        for(int i=0;i<9;++i) {
            r.first_piola[i]=stress[i].value;
            for(int j=0;j<9;++j) {
                const double value=stress[i].derivative[j];
                if(!std::isfinite(value)) throw StepRejected("Nonfinite solid material tangent");
                r.tangent[9*i+j]=value;
            }
        }
    } else r.first_piola=passive_piola(h,k,young,nu,law,p,r.energy,fixed_pressure);
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int t=0;t<3;++t)
        r.cauchy[3*i+j]+=r.first_piola[3*i+t]*F[3*j+t]/r.jacobian;
    for(double value:r.cauchy) if(!std::isfinite(value)) throw StepRejected("Nonfinite solid Cauchy stress");
    return r;
}

HyperelasticResponse passive_solid_from_gradient(const Tensor& h,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,bool tangent) {
    return passive_response(h,young,nu,law,p,tangent,nullptr);
}

HyperelasticResponse mixed_passive_solid_from_gradient(const Tensor& h,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,double pressure,bool tangent) {
    if(!uses_solid_coefficients(law)) throw std::invalid_argument("Expected MR or tissue law");
    return passive_response(h,young,nu,law,p,tangent,&pressure);
}

HyperelasticResponse passive_solid(const Tensor& F,double young,double nu,SolidLaw law,
    const SolidCoefficients& p,bool tangent) {
    auto h=F;
    for(int i=0;i<3;++i) h[4*i]-=1.;
    return passive_solid_from_gradient(h,young,nu,law,p,tangent);
}

Tensor passive_young_piola(const Tensor& h,double nu,SolidLaw law,const SolidCoefficients& p) {
    if(!uses_solid_coefficients(law)) throw std::invalid_argument("Expected a parameterized solid law");
    Tensor F;
    const auto k=passive_kinematics(h,F,1.,nu,law,p);
    const auto volume=split_matrix_law(p.volume);
    // HGO also has a Neo-Hookean ground matrix. All other coefficients
    // are dimensional inputs, independent of E at fixed Poisson ratio.
    if(law==SolidLaw::hgo || law==SolidLaw::hgo_ma)
        return neo_hookean_piola(h,1.,nu,volume,nullptr).first_piola;
    const double pressure=dilation(k,1./(3*(1-2*nu)),volume).pressure;
    auto result=k.inverse_transpose;
    for(auto& value:result) value*=pressure;
    return result;
}

static Tensor passive_action(const Tensor& h,const Tensor& direction,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,const double* fixed_pressure) {
    Tensor F,result{};
    const auto k=passive_kinematics(h,F,young,nu,law,p);
    Matrix<Dual<1>> seeded{};
    for(int i=0;i<9;++i) { seeded[i].value=h[i]; seeded[i].derivative[0]=direction[i]; }
    double energy=0;
    const auto stress=passive_piola(seeded,k,young,nu,law,p,energy,fixed_pressure);
    for(int i=0;i<9;++i) {
        result[i]=stress[i].derivative[0];
        if(!std::isfinite(result[i])) throw StepRejected("Nonfinite solid material action");
    }
    return result;
}

Tensor passive_solid_action(const Tensor& h,const Tensor& direction,double young,double nu,
    SolidLaw law,const SolidCoefficients& p) {
    return passive_action(h,direction,young,nu,law,p,nullptr);
}

Tensor mixed_passive_solid_action(const Tensor& h,const Tensor& direction,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,double pressure) {
    if(!uses_solid_coefficients(law)) throw std::invalid_argument("Expected MR or tissue law");
    return passive_action(h,direction,young,nu,law,p,&pressure);
}
}
