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

struct Kinematics {
    Space3::Tensor<double> inverse_transpose;
    double jacobian=0, nonlinear_volume=0, volume_change=0, logJ=0, invariant=0;
    bool small_gradient=false;
};
Kinematics kinematics(const Space3::Tensor<double>& F,const Space3::Tensor<double>* gradient,double E,double nu) {
    if(!(E>0 && nu>-1 && nu<.5) || !std::isfinite(E+nu)) throw std::runtime_error("Invalid hyperelastic Young modulus or Poisson ratio");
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
double dilation_energy(const Kinematics& k,double bulk,SolidLaw law) {
    const double v=k.volume_change;
    if(law==SolidLaw::nhk_quad) return .5*bulk*v*v;
    const double remainder=log_remainder(v,k.logJ);
    if(law==SolidLaw::nhk_st91) return .5*bulk*(remainder+.5*v*v);
    return bulk*remainder;
}

SplitWeights split_weights(const Kinematics& k,double young,double poisson,double mu,SolidLaw law) {
    constexpr double exponent=-2./Space3::dimension;
    const double bulk=young/(3*(1-2*poisson)), scale=std::exp(exponent*k.logJ);
    const double shear=mu*scale, mean=shear*k.invariant/Space3::dimension;
    const auto d=dilation(k,bulk,law);
    return {bulk,d.pressure,scale,shear,d.pressure-mean,d.tangent-exponent*mean,exponent*shear};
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
        const double remainder=log_remainder(volume_change,logJ);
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
        const double volume_energy=dilation_energy(kinematics_data,w.bulk,law);
        shear=w.shear; inverse_weight=w.inverse_weight; volume_tangent=w.volume_tangent; cross_tangent=w.cross_tangent;
        if(!small_gradient) {
            r.energy=.5*mu*(w.isochoric_scale*invariant-Space3::dimension)+volume_energy;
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
            if(std::abs(v)<1e-4) {
                // Cancel the constant and linear terms analytically near J=1.
                power_remainder=v*v*(-1./9+v*(4./81+v*(-7./243+v*14./729)));
            }
            r.energy=.5*shear*(squared_gradient-2*nonlinear_volume-3*power_remainder)+volume_energy;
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
            // Stable logistic with its exact derivatives, including the
            // second derivative missing from the approximate svFSI tangent.
            const S z=exponential((primal(e)>=0?-p.k:p.k)*e);
            const S gate=(primal(e)>=0?S(1.):z)/(1.+z);
            const S dg=p.k*z/((1.+z)*(1.+z));
            const S w=exponential_minus_one(q);
            energy+=.5*a/b*primal(gate)*primal(w);
            add_scaled(fibers,a*(2*gate*e*exponential(q)+dg*w/b),d);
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
    double young,double nu,SolidLaw law,const SolidCoefficients& p,double& energy)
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
        const auto volume=split_matrix_law(p.volume);
        const auto d=dilation(k,bulk,volume);
        pressure=lift(d.pressure,d.tangent,logJ);
        energy+=dilation_energy(k,bulk,volume);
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
            const double minors=(b[0]*b[4]-b[1]*b[3])+(b[0]*b[8]-b[2]*b[6])+(b[4]*b[8]-b[5]*b[7]);
            tr_bar=lift(-minors-determinant(b),1.,tr_bar);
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
    return kinematics(F,&h,young,nu);
}
}

HyperelasticResponse passive_solid_from_gradient(const Tensor& h,double young,double nu,
    SolidLaw law,const SolidCoefficients& p,bool tangent) {
    Tensor F;
    const auto k=passive_kinematics(h,F,young,nu,law,p);
    HyperelasticResponse r;
    r.jacobian=k.jacobian;
    if(tangent) {
        Matrix<Dual<9>> seeded{};
        for(int i=0;i<9;++i) { seeded[i].value=h[i]; seeded[i].derivative[i]=1.; }
        const auto stress=passive_piola(seeded,k,young,nu,law,p,r.energy);
        for(int i=0;i<9;++i) {
            r.first_piola[i]=stress[i].value;
            for(int j=0;j<9;++j) {
                const double value=stress[i].derivative[j];
                if(!std::isfinite(value)) throw StepRejected("Nonfinite solid material tangent");
                r.tangent[9*i+j]=value;
            }
        }
    } else r.first_piola=passive_piola(h,k,young,nu,law,p,r.energy);
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int t=0;t<3;++t)
        r.cauchy[3*i+j]+=r.first_piola[3*i+t]*F[3*j+t]/r.jacobian;
    for(double value:r.cauchy) if(!std::isfinite(value)) throw StepRejected("Nonfinite solid Cauchy stress");
    return r;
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

Tensor passive_solid_action(const Tensor& h,const Tensor& direction,double young,double nu,
    SolidLaw law,const SolidCoefficients& p) {
    Tensor F,result{};
    const auto k=passive_kinematics(h,F,young,nu,law,p);
    Matrix<Dual<1>> seeded{};
    for(int i=0;i<9;++i) { seeded[i].value=h[i]; seeded[i].derivative[0]=direction[i]; }
    double energy=0;
    const auto stress=passive_piola(seeded,k,young,nu,law,p,energy);
    for(int i=0;i<9;++i) {
        result[i]=stress[i].derivative[0];
        if(!std::isfinite(result[i])) throw StepRejected("Nonfinite solid material action");
    }
    return result;
}
}
