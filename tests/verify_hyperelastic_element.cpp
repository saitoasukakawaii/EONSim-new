/** @file @brief 超弹性能量/应力/切线、刚体旋转客观性及 Nanson 牵引映射。 */
#include "eonsim/hyperelastic.hpp"
#include "eonsim/solid_integrand.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>
template<class Material>
void verify_hyperelastic(eonsim::SolidLaw law,Material material,const eonsim::SolidCoefficients* coefficients=nullptr) {
    using namespace eonsim;
    std::array<double,9> F={1.2,.1,.03,.02,.9,.04,.01,.03,1.1},D;
    for(int i=0;i<9;++i) D[i]=std::sin(i+.4);
    const auto response=material(F,120,.28,true);
    const auto residual_only=material(F,120,.28,false);
    if(residual_only.energy!=response.energy || residual_only.jacobian!=response.jacobian ||
       residual_only.first_piola!=response.first_piola || residual_only.cauchy!=response.cauchy)
        throw std::runtime_error("Residual-only material response changed");
    for(double value:residual_only.tangent) if(value!=0) throw std::runtime_error("Residual-only material computed a tangent");
    auto plus=F,minus=F;
    const double eps=1e-6;
    for(int i=0;i<9;++i) { plus[i]+=eps*D[i]; minus[i]-=eps*D[i]; }
    const auto rp=material(plus,120,.28,false),rm=material(minus,120,.28,false);
    double energy=0,error=0,norm=0;
    for(int i=0;i<9;++i) {
        energy+=response.first_piola[i]*D[i];
        double jv=0; for(int j=0;j<9;++j) jv+=response.tangent[i*9+j]*D[j];
        double delta=(rp.first_piola[i]-rm.first_piola[i])/(2*eps)-jv;
        error+=delta*delta; norm+=jv*jv;
    }
    if(!(std::abs((rp.energy-rm.energy)/(2*eps)-energy)<=1e-7 && std::sqrt(error/norm)<=1e-8))
        throw std::runtime_error("Hyperelastic derivative mismatch");
    for(int i=0;i<9;++i) for(int j=0;j<9;++j)
        if(!(std::abs(response.tangent[9*i+j]-response.tangent[9*j+i])<=2e-12))
            throw std::runtime_error("Nonsymmetric material Hessian");
    const double c=std::cos(.7),s=std::sin(.7);
    const std::array<double,9> Q={c,-s,0,s,c,0,0,0,1};
    const auto rotation=material(Q,120,.28,true);
    if(std::abs(rotation.energy)>1e-12) throw std::runtime_error("Rigid rotation stores energy");
    for(double value:rotation.first_piola) if(std::abs(value)>1e-12) throw std::runtime_error("Rigid rotation has stress");
    if(law==SolidLaw::neo_hookean || is_split_nhk(law)) {
        // Q times a simple shear has J=1 and W=mu*gamma^2/2. Exercise both
        // gradient branches at a stiffness where cancellation can reject a step.
        constexpr double E=2.e11,nu=.3;
        for(double angle:{.01,.7}) for(double gamma:{0.,1.e-8}) {
            const double ca=std::cos(angle),sa=std::sin(angle);
            const std::array<double,9> qf{ca,ca*gamma-sa,0,sa,sa*gamma+ca,0,0,0,1};
            const double expected=E/(4*(1+nu))*gamma*gamma;
            const double w=material(qf,E,nu,false).energy;
            if(!(std::abs(w-expected)<1.e-18+1.e-7*expected))
                throw std::runtime_error("Neo-Hookean energy lost near a rigid rotation");
        }
    }
    // Superpose a spatial rotation while keeping the reference fibers fixed.
    const auto rotate=[&](const auto& tensor) {
        std::array<double,9> rotated{};
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k)
            rotated[3*i+j]+=Q[3*i+k]*tensor[3*k+j];
        return rotated;
    };
    const auto rotated=material(rotate(F),120,.28,false);
    const auto expected=rotate(response.first_piola);
    if(!(std::abs(rotated.energy-response.energy)<=1e-12)) throw std::runtime_error("W(QF) differs from W(F)");
    for(int i=0;i<9;++i) if(!(std::abs(rotated.first_piola[i]-expected[i])<=2e-12))
        throw std::runtime_error("P(QF) differs from Q P(F)");
    // N=e_x: deformed oriented area is cofactor(F)*N; sigma*area == P*N.
    std::array<double,3> area;
    for(int i=0;i<3;++i) area[i]=F[3*((i+1)%3)+1]*F[3*((i+2)%3)+2]-F[3*((i+1)%3)+2]*F[3*((i+2)%3)+1];
    for(int i=0;i<3;++i) {
        double traction=0; for(int j=0;j<3;++j) traction+=response.cauchy[3*i+j]*area[j];
        if(std::abs(traction-response.first_piola[3*i])>1e-11) throw std::runtime_error("Reference/current traction mismatch");
    }
    const std::array<Point,4> xyz={Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}};
    const auto g=tet4_geometry(xyz);
    std::array<double,12> x,dn,vn,direction;
    for(int i=0;i<12;++i) { x[i]=.03*std::sin(i+1); dn[i]=.02*std::cos(i+1); vn[i]=.04*std::sin(2*i); direction[i]=std::sin(3*i+.7); }
    for(double dt:{0.,.03}) {
        const SolidParameters p{120,.28,1.3,dt,law,dt*.7,coefficients};
        const auto e=solid_element(g,p,x,dn,vn);
        const auto only=solid_element(g,p,x,dn,vn,false);
        if(only.residual!=e.residual || only.strain_energy!=e.strain_energy || only.kinetic_energy!=e.kinetic_energy)
            throw std::runtime_error("Residual-only hyperelastic element changed");
        for(double value:only.tangent) if(value!=0) throw std::runtime_error("Residual-only hyperelastic element computed a tangent");
        if(dt==0) {
            // Dimensional fiber coefficients stay fixed. The remaining terms
            // are affine in Young's modulus, so a wide secant suppresses roundoff.
            const auto derivative=solid_young_derivative(g,p.poisson,law,p.material(),x);
            auto low=p,high=p;
            low.young-=10.; high.young+=10.;
            const auto a=solid_element(g,low,x,dn,vn,false),b=solid_element(g,high,x,dn,vn,false);
            for(int i=0;i<12;++i)
                if(!(std::abs(derivative[i]-(b.residual[i]-a.residual[i])/20.)<=2e-13))
                    throw std::runtime_error("Solid Young derivative changed fixed constitutive coefficients");
        }
        auto xp=x,xm=x;
        for(int i=0;i<12;++i) { xp[i]+=eps*direction[i]; xm[i]-=eps*direction[i]; }
        const auto ep=solid_element(g,p,xp,dn,vn,false),em=solid_element(g,p,xm,dn,vn,false);
        const auto direct=solid_element_action(g,p,x,direction,dn);
        const auto cached=solid_element_action(solid_prepare_action(g,p,x,dn),direction);
        error=norm=0;
        for(int i=0;i<12;++i) {
            double jv=0; for(int j=0;j<12;++j) jv+=e.tangent[12*i+j]*direction[j];
            for(double result:{direct[i],cached[i]}) if(!(std::abs(result-jv)<=2e-12*(1+std::abs(jv))))
                throw std::runtime_error("Hyperelastic action differs from assembled tangent");
            const double delta=(ep.residual[i]-em.residual[i])/(2*eps)-jv;
            error+=delta*delta; norm+=jv*jv;
        }
        if(!(std::sqrt(error/norm)<=1e-8)) throw std::runtime_error("Hyperelastic element tangent mismatch");
    }
    for(bool tangent:{false,true}) {
        bool rejected=false;
        try { (void)material({-1,0,0,0,1,0,0,0,1},120,.28,tangent); } catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Inverted deformation accepted");
    }
}

// Independent reductions of the passive 3D laws in svFSI 7bdb74c, MATMODELS.f.
// F = l [1 t 0; 0 1 t; 0 0 1] separates I1bar and I2bar by t^4. Varying l
// also distinguishes full fiber invariants from their isochoric counterparts.
void verify_passive_materials() {
    using namespace eonsim;
    using Z=std::complex<double>;
    SolidCoefficients m;
    m.c1=14; m.c2=6;
    m.a4=12; m.a6=7; m.b4=2; m.b6=1.5; m.kappa=.12;
    m.c=15; m.bf=3; m.bs=1.5; m.bfs=2;
    m.a=17; m.b=1.6; m.a4f=13; m.b4f=1.8; m.a4s=9; m.b4s=1.2; m.afs=4; m.k=10;
    m.fiber={.6,.8,0};
    for(auto law:{SolidLaw::stvk,SolidLaw::modified_stvk,SolidLaw::mooney_rivlin,
                  SolidLaw::hgo,SolidLaw::hgo_ma,SolidLaw::guccione,SolidLaw::ho,SolidLaw::ho_ma}) {
        const bool hgo=law==SolidLaw::hgo||law==SolidLaw::hgo_ma;
        m.sheet=hgo?Point{.6,-.8,0}:Point{-.8,.6,0};
        m.volume=VolumeLaw::st91;
        verify_hyperelastic(law,[&](const Space3::Tensor<double>& F,double E,double nu,bool tangent) {
            return passive_solid(F,E,nu,law,m,tangent);
        },&m);

        // E=120, nu=.25 give mu=lambda=48 and bulk=80. Complex steps
        // differentiate the scalar oracle without using production stresses.
        const auto energy=[&](Z l,Z t) -> Z {
            const auto sq=[](Z x) {return x*x;};
            const Z u=l*l,v=t*t,J=l*u;
            if(law==SolidLaw::stvk||law==SolidLaw::modified_stvk) {
                const Z a=u-1.,b=u*(1.+v)-1.;
                return 12.*(sq(a)+2.*sq(b)+4.*u*u*v)
                    +(law==SolidLaw::stvk?6.*sq(a+2.*b):40.*sq(std::log(J)));
            }
            Z W=20.*(J*J-1.-2.*std::log(J));
            if(m.volume==VolumeLaw::m94) W=80.*(J-1.-std::log(J));
            if(m.volume==VolumeLaw::quad) W=40.*sq(J-1.);
            if(law==SolidLaw::mooney_rivlin) return W+2.*m.c1*v+m.c2*(2.*v+v*v);

            const Z ff=.96*t+.64*v,ss=-.96*t+.36*v,fs=-.28*t+.48*v;
            if(law==SolidLaw::guccione) {
                const Z Q=.25*(m.bf*sq(ff)+m.bs*(sq(ss)+v*v+2.*sq(.6*t))
                              +2.*m.bfs*(sq(fs)+sq(.8*t)));
                return W+.5*m.c*(std::exp(Q)-1.);
            }
            const Z scale=(law==SolidLaw::hgo_ma||law==SolidLaw::ho_ma)?u:Z{1};
            const auto term=[&](double a,double b,Z x) {return .5*a/b*(std::exp(b*sq(x))-1.);};
            if(hgo) {
                // The nonorthogonal families have opposite shear projections.
                const auto strain=[&](Z f) {return scale*(1.+2.*m.kappa*v+(1.-3.*m.kappa)*f)-1.;};
                return W+48.*v+term(m.a4,m.b4,strain(ff))+term(m.a6,m.b6,strain(-.96*t+.64*v));
            }
            const Z f=scale*(1.+ff)-1.,s=scale*(1.+ss)-1.;
            return W+.5*m.a/m.b*(std::exp(2.*m.b*v)-1.)+term(m.afs,m.bfs,scale*fs)
                +term(m.a4f,m.b4f,f)/(1.+std::exp(-m.k*f))+term(m.a4s,m.b4s,s)/(1.+std::exp(-m.k*s));
        };
        for(auto volume:{VolumeLaw::st91,VolumeLaw::quad,VolumeLaw::m94}) {
            if((law==SolidLaw::stvk||law==SolidLaw::modified_stvk)&&volume!=VolumeLaw::st91) continue;
            m.volume=volume;
            for(double l:{.94,1.09}) {
                constexpr double t=.28,h=1e-25;
                const auto r=passive_solid({l,l*t,0,0,l,l*t,0,0,l},120,.25,law,m);
                const auto& P=r.first_piola;
                const double Pt=P[1]+P[5];
                if(!(std::abs(r.energy-energy(l,t).real())<1e-12 &&
                     std::abs(l*Pt-energy(l,Z{t,h}).imag()/h)<1e-11 &&
                     std::abs(P[0]+P[4]+P[8]+t*Pt-energy(Z{l,h},t).imag()/h)<1e-11))
                    throw std::runtime_error("Independent shear/dilation mismatch for solid law "+std::to_string(int(law)));
            }
        }
    }
}

void verify_ho_compression() {
    using namespace eonsim;
    using Tensor=Space3::Tensor<double>;
    SolidCoefficients m;
    m.fiber={1,0,0}; m.sheet={0,1,0};
    m.a=m.b=m.a4s=m.b4s=m.afs=m.bfs=1;
    m.a4f=m.b4f=1600;
    // F=diag(t,1,2), t=1/2. At e_f=-3/4, q=900 and k e_f=-897 or -903.
    // The gated contribution is substantial even though exp(k e_f) rounds
    // to zero. Values below are W(t), W'(t), W''(t) from 100-digit mpmath
    // differentiation of the scalar energy, with J=2t, B=J^(-2/3),
    // D=B (HO) or 1 (HO_MA), G(b,x)=expm1(b x^2)/(1+exp(-k x)):
    // W=20(J^2-1-2log J)+[expm1(B(t^2+5)-3)+G(1600,Dt^2-1)+G(1,D-1)]/2.
    const Tensor F{.5,0,0,0,1,0,0,0,2},H{-.5,0,0,0,0,0,0,0,1},dH{1};
    const auto check=[&](SolidLaw law,double k,double w,double p,double a) {
        m.k=k;
        const auto r=passive_solid(F,120,.25,law,m);
        const auto residual=passive_solid(F,120,.25,law,m,false);
        const auto action=passive_solid_action(H,dH,120,.25,law,m);
        if(!(std::abs(r.energy/w-1)<1e-13 && std::abs(r.first_piola[0]/p-1)<1e-13 &&
             std::abs(r.tangent[0]/a-1)<1e-13 && std::abs(action[0]/a-1)<1e-13 &&
             residual.energy==r.energy && residual.first_piola==r.first_piola))
            throw std::runtime_error("HO compressed fiber energy, stress or tangent mismatch");
    };
    check(SolidLaw::ho,1196,14.286636379773097,-8089.458692681726,6479800.623393932);
    check(SolidLaw::ho_ma,1196,14.286636379773097,-12119.956435268052,14566710.025761256);
    check(SolidLaw::ho,1204,4.268761452363195,-48.31165209839734,16447.194133754443);
    check(SolidLaw::ho_ma,1204,4.268761452363195,-58.23587439305822,36226.53048673037);

    // Unrepresentable energies must still reject a trial. With b=3200 the
    // combined compression exponent exceeds 890. Tension also overflows.
    m.b4f=3200;
    for(auto law:{SolidLaw::ho,SolidLaw::ho_ma}) for(bool tangent:{false,true})
    for(const auto& f:{F,Tensor{2,0,0,0,1,0,0,0,.5}}) {
        bool rejected=false;
        try { (void)passive_solid(f,120,.25,law,m,tangent); }
        catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("HO accepted an overflowing fiber energy");
    }
}

// Passive GETPK2CC from svFSI 7bdb74c, ST91 for split laws, no active stress.
// Convert with P=F S and A_iJkL=delta_ik S_LJ+F_iI CC_IJKL F_kK.
// HO uses exact sigmoid derivatives here and is checked by the energy oracle.
void verify_svfsi_samples() {
    using namespace eonsim;
    const Space3::Tensor<double> F{1.12,.07,-.04,.02,.95,.10,.03,-.06,1.05};
    SolidCoefficients m;
    m.c1=180; m.c2=60;
    m.a4=60; m.b4=3; m.a6=50; m.b6=4; m.kappa=.15;
    m.c=200; m.bf=8; m.bs=3; m.bfs=5;
    m.fiber={.8,.6,0}; m.sheet={.8,-.6,0};
    const auto check=[&](SolidLaw law,double p00,double p01,double a0112) {
        const auto r=passive_solid(F,1200,.25,law,m);
        if(!(std::abs(r.first_piola[0]-p00)<1e-11 && std::abs(r.first_piola[1]-p01)<1e-11 &&
             std::abs(r.tangent[Space3::derivative(0,1,1,2)]-a0112)<1e-11))
            throw std::runtime_error("svFSI material sample mismatch for solid law "+std::to_string(int(law)));
    };
    check(SolidLaw::stvk,216.37248,52.56096,-14.88);
    check(SolidLaw::modified_stvk,224.2977194390203,46.34747911320144,-16.44444522955282);
    check(SolidLaw::mooney_rivlin,157.0517664780955,37.51168547224722,-10.80501942318049);
    check(SolidLaw::hgo,159.3996530491948,40.42876698108206,-13.18355614657655);
    check(SolidLaw::hgo_ma,173.6868632299426,42.28575696725068,-12.05174885459649);
    m.sheet={-.6,.8,0};
    check(SolidLaw::guccione,191.7371110905008,52.98900660400359,-25.90667606610397);

    // A rigid rotation can have a large displacement gradient. Do not
    // amplify O(epsilon) trace cancellation by the material stiffness.
    m.c1=1.8e8; m.c2=6.e7;
    for(double angle:{.8,1.2,2.1}) {
        const double c=std::cos(angle),s=std::sin(angle);
        const auto rigid=passive_solid({c,-s,0,s,c,0,0,0,1},1.2e9,.25,SolidLaw::mooney_rivlin,m);
        if(!(std::abs(rigid.energy)<1.e-18)) throw std::runtime_error("Spurious rigid rotation energy");
    }
    // Along H11=t the linearized modulus is lambda+2mu=1440.
    m.c1=180; m.c2=60;
    constexpr double t=1.e-18;
    const auto tiny=passive_solid_from_gradient({t,0,0,0,0,0,0,0,0},1200,.25,SolidLaw::mooney_rivlin,m,true);
    if(!(std::abs(tiny.energy/(t*t)-720)<1.e-10 && std::abs(tiny.first_piola[0]/t-1440)<1.e-10))
        throw std::runtime_error("Lost sub-roundoff strain in Mooney-Rivlin response");

    // c1=mu/2 and c2=0 must recover the complete split nHK Hessian.
    m.c1=240; m.c2=0;
    for(auto volume:{VolumeLaw::st91,VolumeLaw::m94,VolumeLaw::quad}) {
        m.volume=volume;
        const auto nhk=volume==VolumeLaw::st91?nhk_st91:volume==VolumeLaw::m94?nhk_m94:nhk_quad;
        const auto old=nhk(F,1200,.25,true);
        const auto mr=passive_solid(F,1200,.25,SolidLaw::mooney_rivlin,m);
        for(std::size_t i=0;i<mr.tangent.size();++i)
            if(!(std::abs(mr.tangent[i]-old.tangent[i])<=1e-11))
                throw std::runtime_error("Mooney-Rivlin failed to recover split nHK tangent");
    }
}

// Unit reference tetrahedron: displacement differences are gradient columns.
// Differentiate Piola stress by complex step, without production geometry,
// material or tangent helpers. No conjugation in the analytic continuation.
void verify_reference_columns() {
    using namespace eonsim;
    using Z=std::complex<double>;
    using State=std::array<double,12>;
    const std::array<Point,4> nodes={Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}};
    const auto geometry=tet4_geometry(nodes);
    constexpr double grad[4][3]={{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
    constexpr double h=1e-25;
    // E=120, nu=1/4 give mu=lambda=48, K=80.
    const State x={0,0,0,.15,.04,-.03,.1,-.07,.05,-.02,.06,.12};
    const State history={0,0,0,.06,-.03,.02,.04,.07,-.02,.05,.01,-.04};
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad})
    for(double dt:{0.,.125}) {
        const double chain=dt>0?.0625:1.;
        const SolidParameters p{120,.25,1.5,dt,law,dt/2};
        const auto element=solid_element(geometry,p,x,history,State{});
        const auto cache=solid_prepare_action(geometry,p,x,history);
        double worst=0;
        for(int col=0;col<12;++col) {
            State v{};
            v[col]=1.;
            const auto direct=solid_element_action(geometry,p,x,v,history);
            const auto cached=solid_element_action(cache,v);
            auto displacement=[&](int k) {
                return (dt>0?history[k]:0.)+chain*Z(x[k],h*v[k]);
            };
            Z F[3][3],cofactor[3][3],invariant{},det{},trace{};
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                F[i][j]=(i==j?1.:0.)+displacement(3*(j+1)+i)-displacement(i);
                invariant+=F[i][j]*F[i][j];
                if(i==j) trace+=F[i][j]-1.;
            }
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                const int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,d=(j+2)%3;
                cofactor[i][j]=F[a][c]*F[b][d]-F[a][d]*F[b][c];
                if(i==0) det+=F[i][j]*cofactor[i][j];
            }
            for(int row=0;row<12;++row) {
                const int i=row%3,a=row/3;
                double expected=0;
                for(int j=0;j<3;++j) {
                    const Z inverse_transpose=cofactor[i][j]/det;
                    Z stress=48.*(F[i][j]+F[j][i]+(i==j?trace-2.:Z{}));
                    if(law==SolidLaw::neo_hookean)
                        stress=48.*(F[i][j]+(std::log(det)-1.)*inverse_transpose);
                    if(law==SolidLaw::nhk_m94||law==SolidLaw::nhk_st91||law==SolidLaw::nhk_quad) {
                        Z pressure=80.*(det-1.);
                        if(law==SolidLaw::nhk_st91) pressure=40.*(det*det-1.);
                        if(law==SolidLaw::nhk_quad) pressure*=det;
                        stress=48.*std::pow(det,-2./3.)*(F[i][j]-invariant*inverse_transpose/3.)
                              +pressure*inverse_transpose;
                    }
                    expected+=grad[a][j]*stress.imag()/(6.*h);
                }
                // Integral of Na Nb is (1+delta_ab)/120 on the unit tet.
                if(dt>0&&i==col%3) expected+=1.5*(a==col/3?2.:1.)/(120.*dt);
                for(double value:{direct[row],cached[row],element.tangent[12*row+col]}) {
                    const double error=std::abs(value-expected);
                    // Roundoff allowance for cofactor and stress contractions
                    // at this well-conditioned state, as in the ALE oracle.
                    if(!(error<=3e-13*(1+std::abs(expected))))
                        throw std::runtime_error("Independent solid column mismatch at row "+
                            std::to_string(row)+" column "+std::to_string(col));
                    worst=std::max(worst,error);
                }
            }
        }
        std::cout<<"solid_law="<<int(law)<<" dt="<<dt<<" max_column_error="<<worst<<'\n';
    }
}

namespace {
using namespace eonsim;

void check_field(double actual,double expected,const char* label) {
    if(!(std::abs(actual-expected)<=2.e-12*(1+std::abs(expected))))
        throw std::runtime_error(label);
}

template<class T>
void verify_solid_volume(const std::array<Point,T::nodes>& xyz) {
    using State=solid_detail::State<T>;
    const auto g=make_solid_geometry<T>(xyz);
    // The fields receive physical displacements even for a dynamic material.
    // E=120, nu=1/4 give mu=lambda=48. Test tensor shear and true stress.
    State extension{},shear{};
    constexpr double e=.125,t=.25;
    for(int a=0;a<T::nodes;++a) {
        for(int i=0;i<3;++i) extension[3*a+i]=e*xyz[a][i]*(i==0?1.:-.25);
        shear[3*a]=.2+t*xyz[a][1];
    }
    const auto linear=solid_detail::cell_response<T>(g,{120,.25,1,.2},extension);
    const auto finite=solid_detail::cell_response<T>(g,{120,.25,1,.2,SolidLaw::nhk_m94},shear);
    const Space3::Tensor<double> sigma{32*t*t,48*t,0,48*t,-16*t*t,0,0,0,-16*t*t};
    const Space3::Tensor<double> green{0,t/2,0,t/2,t*t/2,0,0,0,0};
    for(int i=0;i<9;++i) {
        check_field(linear.stress[i],i==0?120*e:0.,"Linear axial stress");
        check_field(linear.strain[i],i==0?e:(i%4==0?-.25*e:0.),"Linear axial strain");
        check_field(finite.stress[i],sigma[i],"Cauchy shear stress");
        check_field(finite.strain[i],green[i],"Green-Lagrange shear strain");
    }
    check_field(linear.jacobian,(1+e)*(1-.25*e)*(1-.25*e),"Geometric J under linear elasticity");
    check_field(linear.von_mises,120*e,"Linear axial von Mises");
    check_field(linear.energy,60*e*e,"Linear energy density");
    check_field(finite.jacobian,1.,"Finite simple shear J");
    check_field(finite.min_jacobian,1.,"Finite simple shear minimum J");
    check_field(finite.von_mises,48*t*std::sqrt(3+t*t),"Finite shear von Mises");
    check_field(finite.energy,24*t*t,"Finite shear energy density");

    if constexpr(!T::affine) {
        State x{},dn{},v{};
        for(int i=0;i<3*T::nodes;++i) {
            x[i]=.018*std::sin(i+.1);
            dn[i]=.013*std::cos(1.3*i);
            v[i]=.7+std::sin(i+.4);
        }
        SolidCoefficients m;
        m.a4=12; m.a6=7; m.b4=2; m.b6=1.5; m.kappa=.12;
        m.fiber={.6,.8,0}; m.sheet={.6,-.8,0};
        for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,
                      SolidLaw::nhk_st91,SolidLaw::nhk_quad,SolidLaw::hgo_ma})
        for(double dt:{0.,.125}) {
            const SolidParameters p{120,.25,1.5,dt,law,dt*.6,&m};
            const auto assembled=solid_element(g,p,x,dn,{});
            const auto action=solid_element_action(g,p,x,v,dn);
            for(int i=0;i<3*T::nodes;++i) {
                double reference=0;
                for(int j=0;j<3*T::nodes;++j) reference+=assembled.tangent[i*3*T::nodes+j]*v[j];
                check_field(action[i],reference,"Mapped solid action differs from assembled tangent");
            }
            if(dt==0) {
                const auto fields=solid_detail::cell_response<T>(g,p,x);
                check_field(fields.energy*g.volume_geometry().volume,assembled.strain_energy,
                    "Cell recovery ignores physical quadrature weights");
            }
        }
    }
}

void verify_solid_fields_and_actions() {
    verify_solid_volume<Tet4Topology>({{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}});
    verify_solid_volume<Pyramid5Topology>({{{0,0,0},{1,0,0},{1.1,1,0},{0,1,0},{.5,.5,1}}});
    verify_solid_volume<Prism6Topology>({{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1.1,0,1},{0,1,1}}});
    constexpr std::array<Point,8> cube{{
        {0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}}};
    auto warped=cube;
    warped[6][0]+=.15;
    verify_solid_volume<Hex8Topology>(warped);

    // u_x = t (x-1/2)(y-1/2) has zero mean linear stress but nonzero
    // mean equivalent stress. Sample both measures with the same Gauss rule.
    const auto g=make_solid_geometry<Hex8Topology>(cube);
    solid_detail::State<Hex8Topology> d{};
    constexpr double t=.2;
    for(int a=0;a<8;++a) d[3*a]=t*(cube[a][0]-.5)*(cube[a][1]-.5);
    const auto r=solid_detail::cell_response<Hex8Topology>(g,{120,.25},d);
    using Q=GaussLegendre<4>;
    double vm=0;
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
        const double x=Q::points[i]-.5,y=Q::points[j]-.5;
        vm+=Q::weights[i]*Q::weights[j]*48*t*std::sqrt(4*y*y+3*x*x);
    }
    for(double s:r.stress) check_field(s,0.,"Mean linear stress");
    check_field(r.von_mises,vm,"von Mises must precede averaging");
    check_field(r.jacobian,1.,"Average geometric J");
    check_field(r.min_jacobian,1+t*(Q::points[0]-.5),"Minimum quadrature J");

    // A corner inversion can escape the quadrature points.
    d={}; d[3*6]=-1.01;
    const SolidParameters p{120,.25,1.,0.,SolidLaw::stvk};
    for(bool recover:{false,true}) {
        bool rejected=false;
        try {
            if(recover) (void)solid_detail::cell_response<Hex8Topology>(g,p,d);
            else (void)solid_element_action(g,p,d,{},{});
        } catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Mapped action or recovery accepted corner inversion");
    }
}
} // namespace

int main() {
    // Simple shear has J=1 exactly, giving a closed-form independent oracle.
    for(double g:{1e-12,-1e-10,1e-8,1e-6}) {
        const auto r=eonsim::neo_hookean({1,g,0,0,1,0,0,0,1},120,.25,true);
        if(!(std::abs(r.energy/(24*g*g)-1)<1e-14 &&
             std::abs(r.first_piola[1]/(48*g)-1)<1e-14 &&
             std::abs(r.tangent[10]/48-1)<1e-14))
            throw std::runtime_error("Neo-Hookean micro-shear energy, Piola or tangent");
    }
    using namespace eonsim;
    verify_reference_columns();
    verify_passive_materials();
    verify_ho_compression();
    verify_svfsi_samples();
    verify_solid_fields_and_actions();
    verify_hyperelastic(SolidLaw::neo_hookean,neo_hookean);
    verify_hyperelastic(SolidLaw::nhk_m94,nhk_m94);
    verify_hyperelastic(SolidLaw::nhk_st91,nhk_st91);
    verify_hyperelastic(SolidLaw::nhk_quad,nhk_quad);

    constexpr double young=1e7,poisson=.3,bulk=young/(3*(1-2*poisson)),mu=young/(2*(1+poisson));
    // svFSI GETSVOLP gives p=bulk*(1-1/J). Pure dilation has no nHK deviatoric stress.
    for(double stretch:{.85,1.,1.25}) {
        const auto material=nhk_m94({stretch,0,0,0,stretch,0,0,0,stretch},young,poisson);
        const double pressure=bulk*(1-1/(stretch*stretch*stretch));
        for(int i=0;i<9;++i)
            if(std::abs(material.cauchy[i]-(i%4==0?pressure:0))>1e-8)
                throw std::runtime_error("M94 hydrostatic stress mismatch");
    }
    // For F=sI, the stress is U'(J) I. Exercise both gradient regimes.
    for(double stretch:{.8,1.,1.2,1.75}) {
        const Space3::Tensor<double> F{stretch,0,0,0,stretch,0,0,0,stretch};
        const double J=stretch*stretch*stretch;
        const auto st=nhk_st91(F,young,poisson),quad=nhk_quad(F,young,poisson);
        if(!(std::abs(st.energy/bulk-.25*(J*J-1-2*std::log(J)))<2e-14 &&
             std::abs(quad.energy/bulk-.5*(J-1)*(J-1))<2e-14))
            throw std::runtime_error("ST91 or QUAD dilation energy mismatch");
        for(int i=0;i<9;++i) {
            const double diagonal=i%4==0?1.:0.;
            if(!(std::abs(st.cauchy[i]/bulk-.5*(J-1/J)*diagonal)<2e-14 &&
                 std::abs(quad.cauchy[i]/bulk-(J-1)*diagonal)<2e-14))
                throw std::runtime_error("ST91 or QUAD hydrostatic stress mismatch");
        }
    }
    // Isochoric simple shear has J=1 and no M94 contribution.
    constexpr double shear=.4;
    const auto material=nhk_m94({1,shear,0,0,1,0,0,0,1},young,poisson);
    if(std::abs(material.energy-.5*mu*shear*shear)>1e-8 ||
       std::abs(material.cauchy[1]-mu*shear)>1e-8 ||
       std::abs(material.cauchy[0]+material.cauchy[4]+material.cauchy[8])>1e-8)
        throw std::runtime_error("nHK isochoric shear response mismatch");
    // In a reference Tet4, grad(d) can be well resolved even when 1+grad(d) rounds to 1.
    constexpr double epsilon=1e-18,lambda=bulk-2*mu/3,uniaxial=lambda+2*mu;
    const auto tet=tet4_geometry({Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}});
    for(auto law:{SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad})
    for(double strain:{epsilon,-epsilon}) {
        const Space3::Tensor<double> h{strain,0,0,0,0,0,0,0,0};
        const auto tiny=is_split_nhk(law)?split_nhk_from_displacement_gradient(h,young,poisson,law)
                                         :neo_hookean_from_displacement_gradient(h,young,poisson);
        const SolidParameters p{young,poisson,1,0,law};
        Tet4Vector::State<double> d{};
        d[3]=strain;
        const auto element=solid_element(tet,p,d,{},{});
        const auto field=solid_detail::cell_response<Tet4Topology>(tet,p,d);
        if(!(std::abs(tiny.first_piola[0]/(uniaxial*strain)-1)<1e-14 &&
             std::abs(tiny.first_piola[4]/(lambda*strain)-1)<1e-14 &&
             std::abs(tiny.energy/(.5*uniaxial*strain*strain)-1)<1e-14 &&
             std::abs(element.residual[3]/(tet.volume*uniaxial*strain)-1)<1e-14 &&
             std::abs(field.stress[0]/(uniaxial*strain)-1)<1e-14))
            throw std::runtime_error("Neo-Hookean response lost a resolved small strain");
    }
    std::cout << "Hyperelastic energies, stress, tangents, actions and traction mapping passed\n";
}
