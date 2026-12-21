/** @file @brief Neo-Hookean 能量/应力/切线、刚体旋转客观性及 Nanson 牵引映射。 */
#include "eonsim/hyperelastic.hpp"
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>
void verify_hyperelastic(eonsim::SolidLaw law,
    eonsim::HyperelasticResponse (*material)(const std::array<double,9>&,double,double,bool)) {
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
    if(std::abs((rp.energy-rm.energy)/(2*eps)-energy)>1e-7 || std::sqrt(error/norm)>1e-8)
        throw std::runtime_error("Hyperelastic derivative mismatch");
    const double c=std::cos(.7),s=std::sin(.7);
    const std::array<double,9> Q={c,-s,0,s,c,0,0,0,1};
    const auto rotation=material(Q,120,.28,true);
    if(std::abs(rotation.energy)>1e-12) throw std::runtime_error("Rigid rotation stores energy");
    for(double value:rotation.first_piola) if(std::abs(value)>1e-12) throw std::runtime_error("Rigid rotation has stress");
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
        const SolidParameters p{120,.28,1.3,dt,law,dt*.7};
        const auto e=solid_element(g,p,x,dn,vn);
        const auto only=solid_element(g,p,x,dn,vn,false);
        if(only.residual!=e.residual || only.strain_energy!=e.strain_energy || only.kinetic_energy!=e.kinetic_energy)
            throw std::runtime_error("Residual-only hyperelastic element changed");
        for(double value:only.tangent) if(value!=0) throw std::runtime_error("Residual-only hyperelastic element computed a tangent");
        auto xp=x,xm=x;
        for(int i=0;i<12;++i) { xp[i]+=eps*direction[i]; xm[i]-=eps*direction[i]; }
        const auto ep=solid_element(g,p,xp,dn,vn,false),em=solid_element(g,p,xm,dn,vn,false);
        error=norm=0;
        for(int i=0;i<12;++i) {
            double jv=0; for(int j=0;j<12;++j) jv+=e.tangent[12*i+j]*direction[j];
            const double delta=(ep.residual[i]-em.residual[i])/(2*eps)-jv;
            error+=delta*delta; norm+=jv*jv;
        }
        if(std::sqrt(error/norm)>1e-8) throw std::runtime_error("Neo-Hookean element tangent mismatch");
    }
    for(bool tangent:{false,true}) {
        bool rejected=false;
        try { (void)material({-1,0,0,0,1,0,0,0,1},120,.28,tangent); } catch(const std::runtime_error&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Inverted deformation accepted");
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
    for(auto law:{SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad}) for(double strain:{epsilon,-epsilon}) {
        const auto tiny=split_nhk_from_displacement_gradient({strain,0,0,0,0,0,0,0,0},young,poisson,law);
        if(std::abs(tiny.first_piola[0]/(uniaxial*strain)-1)>1e-14 ||
           std::abs(tiny.first_piola[4]/(lambda*strain)-1)>1e-14 ||
           std::abs(tiny.energy/(.5*uniaxial*strain*strain)-1)>1e-14)
            throw std::runtime_error("Split nHK lost a resolved small strain");
    }
    std::cout << "Neo-Hookean, M94, ST91 and QUAD energy, stress, tangents and traction mapping passed\n";
}
