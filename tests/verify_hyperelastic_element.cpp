/** @file @brief Neo-Hookean 能量/应力/切线、刚体旋转客观性及 Nanson 牵引映射。 */
#include "eonsim/hyperelastic.hpp"
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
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

int main() {
    using namespace eonsim;
    verify_hyperelastic(SolidLaw::neo_hookean,neo_hookean);
    verify_hyperelastic(SolidLaw::nhk_m94,nhk_m94);

    constexpr double young=1e7,poisson=.3,bulk=young/(3*(1-2*poisson)),mu=young/(2*(1+poisson));
    // svFSI GETSVOLP gives p=bulk*(1-1/J). Pure dilation has no nHK deviatoric stress.
    for(double stretch:{.85,1.,1.25}) {
        const auto material=nhk_m94({stretch,0,0,0,stretch,0,0,0,stretch},young,poisson);
        const double pressure=bulk*(1-1/(stretch*stretch*stretch));
        for(int i=0;i<9;++i)
            if(std::abs(material.cauchy[i]-(i%4==0?pressure:0))>1e-8)
                throw std::runtime_error("M94 hydrostatic stress mismatch");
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
    for(double strain:{epsilon,-epsilon}) {
        const auto tiny=nhk_m94_from_displacement_gradient({strain,0,0,0,0,0,0,0,0},young,poisson);
        if(std::abs(tiny.first_piola[0]/(uniaxial*strain)-1)>1e-14 ||
           std::abs(tiny.first_piola[4]/(lambda*strain)-1)>1e-14 ||
           std::abs(tiny.energy/(.5*uniaxial*strain*strain)-1)>1e-14)
            throw std::runtime_error("nHK/M94 lost a resolved small strain");
    }
    std::cout << "Neo-Hookean and nHK/M94 energy, stress, tangents and traction mapping passed\n";
}
