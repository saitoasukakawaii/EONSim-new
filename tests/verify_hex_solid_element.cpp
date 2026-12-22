/** @file First-order solid volumes: analytic patch, mapped mass, tangents and inversion guards. */
#include "eonsim/hex_solid_element.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim;
using L=HexSolidLayout;
using State=L::State<double>;
constexpr std::array<Point,8> cube{{
    {0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}}};

void check(double actual,double reference,double tol,const char* label)
{
    if(!std::isfinite(actual)||!std::isfinite(reference)||
       std::abs(actual-reference)>tol*std::max(1.,std::abs(reference))) throw std::runtime_error(label);
}

void patch()
{
    const HexSolidGeometry unit(cube);
    for(int a=0;a<8;++a) for(int b=0;b<8;++b) {
        double exact=1;
        for(int k=0;k<3;++k) exact*=cube[a][k]==cube[b][k]?1./3:1./6;
        check(unit.mass(a,b),exact,1e-14,"Q1 tensor-product mass");
    }
    // x = r*(1 + 0.15*s*t), y=s, z=t. The determinant is 1 + 0.15*s*t.
    auto xyz=cube;
    xyz[6][0]+=.15;
    const HexSolidGeometry geometry(xyz);
    constexpr double volume=1+.15/4, strain=.02,E=110.,nu=.27,rho=3.;
    State d{},rigid{},v{};
    for(int a=0;a<8;++a) {
        for(int i=0;i<3;++i) d[L::dof(a,i)]=strain*xyz[a][i]*(i==0?1.:-nu);
        rigid[L::dof(a,0)]=-xyz[a][1]-xyz[a][0]+.2;
        rigid[L::dof(a,1)]=xyz[a][0]-xyz[a][1]-.4;
        v[L::dof(a,2)]=2.;
    }
    const auto linear=solid_element(geometry,{E,nu,rho},d,{},{});
    check(linear.strain_energy,.5*E*strain*strain*volume,2e-13,"Mapped affine strain energy");
    for(int a=0;a<8;++a) for(int i=0;i<3;++i) {
        // The x-component of vector area on the two x faces is +/- ds dt.
        const double expected=i==0?E*strain*(cube[a][0]-.5)/2:0;
        check(linear.residual[L::dof(a,i)],expected,3e-13,"Uniaxial nodal force balance");
    }
    const auto translation=solid_element(geometry,{E,nu,rho,.1},v,{},v);
    check(translation.kinetic_energy,2*rho*volume,2e-13,"Mapped kinetic energy");
    for(double r:translation.residual) check(r,0.,1e-13,"Uniform velocity");
    const auto rotation=solid_element(geometry,{E,nu,rho,0,SolidLaw::neo_hookean},rigid,{},{});
    check(rotation.strain_energy,0.,3e-13,"Rigid rotation energy");
    for(double r:rotation.residual) check(r,0.,2e-12,"Rigid rotation force");
}

void prism_patch()
{
    constexpr std::array<Point,6> prism{{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,0,1},{0,1,1}}};
    const SolidGeometry<Prism6Topology> g(prism);
    constexpr double E=80.,nu=.3,strain=.03;
    using P=NodalLayout<Prism6Topology,3>;
    P::State<double> d{};
    for(int a=0;a<6;++a) {
        for(int b=0;b<6;++b) {
            const double m=(1+(a%3==b%3))*(1+(a/3==b/3))/144.;
            check(g.mass(a,b),m,1.e-14,"Prism P1 tensor-product mass");
        }
        for(int i=0;i<3;++i) d[P::dof(a,i)]=strain*prism[a][i]*(i==2?1.:-nu);
    }
    const auto e=solid_element(g,{E,nu,1.},d,{},{});
    check(e.strain_energy,.25*E*strain*strain,2.e-13,"Prism strain energy");
    for(int a=0;a<6;++a) for(int i=0;i<3;++i) {
        const double expected=i==2?(a<3?-1.:1.)*E*strain/6:0.;
        check(e.residual[P::dof(a,i)],expected,3.e-13,"Prism patch force balance");
    }
    d={};
    d[P::dof(4)]=-1.01;
    bool rejected=false;
    try { (void)solid_element(g,{100,.3,1,0,SolidLaw::neo_hookean},d,{},{},false); }
    catch(const StepRejected&) { rejected=true; }
    if(!rejected) throw std::runtime_error("Prism inverted above all Gauss points");
}

void pyramid_patch()
{
    using P=NodalLayout<Pyramid5Topology,3>;
    constexpr std::array<Point,5> xyz{{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{.5,.5,1}}};
    const SolidGeometry<Pyramid5Topology> g(xyz);
    // At height z the square has area (1-z)^2. Each base basis contributes
    // one additional (1-z), and the apex basis contributes z.
    for(int a=0;a<5;++a) for(int b=0;b<5;++b) {
        const double exact=(a==4 || b==4) ? (a==b?1./30:1./80) :
            (1+(xyz[a][0]==xyz[b][0]))*(1+(xyz[a][1]==xyz[b][1]))/180.;
        check(g.mass(a,b),exact,1.e-14,"Pyramid consistent mass");
    }
    constexpr double E=80.,nu=.3,strain=.03;
    P::State<double> d{};
    for(int a=0;a<5;++a) for(int i=0;i<3;++i)
        d[P::dof(a,i)]=strain*xyz[a][i]*(i==2?1.:-nu);
    const auto e=solid_element(g,{E,nu,1.},d,{},{});
    check(e.strain_energy,E*strain*strain/6,2.e-13,"Pyramid strain energy");
    check(e.residual[P::dof(4,2)],E*strain/3,3.e-13,"Pyramid axial apex force");
}

template<class T>
void derivatives(const std::array<Point,T::nodes>& xyz)
{
    using L=NodalLayout<T,3>;
    using State=typename L::template State<double>;
    const auto geometry=make_solid_geometry<T>(xyz);
    State x{},dn{},vn{};
    for(int i=0;i<L::dofs;++i) {
        x[i]=.03*std::sin(1.3*i); dn[i]=.01*std::cos(i); vn[i]=.2*std::sin(i);
    }
    SolidCoefficients fibers;
    fibers.fiber={.6,.8,0}; fibers.sheet={.6,-.8,0};
    fibers.a4=8; fibers.a6=11; fibers.b4=1.2; fibers.b6=1.5; fibers.kappa=.12;
    fibers.volume=VolumeLaw::m94;
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::hgo})
        for(double dt:{0.,.12}) {
            const SolidParameters p{83.,.31,1.82,dt,law,.053,law==SolidLaw::hgo?&fibers:nullptr};
            const auto base=solid_element(geometry,p,x,dn,vn);
            const auto lite=solid_element(geometry,p,x,dn,vn,false);
            if(base.residual!=lite.residual||base.strain_energy!=lite.strain_energy||
               base.kinetic_energy!=lite.kinetic_energy||lite.tangent!=typename L::template Matrix<double>{})
                throw std::runtime_error("Residual-only evaluation mismatch");
            for(int j=0;j<L::dofs;++j) {
                constexpr double eps=1.e-6;
                auto xp=x,xm=x;
                xp[j]+=eps; xm[j]-=eps;
                const auto plus=solid_element(geometry,p,xp,dn,vn,false);
                const auto minus=solid_element(geometry,p,xm,dn,vn,false);
                if(dt==0) check((plus.strain_energy-minus.strain_energy)/(2*eps),base.residual[j],
                                2.e-8,"Static energy derivative");
                for(int i=0;i<L::dofs;++i) {
                    const double t=base.tangent[L::matrix(i,j)];
                    check(t,base.tangent[L::matrix(j,i)],3.e-13,"Tangent symmetry");
                    check((plus.residual[i]-minus.residual[i])/(2*eps),t,2.e-8,"Stage tangent");
                }
            }
        }
}

void corner_inversion()
{
    // det(J) = 1 - 1.01*s*t stays positive at every Gauss point but fails at (1,1,1).
    auto xyz=cube;
    xyz[6][0]-=1.01;
    bool rejected=false;
    try { (void)HexSolidGeometry(xyz); } catch(const std::runtime_error&) { rejected=true; }
    if(!rejected) throw std::runtime_error("Accepted a corner-inverted reference map");
    State d{};
    d[L::dof(6)]=-1.01;
    for(bool tangent:{true,false}) {
        rejected=false;
        try { (void)solid_element(HexSolidGeometry(cube),{100,.3,1,0,SolidLaw::neo_hookean},d,{},{},tangent); }
        catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Accepted a corner-inverted trial deformation");
    }
}
} // namespace

int main() {
    try {
        patch(); prism_patch(); pyramid_patch(); corner_inversion();
        auto xyz=cube;
        xyz[6]={1.1,1.05,.93};
        xyz[3]={-.06,.94,.03};
        derivatives<Hex8Topology>(xyz);
        derivatives<Prism6Topology>({{{0,0,0},{1,0,0},{0,1,0},{0,0,.91},{1,.1,1},{.1,1,1.05}}});
        derivatives<Pyramid5Topology>({{{0,0,0},{1,0,0},{1.08,1,.03},{0,1,0},{.56,.43,1.05}}});
        derivatives<Tet4Topology>({{{0,0,0},{1,0,0},{0,1,0},{.05,.1,.93}}});
        std::cout<<"Solid volume patches, mass, tangents and geometry guards passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
    return 0;
}
