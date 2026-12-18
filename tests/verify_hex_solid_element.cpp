/** @file Hex8 solid: analytic patch, mapped mass, tangents and inversion guards. */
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

void derivatives()
{
    auto xyz=cube;
    xyz[6]={1.1,1.05,.93};
    xyz[3]={-.06,.94,.03};
    const HexSolidGeometry geometry(xyz);
    State x{},dn{},vn{};
    for(int i=0;i<L::dofs;++i) {
        x[i]=.03*std::sin(1.3*i); dn[i]=.01*std::cos(i); vn[i]=.2*std::sin(i);
    }
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94})
        for(double dt:{0.,.12}) {
            const SolidParameters p{83.,.31,1.82,dt,law,.053};
            const auto base=solid_element(geometry,p,x,dn,vn);
            const auto lite=solid_element(geometry,p,x,dn,vn,false);
            if(base.residual!=lite.residual||base.strain_energy!=lite.strain_energy||
               base.kinetic_energy!=lite.kinetic_energy||lite.tangent!=L::Matrix<double>{})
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
        patch(); derivatives(); corner_inversion();
        std::cout<<"Hex8 solid patch, mass, tangent and geometry guards passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
    return 0;
}
