/** @file Closed-form Q1 fluid checks and independent differences of all 32 columns. */
#include "eonsim/hex_fluid_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim;
using Flow=Hex8Flow;
using State=Flow::State<double>;

void check(double actual,double expected,const char* label,double tolerance=3e-13) {
    if(!(std::abs(actual-expected)<=tolerance*(1+std::abs(expected)))) {
        std::cerr<<label<<": got "<<actual<<", expected "<<expected<<'\n';
        throw std::runtime_error(label);
    }
}

void check_patch(const HexFluidGeometry& g) {
    State v{};
    const FluidParameters p{1.2,.7,0,.31,false,.21};
    for(int a=0;a<8;++a) {
        const auto& x=g.coordinates[a];
        v[Flow::dof(a,0)]=.8*x[1]+.4;
        v[Flow::dof(a,1)]=-.8*x[0];
    }
    const auto rigid=hex_fluid_element(g,p,v,{});
    for(double r:rigid.residual)check(r,0,"rigid rotation on warped cell");
    // Work of uniform shear and isotropic dilation checks both symmetric stress
    // and the divergence penalty without reusing the mapped basis in the oracle.
    for(bool shear:{true,false}) {
        for(int a=0;a<8;++a)for(int i=0;i<3;++i)
            v[Flow::dof(a,i)]=shear?(i==0?g.coordinates[a][1]:0.):g.coordinates[a][i];
        const auto e=hex_fluid_element(g,p,v,{});
        double work=0,flux=0;
        for(int i=0;i<Flow::dofs;++i) {
            work+=e.residual[i]*v[i];
            if(Flow::component(i)==Flow::pressure)flux+=e.residual[i];
            double action=0;
            for(int j=0;j<Flow::dofs;++j)action+=e.tangent[Flow::matrix(i,j)]*v[j];
            check(action,e.residual[i],"linear Stokes action");
        }
        check(work,g.volume*(shear?p.viscosity:6*p.viscosity+9*p.grad_div_viscosity),"viscous work");
        check(flux,shear?0.:3*g.volume,"integrated divergence");
    }
}

void check_stabilization(const HexFluidGeometry& cube) {
    // On the unit cube u=(xy,0,0), p=0 gives strong momentum (rho*x*y^2,-mu,0).
    // Its y component comes solely from grad(div u). Integrate the stabilization
    // increment exactly using one-dimensional polynomial moments.
    const double rho=1.7,mu=.29,tau=.13;
    State v{};
    for(int a=0;a<8;++a)v[Flow::dof(a,0)]=cube.coordinates[a][0]*cube.coordinates[a][1];
    const auto base=hex_fluid_element(cube,{rho,mu,0,0,true},v,{});
    const auto stabilized=hex_fluid_element(cube,{rho,mu,0,tau,true},v,{});
    for(int a=0;a<8;++a) {
        const double sx=cube.coordinates[a][0]?1.:-1.;
        const bool high=cube.coordinates[a][1]!=0;
        const double sy=high?1.:-1.;
        const double y1=high?1./3:1./6,y2=high?1./4:1./12,y3=high?1./5:1./20;
        const std::array<double,4> expected{{rho*rho*sx*y3/6,-rho*mu*sx*y1/4,0,
                                            rho*sx*y2/4-mu*sy/4}};
        for(int c=0;c<4;++c) {
            const int row=Flow::dof(a,c);
            check(stabilized.residual[row]-base.residual[row],tau*expected[c],"SUPG/PSPG moment");
        }
    }
}

void check_mapped_viscosity() {
    // x=r, y=s+b*r*t, z=t+a*r has unit Jacobian. For u=(s,0,0) the physical
    // polynomial s=y-b*x*z+a*b*x^2 gives div(2 eps(u))=(4ab,0,-b). The pressure
    // below cancels it pointwise, including the inverse-map Hessian term.
    auto xyz=cell_topology3d(8).reference;
    const double a=.36,b=.22,mu=.73;
    State v{};
    for(int n=0;n<8;++n) {
        auto& x=xyz[n];
        v[Flow::dof(n,0)]=x[1];
        x[1]+=b*x[0]*x[2];
        x[2]+=a*x[0];
        v[Flow::dof(n,Flow::pressure)]=mu*b*(4*a*x[0]-x[2]);
    }
    const auto g=make_hex_fluid_geometry(xyz);
    check(g.volume,1,"mapped volume");
    const auto stable=hex_fluid_element(g,{1.,mu,0,.52,false},v,{});
    const auto weak=hex_fluid_element(g,{1.,mu,0,0,false},v,{});
    for(int n=0;n<8;++n) {
        const int row=Flow::dof(n,Flow::pressure);
        check(stable.residual[row],weak.residual[row],"mapped PSPG strong balance");
    }
}

void check_newton(const HexFluidGeometry& g,const FluidParameters& p) {
    State x{},old{};
    for(int i=0;i<Flow::dofs;++i) {
        x[i]=.37*std::sin(.2+i);
        old[i]=.23*std::cos(2*i+.8);
    }
    const auto full=hex_fluid_element(g,p,x,old);
    const auto only=hex_fluid_element(g,p,x,old,false);
    for(double entry:only.tangent)check(entry,0,"residual-only tangent",0.);
    for(int i=0;i<Flow::dofs;++i)check(only.residual[i],full.residual[i],"residual-only mismatch");
    const double h=5e-6;
    for(int j=0;j<Flow::dofs;++j) {
        auto plus=x,minus=x;
        plus[j]+=h;
        minus[j]-=h;
        const auto rp=hex_fluid_element(g,p,plus,old,false);
        const auto rm=hex_fluid_element(g,p,minus,old,false);
        for(int i=0;i<Flow::dofs;++i)check(full.tangent[Flow::matrix(i,j)],
            (rp.residual[i]-rm.residual[i])/(2*h),"Hex8 Newton column",2e-9);
    }
}
} // namespace

int main() {
    using namespace eonsim;
    auto xyz=cell_topology3d(8).reference;
    const auto unit=make_hex_fluid_geometry(xyz);
    check(unit.volume,1,"unit volume");
    auto stretched=xyz;
    // J = [[2,1,0],[0,1,0],[0,0,4]], determinant 8.
    for(auto& x:stretched) { x[0]=2*x[0]+x[1]; x[2]*=4; }
    const auto brick=make_hex_fluid_geometry(stretched);
    check(brick.volume,8,"brick volume");
    check(brick.metric[0][0],.25,"metric xx");
    check(brick.metric[1][1],1.25,"metric yy");
    check(brick.metric[2][2],.0625,"metric zz");
    check(brick.metric[0][1],-.25,"metric xy");
    check_stabilization(unit);
    check_mapped_viscosity();
    xyz[2]={1.09,.97,.14};
    xyz[5]={.94,-.04,1.12};
    xyz[6]={1.15,1.09,.88};
    const auto warped=make_hex_fluid_geometry(xyz);
    check_patch(warped);
    check_newton(warped,{1.1,.26,0,.15,false,.18});
    check_newton(warped,{1.2,.31,0,.09,true});
    check_newton(warped,{1.3,.43,.17,.11,true,.07});

    xyz[6]=xyz[0];
    try {
        (void)make_hex_fluid_geometry(xyz);
    } catch(const std::runtime_error&) {
        std::cout<<"Hex8 mapped viscous balance, patches, SUPG/PSPG, Newton and geometry passed\n";
        return 0;
    }
    throw std::runtime_error("Folded Hex8 accepted");
}
