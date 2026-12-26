#include "eonsim/heat_mass3d_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using namespace eonsim;
void close(double got,double expected,const char* name) {
    if(!std::isfinite(got)||std::abs(got-expected)>2e-12*std::max(1.,std::abs(expected)))
        throw std::runtime_error(std::string(name)+" expected "+std::to_string(expected)+" got "+std::to_string(got));
}

HeatMass3DConfig parameters() {
    HeatMass3DConfig c;
    c.heat_capacity=3;c.conductivity=2;c.diffusivity=.2;
    c.velocity={.4,-.1,.3};
    c.rate=1.2;c.equilibrium_slope=.17;c.heat_release=4;c.equilibrium_offset=.8;
    c.transient=true;c.dt=.25;
    return c;
}

void check_tet_matrix() {
    const auto c=parameters();
    const auto e=heat_mass_volume(c,cell_topology3d(4).reference,4,{});
    const Point grad[4]={{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
    // Closed-form moments on the unit simplex separate advection orientation,
    // both cross derivatives and the off-diagonal consistent mass entries.
    for(int i=0;i<4;++i) {
        close(e.rhs[2*i],-c.heat_release*c.rate*c.equilibrium_offset/24,"heat offset");
        close(e.rhs[2*i+1],c.rate*c.equilibrium_offset/24,"concentration offset");
        for(int j=0;j<4;++j) {
            const double m=(i==j?2.:1.)/120;
            const double d=volume_dot(grad[i],grad[j])/6;
            const double a=volume_dot(c.velocity,grad[j])/24+m/c.dt;
            const int k=16*i+2*j;
            close(e.mass[i*4+j],m,"mass");
            close(e.matrix[k],c.heat_capacity*a+c.conductivity*d+c.heat_release*c.rate*c.equilibrium_slope*m,"TT");
            close(e.matrix[k+1],-c.heat_release*c.rate*m,"TC");
            close(e.matrix[k+8],-c.rate*c.equilibrium_slope*m,"CT");
            close(e.matrix[k+9],a+c.diffusivity*d+c.rate*m,"CC");
        }
    }
}

void check_affine(int n,bool transient) {
    const auto& cell=cell_topology3d(n);
    const auto& xyz=cell.reference;
    auto c=parameters();
    c.transient=transient;
    ScalarFunction3D t,y,t_old,y_old;
    t.polynomial={2,.4,.7,-.2};
    y.polynomial={1,-.3,.5,.2};
    t_old.polynomial={1.8,.6,-.1,.3};
    y_old.polynomial={.9,.1,.2,-.1};
    const double inv_dt=transient?1/c.dt:0;
    for(int j=0;j<4;++j) {
        const double r=c.rate*(y.polynomial[j]-c.equilibrium_slope*t.polynomial[j]-(j==0?c.equilibrium_offset:0));
        c.heat_source.polynomial[j]=c.heat_capacity*(t.polynomial[j]-t_old.polynomial[j])*inv_dt-c.heat_release*r;
        c.mass_source.polynomial[j]=(y.polynomial[j]-y_old.polynomial[j])*inv_dt+r;
    }
    c.heat_source.polynomial[0]+=c.heat_capacity*volume_dot(c.velocity,t.gradient({}));
    c.mass_source.polynomial[0]+=volume_dot(c.velocity,y.gradient({}));
    std::array<double,16> exact{},previous{};
    for(int i=0;i<n;++i) {
        exact[2*i]=t.evaluate(xyz[i]);exact[2*i+1]=y.evaluate(xyz[i]);
        previous[2*i]=t_old.evaluate(xyz[i]);previous[2*i+1]=y_old.evaluate(xyz[i]);
    }
    auto e=heat_mass_volume(c,xyz,n,previous);
    auto cached=heat_mass_volume(c,xyz,n,{});
    if(transient)add_heat_mass_history(c,n,previous,cached.mass,cached.rhs);
    double volume=0;
    for(int i=0;i<n*n;++i)volume+=e.mass[i];
    close(volume,n==4?1./6:n==5?1./3:n==6?.5:1.,"physical volume");
    for(int i=0;i<2*n;++i)close(cached.rhs[i],e.rhs[i],"cached RHS");
    for(int face=0;face<cell.faces;++face) {
        // These reference faces are planar. Determine the outward normal
        // from the cyclic node ordering, independently of the trace map.
        const auto& ids=cell.face_nodes[face];
        Point a{},b{},normal{};
        for(int d=0;d<3;++d) {
            a[d]=xyz[ids[1]][d]-xyz[ids[0]][d];
            b[d]=xyz[ids[2]][d]-xyz[ids[0]][d];
        }
        for(int d=0;d<3;++d)normal[d]=a[(d+1)%3]*b[(d+2)%3]-a[(d+2)%3]*b[(d+1)%3];
        const double length=std::sqrt(volume_dot(normal,normal));
        for(double& v:normal)v/=length;
        for(int component=0;component<2;++component) {
            const auto& field=component?y:t;
            const double flux=(component?c.diffusivity:c.conductivity)*volume_dot(normal,field.gradient({}));
            ScalarBoundary3D bc;
            if((face+component)%2) {
                bc.type=ScalarBoundary3D::Type::robin;bc.coefficient=2.3;
                bc.value=field;bc.value.polynomial[0]+=flux/bc.coefficient;
            } else {
                bc.type=ScalarBoundary3D::Type::neumann;bc.value.polynomial[0]=flux;
            }
            add_heat_mass_boundary(e,xyz,n,face,component,bc);
        }
    }
    for(int i=0;i<2*n;++i) {
        double residual=-e.rhs[i];
        for(int j=0;j<2*n;++j)residual+=e.matrix[i*2*n+j]*exact[j];
        close(residual,0,"affine patch residual");
    }
}

void check_closed_cell(int n) {
    const auto& xyz=cell_topology3d(n).reference;
    auto c=parameters();
    c.velocity={};
    std::array<double,16> state{};
    for(int i=0;i<2*n;++i)state[i]=.5+.02*i*i;
    const auto e=heat_mass_volume(c,xyz,n,state);
    double balance=0;
    for(int i=0;i<2*n;++i) {
        double residual=-e.rhs[i];
        for(int j=0;j<2*n;++j)residual+=e.matrix[i*2*n+j]*state[j];
        balance+=(i%2?c.heat_release:1)*residual;
    }
    close(balance,0,"closed-cell heat plus stored chemical energy");
}

template<class Operation> void must_fail(Operation op) {
    try { op(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Invalid heat/mass input accepted");
}
void check_invalid() {
    auto c=parameters();
    const auto& x=cell_topology3d(4).reference;
    auto e=heat_mass_volume(c,x,4,{});
    ScalarBoundary3D bc;bc.type=ScalarBoundary3D::Type::robin;
    must_fail([&]{add_heat_mass_boundary(e,x,4,1,0,bc);});
    bc.coefficient=1;
    must_fail([&]{add_heat_mass_boundary(e,x,4,1,2,bc);});
    c.dt=0;
    must_fail([&]{heat_mass_volume(c,x,4,{});});
    c.transient=false;c.heat_source.polynomial[1]=std::numeric_limits<double>::infinity();
    must_fail([&]{heat_mass_volume(c,x,4,{});});
}
} // namespace

int main() {
    try {
        check_tet_matrix();
        for(int n:{4,5,6,8}) {
            check_affine(n,false);check_affine(n,true);check_closed_cell(n);
        }
        check_invalid();
        std::cout<<"Heat/mass volume, trace, history and conservation checks passed\n";
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
