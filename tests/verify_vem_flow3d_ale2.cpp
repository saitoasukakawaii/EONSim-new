#include "eonsim/vem_flow3d_ale2.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void check(double a,double b,const char* why) {
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>3e-10*(1+std::abs(b))) {
        std::cerr<<why<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error("P2 ALE verification failed");
    }
}
template<class F> void rejects(F f) {
    try { f(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Invalid P2 ALE data accepted");
}
double dot(const Vector& a,const Vector& b) {
    if(a.size()!=b.size()) throw std::runtime_error("P2 ALE output size");
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
constexpr double dt=.125;
const Point shift{-.25,.125,.0625};

void verify(const Element& old,const Element& now,bool translation) {
    const auto a=quadratic(old),b=quadratic(now);
    const auto t=transport2(now);
    const auto m=mesh_transport2(old,now,a,b,t,dt);
    Vector u(a.nv),v(a.nv),w(a.nv),sum(a.nv),constant(a.nv);
    for(std::size_t i=0;i<a.nv;++i) {
        u[i]=std::sin(.21*i);
        v[i]=std::cos(.47*i);
        w[i]=std::cos(1+.39*i);
        sum[i]=u[i]+v[i];
    }
    check(dot(w,t.advect(b,u,v)),dot(v,t.advect_transpose(b,u,w)),"transpose of advection");
    // Cross identity, also involving all three interior test and trial rows.
    const auto av=m.apply(a,b,t,v),au=m.apply(a,b,t,u);
    const double mixed=.5*(m.boundary(sum)-m.boundary(u)-m.boundary(v));
    check(dot(u,av)+dot(v,au)+mixed,(dot(u,b.mass(v))-dot(u,a.mass(v)))/dt,
          "discrete mesh integration by parts");
    for(int d=0;d<3;++d) {
        constant.assign(a.nv,0);
        for(std::size_t i=0;i<b.nodes.size();++i) constant[3*i+d]=1;
        check(m.boundary(constant),(now.volume-old.volume)/dt,"geometric conservation");
        for(double x:m.apply(a,b,t,constant)) check(x,0,"constant mesh transport");
    }
    if(translation) {
        // Test all quadratic monomials, not just solenoidal ones, in a
        // moving frame. For x_i x_j the analytical transport is
        // -(shift_i x_j+shift_j x_i)/dt, integrated against each test.
        for(int i=0;i<3;++i) for(int j=i;j<3;++j) for(int d=0;d<3;++d) {
            Vector z(b.nv);
            for(std::size_t k=0;k<b.nodes.size();++k)
                z[3*k+d]=b.nodes[k][i]*b.nodes[k][j];
            for(int r=0;r<3;++r) {
                const auto h=b.pressure_mass.begin()+4*(1+r)+1;
                z[z.size()-3+r]=b.h*b.h/b.volume*((d==i)*h[j]+(d==j)*h[i]);
            }
            const auto expected=t.load(b,[=](Point x) {
                Point f{};
                f[d]=-(shift[i]*x[j]+shift[j]*x[i])/dt;
                return f;
            });
            const auto actual=m.apply(a,b,t,z);
            for(std::size_t k=0;k<z.size();++k) check(actual[k],expected[k],"quadratic translation");
        }
    }
    rejects([&]{mesh_transport2(old,now,a,b,t,0);});
    rejects([&]{m.apply(a,b,t,{});});
    if(old.nodes!=now.nodes) {
        rejects([&]{mesh_transport2(old,now,b,a,t,dt);});
        rejects([&]{m.apply(b,a,t,u);});
    }
    u[0]=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{m.boundary(u);});
    rejects([&]{m.apply(a,b,t,u);});
}

void quintic_flux() {
    std::vector<Point> x{{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const std::vector<Face> cells{{0,1,2},{1,2,3},{2,3,0},{3,0,1}};
    const auto old=element(x,cells);
    x[1][0]+=dt;
    const auto now=element(x,cells);
    const auto a=quadratic(old),b=quadratic(now);
    const auto m=mesh_transport2(old,now,a,b,transport2(now),dt);
    Vector z(a.nv);
    for(std::size_t k=0;k<a.nodes.size();++k) z[3*k+1]=a.nodes[k][0]*a.nodes[k][0];
    // Unit tetrahedron stretched along x. The reference flux is x^5 n_x,
    // with integral 5 * integral x^4 = 5 * 4! / 7! = 1/42.
    check(m.boundary(z),1./42,"quintic swept trace moment");
}
} // namespace

int main() {
    try {
        quintic_flux();
        std::vector<Point> x{{0,0,0},{2,0,0},{2,1,0},{0,1,0},{0,0,1},{2,0,1},{2,1,1.2},{0,1,1}};
        const std::vector<Face> f{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
        const auto old=element(x,f);
        verify(old,old,false);
        for(auto& p:x) for(int d=0;d<3;++d) p[d]+=shift[d];
        verify(old,element(x,f),true);
        x[1][0]+=.2;
        x[6][1]-=.17;
        x[4][2]-=.08;
        verify(old,element(x,f),false);
        std::cout<<"P2 ALE mesh work, swept flux, translation and deformed fan checks passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
