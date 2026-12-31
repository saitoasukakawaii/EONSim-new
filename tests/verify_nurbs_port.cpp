#include "eonsim/nurbs_port.hpp"
#include "nurbs_aorta.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::iga;
using Point=std::array<double,3>;
const double pi=std::acos(-1.);
double error=0.;
void check(bool ok) { if(!ok) throw std::runtime_error("NURBS port verification failed"); }
void near(double value,double expected) {
    const auto diff=std::abs(value-expected);
    check(diff<=1.e-12*(1.+std::abs(expected)));
    error=std::max(error,diff);
}
template<class Work> void reject(Work action) {
    try { action(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid NURBS port accepted");
}

// Oblique prism, arbitrary knot origins and interval lengths. Every
// Bernstein function on the same face has the same integral.
Patch affine() {
    Patch p;
    p.degree={1,2,3};
    p.knots[0]={1.,1.,4.,4.};
    p.knots[1]={-4.,-4.,-4.,2.,2.,2.};
    p.knots[2]={0.,0.,0.,0.,.5,.5,.5,.5};
    for(int w=0;w<4;++w) for(int v=0;v<3;++v) for(int u=0;u<2;++u) {
        p.control.push_back({2*u+w/3.,u+1.5*v,.5*v+4.*w/3.});
        p.weights.push_back(1.);
    }
    return p;
}
void planar() {
    const auto p=affine();
    constexpr Point area[]={{12.,1.,-3.},{-4.,8.,1.},{1.,-2.,6.}};
    constexpr int stride[]={1,2,6};
    for(int axis=0;axis<3;++axis) for(bool upper:{false,true}) {
        const auto g=fixed_flux_weights(p,axis,upper);
        const auto n=p.shape()[axis],count=p.control.size()/n;
        check(g.size()==3*count);
        std::size_t next=0;
        for(const auto& [slot,b]:g) {
            check(slot>=next && slot%4!=3 && slot/4<p.control.size());
            check(slot/4/stride[axis]%n==(upper?n-1:0));
            near(b,(upper?1.:-1.)*area[axis][slot%4]/count);
            next=slot+1;
        }
    }
}

Patch cylinder() {
    Patch p;
    p.degree={1,2,1};
    p.knots[0]=p.knots[2]={0.,0.,1.,1.};
    p.knots[1]={0.,0.,0.,1.,1.,1.};
    for(double z:{0.,3.}) for(int j=0;j<3;++j) for(double r:{1.,2.}) {
        p.control.push_back({j==2?0.:r,j==0?0.:r,z});
        p.weights.push_back(j==1?std::sqrt(.5):1.);
    }
    return p;
}
void curved(const Patch& p) {
    Point area{};
    double flow=0.,power=0.;
    // On the outer quarter cylinder, velocity equal to position
    // gives a normal speed of 2. Check both its flow and pressure work.
    constexpr double pressure=3.5;
    for(const auto& [slot,b]:fixed_flux_weights(p,0,true)) {
        const double velocity=p.control.at(slot/4).at(slot%4);
        area[slot%4]+=b;
        flow+=b*velocity;
        power+=velocity*(-pressure*b);
    }
    near(area[0],6.); near(area[1],6.); near(area[2],0.);
    near(flow,6.*pi); near(power,-pressure*6.*pi);
    double bottom=0.;
    for(const auto& [slot,b]:fixed_flux_weights(p,2,false)) {
        check(slot%4==2);
        bottom+=b;
    }
    near(bottom,-.75*pi);
}

double arch_area() {
    double area=0.;
    for(int side=-1;side<4;++side)
        for(const auto& [slot,b]:fixed_flux_weights(aorta::volume(side),1,true)) {
            check(slot%4==2);
            area+=b;
        }
    near(area,-pi);
    return area;
}
} // namespace

int main() {
    planar();
    const auto p=cylinder();
    curved(p);
    auto refined=insert_knots(p,1,{.125,.5,.5,.8125});
    for(auto& t:refined.knots[1]) t+=1.e8;
    for(auto& w:refined.weights) w=std::ldexp(w,300);
    curved(refined);
    const double area=arch_area();
    for(int axis:{-1,3}) reject([&]{fixed_flux_weights(p,axis,false);});
    auto bad=p;
    bad.weights.pop_back();
    reject([&]{fixed_flux_weights(bad,2,true);});
    bad=p;
    for(auto& q:bad.control) q[2]=0.;
    reject([&]{fixed_flux_weights(bad,0,true);});
    bad=p;
    for(auto& q:bad.control) q[2]*=-1.;
    reject([&]{fixed_flux_weights(bad,0,true);});
    std::cout<<"Signed NURBS arch outlet z area="<<area<<" max absolute error="<<error<<'\n';
}
