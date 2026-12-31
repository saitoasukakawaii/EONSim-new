#include "eonsim/vem_flow3d_wall.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void near(double a,double b,const char* what) {
    if(!(std::abs(a-b)<=2e-12*(1+std::abs(b)))) throw std::runtime_error(what);
}
double dot(const Vector& a,const Vector& b) {
    if(a.size()!=b.size()) throw std::runtime_error("wall vector length");
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
double form(const Vector& a,const Vector& u) {
    const auto n=u.size();
    if(a.size()!=n*n) throw std::runtime_error("wall matrix size");
    double value=0;
    for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<n;++j) {
        near(a[i*n+j],a[j*n+i],"wall matrix symmetry");
        value+=a[i*n+j]*u[i]*u[j];
    }
    return value;
}

void polynomial() {
    const Vector single={0,0,0,1,1,1};
    const auto b=membrane(3,5,Vector(9,1),single,single);
    near(b.size,1,"Bernstein size");
    near(b.basis(.2,.7)[0],4*.2*.8*.7*.3,"Bernstein function");
    near(b.mass[0],3*4./225,"Bernstein mass");
    near(b.stiffness[0],5*16./45,"Bernstein stiffness");

    // The quadratic blossom of 4x(1-x) at the two consecutive knots.
    const Vector x={0,0,0,.27,.27,.63,1,1,1}, y={0,0,0,.4,1,1,1};
    const auto wall=membrane(2,3,Vector(24,1),x,y);
    auto coefficient=[](double a,double b) { return 2*(a+b)-4*a*b; };
    Vector u;
    for(std::size_t j=1;j+4<y.size();++j)
        for(std::size_t i=1;i+4<x.size();++i)
            u.push_back(coefficient(x[i+1],x[i+2])*coefficient(y[j+1],y[j+2]));
    near(wall.size,8,"multi-span size");
    for(double a:{0.,.1,.27,.37,.63,.82,1.}) for(double b0:{0.,.15,.4,.76,1.})
        near(dot(u,wall.basis(a,b0)),16*a*(1-a)*b0*(1-b0),"multi-span reproduction");
    near(form(wall.mass,u),2*64./225,"polynomial mass");
    near(form(wall.stiffness,u),3*256./45,"polynomial stiffness");
}

void rational() {
    const auto w=membrane(1,1);
    near(w.size,4,"default control count");
    const Vector ones(4,1);
    for(double x:{0.,.31,.5,.88,1.}) for(double y:{0.,.14,.5,.72,1.}) {
        const auto a=w.basis(x,y);
        const double f=16*x*(1-x)*y*(1-y);
        near(dot(a,ones),1.125*f/(1+.125*f),"rational denominator");
        if(x==0||x==1||y==0||y==1) near(dot(a,a),0,"fixed perimeter");
    }
    // Independent integrals of the rational field above. Expand
    // (1+f/8)^(-2) for mass and (1+f/8)^(-4) for gradient squared.
    // I_n=int_0^1 (4x(1-x))^n dx, and (4-8x)^2=16*(1-4x(1-x)).
    double integral[27]={1},mass=0,stiffness=0,power=1;
    for(int n=1;n<27;++n) integral[n]=integral[n-1]*(2*n)/(2*n+1);
    for(int n=0;n<25;++n) {
        mass+=power*(n+1)*integral[n+2]*integral[n+2];
        stiffness+=power*((n+1)*(n+2)*(n+3)/6)*32*(integral[n]-integral[n+1])*integral[n+2];
        power*=-.125;
    }
    near(form(w.mass,ones),1.125*1.125*mass,"rational mass");
    near(form(w.stiffness,ones),1.125*1.125*stiffness,"rational stiffness");

    Vector weights(16,1);
    weights[5]=2; weights[6]=.75; weights[9]=1.5;
    const auto nonuniform=membrane(1,1,weights);
    const auto center=nonuniform.basis(.5,.5);
    for(int i=0;i<4;++i) near(center[i],weights[5+4*(i/2)+i%2]/5.25,"weight order");
    for(auto& a:weights) a*=7;
    const auto scaled=membrane(1,1,weights);
    for(int i=0;i<16;++i) {
        near(nonuniform.mass[i],scaled.mass[i],"common weight factor in mass");
        near(nonuniform.stiffness[i],scaled.stiffness[i],"common weight factor in stiffness");
    }
    // Interface velocity R v and generalized nodal forces R^T t are work duals.
    const Vector velocity={.2,-.4,.3,.1}, force={-.7,.9,1.1};
    const Point nodes[]={{.33,.4,1},{.9,.25,1},{.67,.78,1}};
    Vector load(4);
    double power_f=0;
    for(int j=0;j<3;++j) {
        const auto row=nonuniform.basis(nodes[j][0],nodes[j][1]);
        power_f+=dot(row,velocity)*force[j];
        for(int i=0;i<4;++i) load[i]+=row[i]*force[j];
    }
    near(power_f,dot(velocity,load),"interface power");
}

template<class F> void reject(const F& f) {
    try { f(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("invalid membrane input accepted");
}
} // namespace

int main() {
    try {
        polynomial();
        rational();
        reject([]{ membrane(0,1); });
        reject([]{ membrane(1,-1); });
        reject([]{ membrane(1,1,Vector(15,1)); });
        reject([]{ membrane(1,1,Vector(16,0)); });
        reject([]{ membrane(1,1,{},Vector{0,0,0,.3,.3,.3,1,1,1}); });
        reject([]{ membrane(1,1,{},Vector{0,0,0,.8,.2,1,1,1}); });
        reject([]{ membrane(1,1).basis(1.1,0); });
        reject([]{ membrane(1,1).basis(0,std::numeric_limits<double>::quiet_NaN()); });
        std::cout<<"VEM 3D membrane: polynomial, rational, power, input checks passed\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
