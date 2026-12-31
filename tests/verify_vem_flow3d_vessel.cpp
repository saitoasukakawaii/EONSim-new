#include "eonsim/vem_flow3d_vessel.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
constexpr double pi=3.14159265358979323846;

void check(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}
void near(double a,double b,const char* what,double tol=2e-12) {
    check(std::abs(a-b)<=tol*(1+std::abs(b)),what);
}
template<class F> void reject(F work) {
    try { work(); } catch(const std::runtime_error&) {return;}
    throw std::runtime_error("Invalid vessel input or inverted geometry accepted");
}
double dot(const Vector& a,const Vector& b) {
    check(a.size()==b.size(),"Mismatched vector size");
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
Vector shift(Vector u,const Vector& v,double scale) {
    for(std::size_t i=0;i<u.size();++i) u[i]+=scale*v[i];
    return u;
}

Vector column(int d,double value) {
    Vector u(48);
    for(int i=0;i<16;++i) u[3*i+d]=value;
    return u;
}
Vector expansion(double inner,double outer,bool twist=false) {
    constexpr int x[]={1,1,0,-1,-1,-1,0,1},y[]={0,1,1,1,0,-1,-1,-1};
    Vector u(48);
    for(int j=0;j<16;++j) {
        const double r=j<8?inner:outer;
        u[3*j]=r*(twist?-y[j%8]:x[j%8]);
        u[3*j+1]=r*(twist?x[j%8]:y[j%8]);
    }
    return u;
}

void traces(const Vessel& v) {
    check(v.size==48,"Expected 48 free vessel controls");
    const auto xy=expansion(v.radius,0);
    for(int i=0;i<=64;++i) for(double t:{0.,.23,.5,.88,1.}) {
        const double a=i*pi/32;
        Point p{v.radius*std::cos(a),v.radius*std::sin(a),t*v.length};
        for(int d=0;d<3;++d) {
            const auto row=v.trace(p,d);
            near(dot(row,column(d,1)),2*t*(1-t),"Axial trace or clamping");
            if(d<2) near(dot(row,xy),p[d]*2*t*(1-t),"Rational circle inverse");
            for(int j=0;j<v.size;++j)
                if(j>=24||j%3!=d) near(row[j],0,"Outer layer or component leaked");
        }
    }
    const double r=v.radius/std::sqrt(2.);
    const auto mid=v.trace({r,r,v.length/2},2);
    near(mid[5],.5*(std::sqrt(2.)-1),"Rational midpoint weight");
    const auto seam=v.trace({v.radius,0,v.length/2},0);
    near(seam[0],.5,"Seam control ownership");
    near(dot(seam,seam),.25,"Seam duplication");
}

void exact(const Vessel& v,double thickness,double rho,double mu,double lambda) {
    const double r=v.radius,b=r+thickness,L=v.length;
    const double volume=pi*(2*r+thickness)*thickness*L;
    const double z2=2./15,dz2=4/(3*L*L),r2=(r*r+b*b)/2;
    const Vector zero(v.size),x=column(0,1),z=column(2,1);
    near(v.energy(zero),0,"Reference energy");
    const auto rest=v.force(zero);
    near(dot(rest,rest),0,"Reference force");
    near(dot(x,v.mass(x)),rho*volume*z2,"Reference mass");
    Vector outer=x;
    std::fill_n(outer.begin(),24,0.);
    near(dot(outer,v.mass(outer)),rho*volume*z2*(r/3+thickness/4)/(r+thickness/2),
         "Through-thickness mass");
    // x displacement b(z)=2(z/L)(1-z/L) produces pure shear with J=1.
    near(v.energy(x),.5*mu*volume*dz2,"Exact finite shear energy");
    near(dot(x,v.force(x)),mu*volume*dz2,"Exact finite shear force");
    near(dot(x,v.tangent(x,x)),mu*volume*dz2,"Exact finite shear tangent");
    near(dot(z,v.tangent(zero,z)),(lambda+2*mu)*volume*dz2,"Axial stiffness");
    const auto radial=expansion(r,b),twist=expansion(r,b,true);
    near(dot(radial,v.mass(radial)),rho*volume*r2*z2,"Radial inertia");
    near(dot(radial,v.tangent(zero,radial)),volume*(4*(mu+lambda)*z2+mu*r2*dz2),
         "Linearized radial stiffness");
    near(dot(twist,v.tangent(zero,twist)),mu*volume*r2*dz2,"Torsional stiffness");
    near(v.energy(column(0,1e-10))*1e20,.5*mu*volume*dz2,"Small shear energy",1e-9);
}

void diagonal(const Vessel& v,const Vector& u) {
    constexpr double dt1=.002,dt2=.48;
    const auto d1=v.diagonal(u,dt1),d2=v.diagonal(u,dt2);
    check(int(d1.size())==v.size&&int(d2.size())==v.size,"Invalid diagonal size");
    Vector e(v.size);
    for(int i=0;i<v.size;++i) {
        e[i]=1;
        const double m=v.mass(e)[i],k=v.tangent(u,e)[i];
        near(d1[i],m/dt1+dt1*k,"Vessel diagonal with small time step",1e-13);
        near(d2[i],m/dt2+dt2*k,"Vessel diagonal with large time step",1e-13);
        e[i]=0;
    }
}

void derivatives(const Vessel& v) {
    Vector u(v.size),a(v.size),b(v.size);
    for(int i=0;i<v.size;++i) {
        u[i]=.011*std::sin(.73*i);
        a[i]=.21*std::cos(1.31*i+.13);
        b[i]=.44*std::sin(2.17*i+.1);
    }
    diagonal(v,Vector(v.size));
    diagonal(v,u);
    constexpr double eps=1e-6;
    const auto up=shift(u,a,eps),um=shift(u,a,-eps);
    const double slope=(v.energy(up)-v.energy(um))/(2*eps);
    near(slope,dot(a,v.force(u)),"Internal force is not the energy gradient",2e-8);
    const auto ka=v.tangent(u,a),kb=v.tangent(u,b);
    const auto plus=v.force(up),minus=v.force(um);
    double err2=0;
    for(int i=0;i<v.size;++i) {
        const double e=ka[i]-(plus[i]-minus[i])/(2*eps);
        err2+=e*e;
    }
    const auto error=std::sqrt(err2/dot(ka,ka));
    check(error<1e-8,"Inconsistent directional tangent");
    near(dot(a,kb),dot(b,ka),"Tangent symmetry");
    near(dot(a,v.mass(b)),dot(b,v.mass(a)),"Mass symmetry");
    check(dot(a,v.mass(a))>0,"Mass positivity");
    std::cout<<"Vessel tangent relative error="<<error<<'\n';
}
} // namespace

int main() {
    try {
        constexpr double r=1.1,h=.24,L=3.7,rho=1.3,mu=2.1,lambda=5.2;
        const auto v=vessel(r,h,L,rho,mu,lambda);
        traces(v);
        exact(v,h,rho,mu,lambda);
        derivatives(v);

        // These folds occur at an end section and between axial Gauss
        // points, respectively. Both have positive J at every sample.
        reject([&]{ v.energy(column(2,.501*L)); });
        const auto bad=expansion(0,-2.01*h);
        reject([&]{ v.force(bad); });
        reject([&]{ v.tangent(bad,column(0,1)); });
        reject([&]{ v.diagonal(bad,.01); });
        reject([&]{ v.diagonal(Vector(47),.01); });
        reject([&]{ v.diagonal(Vector(48),0); });
        reject([&]{ v.diagonal(Vector(48),-1); });
        reject([&]{ v.diagonal(Vector(48),std::numeric_limits<double>::infinity()); });
        // Mixed Bernstein coefficients can still define an admissible map.
        check(v.energy(expansion(0,-1.96*h))>0,"Positive compressed span rejected");
        reject([&]{ vessel(0,h,L,rho,mu,lambda); });
        reject([&]{ vessel(r,-h,L,rho,mu,lambda); });
        reject([&]{ vessel(r,h,L,rho,mu,-1); });
        reject([&]{ v.trace({0,0,0},0); });
        reject([&]{ v.trace({r,0,2*L},0); });
        reject([&]{ v.trace({r,0,0},3); });
        reject([&]{ v.force(Vector(47)); });
        reject([&]{ v.mass(column(1,std::numeric_limits<double>::infinity())); });
        reject([&]{ v.tangent(Vector(48),Vector(49)); });
        std::cout<<"Vessel traces, mass, constitutive response, diagonal and span checks passed\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
