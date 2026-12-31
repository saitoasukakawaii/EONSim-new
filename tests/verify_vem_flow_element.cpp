#include "eonsim/vem_flow_element.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::vem_flow;
using eonsim::VemPoint;
using Polygon = std::vector<VemPoint>;

void check(double actual,double expected,const char* label,double tol=2e-10) {
    if(!std::isfinite(actual)||!std::isfinite(expected)||std::abs(actual-expected)>tol*(1+std::abs(expected))) {
        std::cerr<<"error "<<actual-expected<<", expected "<<expected<<'\n';
        throw std::runtime_error(label);
    }
}

double dot(const Vector& x,const Vector& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}

double row(const Vector& a,std::size_t i,const Vector& x) {
    return std::inner_product(x.begin(),x.end(),a.begin()+i*x.size(),0.);
}

void patch(const Polygon& p) {
    const auto e=element(p);
    const auto n=p.size(),m=4*n+2;
    if(e.nv!=m||e.velocity.size()!=12*m||e.gradient.size()!=12*m||
       e.B.size()!=3*m||e.pressure_mass.size()!=9||e.mass.size()!=m*m||e.stiffness.size()!=m*m)
        throw std::runtime_error("Wrong VEM operator dimensions");
    Polygon x=p;
    for(auto& a:x)for(int i=0;i<2;++i)a[i]=(a[i]-e.center[i])/e.h;

    // Independent area moments by the divergence theorem. Three Gauss points
    // integrate every degree-five homogeneous monomial on a straight edge.
    double mom[6][6]{};
    const double offset=std::sqrt(.15);
    const double orientation=eonsim::vem_projection(p).counterclockwise?1:-1;
    for(std::size_t i=0;i<n;++i) {
        auto a=x[i],b=x[(i+1)%n];
        const double det=orientation*e.h*e.h*(a[0]*b[1]-a[1]*b[0]);
        for(int s=-1;s<=1;++s) {
            const double t=.5+s*offset,w=s==0?4./9:5./18;
            for(int r=0;r<=5;++r)for(int q=0;q+r<=5;++q)
                mom[r][q]+=det*w*std::pow(a[0]+t*(b[0]-a[0]),r)*
                                 std::pow(a[1]+t*(b[1]-a[1]),q)/(2+r+q);
        }
    }
    check(mom[0][0],e.area,"area");
    check(mom[1][0],0,"centroid x");
    check(mom[0][1],0,"centroid y");
    const int a[]={0,1,0,2,1,0},b[]={0,0,1,0,1,2};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        check(e.pressure_mass[3*i+j],mom[a[i]+a[j]][b[i]+b[j]],"P1 pressure mass");

    // Each column is the interpolation of a single component monomial.
    std::vector<Vector> d(12,Vector(m));
    for(int i=0;i<12;++i) {
        const int c=i/6,r=a[i%6],q=b[i%6];
        auto value=[&](double X,double Y){return std::pow(X,r)*std::pow(Y,q);};
        for(std::size_t j=0;j<n;++j) {
            auto u=x[j],v=x[(j+1)%n];
            d[i][2*j+c]=value(u[0],u[1]);
            d[i][2*(j+n)+c]=value(.5*(u[0]+v[0]),.5*(u[1]+v[1]));
        }
        double div[3]{};
        for(int k=0;k<3;++k) {
            const int power=c?q:r;
            if(power)div[k]=power*mom[r+a[k]-(c==0)][q+b[k]-(c==1)]/e.h;
            if(k)d[i][m-3+k]=e.h*div[k]/e.area;
        }
        for(int k=0;k<3;++k)check(row(e.B,k,d[i]),div[k],"divergence moment");
        for(int j=0;j<12;++j) {
            check(row(e.velocity,j,d[i]),i==j,"P2 projection");
            const int axis=(j/3)%2;
            const bool match=c==j/6&&a[j%3]==r-(axis==0)&&b[j%3]==q-(axis==1);
            check(row(e.gradient,j,d[i]),match?(axis?q:r)/e.h:0,"P1 gradient");
        }
        const auto v=e.value(d[i],p.front());
        check(v[c],value(x[0][0],x[0][1]),"point evaluation");
        check(v[1-c],0,"point evaluation cross component");
    }
    for(int i=0;i<12;++i)for(int j=0;j<12;++j) {
        double mass=0,stiffness=0;
        for(std::size_t k=0;k<m;++k) {
            mass+=d[i][k]*row(e.mass,k,d[j]);
            stiffness+=d[i][k]*row(e.stiffness,k,d[j]);
        }
        const int r=a[i%6],s=a[j%6],q=b[i%6],t=b[j%6];
        const double grad=(r&&s?r*s*mom[r+s-2][q+t]:0)+(q&&t?q*t*mom[r+s][q+t-2]:0);
        check(mass,i/6==j/6?mom[r+s][q+t]:0,"mass");
        check(stiffness,i/6==j/6?grad/(e.h*e.h):0,"viscosity");
    }
    Vector out(m);
    e.advect(d[3],d[4],out);
    // w=(X²,0), u=(XY,0), v=(Y²,0) gives X²Y³/(2h).
    check(dot(out,d[5]),mom[2][3]/(2*e.h),"skew convection");
    const auto load=e.load([&](VemPoint z){return VemPoint{(z[0]-e.center[0])/e.h,1};});
    if(load.size()!=m)throw std::runtime_error("Invalid load size");
    check(dot(load,d[1]),mom[2][0],"projected load");

    Vector u(m),v(m),du(m),plus(m),minus(m),fp(m),fm(m),jv(m);
    const double eps=1e-5;
    for(std::size_t j=0;j<m;++j) {
        u[j]=std::sin(1.7*j); v[j]=std::cos(.7*j); du[j]=std::sin(.9*j+.4);
        plus[j]=u[j]+eps*du[j]; minus[j]=u[j]-eps*du[j];
    }
    // A polynomial patch alone would pass even if both stabilizations vanished.
    Vector kernel=u;
    for(int i=0;i<12;++i) {
        const double coefficient=row(e.velocity,i,u);
        for(std::size_t j=0;j<m;++j)kernel[j]-=coefficient*d[i][j];
    }
    double mass=0,dissipation=0;
    for(std::size_t j=0;j<m;++j) {
        mass+=kernel[j]*row(e.mass,j,kernel);
        dissipation+=kernel[j]*row(e.stiffness,j,kernel);
    }
    if(!(mass>1e-10*e.area*dot(kernel,kernel)&&dissipation>1e-10*dot(kernel,kernel)))
        throw std::runtime_error("Uncontrolled virtual mode");
    std::fill(out.begin(),out.end(),0.);
    e.advect(v,u,out);
    check(dot(u,out),0,"advective power");
    e.tangent(u,du,jv);
    e.advect(plus,plus,fp);
    e.advect(minus,minus,fm);
    for(std::size_t j=0;j<m;++j)
        check(jv[j],(fp[j]-fm[j])/(2*eps),"convective derivative",2e-8);
}
} // namespace

int main() {
    try {
        for(Polygon p:std::vector<Polygon>{{{0,0},{1,0},{.1,.6}},
               {{-.7,1},{.3,0},{.8,.2},{1.3,1.5},{.4,1.7}},
               {{0,0},{2,0},{2,.5},{.5,.5},{.5,2},{0,2}}}) {
            patch(p);
            std::reverse(p.begin(),p.end());
            patch(p);
        }
        const auto concave=element({{0,0},{2,0},{2,.5},{.5,.5},{.5,2},{0,2}});
        concave.load([](VemPoint x) {
            if(x[0]>.5 && x[1]>.5) throw std::runtime_error("Body force sampled outside polygon");
            return VemPoint{1,0};
        });
        constexpr double b=1e9;
        const auto shifted=element({{b,b},{b+2,b},{b+2,b+1},{b,b+1}});
        Vector constant(shifted.nv);
        for(std::size_t j=0;j<16;j+=2) constant[j]=1;
        for(int i=0;i<12;++i) check(row(shifted.velocity,i,constant),i==0,"translation invariance");
        std::cout<<"VEM flow polynomial patches, skew convection and tangent passed\n";
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
