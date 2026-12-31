#include "eonsim/vem_flow3d_transport2.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void near(double a,double b,const char* why) {
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>3e-10*(1+std::abs(b))) {
        std::cerr<<why<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error("P2 transport verification failed");
    }
}
template<class F> void rejects(F f) {
    try { f(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Invalid P2 transport data accepted");
}
double dot(const Vector& a,const Vector& b) {
    if(a.size()!=b.size()) throw std::runtime_error("Transport output size");
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

// Physical quadratic x_a x_b in component d. Use the exact divergence
// moments to fill the three interior values, even for non-solenoidal data.
Vector mode(const Quadratic& q,int d,int a,int b) {
    Vector u(q.nv);
    for(std::size_t j=0;j<q.nodes.size();++j)
        u[3*j+d]=q.nodes[j][a]*q.nodes[j][b];
    for(int k=0;k<3;++k) {
        const auto m=q.pressure_mass.begin()+4*(k+1)+1;
        u[q.nv-3+k]=q.h*q.h/q.volume*((d==a)*m[b]+(d==b)*m[a]);
    }
    return u;
}

void polynomial(const Element& e,const Quadratic& q,const Transport2& t,bool simplex) {
    const Point lengths{e.nodes[1][0],e.nodes[2][1],e.nodes[3][2]};
    for(int d=0;d<3;++d) for(int a=0;a<3;++a) for(int b=a;b<3;++b) {
        const int c=(d+1)%3;
        const auto u=mode(q,d,a,b);
        const auto v=mode(q,c,d,b);
        const auto cv=t.advect(q,u,v);
        // x_a x_b d_d(x_d x_b) = (1 + delta_db) x_a x_b^2.
        const auto rhs=t.load(q,[=](Point x) {
            Point f{};
            f[c]=(1+(d==b))*x[a]*x[b]*x[b];
            return f;
        });
        for(std::size_t j=0;j<q.nv;++j) near(cv.at(j),rhs.at(j),"cubic advection force");
        if(!simplex) continue;
        // Independent degree-five simplex integral by barycentric factorials:
        // integral x^i y^j z^k = A B C A^i B^j C^k i!j!k!/(3+i+j+k)!.
        for(int l=0;l<3;++l) for(int m=l;m<3;++m) {
            const auto test=mode(q,c,l,m);
            int exponents[3]{};
            for(int i:{a,b,b,l,m}) ++exponents[i];
            double exact=(1+(d==b))*lengths[0]*lengths[1]*lengths[2]/40320.;
            for(int i=0;i<3;++i) for(int r=1;r<=exponents[i];++r) exact*=lengths[i]*r;
            near(dot(test,cv),exact,"quintic advection integral");
            near(dot(test,rhs),exact,"quintic load integral");
        }
    }
}

void check(const Element& e,bool simplex) {
    const auto q=quadratic(e);
    const auto t=transport2(e);
    polynomial(e,q,t,simplex);
    Vector u(q.nv),v(q.nv),w(q.nv),a(q.nv),b(q.nv),plus(q.nv),minus(q.nv);
    constexpr double delta=1./16;
    for(std::size_t i=0;i<q.nv;++i) {
        u[i]=std::sin(.47*i);
        v[i]=std::cos(.82*i);
        w[i]=std::sin(.23*i+1.);
        a[i]=u[i]-.5*w[i];
        b[i]=v[i]+2*w[i];
        plus[i]=u[i]+delta*v[i];
        minus[i]=u[i]-delta*v[i];
    }
    const auto uv=t.advect(q,u,v),vu=t.advect(q,v,u),uw=t.advect(q,u,w);
    const auto wv=t.advect(q,w,v),ww=t.advect(q,w,w),ab=t.advect(q,a,b);
    const auto p=t.advect(q,plus,plus),m=t.advect(q,minus,minus);
    const Point constant{2,-1,.25};
    int count=0;
    const auto f=t.load(q,[&](Point){++count;return constant;});
    if(count<=0) throw std::runtime_error("Missing load evaluation");
    for(std::size_t i=0;i<q.nv;++i) {
        near(ab.at(i),uv.at(i)+2*uw.at(i)-.5*wv.at(i)-ww.at(i),"bilinear expansion");
        near((p.at(i)-m.at(i))/(2*delta),uv.at(i)+vu.at(i),"Newton tangent");
        double expected=0;
        for(int d=0;d<3;++d) expected+=q.volume*constant[d]*q.mean[d*q.nv+i];
        near(f.at(i),expected,"constant load and virtual mean");
    }
    constexpr auto nan=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{ t.advect(q,{},u); });
    u[0]=nan;
    rejects([&]{ t.advect(q,u,v); });
    rejects([&]{ t.advect(q,v,u); });
    rejects([&]{ t.load(q,{}); });
    rejects([&]{ t.load(q,[&](Point)->Point{return {0,0,nan};}); });
    auto bad=q;
    bad.projection[0]=std::numeric_limits<double>::infinity();
    rejects([&]{ t.advect(bad,v,v); });
    bad=q;
    bad.center[1]+=1;
    rejects([&]{ t.advect(bad,v,v); });
}
} // namespace

int main() {
    try {
        check(element({{0,0,0},{1,0,0},{0,2,0},{0,0,3}},
                      {{0,1,2},{0,1,3},{1,2,3},{2,0,3}}),true);
        check(element({{0,0,0},{2,0,0},{2,1,0},{0,1,0},{0,0,1},{2,0,1},{2,1,1.2},{0,1,1}},
                      {{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}}),false);
        rejects([]{transport2({});});
        std::cout<<"P2 transport, quintic integrals, tangent and data checks passed\n";
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
