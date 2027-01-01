#include "eonsim/vem_flow3d_transport2.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
using Scalar=std::array<double,10>;
using Coefficients=std::array<Scalar,3>;

void require(bool good) {
    if(!good) throw std::runtime_error("Invalid P2 VEM transport data or geometry");
}
template<class T> void finite(const T& values) {
    for(double v:values) require(std::isfinite(v));
}
Point operator-(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
double triple(Point a,Point b,Point c) {
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}

struct Gauss { double x,w; };
constexpr Gauss rule4[]={{.06943184420297371,.17392742256872693},
                         {.33000947820757187,.32607257743127307},
                         {.66999052179242813,.32607257743127307},
                         {.93056815579702629,.17392742256872693}};
constexpr Gauss rule3[]={{.11270166537925831,5./18},{.5,4./9},{.88729833462074169,5./18}};

// Duffy coordinates have Jacobian det*(1-s)^2*(1-t). A quintic therefore
// requires exactness through degree 7,6,5 along the three integration axes.
template<class F> void integrate(const std::vector<Point>& nodes,
        const std::vector<std::array<int,3>>& triangles,Point apex,Point center,double h,F visit) {
    const auto offset=apex-center;
    for(auto [i,j,k]:triangles) {
        const Point a=nodes.at(i)-apex,b=nodes.at(j)-apex,c=nodes.at(k)-apex;
        const double det=triple(a,b,c);
        require(det>0&&std::isfinite(det));
        for(auto [s,ws]:rule4) for(auto [t,wt]:rule4) for(auto [u,wu]:rule3) {
            const double l=(1-s)*t,m=(1-s)*(1-t);
            Point local{};
            for(int d=0;d<3;++d) local[d]=(offset[d]+s*a[d]+l*b[d]+m*u*c[d])/h;
            const auto [x,y,z]=local;
            const Scalar basis{1,x,y,z,x*x,x*y,x*z,y*y,y*z,z*z};
            visit(basis,det*ws*wt*wu*(1-s)*m);
        }
    }
}

Coefficients project(const Quadratic& q,const Vector& u) {
    require(u.size()==q.nv);
    finite(u);
    Coefficients c{};
    for(int d=0;d<3;++d) for(int i=0;i<10;++i)
        c[d][i]=std::inner_product(u.begin(),u.end(),q.projection.begin()+(10*d+i)*q.nv,0.);
    return c;
}
Vector transpose(const Quadratic& q,const Coefficients& c) {
    Vector out(q.nv);
    for(int d=0;d<3;++d) for(int i=0;i<10;++i)
        for(std::size_t j=0;j<q.nv;++j)
            out[j]+=c[d][i]*q.projection[(10*d+i)*q.nv+j];
    finite(out);
    return out;
}
} // namespace

Transport2 transport2(const Element& e) {
    require(e.h>0&&e.volume>0&&std::isfinite(e.h)&&std::isfinite(e.volume)&&!e.triangles.empty());
    Transport2 t;
    t.center=e.center;
    t.apex=e.kernel_point;
    t.h=e.h;
    t.volume=e.volume;
    t.nodes=e.nodes;
    t.triangles=e.triangles;
    // Geometry is the only input to these scalar polynomial moments. Neither
    // a velocity tensor nor a cell Jacobian is formed in virtual DoF space.
    integrate(t.nodes,t.triangles,t.apex,t.center,t.h,[&](const Scalar& p,double w) {
        for(int i=0;i<10;++i) for(int r=0;r<4;++r) {
            const double factor=w*p[i]*p[r];
            for(int j=0;j<10;++j) t.moments[(4*i+r)*10+j]+=factor*p[j];
        }
    });
    finite(t.moments);
    require(std::abs(t.moments[0]-t.volume)<1e-9*t.volume);
    return t;
}

void Transport2::check(const Quadratic& q) const {
    require(h>0&&q.h==h&&q.volume==volume&&q.center==center&&
            q.nv==3*q.nodes.size()+3&&q.projection.size()==30*q.nv&&
            q.nodes.size()==nodes.size()+q.edges.size()&&
            std::equal(nodes.begin(),nodes.end(),q.nodes.begin()));
}

Vector Transport2::advect(const Quadratic& q,const Vector& u,const Vector& v) const {
    check(q);
    const auto a=project(q,u),b=project(q,v);
    Coefficients result{};
    // Each derivative is linear in the scaled coordinates. Contract its four
    // coefficients with the triple moments, then lift once by the transpose.
    for(int d=0;d<3;++d) {
        const auto& p=b[d];
        const double grad[3][4]={{p[1],2*p[4],p[5],p[6]},
                                 {p[2],p[5],2*p[7],p[8]},
                                 {p[3],p[6],p[8],2*p[9]}};
        for(int r=0;r<4;++r) {
            Scalar product{};
            for(int j=0;j<10;++j)
                product[j]=(grad[0][r]*a[0][j]+grad[1][r]*a[1][j]+grad[2][r]*a[2][j])/h;
            for(int i=0;i<10;++i)
                result[d][i]+=std::inner_product(product.begin(),product.end(),moments.begin()+(4*i+r)*10,0.);
        }
    }
    return transpose(q,result);
}

Vector Transport2::advect_transpose(const Quadratic& q,const Vector& u,const Vector& v) const {
    check(q);
    const auto a=project(q,u),b=project(q,v);
    Coefficients result{};
    // Reverse the contraction with the coefficients of grad(Pi trial).
    // A square monomial contributes twice, once through each factor.
    constexpr int product[3][3]={{4,5,6},{5,7,8},{6,8,9}};
    for(int d=0;d<3;++d) for(int r=0;r<4;++r) {
        Scalar weight{};
        for(int i=0;i<10;++i) for(int j=0;j<10;++j)
            weight[j]+=b[d][i]*moments[(4*i+r)*10+j];
        for(int k=0;k<3;++k) {
            const double value=std::inner_product(weight.begin(),weight.end(),a[k].begin(),0.)/h;
            if(r==0) result[d][k+1]+=value;
            else result[d][product[k][r-1]]+=(1+(k==r-1))*value;
        }
    }
    return transpose(q,result);
}

Vector Transport2::load(const Quadratic& q,const std::function<Point(Point)>& force) const {
    check(q);
    require(bool(force));
    Coefficients result{};
    integrate(nodes,triangles,apex,center,h,[&](const Scalar& p,double w) {
        Point x{};
        for(int d=0;d<3;++d) x[d]=center[d]+h*p[d+1];
        finite(x);
        const Point f=force(x);
        finite(f);
        for(int d=0;d<3;++d) for(int i=0;i<10;++i)
            result[d][i]+=w*f[d]*p[i];
    });
    return transpose(q,result);
}
} // namespace eonsim::flow3d
