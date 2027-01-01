#include "eonsim/vem_flow3d_reconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
using Tet=std::array<Point,4>;

void check(bool ok,const char* label) {
    if(!ok) throw std::runtime_error(label);
}
void near(double a,double b,const char* label,double tolerance=3e-10) {
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>tolerance*(1+std::abs(b))) {
        std::cerr<<label<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error("BDM1 reconstruction mismatch");
    }
}
Point operator-(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(Point a,Point b) { return std::inner_product(a.begin(),a.end(),b.begin(),0.); }
double row(const Vector& a,int i,const Vector& v) {
    return std::inner_product(v.begin(),v.end(),a.begin()+i*v.size(),0.);
}
Point node(const Vector& u,int i) { return {u[3*i],u[3*i+1],u[3*i+2]}; }
Tet coordinates(const Element& e,const Reconstruction& r,std::size_t k) {
    const auto t=r.triangles.at(k);
    return {r.apex,e.nodes.at(t[0]),e.nodes.at(t[1]),e.nodes.at(t[2])};
}

// Linear face traces agree everywhere if they agree at the three corners.
// Test each interior face from both sides using the same unit normal.
void fluxes(const Element& e,const Reconstruction& r,const Vector& u) {
    struct Trace { int count=0; Point normal_values{}; };
    std::map<std::pair<int,int>,Trace> traces;
    const auto field=r.apply(u);
    check(field.size()==r.triangles.size()&&r.triangles.size()==e.triangles.size(),"tet count");
    const double div=row(e.B,0,u)/e.volume;
    double volume=0;
    for(std::size_t k=0;k<field.size();++k) {
        const auto x=coordinates(e,r,k);
        const auto& v=field[k];
        const Point a=x[1]-x[0],b=x[2]-x[0],c=x[3]-x[0];
        const double det=dot(a,cross(b,c));
        check(det>0,"apex outside visibility kernel");
        volume+=det/6;
        // Differentiate the actual reconstructed affine vector field.
        const double d=dot(v[1]-v[0],cross(b,c))+dot(v[2]-v[0],cross(c,a))+dot(v[3]-v[0],cross(a,b));
        near(d/det,div,"subtet divergence",3e-9);
        const auto t=r.triangles[k];
        const Point n=cross(x[2]-x[1],x[3]-x[1]);
        for(int j=0;j<3;++j) {
            near(dot(n,v[j+1]-node(u,t[j]))/std::sqrt(dot(n,n)),0,"outer normal trace");
            int l=j+1,h=(j+1)%3+1;
            if(t[l-1]>t[h-1]) std::swap(l,h);
            const auto m=cross(x[l]-x[0],x[h]-x[0]);
            auto& entry=traces[{t[l-1],t[h-1]}];
            int i=0;
            for(int p:{0,l,h}) {
                const double value=dot(m,v[p])/std::sqrt(dot(m,m));
                if(entry.count) near(value,entry.normal_values[i],"interior normal jump");
                else entry.normal_values[i]=value;
                ++i;
            }
            ++entry.count;
        }
    }
    near(volume,e.volume,"subtet volume");
    for(const auto& pair:traces) check(pair.second.count==2,"unpaired interior face");
}

// phi = z + yz + x^2 y - x^3/4. Integrate on the original boundary only.
// For a homogeneous polynomial of degree m, div(x phi_m)=(3+m) phi_m.
// The Duffy product rule integrates phi times a linear normal trace exactly.
void gradient_load(const Element& e,const Reconstruction& r) {
    const auto load=r.load([](Point x)->Point {
        return {2*x[0]*x[1]-.75*x[0]*x[0],x[2]+x[0]*x[0],1+x[1]};
    });
    Vector trace(e.B.size());
    check(load.size()==trace.size(),"load size");
    double integral=0;
    const double offset=.5*std::sqrt(.6);
    const double points[]={.5-offset,.5,.5+offset},weights[]={5./18,4./9,5./18};
    for(const auto& t:e.triangles) {
        const auto a=e.nodes[t[0]],b=e.nodes[t[1]],c=e.nodes[t[2]];
        const Point normal=cross(b-a,c-a);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            const double s=points[i],q=points[j],w=weights[i]*weights[j]*(1-s);
            const double l[]={(1-s)*(1-q),s,(1-s)*q};
            Point x{};
            for(int d=0;d<3;++d) x[d]=l[0]*a[d]+l[1]*b[d]+l[2]*c[d];
            const double p=x[2],p2=x[1]*x[2],p3=x[0]*x[0]*(x[1]-.25*x[0]);
            integral+=w*dot(a,normal)*(p/4+p2/5+p3/6);
            for(int h=0;h<3;++h) for(int d=0;d<3;++d)
                trace[3*t[h]+d]+=w*l[h]*normal[d]*(p+p2+p3);
        }
    }
    for(std::size_t i=0;i<load.size();++i)
        near(load[i],trace[i]-integral*e.B[i]/e.volume,"gradient load including boundary");
}

void rotation(const Element& e,const Reconstruction& r,const Vector& u,const Vector& v,const Vector& w) {
    const auto n=u.size();
    Vector uv(n),uw(n),wv(n),uu(n),sum(n,.25),a(n),b(n);
    r.rotate(u,v,uv);
    r.rotate(u,w,uw);
    r.rotate(w,v,wv);
    r.rotate(u,u,uu);
    near(row(uv,0,v),0,"rotational work");
    near(row(uv,0,w),-row(uw,0,v),"rotational skew symmetry");
    for(std::size_t i=0;i<n;++i) { a[i]=u[i]-2*w[i]; b[i]=v[i]+.5*u[i]; }
    r.rotate(a,b,sum);
    Vector wu(n);
    r.rotate(w,u,wu);
    for(std::size_t i=0;i<n;++i)
        near(sum[i],.25+uv[i]-2*wv[i]+.5*uu[i]-wu[i],"bilinear accumulation");

    // The Newton tangent includes variations of both vorticity and transport.
    Vector plus(n),minus(n),rp(n),rm(n),jv(n);
    constexpr double delta=1.e-5;
    for(std::size_t i=0;i<n;++i) { plus[i]=u[i]+delta*v[i]; minus[i]=u[i]-delta*v[i]; }
    r.rotate(plus,plus,rp);
    r.rotate(minus,minus,rm);
    r.tangent(u,v,jv);
    for(std::size_t i=0;i<n;++i)
        near(jv[i],(rp[i]-rm[i])/(2*delta),"rotational derivative",2e-8);

    // Check sign, magnitude and component order independently by contracting
    // with a non-affine test field using exact P1 tetrahedral mass entries.
    const auto& g=e.gradient;
    const Point curl{row(g,7,u)-row(g,5,u),row(g,2,u)-row(g,6,u),row(g,3,u)-row(g,1,u)};
    const auto rv=r.apply(v),rw=r.apply(w);
    double power=0;
    for(std::size_t k=0;k<r.triangles.size();++k) {
        const auto x=coordinates(e,r,k);
        const double volume=dot(x[1]-x[0],cross(x[2]-x[0],x[3]-x[0]))/6;
        for(int i=0;i<4;++i) for(int j=0;j<4;++j)
            power+=volume*(1+(i==j))*dot(cross(curl,rv.at(k)[i]),rw.at(k)[j])/20;
    }
    near(row(uv,0,w),power,"integrated rotational form");
}

void verify(const Element& e) {
    const auto r=reconstruct(e);
    const auto n=e.B.size();
    Vector u(n),v(n),w(n);
    for(std::size_t i=0;i<n;++i) {
        u[i]=std::sin(.39*i+.1);
        v[i]=std::cos(.89*i+.5);
        w[i]=std::sin(1.41*i+.9);
    }
    fluxes(e,r,u);
    gradient_load(e,r);
    rotation(e,r,u,v,w);
    for(int d=0;d<3;++d) for(int j=0;j<4;++j) {
        Vector p(n);
        for(std::size_t i=0;i<e.nodes.size();++i) p[3*i+d]=j?e.nodes[i][j-1]:1.;
        const auto affine=r.apply(p);
        for(std::size_t k=0;k<r.triangles.size();++k) {
            const auto x=coordinates(e,r,k);
            for(int h=0;h<4;++h) for(int c=0;c<3;++c)
                near(affine.at(k)[h][c],d==c?(j?x[h][j-1]:1.):0.,"affine reproduction");
        }
    }
}
} // namespace

int main() {
    try {
        verify(element({{0,0,0},{1,0,0},{0,2,0},{0,0,3}},{{0,1,2},{0,1,3},{1,2,3},{2,0,3}}));
        verify(element({{0,0,0},{2,0,0},{2,1,0},{0,1,0},{0,0,1},{2,0,1},{2,1,1.2},{0,1,1}},
                       {{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}}));
        // The volume centroid of this L-shaped prism lies outside the cell.
        std::vector<Point> l;
        for(double z:{0.,1.}) for(const Point& p:std::vector<Point>{
                {0,0,z},{2,0,z},{2,.5,z},{.5,.5,z},{.5,2,z},{0,2,z},{0,.5,z}})
            l.push_back(p);
        std::vector<Face> faces{{0,1,2,3,6},{7,8,9,10,13},{3,4,5,6},{10,11,12,13}};
        for(int i=0;i<7;++i) {
            const int j=(i+1)%7;
            faces.push_back({i,j,j+7,i+7});
        }
        verify(element(l,faces));
        std::cout<<"VEM BDM1 divergence, traces, affine, load and rotation checks passed\n";
    } catch(const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
