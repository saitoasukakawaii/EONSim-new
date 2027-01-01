#include "eonsim/vem_flow3d_ale2.hpp"
#include "eonsim/vem_flow3d_time.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
void require(bool good) {
    if(!good) throw std::runtime_error("Invalid P2 ALE transport data or geometry");
}
void finite(const Vector& data) {
    for(double v:data) require(std::isfinite(v));
}
Point operator-(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

// A P2 trace times a P2 test times the linear normal velocity has degree
// five. Average barycentric monomials exactly by 2 a! b! c! / (a+b+c+2)!.
constexpr auto trace_moments() {
    std::array<Point,36> table{};
    constexpr int factorial[]={1,1,2,6,24,120,720,5040};
    for(int i=0;i<6;++i) for(int j=0;j<6;++j) for(int k=0;k<3;++k) {
        // Vertex: 2 lambda_i^2 - lambda_i. Edge: 4 lambda_i lambda_(i+1).
        for(int a=0;a<=(i<3);++a) for(int b=0;b<=(j<3);++b) {
            int e[3]{};
            ++e[k];
            ++e[i%3];
            ++e[j%3];
            if(!a) ++e[i<3?i:(i+1)%3];
            if(!b) ++e[j<3?j:(j+1)%3];
            const int weight=(a?-1:i<3?2:4)*(b?-1:j<3?2:4);
            table[i*6+j][k]+=2.*weight*factorial[e[0]]*factorial[e[1]]*factorial[e[2]]
                            /factorial[7-a-b];
        }
    }
    return table;
}
constexpr auto moments=trace_moments();

void validate(const Element& e,const Quadratic& q) {
    require(e.volume>0&&e.volume==q.volume&&e.h==q.h&&e.center==q.center&&
            !e.nodes.empty()&&e.nodes.size()+q.edges.size()==q.nodes.size()&&
            q.nv==3*q.nodes.size()+3&&std::equal(e.nodes.begin(),e.nodes.end(),q.nodes.begin()));
    for(std::size_t i=0;i<q.edges.size();++i) {
        const auto [a,b]=q.edges[i];
        require(a>=0&&a<b&&std::size_t(b)<e.nodes.size());
        for(int k=0;k<3;++k)
            require(q.nodes[e.nodes.size()+i][k]==.5*e.nodes[a][k]+.5*e.nodes[b][k]);
    }
}

// Normal speed times the oriented area, at the three trace vertices.
// The area vector is quadratic in time along each straight interval.
Point swept_rates(const Element& old,const Element& now,const std::array<int,3>& f,double dt) {
    const auto& x=old.nodes;
    const auto& y=now.nodes;
    const auto [i,j,k]=f;
    const auto u=x[j]-x[i],v=x[k]-x[i],r=y[j]-y[i],s=y[k]-y[i];
    const auto a=cross(u,v),b=cross(r,s),c=cross(u,s),d=cross(r,v);
    Point speed{};
    for(int l=0;l<3;++l) for(int m=0;m<3;++m) {
        const double area=(2*(a[m]+b[m])+c[m]+d[m])/12;
        speed[l]-=area*((x[f[l]][m]-y[f[l]][m])/dt);
    }
    return speed;
}
} // namespace

MeshTransport2 mesh_transport2(const Element& a0,const Element& a1,const Quadratic& q0,
                               const Quadratic& q1,const Transport2& adv,double dt) {
    MeshTransport2 op;
    op.step=dt;
    op.prepare(a0,a1,q0,q1,adv,nullptr);
    return op;
}

MeshTransport2 mesh_transport2_bdf(const Element& am,const Element& a0,const Element& a1,
                                   const Quadratic& qm,const Quadratic& q0,const Quadratic& q1,
                                   const Transport2& adv,double previous_dt,double dt) {
    validate(am,qm);
    require(previous_dt>0&&qm.edges==q0.edges&&qm.nv==q0.nv&&am.triangles==a0.triangles);
    MeshTransport2 op;
    op.step=dt;
    op.previous=previous_dt;
    op.beta=flow_time(dt,previous_dt).beta;
    op.history=qm.nodes;
    op.prepare(a0,a1,q0,q1,adv,&am);
    return op;
}

void MeshTransport2::prepare(const Element& a0,const Element& a1,const Quadratic& q0,
                             const Quadratic& q1,const Transport2& adv,const Element* am) {
    validate(a0,q0);
    validate(a1,q1);
    require(step>0&&std::isfinite(step)&&q0.nv==q1.nv&&q0.edges==q1.edges&&
            !a1.triangles.empty()&&a0.triangles==a1.triangles);
    before=q0.nodes;
    after=q1.nodes;
    // Lift -D_t x from its trace with constant virtual divergence. Work in
    // differences to avoid cancellation of absolute positions in BDF2.
    velocity.resize(q1.nv);
    for(std::size_t i=0;i<q1.nodes.size();++i) for(int d=0;d<3;++d) {
        velocity[3*i+d]=(1+beta)*((before[i][d]-after[i][d])/step);
        if(am) velocity[3*i+d]-=beta*((history[i][d]-before[i][d])/previous);
    }
    adv.advect(q1,velocity,Vector(q1.nv)); // Validate even on a static mesh.
    if(before==after&&(!am||history==before)) return;
    const auto& y=a1.nodes;
    std::map<std::array<int,2>,std::size_t> mids;
    for(std::size_t i=0;i<q1.edges.size();++i)
        require(mids.emplace(q1.edges[i],y.size()+i).second);
    faces.reserve(a1.triangles.size());
    for(const auto& f:a1.triangles) {
        MeshTransport2::Triangle t{};
        for(int i=0;i<3;++i) {
            require(f[i]>=0&&std::size_t(f[i])<y.size());
            t.ids[i]=f[i];
            const auto [a,b]=std::minmax(f[i],f[(i+1)%3]);
            const auto it=mids.find({a,b});
            require(it!=mids.end());
            t.ids[i+3]=it->second;
        }
        // Use both actual swept paths. A single area evaluated with the
        // BDF velocity would generally lose the volume identity.
        auto speed=swept_rates(a0,a1,f,step);
        if(am) {
            const auto older=swept_rates(*am,a0,f,previous);
            for(int l=0;l<3;++l) speed[l]=(1+beta)*speed[l]-beta*older[l];
        }
        for(int h=0;h<36;++h) {
            t.flux[h]=std::inner_product(speed.begin(),speed.end(),moments[h].begin(),0.);
            require(std::isfinite(t.flux[h]));
        }
        faces.push_back(t);
    }
}

Vector MeshTransport2::flux(const Vector& u) const {
    require(step>0&&u.size()==velocity.size());
    finite(u);
    Vector f(u.size());
    for(const auto& t:faces) for(int i=0;i<6;++i) for(int j=0;j<6;++j)
        for(int d=0;d<3;++d) f[3*t.ids[i]+d]+=t.flux[i*6+j]*u[3*t.ids[j]+d];
    return f;
}

double MeshTransport2::boundary(const Vector& u) const {
    const auto f=flux(u);
    const double value=std::inner_product(u.begin(),u.end(),f.begin(),0.);
    require(std::isfinite(value));
    return value;
}

Vector MeshTransport2::apply(const Quadratic& old,const Quadratic& now,const Transport2& adv,
                             const Vector& u,const Quadratic* older) const {
    const auto n=now.nv,start=10*now.nodes.size();
    require(step>0&&n==old.nv&&n==u.size()&&n==velocity.size()&&before==old.nodes&&after==now.nodes&&
            now.projection.size()==30*n&&now.samples.size()==start+90);
    require(older ? previous>0&&history==older->nodes&&older->nv==n : previous==0);
    finite(u);
    if(faces.empty()) return Vector(n);
    // S0 and S1 sample the constant and remaining coefficients of the
    // projected polynomial. N=I-S0-S1 is the virtual remainder. Include
    // interior divergence moments in both sampling and transpose sampling.
    std::array<double,30> p{},dual{};
    for(int i=0;i<30;++i)
        p[i]=std::inner_product(u.begin(),u.end(),now.projection.begin()+i*n,0.);
    auto samples=[&](auto visit) {
        for(std::size_t i=0;i<n;++i) {
            const bool inner=i>=n-3;
            const auto j=inner?start+30*(i-(n-3)):10*(i/3);
            const int offset=inner?0:10*int(i%3),count=inner?30:10;
            for(int k=0;k<count;++k) visit(i,offset+k,now.samples[j+k]);
        }
    };
    Vector s(n),linear(n),r=u;
    samples([&](std::size_t i,int k,double m) {
        if(k%10) s[i]+=m*p[k];
        if(k%10>0&&k%10<4) linear[i]+=m*p[k];
        r[i]-=m*p[k];
    });
    auto H=[&](const Vector& v) {
        auto y=now.mass(v);
        const auto z=old.mass(v),f=flux(v);
        const auto prior=older?older->mass(v):Vector{};
        for(std::size_t i=0;i<n;++i) {
            y[i]=(1+beta)*((y[i]-z[i])/step)-f[i];
            if(older) y[i]-=beta*((z[i]-prior[i])/previous);
        }
        return y;
    };
    // H=D_t M-F and C is projected advection by -w. The triangular
    // split assigns H between distinct subspaces only once and annihilates
    // constants (S0^T H S0=0 by swept volume conservation).
    // For S1=L+Q (linear, quadratic) and R=H-C-C^T, use
    // A = S0^T H S1 + S1^T C S1 + (L^T R S1 + S1^T R Q)/2
    //     + (I+S0+S1)^T H N/2.
    // This assigns all of the L/Q defect to the quadratic trial. It keeps
    // affine trials exact when H=C+C^T on affine pairs (e.g. axial
    // stretch), even if the quadratic divergence moments change.
    // Under translation H=C+C^T on polynomial pairs by integration by
    // parts, so A u = C u for any quadratic trial and any virtual test.
    auto result=H(r);
    for(double& a:result) a*=.5;
    const auto h=H(s),c=adv.advect(now,velocity,s),ct=adv.advect_transpose(now,velocity,s);
    const auto hl=H(linear),cl=adv.advect(now,velocity,linear),
               ctl=adv.advect_transpose(now,velocity,linear);
    samples([&](std::size_t i,int k,double m) {
        double y=h[i];
        if(k%10) {
            const double rs=h[i]-c[i]-ct[i],rl=hl[i]-cl[i]-ctl[i];
            y=c[i]+.5*((rs-rl)+(k%10<4?rs:0.));
        }
        dual[k]+=m*(result[i]+y);
    });
    for(int k=0;k<30;++k) for(std::size_t i=0;i<n;++i)
        result[i]+=dual[k]*now.projection[k*n+i];
    finite(result);
    return result;
}
} // namespace eonsim::flow3d
