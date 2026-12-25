#include "eonsim/valve/contact.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace eonsim::valve {
namespace {
constexpr double tol = 128 * std::numeric_limits<double>::epsilon();
Vec sub(const Vec& a, const Vec& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
double dot(const Vec& a, const Vec& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double norm2(const Vec& v) { return dot(v,v); }

struct Box {
    Vec lo, hi;
    double size;
};

std::vector<Box> boxes(const Points& x, const Faces& f, const std::vector<int>& id) {
    if (id.size()!=f.size() || x.size()>std::numeric_limits<int>::max()/3u)
        throw std::invalid_argument("Valve contact: inconsistent dimensions");
    std::vector<Box> b;
    b.reserve(f.size());
    for (const auto& t : f) {
        for (const int i : t) {
            if (i<0 || static_cast<size_t>(i)>=x.size())
                throw std::invalid_argument("Valve contact: face index out of range");
            for (const double v : x[i]) if (!std::isfinite(v))
                throw std::domain_error("Valve contact: nonfinite coordinate");
        }
        const auto u=sub(x[t[1]],x[t[0]]), v=sub(x[t[2]],x[t[0]]);
        const double l2=std::max({norm2(u),norm2(v),norm2(sub(u,v))});
        const double area=std::sqrt(norm2(cross(u,v)));
        if (!(area>tol*l2) || !std::isfinite(area))
            throw std::domain_error("Valve contact: degenerate triangle");
        Box box{x[t[0]],x[t[0]],std::sqrt(l2)};
        for (int i : t) for (int c=0;c<3;++c) {
            box.lo[c]=std::min(box.lo[c],x[i][c]);
            box.hi[c]=std::max(box.hi[c],x[i][c]);
        }
        b.push_back(box);
    }
    return b;
}

bool incident(const Tri& a, const Tri& b) {
    for (int i : a) for (int j : b) if (i==j) return true;
    return false;
}

bool separated(const Box& a, const Box& b, double margin) {
    for (int c=0;c<3;++c)
        if (a.lo[c]-b.hi[c]>margin || b.lo[c]-a.hi[c]>margin) return true;
    return false;
}

// A separating vector r = sum_i w_i x_i. Each column of dw describes a
// barycentric coordinate free to slide on the active geometric feature.
using Weights = std::array<double,4>;
struct Feature {
    std::array<int,4> node;
    Weights w;
    Weights dw[2];
    int free;
    Vec vector(const Points& x, const Weights& a) const {
        Vec v{};
        for (int j=1;j<4;++j)
            for (int c=0;c<3;++c) v[c]+=a[j]*(x[node[j]][c]-x[node[0]][c]);
        return v;
    }
};

// Solve for the interior projection in a two-vector basis without subtracting
// near-equal products in the Gram determinant.
bool project(const Vec& v, const Vec& u, const Vec& w, double& s, double& t) {
    const Vec n=cross(u,w);
    const double det=norm2(n);
    if (det<=tol*tol*norm2(u)*norm2(w)) return false;
    s=dot(cross(v,w),n)/det;
    t=dot(cross(u,v),n)/det;
    return true;
}

// Interior piercings have zero triangle distance but need not give zero on
// any vertex-face or edge-edge pair. Coplanar overlap is caught by those pairs.
void check_piercing(const Points& x, const Tri& a, const Tri& b) {
    const Vec u=sub(x[b[1]],x[b[0]]), v=sub(x[b[2]],x[b[0]]), n=cross(u,v);
    for (int i=0;i<3;++i) {
        const Vec p=sub(x[a[i]],x[b[0]]), q=sub(x[a[(i+1)%3]],x[b[0]]);
        const double l=dot(p,n), r=dot(q,n);
        if ((l<0 && r>0) || (l>0 && r<0)) {
            const double t=l/(l-r);
            Vec hit{};
            for (int c=0;c<3;++c) hit[c]=(1-t)*p[c]+t*q[c];
            double s1=0,s2=0;
            if (project(hit,u,v,s1,s2) && s1>=-tol && s2>=-tol && s1+s2<=1+tol)
                throw std::domain_error("Valve contact: intersecting midsurfaces");
        }
    }
}

// Enumerate only relative interiors. The 9 + 18 + 6 + 9 candidate features
// include lower-dimensional limits once each, without clamping duplicates.
struct Closest {
    std::array<Feature,42> hits;
    int count=0;
    double distance=std::numeric_limits<double>::infinity();

    Closest(const Points& x, const Tri& a, const Tri& b, double scale) {
        check_piercing(x,a,b);
        check_piercing(x,b,a);
        const double eps=tol*scale;
        auto take=[&](const Feature& f) {
            const double d=std::sqrt(norm2(f.vector(x,f.w)));
            if (!std::isfinite(d) || d<=eps)
                throw std::domain_error("Valve contact: unresolved or zero separation");
            if (d<distance-eps) count=0;
            if (d<=distance+eps) {
                distance=std::min(distance,d);
                hits[count++]=f;
            }
        };
        for (int i : a) for (int j : b)
            take({{i,j,i,i},{1,-1,0,0},{},0});
        auto vertex_face=[&](int i, const Tri& t) {
            for (int k=0;k<3;++k) {
                const int j=t[k], l=t[(k+1)%3];
                const Vec e=sub(x[l],x[j]);
                const double s=dot(sub(x[i],x[j]),e)/norm2(e);
                if (s>tol && s<1-tol)
                    take({{i,j,l,i},{1,s-1,-s,0},{{0,1,-1,0},{}},1});
            }
            double s=0,r=0;
            if (project(sub(x[i],x[t[0]]),sub(x[t[1]],x[t[0]]),sub(x[t[2]],x[t[0]]),s,r)
                && s>tol && r>tol && s+r<1-tol)
                take({{i,t[0],t[1],t[2]},{1,s+r-1,-s,-r},{{0,1,-1,0},{0,1,0,-1}},2});
        };
        for (int i : a) vertex_face(i,b);
        for (int j : b) vertex_face(j,a);
        for (int k=0;k<3;++k) for (int l=0;l<3;++l) {
            const int i=a[k], j=a[(k+1)%3], m=b[l], n=b[(l+1)%3];
            double s=0,t=0;
            if (project(sub(x[m],x[i]),sub(x[j],x[i]),sub(x[m],x[n]),s,t)
                && s>tol && s<1-tol && t>tol && t<1-tol)
                take({{i,j,m,n},{1-s,s,t-1,-t},{{-1,1,0,0},{0,0,1,-1}},2});
        }
    }
};

// Let m = |r|²/2 at the closest coordinates q. Stationarity eliminates dq
// from dm. The reduced Hessian is m_xx - m_xq (m_qq)^(-1) m_qx.
// The last term is essential for frictionless sliding along a facet.
void assemble(const Points& x, const Feature& f, double h, double k, Points& g, const Add& add) {
    const Vec r=f.vector(x,f.w);
    const double d=std::sqrt(norm2(r)), c1=k*(d-h)/d;
    for (int i=0;i<4;++i)
        for (int c=0;c<3;++c) g[f.node[i]][c]+=c1*f.w[i]*r[c];
    if (!add) return;
    const Vec u=f.vector(x,f.dw[0]), v=f.vector(x,f.dw[1]);
    double inv00=0,inv01=0,inv11=0;
    if (f.free==1) inv00=1/norm2(u);
    if (f.free==2) {
        const double det=norm2(cross(u,v));
        inv00=norm2(v)/det;
        inv01=-dot(u,v)/det;
        inv11=norm2(u)/det;
    }
    const double c2=k*h/(d*d*d);
    for (int i=0;i<2+f.free;++i) for (int a=0;a<3;++a) {
        const double bi=f.w[i]*u[a]+f.dw[0][i]*r[a];
        const double ci=f.w[i]*v[a]+f.dw[1][i]*r[a];
        for (int j=0;j<2+f.free;++j) for (int b=0;b<3;++b) {
            const double bj=f.w[j]*u[b]+f.dw[0][j]*r[b];
            const double cj=f.w[j]*v[b]+f.dw[1][j]*r[b];
            const double schur=inv00*bi*bj+inv01*(bi*cj+ci*bj)+inv11*ci*cj;
            const double e=c1*((a==b ? f.w[i]*f.w[j] : 0.0)-schur)
                           + c2*f.w[i]*f.w[j]*r[a]*r[b];
            add(3*f.node[i]+a,3*f.node[j]+b,e);
        }
    }
}
} // namespace

ContactResult contact(const Points& x, const Faces& f, const std::vector<int>& id,
                      double h, double k, Points& gradient, const Add& add, SurfaceSlice slice) {
    slice.validate();
    if (gradient.size()!=x.size() || &x==&gradient || !std::isfinite(h) || !(h>0)
        || !std::isfinite(k) || !(k>0))
        throw std::invalid_argument("Valve contact: invalid gradient, thickness or stiffness");
    const auto b=boxes(x,f,id);
    ContactResult result;
    for (size_t i=slice.first;i<f.size();i+=slice.stride) for (size_t j=0;j<i;++j) {
        if (id[i]==id[j] || separated(b[i],b[j],h) || incident(f[i],f[j])) continue;
        const Closest p(x,f[i],f[j],std::max(b[i].size,b[j].size));
        const double gap=h-p.distance;
        if (gap<=0) continue;
        ++result.active;
        result.pairs.insert(std::minmax(id[i],id[j]));
        result.penetration=std::max(result.penetration,gap);
        result.energy+=0.5*k*gap*gap;
        for (int l=0;l<p.count;++l) assemble(x,p.hits[l],h,k/p.count,gradient,add);
    }
    return result;
}

double contact_step_limit(const Points& x, const Points& dx, const Faces& f,
                          const std::vector<int>& id, double safety, SurfaceSlice slice) {
    slice.validate();
    if (dx.size()!=x.size() || !(safety>0 && safety<1))
        throw std::invalid_argument("Valve contact: invalid direction size or safety");
    for (const auto& v : dx) for (double c : v)
        if (!std::isfinite(c)) throw std::invalid_argument("Valve contact: nonfinite direction");
    const auto b=boxes(x,f,id);
    double step=1;
    for (size_t i=slice.first;i<f.size();i+=slice.stride) for (size_t j=0;j<i;++j) {
        if (id[i]==id[j] || incident(f[i],f[j])) continue;
        double bound=0;
        for (int a : f[i]) for (int c : f[j])
            bound=std::max(bound,norm2(sub(dx[a],dx[c])));
        const double speed=std::sqrt(bound);
        if (separated(b[i],b[j],step*speed/safety)) continue;
        const Closest p(x,f[i],f[j],std::max(b[i].size,b[j].size));
        if (speed>0) step=std::min(step,safety*p.distance/speed);
    }
    return step;
}

} // namespace eonsim::valve
