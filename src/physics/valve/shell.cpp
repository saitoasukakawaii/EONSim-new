#include "eonsim/valve/shell.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace eonsim::valve {
namespace {
using V = Vec;
using Four = std::array<V,4>;

V sub3(const V& a,const V& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
V times3(const V& a,double b) { return {a[0]*b,a[1]*b,a[2]*b}; }
void axpy3(V& a,double b,const V& c) {
    for (int i=0;i<3;++i) a[i]+=b*c[i];
}
double dot3(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
V cross3(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double length3(const V& a) { return std::sqrt(dot3(a,a)); }

double twice_area(const V& e,const V& c) {
    const double area=length3(cross3(e,c));
    const double scale=std::max(dot3(e,e),dot3(c,c));
    if (!std::isfinite(area) || !(area>64*std::numeric_limits<double>::epsilon()*scale))
        throw std::domain_error("Valve shell: degenerate triangle");
    return area;
}

// Edge (a,b) with opposite vertices c,d. Use the same orientation on
// both faces regardless of the winding supplied by the mesh reader.
struct Fold {
    V e,c,d,n,m;
    double l2,l,n2,m2,u,v;

    Fold(const Points& x,const std::array<int,4>& id)
        : e(sub3(x[id[1]],x[id[0]])), c(sub3(x[id[2]],x[id[0]])),
          d(sub3(x[id[3]],x[id[0]])), n(cross3(e,c)), m(cross3(d,e)),
          l2(dot3(e,e)), l(std::sqrt(l2)), n2(dot3(n,n)), m2(dot3(m,m)),
          u(dot3(e,c)/l2), v(dot3(e,d)/l2) {}

    double angle() const {
        return std::atan2(dot3(e,cross3(n,m))/l,dot3(n,m));
    }

    Four gradient() const {
        Four g{};
        g[2]=times3(n,-l/n2);
        g[3]=times3(m,-l/m2);
        axpy3(g[1],-u,g[2]);
        axpy3(g[1],-v,g[3]);
        axpy3(g[0],u-1,g[2]);
        axpy3(g[0],v-1,g[3]);
        return g;
    }

    // Differentiate the signed-angle gradient in one Cartesian direction.
    Four variation(const Four& g,int j,int k) const {
        V de{},dc{},dd{};
        de[k]=(j==1)-(j==0);
        dc[k]=(j==2)-(j==0);
        dd[k]=(j==3)-(j==0);
        V dn=cross3(de,c), dm=cross3(dd,e);
        axpy3(dn,1,cross3(e,dc));
        axpy3(dm,1,cross3(d,de));
        const double dl_over_l=dot3(e,de)/l2;
        const double du=(dot3(de,c)+dot3(e,dc))/l2-2*u*dl_over_l;
        const double dv=(dot3(de,d)+dot3(e,dd))/l2-2*v*dl_over_l;
        Four h{};
        h[2]=times3(dn,-l/n2);
        h[3]=times3(dm,-l/m2);
        axpy3(h[2],dl_over_l-2*dot3(n,dn)/n2,g[2]);
        axpy3(h[3],dl_over_l-2*dot3(m,dm)/m2,g[3]);
        axpy3(h[1],-du,g[2]);
        axpy3(h[1],-dv,g[3]);
        axpy3(h[1],-u,h[2]);
        axpy3(h[1],-v,h[3]);
        for (int i=1;i<4;++i) axpy3(h[0],-1,h[i]);
        return h;
    }
};
} // namespace

Shell::Shell(const Points& X,const Faces& faces,double E,double nu,double t)
    : count_(X.size()),nu_(nu) {
    if (faces.empty() || count_>std::size_t(std::numeric_limits<int>::max()/3)
        || !std::isfinite(E) || !std::isfinite(t) || !(E>0 && t>0 && nu>-1 && nu<0.5))
        throw std::invalid_argument("Valve shell: invalid mesh or material");
    const double A=E*t/(1-nu*nu), D=A*t*t/12;
    if (!(A>0 && D>0) || !std::isfinite(A) || !std::isfinite(D))
        throw std::invalid_argument("Valve shell: invalid stiffness");

    struct Half { int opposite,start; std::size_t triangle; double area; };
    struct Trace { std::size_t edge; V tangent; double scale; };
    std::vector<std::vector<Trace>> traces(faces.size());
    std::map<std::pair<int,int>,Half> half;
    std::set<Tri> seen;
    membrane_.reserve(faces.size());
    for (const Tri& face:faces) {
        Tri key=face;
        std::sort(key.begin(),key.end());
        if (key[0]<0 || std::size_t(key[2])>=count_ || !seen.insert(key).second)
            throw std::invalid_argument("Valve shell: invalid or duplicate face");
        const V e=sub3(X[face[1]],X[face[0]]), c=sub3(X[face[2]],X[face[0]]);
        const double area2=twice_area(e,c), l=length3(e);
        // Invert the reference triangle map in its own orthonormal basis.
        Membrane tri{face,{},0.5*area2*A};
        tri.grad[1]={1/l,-dot3(e,c)/(l*area2)};
        tri.grad[2]={0,l/area2};
        for (int a=0;a<2;++a) tri.grad[0][a]=-tri.grad[1][a]-tri.grad[2][a];
        membrane_.push_back(tri);
        for (int i=0;i<3;++i) {
            const int a=face[i], b=face[(i+1)%3], q=face[(i+2)%3];
            const auto triangle=membrane_.size()-1;
            auto match=half.emplace(std::minmax(a,b),Half{q,a,triangle,0.5*area2});
            if (match.second) continue;
            auto& prior=match.first->second;
            if (prior.opposite<0) throw std::invalid_argument("Valve shell: non-manifold edge");
            const std::array<int,4> id{a,b,prior.opposite,q};
            const Fold f(X,id);
            // Distribute the integrated change in curvature L*theta over
            // both incident reference triangles in proportion to their area.
            // Use each triangle's own orientation even for mixed face winding.
            const double scale=f.l/(prior.area+0.5*area2);
            const V tangent=times3(f.e,1/f.l);
            traces[triangle].push_back({edges_.size(),tangent,scale});
            traces[prior.triangle].push_back({edges_.size(),tangent,prior.start==a?-scale:scale});
            edges_.push_back({id,f.angle(),D*f.l*scale});
            prior.opposite=-1;
        }
    }
    // On each face B=sum_e scale_e theta_e (m_e tensor m_e) where m_e
    // is its unit in-plane conormal. Boundary edges carry no angle jump.
    // Expand D A/2 [(1-nu) B:B + nu tr(B)^2]. The diagonal is stored
    // on the edges. The cross terms cancel spurious bend-twist coupling.
    for (std::size_t k=0;k<traces.size();++k) {
        const double DA=membrane_[k].weight*t*t/12;
        for (const auto& i:traces[k]) for (const auto& j:traces[k]) if (i.edge<j.edge) {
            const double c=dot3(i.tangent,j.tangent);
            couplings_.push_back({i.edge,j.edge,DA*i.scale*j.scale*((1-nu)*c*c+nu)});
        }
    }
}

double Shell::assemble(const Points& x,Points& gradient,const Add& add,SurfaceSlice slice) const {
    slice.validate();
    if (x.size()!=count_ || gradient.size()!=count_ || &x==&gradient)
        throw std::invalid_argument("Valve shell: incompatible positions or gradient");
    double energy=0;
    const auto constitutive=[nu=nu_](const V& strain) -> V {
        return {strain[0]+nu*strain[1],strain[1]+nu*strain[0],0.5*(1-nu)*strain[2]};
    };
    for (std::size_t t=slice.first;t<membrane_.size();t+=slice.stride) {
        const auto& tri=membrane_[t];
        const auto& id=tri.node;
        const auto& G=tri.grad;
        const V e=sub3(x[id[1]],x[id[0]]), c=sub3(x[id[2]],x[id[0]]);
        twice_area(e,c);
        const V f=times3(e,G[1][0]);
        V h=times3(e,G[1][1]);
        axpy3(h,G[2][1],c);
        // Green strain in engineering shear convention [E11,E22,2E12].
        const V strain{0.5*(dot3(f,f)-1),0.5*(dot3(h,h)-1),dot3(f,h)};
        const V stress=times3(constitutive(strain),tri.weight);
        energy+=0.5*dot3(strain,stress);
        V B[3][3];
        for (int i=0;i<3;++i) for (int k=0;k<3;++k) {
            B[i][k]={G[i][0]*f[k],G[i][1]*h[k],G[i][0]*h[k]+G[i][1]*f[k]};
            gradient[id[i]][k]+=dot3(B[i][k],stress);
        }
        if (!add) continue;
        for (int j=0;j<3;++j) for (int l=0;l<3;++l) {
            const V CB=times3(constitutive(B[j][l]),tri.weight);
            for (int i=0;i<3;++i) {
                const double geometric=G[i][0]*(stress[0]*G[j][0]+stress[2]*G[j][1])
                                      +G[i][1]*(stress[2]*G[j][0]+stress[1]*G[j][1]);
                for (int k=0;k<3;++k)
                    add(3*id[i]+k,3*id[j]+l,dot3(B[i][k],CB)+(k==l?geometric:0));
            }
        }
    }
    std::vector<Four> gradients;
    std::vector<double> angles,moments;
    gradients.reserve(edges_.size());
    angles.reserve(edges_.size());
    moments.reserve(edges_.size());
    for (const auto& edge:edges_) {
        const auto& id=edge.node;
        const Fold fold(x,id);
        const double pi=std::acos(-1.0);
        const double theta=std::remainder(fold.angle()-edge.rest,2*pi);
        if (pi-std::abs(theta)<1.e-12) throw std::domain_error("Valve shell: ambiguous fold");
        angles.push_back(theta);
        moments.push_back(edge.stiffness*theta);
        gradients.push_back(fold.gradient());
    }
    // Every edge needs its incident mixed moments. Keep that scalar pass
    // local, distributing each off-diagonal Hessian pair exactly once.
    for (std::size_t k=0;k<couplings_.size();++k) {
        const auto& pair=couplings_[k];
        const auto i=pair.i,j=pair.j;
        moments[i]+=pair.stiffness*angles[j];
        moments[j]+=pair.stiffness*angles[i];
        if (!add || k%slice.stride!=slice.first) continue;
        for (int a=0;a<4;++a) for (int b=0;b<4;++b)
            for (int k=0;k<3;++k) for (int l=0;l<3;++l) {
                const double v=pair.stiffness*gradients[i][a][k]*gradients[j][b][l];
                const int row=3*edges_[i].node[a]+k, col=3*edges_[j].node[b]+l;
                add(row,col,v);
                add(col,row,v);
            }
    }
    for (std::size_t e=slice.first;e<edges_.size();e+=slice.stride) {
        const auto& edge=edges_[e];
        const auto& id=edge.node;
        const double moment=moments[e];
        energy+=0.5*moment*angles[e];
        const auto& g=gradients[e];
        for (int i=0;i<4;++i) axpy3(gradient[id[i]],moment,g[i]);
        if (!add) continue;
        const Fold fold(x,id);
        for (int j=0;j<4;++j) for (int l=0;l<3;++l) {
            const Four h=fold.variation(g,j,l);
            for (int i=0;i<4;++i) for (int k=0;k<3;++k)
                add(3*id[i]+k,3*id[j]+l,edge.stiffness*g[i][k]*g[j][l]+moment*h[i][k]);
        }
    }
    if (!std::isfinite(energy)) throw std::domain_error("Valve shell: non-finite energy");
    return energy;
}
} // namespace eonsim::valve
