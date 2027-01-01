#pragma once
#include "eonsim/vem_flow3d_detail.hpp"
#include "eonsim/vem_flow3d_quadratic.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::flow3d::detail {

/// Use a fresh topology(mesh). The prescribed stationary plane z is the
/// maximum vertex height. Return all outlet trace IDs (including the rim)
/// as a mask. Only nodes not shared with another exterior patch are freed.
/// Existing free velocity rows keep their IDs. Number pressures afterwards.
inline std::vector<bool> open_outlet(const Mesh& mesh,Topology& t,double z) {
    if(!std::isfinite(z)||t.base.size()<mesh.vertices.size()||t.pressures<0)
        throw std::runtime_error("Invalid P2 outlet geometry");
    for(const auto& x:mesh.vertices)
        if(!std::isfinite(x[2])||x[2]>z) throw std::runtime_error("Outlet must lie at maximum z");
    std::vector<bool> cap(t.base.size()),other(t.base.size());
    std::map<int,Face> graph;
    for(const auto& item:t.sides) {
        const auto& s=item.second;
        const bool top=std::all_of(s.loop.begin(),s.loop.end(),
            [&](int i){return mesh.vertices.at(i)[2]==z;});
        if(top&&s.shared) throw std::runtime_error("Interior face in P2 outlet plane");
        if(s.shared) continue;
        auto& marked=top?cap:other;
        marked.at(s.id)=true;
        int prev=s.loop.back();
        for(int i:s.loop) {
            const int mid=t.midpoints.at(std::minmax(prev,i));
            marked.at(i)=marked.at(mid)=marked.at(t.midpoints.at(std::minmax(i,s.id)))=true;
            if(top) {
                // Cap faces must connect by edges, not just a single vertex.
                graph[s.id].push_back(mid);
                graph[mid].push_back(s.id);
            }
            prev=i;
        }
    }
    if(graph.empty()) throw std::runtime_error("Missing P2 outlet");
    Face queue{graph.begin()->first};
    std::vector<bool> seen(t.base.size());
    seen[queue.front()]=true;
    for(std::size_t i=0;i<queue.size();++i) for(int j:graph.at(queue[i]))
        if(!seen[j]) { seen[j]=true; queue.push_back(j); }
    if(queue.size()!=graph.size()) throw std::runtime_error("Disconnected P2 outlet");
    for(std::size_t i=0;i<mesh.vertices.size();++i)
        if(mesh.vertices[i][2]==z&&!cap[i]) throw std::runtime_error("Ambiguous P2 outlet plane");
    std::size_t count=0;
    for(std::size_t i=0;i<cap.size();++i) if(cap[i]) {
        if(t.base[i]>=0) throw std::runtime_error("P2 outlet already numbered");
        if(!other[i]) ++count;
    }
    if(!count||count>std::size_t((std::numeric_limits<int>::max()-t.pressures)/3))
        throw std::runtime_error("Invalid P2 outlet size");
    for(std::size_t i=0;i<cap.size();++i) if(cap[i]&&!other[i]) {
        t.base[i]=t.pressures;
        t.pressures+=3;
    }
    return cap;
}

struct OutletTriangle {
    std::array<std::size_t,6> node; // a, b, fan center, ab, bc, ca
    double area;
};

/// Both boundary forms use the same stationary P2 fan triangles.
inline std::vector<OutletTriangle> outlet_triangles(const Quadratic& q,const std::vector<Face>& faces,
                                                     const std::vector<Point>& ref,double z) {
    const auto n=ref.size()+faces.size();
    if(!std::isfinite(z)||q.nodes.size()!=n+q.edges.size()||q.nv!=3*q.nodes.size()+3||
       ref.empty()||!std::equal(ref.begin(),ref.end(),q.nodes.begin()))
        throw std::runtime_error("Invalid P2 outlet trace");
    std::vector<OutletTriangle> triangles;
    if(std::none_of(ref.begin(),ref.end(),[&](Point x){return x[2]>=z;})) return triangles;
    for(const auto& x:ref) if(!(x[2]<=z)) throw std::runtime_error("Cell above P2 outlet");
    std::map<Edge,std::size_t> mid;
    for(std::size_t i=0;i<q.edges.size();++i) {
        const auto [a,b]=q.edges[i];
        mid.emplace(Edge{a,b},n+i);
    }
    for(std::size_t f=0;f<faces.size();++f) {
        const auto& face=faces[f];
        if(face.size()<3) throw std::runtime_error("Invalid P2 outlet face");
        if(!std::all_of(face.begin(),face.end(),[&](int i){return ref.at(i)[2]==z;})) continue;
        const int center=int(ref.size()+f);
        const auto& c=q.nodes[center];
        int prev=face.back();
        double sign=0;
        for(int i:face) {
            const auto& a=ref[prev];
            const auto& b=ref[i];
            const double cross=(a[0]-c[0])*(b[1]-c[1])-(a[1]-c[1])*(b[0]-c[0]);
            if(!sign) sign=cross<0?-1.:1.;
            const double area=sign*cross/2;
            if(!(area>0&&std::isfinite(area))) throw std::runtime_error("Invalid P2 outlet area");
            triangles.push_back({{std::size_t(prev),std::size_t(i),std::size_t(center),
                mid.at(std::minmax(prev,i)),mid.at(std::minmax(i,center)),mid.at(std::minmax(center,prev))},area});
            prev=i;
        }
    }
    return triangles;
}

/// Local coefficients for outward flux on the stationary top cap, in q's
/// velocity layout. Retain prescribed rim samples even without a free row.
inline Vector outlet_flux(const Quadratic& q,const std::vector<Face>& faces,
                          const std::vector<Point>& ref,double z) {
    const auto triangles=outlet_triangles(q,faces,ref,z);
    Vector flux(q.nv);
    // Only midpoint basis functions have nonzero integrals, each area/3.
    for(const auto& t:triangles) for(int i=3;i<6;++i) flux[3*t.node[i]+2]+=t.area/3;
    return flux;
}

/// Unit-coefficient backflow traction on a fixed z-max outlet. The caller
/// supplies the density and stabilization factor. Cache per reference cell.
struct Backflow {
    Backflow(const Quadratic& q,const std::vector<Face>& faces,const std::vector<Point>& ref,double z)
        : n(q.nv),triangles(outlet_triangles(q,faces,ref,z)) {}

    /// Integral of phi_i max(-u_z,0) u or its directional linearization.
    /// At zero normal speed use the inactive generalized derivative.
    Vector apply(const Vector& u,const Vector* du=nullptr) const {
        if(u.size()!=n||(du&&du->size()!=n)) throw std::runtime_error("Invalid P2 backflow field");
        struct Sample { std::array<double,6> phi; double weight; };
        // Duffy map with the fan center as apex. Degree-six products on
        // a triangle transform to degrees at most (7,6) with the Jacobian.
        // Positive weights retain nonnegative work even on a split sign.
        static constexpr auto rule=[] {
            constexpr double x[]={.06943184420297371,.33000947820757187,
                                  .6699905217924281,.9305681557970262};
            constexpr double w[]={.17392742256872693,.32607257743127307,
                                  .32607257743127307,.17392742256872693};
            std::array<Sample,16> result{};
            for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
                const double c=x[i],b=x[j]*(1-c),a=(1-x[j])*(1-c);
                result[4*i+j]={{a*(2*a-1),b*(2*b-1),c*(2*c-1),4*a*b,4*b*c,4*c*a},
                               2*(1-c)*w[i]*w[j]};
            }
            return result;
        }();
        Vector out(n);
        for(const auto& t:triangles) for(const auto& s:rule) {
            auto value=[&](const Vector& field) {
                Point a{};
                for(int i=0;i<6;++i) for(int d=0;d<3;++d)
                    a[d]+=s.phi[i]*field[3*t.node[i]+d];
                return a;
            };
            const auto v=value(u);
            if(v[2]>=0) continue;
            const auto a=du?value(*du):v;
            for(int d=0;d<3;++d) {
                const double f=-t.area*s.weight*(v[2]*a[d]+(du?a[2]*v[d]:0.));
                for(int i=0;i<6;++i) out[3*t.node[i]+d]+=s.phi[i]*f;
            }
        }
        for(double x:out) if(!std::isfinite(x)) throw std::runtime_error("Nonfinite P2 backflow");
        return out;
    }

private:
    std::size_t n;
    std::vector<OutletTriangle> triangles;
};
} // namespace eonsim::flow3d::detail
