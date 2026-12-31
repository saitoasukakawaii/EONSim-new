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

/// Local coefficients for outward flux on the stationary top cap, in q's
/// velocity layout. q is built on the reference cell. Retain prescribed
/// rim samples in the flux evaluation, even though they have no free row.
inline Vector outlet_flux(const Quadratic& q,const std::vector<Face>& faces,
                          const std::vector<Point>& ref,double z) {
    const auto n=ref.size()+faces.size();
    if(!std::isfinite(z)||q.nodes.size()!=n+q.edges.size()||q.nv!=3*q.nodes.size()+3||
       ref.empty()||!std::equal(ref.begin(),ref.end(),q.nodes.begin()))
        throw std::runtime_error("Invalid P2 outlet trace");
    Vector flux(q.nv);
    if(std::none_of(ref.begin(),ref.end(),[&](Point x){return x[2]>=z;})) return flux;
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
            // P2 vertex basis functions integrate to zero. Each of the
            // three midpoint functions integrates to one third of the area.
            const double cross=(a[0]-c[0])*(b[1]-c[1])-(a[1]-c[1])*(b[0]-c[0]);
            if(!sign) sign=cross<0?-1.:1.;
            const double weight=sign*cross/6;
            if(!(weight>0&&std::isfinite(weight))) throw std::runtime_error("Invalid P2 outlet area");
            for(Edge edge:{std::minmax(prev,i),std::minmax(prev,center),std::minmax(i,center)})
                flux[3*mid.at(edge)+2]+=weight;
            prev=i;
        }
    }
    return flux;
}

} // namespace eonsim::flow3d::detail
