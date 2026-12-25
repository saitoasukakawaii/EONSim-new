#include "eonsim/vem_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace eonsim {
namespace {

long double turn(VemPoint a,VemPoint b,VemPoint c) {
    const long double u=(static_cast<long double>(b[0])-a[0])*(static_cast<long double>(c[1])-a[1]);
    const long double v=(static_cast<long double>(c[0])-a[0])*(static_cast<long double>(b[1])-a[1]);
    const auto tol=16*std::numeric_limits<long double>::epsilon()*(std::abs(u)+std::abs(v));
    return std::abs(u-v)<=tol?0:u-v;
}

struct Segment {
    VemEdge edge;
    double left,right,bottom,top;
};

void check_intersections(const std::vector<VemPoint>& x,const std::set<VemEdge>& boundary) {
    std::vector<Segment> segments;
    for(const auto& edge:boundary) {
        const auto& a=x[edge.first];
        const auto& b=x[edge.second];
        segments.push_back({edge,std::min(a[0],b[0]),std::max(a[0],b[0]),
                            std::min(a[1],b[1]),std::max(a[1],b[1])});
    }
    std::sort(segments.begin(),segments.end(),[](const Segment& a,const Segment& b) {
        return a.left<b.left;
    });
    for(auto i=segments.begin();i!=segments.end();++i) {
        for(auto j=i+1;j!=segments.end()&&j->left<=i->right;++j) {
            if(i->top<j->bottom||i->bottom>j->top)continue;
            const auto [a,b]=i->edge;
            const auto [c,d]=j->edge;
            const auto side=[&](std::size_t p,const Segment& s) {
                const auto [u,v]=s.edge;
                const auto t=turn(x[u],x[v],x[p]);
                if(t==0&&p!=u&&p!=v&&x[p][0]>=s.left&&x[p][0]<=s.right
                       &&x[p][1]>=s.bottom&&x[p][1]<=s.top)
                    throw std::runtime_error("VEM boundary overlap or hanging vertex");
                return (t>0)-(t<0);
            };
            const int ac=side(a,*j),bc=side(b,*j),ca=side(c,*i),da=side(d,*i);
            if(ac*bc<0&&ca*da<0)throw std::runtime_error("Crossing VEM boundary edges");
        }
    }
}

// Interior edges cancel after orienting all cells positively. Away from
// edges, the number of covering cells equals the winding of the remaining
// loops. One simple CCW loop and simple disjoint CW holes bound this by one,
// avoiding an all-pairs intersection test on interior edges.
void check_loops(const std::vector<VemPoint>& x,std::map<std::size_t,std::size_t>& next) {
    std::size_t outer=0;
    while(!next.empty()) {
        const auto start=next.begin()->first;
        auto id=start;
        long double area=0;
        do {
            const auto it=next.find(id);
            if(it==next.end())throw std::runtime_error("Open VEM boundary loop");
            area+=turn(x[start],x[id],x[it->second]);
            id=it->second;
            next.erase(it);
        } while(id!=start);
        if(area==0)throw std::runtime_error("Degenerate VEM boundary loop");
        if(area>0)++outer;
    }
    if(outer!=1)throw std::runtime_error("VEM mesh requires exactly one outer boundary");
}

struct Incident {
    std::size_t cell;
    bool ascending;
    bool paired=false;
};

} // namespace

VemGeometry prepare_vem_mesh(const VemMesh& mesh) {
    if(mesh.cells.empty())throw std::runtime_error("Empty VEM mesh");
    VemGeometry result;
    result.projections.reserve(mesh.cells.size());
    std::vector<bool> used(mesh.points.size());
    std::vector<std::vector<std::size_t>> adjacent(mesh.cells.size());
    std::map<VemEdge,Incident> edges;
    std::vector<VemPoint> vertices;
    for(std::size_t k=0;k<mesh.cells.size();++k) {
        const auto& cell=mesh.cells[k];
        vertices.clear();
        for(auto id:cell) {
            if(id>=mesh.points.size())throw std::runtime_error("VEM point index out of range");
            used[id]=true;
            vertices.push_back(mesh.points[id]);
        }
        result.projections.push_back(vem_projection(vertices));
        const bool ccw=result.projections.back().counterclockwise;
        for(std::size_t i=0;i<cell.size();++i) {
            const auto a=cell[i],b=cell[(i+1)%cell.size()];
            const bool ascending=(a<b)==ccw;
            auto [it,inserted]=edges.emplace(std::minmax(a,b),Incident{k,ascending});
            if(inserted)continue;
            auto& other=it->second;
            if(other.paired||other.ascending==ascending)
                throw std::runtime_error("Non-manifold or overlapping VEM cells");
            other.paired=true;
            adjacent[k].push_back(other.cell);
            adjacent[other.cell].push_back(k);
        }
    }
    if(std::find(used.begin(),used.end(),false)!=used.end())
        throw std::runtime_error("Unused VEM point");

    std::vector<bool> visited(mesh.cells.size());
    std::vector<std::size_t> queue{0};
    visited[0]=true;
    for(std::size_t i=0;i<queue.size();++i)for(auto k:adjacent[queue[i]]) {
        if(!visited[k]) {
            visited[k]=true;
            queue.push_back(k);
        }
    }
    if(queue.size()!=mesh.cells.size())throw std::runtime_error("VEM cells must be edge-connected");

    std::map<std::size_t,std::size_t> next;
    for(const auto& [edge,incident]:edges) {
        if(incident.paired)continue;
        result.boundary.insert(edge);
        auto [a,b]=edge;
        if(!incident.ascending)std::swap(a,b);
        if(!next.emplace(a,b).second)throw std::runtime_error("Non-manifold VEM boundary vertex");
    }
    check_intersections(mesh.points,result.boundary);
    check_loops(mesh.points,next);
    return result;
}

} // namespace eonsim
