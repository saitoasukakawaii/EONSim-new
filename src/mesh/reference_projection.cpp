#include "eonsim/reference_projection.hpp"
#include "eonsim/boundary_geometry.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace eonsim {
namespace {
double dot(const Point& a,const Point& b) { double s=0;for(int i=0;i<3;++i)s+=a[i]*b[i];return s; }
Point sub(const Point& a,const Point& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
std::array<GlobalId,3> key(const ReferenceTriangle& t) { auto k=t.nodes;std::sort(k.begin(),k.end());return k; }
std::array<double,3> barycentric(const ReferenceTriangle& t,const Point& p) {
    const auto a=sub(t.points[1],t.points[0]),b=sub(t.points[2],t.points[0]),q=sub(p,t.points[0]);
    const double aa=dot(a,a),ab=dot(a,b),bb=dot(b,b),aq=dot(a,q),bq=dot(b,q),det=aa*bb-ab*ab;
    if(!std::isfinite(det)||det<=64*std::numeric_limits<double>::epsilon()*aa*bb)
        throw std::runtime_error("Degenerate reference projection triangle");
    const double v=(bb*aq-ab*bq)/det,w=(aa*bq-ab*aq)/det;
    return {1-v-w,v,w};
}
}
std::vector<ReferenceTriangle> reference_triangles(const MeshPartition& mesh,int tag) {
    const auto facets=build_boundary_facets(mesh);
    std::vector<ReferenceTriangle> result;
    for(std::size_t f=0;f<mesh.boundary.size();++f) if(mesh.boundary[f].physical_tag==tag) {
        const auto& face=mesh.boundary[f];const auto geometry=boundary_geometry(mesh,f,facets[f]);
        ReferenceTriangle t;t.id=face.global_id;t.normal=geometry.normal;t.area=geometry.area;
        for(int a=0;a<3;++a) {t.nodes[a]=mesh.nodes[face.nodes[a]].global_id;t.points[a]=mesh.nodes[face.nodes[a]].position;}
        result.push_back(t);
    }
    return result;
}
std::optional<std::array<double,3>> reference_coordinates(const ReferenceTriangle& t,const Point& p,double tolerance) {
    if(!std::isfinite(tolerance)||tolerance<=0||!std::isfinite(t.area)||t.area<=0)
        throw std::runtime_error("Invalid reference projection geometry/tolerance");
    for(const auto& x:t.points)for(double v:x)if(!std::isfinite(v))throw std::runtime_error("Nonfinite reference projection geometry");
    for(double v:p)if(!std::isfinite(v))throw std::runtime_error("Nonfinite reference projection query");
    if(std::abs(dot(sub(p,t.points[0]),t.normal))>tolerance)return {};
    auto w=barycentric(t,p);
    double length=0;for(int a=1;a<3;++a)length=std::max(length,std::sqrt(dot(sub(t.points[a],t.points[0]),sub(t.points[a],t.points[0]))));
    const double epsilon=std::max(64*std::numeric_limits<double>::epsilon(),tolerance/length);
    for(double v:w)if(!std::isfinite(v)||v< -epsilon||v>1+epsilon)return {};
    for(auto& v:w)if(std::abs(v)<=epsilon)v=0;
    double sum=w[0]+w[1]+w[2];for(auto& v:w)v/=sum;
    return w;
}
bool reference_contains(const ReferenceTriangle& master,const ReferenceTriangle& slave,double tolerance) {
    if(!std::isfinite(slave.area)||slave.area<=0||dot(master.normal,slave.normal)>-1+1e-8)return false;
    for(const auto& p:slave.points)if(!reference_coordinates(master,p,tolerance))return false;
    return true;
}
double reference_overlap_area(const ReferenceTriangle& a,const ReferenceTriangle& b,const ReferenceTriangle& master) {
    using P=std::array<double,2>;
    auto xy=[&](const Point& p){const auto w=barycentric(master,p);return P{w[1],w[2]};};
    auto cross=[](const P& u,const P& v,const P& w){return (v[0]-u[0])*(w[1]-u[1])-(v[1]-u[1])*(w[0]-u[0]);};
    std::vector<P> polygon;for(const auto& p:a.points)polygon.push_back(xy(p));
    std::array<P,3> clip;for(int i=0;i<3;++i)clip[i]=xy(b.points[i]);
    const double orientation=cross(clip[0],clip[1],clip[2])>=0?1:-1;
    for(int e=0;e<3&&!polygon.empty();++e) {
        std::vector<P> next;const auto u=clip[e],v=clip[(e+1)%3];
        for(std::size_t i=0;i<polygon.size();++i) {
            const auto p=polygon[i],q=polygon[(i+1)%polygon.size()];
            const double dp=orientation*cross(u,v,p),dq=orientation*cross(u,v,q);
            const bool inside=dp>=0,other=dq>=0;
            if(inside)next.push_back(p);
            if(inside!=other){const double s=dp/(dp-dq);next.push_back({p[0]+s*(q[0]-p[0]),p[1]+s*(q[1]-p[1])});}
        }
        polygon=std::move(next);
    }
    double twice=0;for(std::size_t i=0;i<polygon.size();++i){const auto p=polygon[i],q=polygon[(i+1)%polygon.size()];twice+=p[0]*q[1]-p[1]*q[0];}
    return std::abs(twice)*master.area;
}
void validate_reference_projection(const MeshPartition& mesh,double tolerance) {
    if(!mesh.reference_projection) {if(!mesh.trace_projection.empty())throw std::runtime_error("Projection rows without reference_projection flag");return;}
    if(mesh.topological_dimension!=3||mesh.general3d)throw std::runtime_error("Reference projection requires Tri3 traces of Tet4 domains");
    std::set<LocalId> slaves;
    for(const auto& r:mesh.trace_projection) {
        if(r.slave<0||static_cast<std::size_t>(r.slave)>=mesh.nodes.size()||!slaves.insert(r.slave).second)
            throw std::runtime_error("Invalid or duplicate reference projection slave");
        double sum=0;Point p{};std::set<LocalId> masters;
        for(int a=0;a<3;++a) {
            const auto m=r.masters[a];const auto w=r.weights[a];
            if(m<0||static_cast<std::size_t>(m)>=mesh.nodes.size()||!masters.insert(m).second||!std::isfinite(w)||w<0||w>1)
                throw std::runtime_error("Invalid reference projection donor/weight");
            sum+=w;for(int d=0;d<3;++d)p[d]+=w*mesh.nodes[m].position[d];
        }
        if(std::abs(sum-1)>1e-12)throw std::runtime_error("Reference projection must reproduce constants");
        for(int d=0;d<3;++d)if(!std::isfinite(p[d])||std::abs(p[d]-mesh.nodes[r.slave].position[d])>tolerance)
            throw std::runtime_error("Reference projection must reproduce reference coordinates");
    }
    for(const auto& r:mesh.trace_projection)for(const auto m:r.masters)if(slaves.count(m))
        throw std::runtime_error("Nested reference projection donors are unsupported");
}
void build_reference_projection(MeshPartition& mesh,int slave_tag,int master_tag,double tolerance) {
    const auto slaves=reference_triangles(mesh,slave_tag),masters=reference_triangles(mesh,master_tag);
    if(slaves.empty()||masters.empty()||slave_tag==master_tag)throw std::runtime_error("Reference projection needs two nonempty distinct traces");
    std::map<GlobalId,LocalId> local;for(std::size_t n=0;n<mesh.nodes.size();++n)local.emplace(mesh.nodes[n].global_id,n);
    std::vector<std::vector<std::size_t>> matches(masters.size());std::set<std::array<GlobalId,3>> unique;
    for(std::size_t s=0;s<slaves.size();++s) {
        if(!unique.insert(key(slaves[s])).second)throw std::runtime_error("Duplicate reference projection slave face");
        std::size_t found=masters.size();
        for(std::size_t m=0;m<masters.size();++m)if(reference_contains(masters[m],slaves[s],tolerance)) {
            if(found!=masters.size())throw std::runtime_error("Overlapping reference projection master faces");
            found=m;
        }
        if(found==masters.size())throw std::runtime_error("Reference projection requires compatible subdivision: uncovered/crossing slave face");
        matches[found].push_back(s);
    }
    for(std::size_t m=0;m<masters.size();++m) {
        double area=0;for(auto s:matches[m])area+=slaves[s].area;
        if(std::abs(area-masters[m].area)>1e-9*masters[m].area)throw std::runtime_error("Incomplete reference projection coverage");
        for(std::size_t i=0;i<matches[m].size();++i)for(std::size_t j=0;j<i;++j)
            if(reference_overlap_area(slaves[matches[m][i]],slaves[matches[m][j]],masters[m])>1e-10*masters[m].area)
                throw std::runtime_error("Overlapping reference projection slave faces");
    }
    std::set<GlobalId> slave_nodes;for(const auto& t:slaves)slave_nodes.insert(t.nodes.begin(),t.nodes.end());
    mesh.trace_projection.clear();
    for(auto id:slave_nodes) {
        const auto node=local.at(id);const auto& x=mesh.nodes[node].position;
        const ReferenceTriangle* chosen=nullptr;std::array<double,3> weights{};
        for(const auto& master:masters)if(const auto w=reference_coordinates(master,x,tolerance))
            if(!chosen||key(master)<key(*chosen)){chosen=&master;weights=*w;}
        if(!chosen)throw std::runtime_error("Uncovered reference projection node");
        TraceProjectionRow row;row.slave=node;row.weights=weights;
        for(int a=0;a<3;++a)row.masters[a]=local.at(chosen->nodes[a]);
        mesh.trace_projection.push_back(row);
    }
    mesh.reference_projection=true;validate_reference_projection(mesh,tolerance);
}
}
