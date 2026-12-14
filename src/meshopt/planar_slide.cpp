#include "eonsim/meshopt_slide.hpp"
#include "eonsim/meshopt_gcl.hpp"
#include "eonsim/field_layout.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using Geometry=Tet4Topology::Nodal<Point>;
using Matrix=Tet4Vector::Matrix<double>;
using State=Tet4Vector::State<double>;
using Ids=Tet4Vector::State<PetscInt>;
using Edge=std::array<LocalId,2>;
Point sub(const Point& a,const Point& b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
Point cross(const Point& a,const Point& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double norm(const Point& a){return std::hypot(a[0],a[1],a[2]);}
Point unit(Point a){const double n=norm(a);if(!(n>0)||!std::isfinite(n))throw std::invalid_argument("Invalid planar patch normal");for(auto& v:a)v/=n;return a;}
Geometry cell_points(const Tet4& cell,const std::vector<Point>& x){
    Geometry g{};for(int a=0;a<4;++a)g[a]=x.at(cell.nodes[a]);return g;
}
Point area(const BoundaryTriangle& f,const std::vector<Point>& x){
    return cross(sub(x.at(f.nodes[1]),x.at(f.nodes[0])),sub(x.at(f.nodes[2]),x.at(f.nodes[0])));
}
std::vector<Point> normalize(const std::vector<Point>& x,const Point& origin,double scale) {
    auto y=x;for(auto& p:y)for(int i=0;i<3;++i)p[i]=(p[i]-origin[i])/scale;return y;
}
struct Patch {
    Point origin{},normal{};
    double scale=0;
    std::vector<int> mode; // 0 fixed, 1 unconstrained, 2 tangent
    std::vector<int> regions;
    GlobalId sliding=0;
};
bool cycle(const std::vector<Edge>& link) {
    std::map<LocalId,std::vector<LocalId>> graph;
    for(auto e:link){graph[e[0]].push_back(e[1]);graph[e[1]].push_back(e[0]);}
    if(graph.size()<3)return false;
    for(const auto& v:graph)if(v.second.size()!=2||v.second[0]==v.second[1])return false;
    std::set<LocalId> visited;std::vector<LocalId> stack{graph.begin()->first};
    while(!stack.empty()){auto a=stack.back();stack.pop_back();if(visited.insert(a).second)
        for(auto b:graph.at(a))stack.push_back(b);}
    return visited.size()==graph.size();
}
Patch prepare(const MeshPartition& mesh,int tag) {
    if(tag<=0||mesh.rank!=0||mesh.ranks!=1||mesh.nodes.empty()||mesh.cells.empty()||
       mesh.general3d||mesh.reference_projection||mesh.topological_dimension!=3||
       mesh.node_boundary_tags.size()!=mesh.nodes.size()||mesh.node_cell_tags.size()!=mesh.nodes.size())
        throw std::invalid_argument("Planar slide needs complete root Tet4 geometry and positive physical tag");
    Patch p;Point hi=mesh.nodes.front().position;p.origin=hi;std::vector<Point> x;
    for(const auto& n:mesh.nodes){x.push_back(n.position);for(int i=0;i<3;++i){
        if(!std::isfinite(n.position[i]))throw std::invalid_argument("Nonfinite root coordinates");
        p.origin[i]=std::min(p.origin[i],n.position[i]);hi[i]=std::max(hi[i],n.position[i]);}}
    for(int i=0;i<3;++i)p.scale=std::max(p.scale,hi[i]-p.origin[i]);
    if(!(p.scale>0)||!std::isfinite(p.scale))throw std::invalid_argument("Invalid planar mesh extent");
    x=normalize(x,p.origin,p.scale);
    std::map<Edge,int> edges;
    std::map<LocalId,std::vector<Edge>> links;
    std::set<LocalId> perimeter;
    Point anchor{};double best=0;
    for(const auto& f:mesh.boundary)if(f.physical_tag==tag){
        const auto a=area(f,x);const auto n=norm(a);
        if(!(n>0)||!std::isfinite(n))throw std::invalid_argument("Degenerate planar patch triangle");
        if(n>best){best=n;p.normal=unit(a);anchor=x.at(f.nodes[0]);}
        for(int i=0;i<3;++i){
            Edge e{f.nodes[(i+1)%3],f.nodes[(i+2)%3]};std::sort(e.begin(),e.end());
            if(++edges[e]>2)throw std::invalid_argument("Nonmanifold planar patch edge");
            links[f.nodes[i]].push_back(e);
        }
    }
    if(!(best>0))throw std::invalid_argument("Selected planar slide tag has no exterior triangles");
    for(const auto& e:edges)if(e.second==1)for(auto a:e.first)perimeter.insert(a);
    if(perimeter.empty())throw std::invalid_argument("Planar patch must have a fixed perimeter");
    for(const auto& f:mesh.boundary)if(f.physical_tag==tag){
        if(std::abs(dot(unit(area(f,x)),p.normal))<1-1e-10)
            throw std::invalid_argument("Selected slide patch is not planar");
        for(auto a:f.nodes)if(std::abs(dot(sub(x[a],anchor),p.normal))>1e-11)
            throw std::invalid_argument("Selected slide patch is not coplanar");
    }
    p.mode.resize(x.size());
    for(std::size_t a=0;a<x.size();++a){
        const auto& tags=mesh.node_boundary_tags[a];const auto& regions=mesh.node_cell_tags[a];
        if(regions.size()!=1)continue;
        if(tags.empty()){p.mode[a]=1;continue;}
        const auto it=links.find(static_cast<LocalId>(a));
        if(tags.size()==1&&tags.front()==tag&&it!=links.end()&&!perimeter.count(static_cast<LocalId>(a))&&cycle(it->second)){
            p.mode[a]=2;++p.sliding;
        }
    }
    if(!p.sliding)throw std::invalid_argument("Selected planar patch has no eligible interior sliding nodes");
    std::set<int> regions;for(const auto& cell:mesh.cells)regions.insert(cell.physical_tag);
    p.regions.assign(regions.begin(),regions.end());
    return p;
}
std::vector<int> distribute(MPI_Comm comm,const MeshPartition& root,const MeshPartition& mesh,
                            const Patch& patch,int rank,int ranks){
    std::vector<GlobalId> local_ids,all_ids;
    std::vector<int> counts,offsets,send,receive;
    int n=0;
    collective::local_stage(comm,"Planar slide local layout",[&]{
        if(mesh.rank!=rank||mesh.ranks!=ranks||mesh.general3d||mesh.reference_projection||
           mesh.topological_dimension!=3||mesh.owned_nodes>mesh.nodes.size()||
           mesh.nodes.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())||
           mesh.node_boundary_tags.size()!=mesh.nodes.size()||mesh.node_cell_tags.size()!=mesh.nodes.size())
            throw std::invalid_argument("Invalid planar slide local partition");
        n=static_cast<int>(mesh.nodes.size());receive.resize(n);
        local_ids.reserve(n);for(const auto& x:mesh.nodes)local_ids.push_back(x.global_id);
        if(rank==0){counts.resize(ranks);offsets.resize(ranks);}
    });
    collective::check(comm,MPI_Gather(&n,1,MPI_INT,counts.data(),1,MPI_INT,0,comm));
    collective::local_stage(comm,"Planar slide counts",[&]{
        if(rank!=0)return;
        int total=0;for(int i=0;i<ranks;++i){
            if(counts[i]<0||counts[i]>std::numeric_limits<int>::max()-total)
                throw std::runtime_error("Planar slide MPI count limit");
            offsets[i]=total;total+=counts[i];
        }
        all_ids.resize(total);send.resize(total);
    });
    collective::check(comm,MPI_Gatherv(local_ids.data(),n,MPI_INT64_T,all_ids.data(),
        counts.data(),offsets.data(),MPI_INT64_T,0,comm));
    collective::local_stage(comm,"Planar slide stable identity",[&]{
        if(rank!=0)return;
        std::map<GlobalId,int> modes;
        for(std::size_t a=0;a<root.nodes.size();++a)
            if(!modes.emplace(root.nodes[a].global_id,patch.mode[a]).second)
                throw std::runtime_error("Duplicate root planar slide node");
        for(std::size_t a=0;a<all_ids.size();++a)send[a]=modes.at(all_ids[a]);
    });
    collective::check(comm,MPI_Scatterv(send.data(),counts.data(),offsets.data(),MPI_INT,
        receive.data(),n,MPI_INT,0,comm));
    return receive;
}
}

Result optimize_planar_slide(MPI_Comm comm,const MeshPartition& root,const MeshPartition& mesh,
        const Options& o,int tag,GlobalId& eligible) {
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&ranks));
    const double params[]{double(tag),double(static_cast<int>(o.method)),double(o.matrix_free),
        o.weight_power,o.min_ratio,o.min_relative_volume,double(o.backtracks),
        o.solver.relative_tolerance,o.solver.absolute_tolerance,double(o.solver.maximum_iterations),
        o.metric[0],o.metric[1],o.metric[2],o.metric[3],o.metric[4],o.metric[5],o.metric[6],o.metric[7],o.metric[8]};
    double canonical[19];std::copy(params,params+19,canonical);
    collective::check(comm,MPI_Bcast(canonical,19,MPI_DOUBLE,0,comm));
    int variable=!o.cell_metrics.empty();
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&variable,1,MPI_INT,MPI_MAX,comm));
    Patch patch;
    collective::local_stage(comm,"Planar slide controls and root geometry",[&]{
        if(!std::equal(params,params+19,canonical)||o.method!=Options::Method::elliptic_tensor||o.matrix_free||
           !(o.weight_power>=0&&o.weight_power<=2)||!(o.min_ratio>=0&&o.min_ratio<=1)||
           !(o.min_relative_volume>0&&o.min_relative_volume<=1)||o.backtracks<1||o.backtracks>60||
           !(o.solver.relative_tolerance>0)||!std::isfinite(o.solver.relative_tolerance)||
           !(o.solver.absolute_tolerance>0)||!std::isfinite(o.solver.absolute_tolerance)||
           o.solver.maximum_iterations<1||!o.solver.fields.empty()||!o.solver.pc_recipe.empty()||
           (variable&&o.cell_metrics.size()!=mesh.cells.size()))
            throw std::invalid_argument("Invalid or inconsistent planar elliptic slide controls");
        validate_metric(o.metric);for(const auto& m:o.cell_metrics)validate_metric(m);
        if(rank==0)patch=prepare(root,tag);
    });
    collective::check(comm,MPI_Bcast(patch.origin.data(),3,MPI_DOUBLE,0,comm));
    collective::check(comm,MPI_Bcast(patch.normal.data(),3,MPI_DOUBLE,0,comm));
    collective::check(comm,MPI_Bcast(&patch.scale,1,MPI_DOUBLE,0,comm));
    collective::check(comm,MPI_Bcast(&patch.sliding,1,MPI_INT64_T,0,comm));
    eligible=patch.sliding;
    int nregions=0;
    collective::local_stage(comm,"Planar slide regions",[&]{
        if(rank==0){
            if(patch.regions.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::runtime_error("Planar slide region count limit");
            nregions=static_cast<int>(patch.regions.size());
        }
    });
    collective::check(comm,MPI_Bcast(&nregions,1,MPI_INT,0,comm));
    collective::local_stage(comm,"Planar slide region allocation",[&]{patch.regions.resize(nregions);});
    collective::check(comm,MPI_Bcast(patch.regions.data(),nregions,MPI_INT,0,comm));
    const auto modes=distribute(comm,root,mesh,patch,rank,ranks);
    int axis=0;for(int i=1;i<3;++i)if(std::abs(patch.normal[i])<std::abs(patch.normal[axis]))axis=i;
    Point e{};e[axis]=1.;const auto t1=unit(cross(patch.normal,e));
    const std::array<Point,3> basis{t1,cross(patch.normal,t1),patch.normal};
    std::vector<Point> original,x;
    std::vector<Tet4Geometry> geometry;
    std::vector<int> region;
    std::vector<double> before_region;
    AlgebraLayout layout;
    std::vector<PetscInt> fixed;std::vector<double> zero;
    GlobalId local_slide=0,local_fixed=0;
    collective::local_stage(comm,"Planar slide local geometry and constraints",[&]{
        layout=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        original.reserve(mesh.nodes.size());
        for(std::size_t a=0;a<mesh.nodes.size();++a){
            original.push_back(mesh.nodes[a].position);
            const auto& bt=mesh.node_boundary_tags[a];const auto& ct=mesh.node_cell_tags[a];
            if((modes[a]==1&&(!bt.empty()||ct.size()!=1))||
               (modes[a]==2&&(bt.size()!=1||bt.front()!=tag||ct.size()!=1))||
               modes[a]<0||modes[a]>2)throw std::runtime_error("Planar slide classification differs from partition");
            if(a<mesh.owned_nodes){
                if(modes[a]==2)++local_slide;
                if(modes[a]==0)++local_fixed;
                for(int j=0;j<3;++j)if(modes[a]==0||(modes[a]==2&&j==2)){
                    fixed.push_back(layout.local_to_global.at(3*a+j));zero.push_back(0.);
                }
            }
        }
        x=normalize(original,patch.origin,patch.scale);
        before_region.assign(nregions,0.);
        geometry.reserve(mesh.cells.size());region.reserve(mesh.cells.size());
        for(const auto& cell:mesh.cells){
            auto i=std::lower_bound(patch.regions.begin(),patch.regions.end(),cell.physical_tag);
            if(i==patch.regions.end()||*i!=cell.physical_tag)throw std::runtime_error("Unknown local material");
            region.push_back(static_cast<int>(i-patch.regions.begin()));
            geometry.push_back(tet4_geometry(cell_points(cell,x)));
            before_region[region.back()]+=geometry.back().volume;
        }
    });
    GlobalId counts[]{local_slide,local_fixed};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_INT64_T,MPI_SUM,comm));
    if(counts[0]!=eligible||counts[1]<=0)throw std::runtime_error("Invalid planar slide owned constraints");
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,before_region.data(),nregions,MPI_DOUBLE,MPI_SUM,comm));
    const auto q0=quality(comm,mesh,x);
    Result result;result.coordinates=original;result.before=quality(comm,mesh,original);result.after=result.before;
    LinearSystem system(comm,layout);
    std::vector<Tet4Scalar::Matrix<double>> stiffness;
    collective::local_stage(comm,"Planar slide tangent-basis assembly",[&]{
        stiffness.reserve(mesh.cells.size());
        for(std::size_t k=0;k<mesh.cells.size();++k){
            const auto& cell=mesh.cells[k];const auto& g=geometry[k];
            const auto& metric=variable?o.cell_metrics[k]:o.metric;
            const double w=std::pow(q0.volume/(mesh.global_cells*g.volume),o.weight_power);
            auto scalar=scalar_tensor_diffusion(g,metric,w);stiffness.push_back(scalar);
            Ids ids{};Matrix mat{};State load{};std::array<Point,4> rotated{};
            for(int a=0;a<4;++a)for(int c=0;c<3;++c){
                ids[3*a+c]=layout.local_to_global.at(3*cell.nodes[a]+c);
                rotated[a][c]=dot(basis[c],sub(x[cell.nodes[a]],x[cell.nodes[0]]));
            }
            // A common orthogonal basis leaves the scalar-times-identity
            // diffusion blocks unchanged. Solve for displacement, not absolute
            // coordinates: K delta = -K x with zero constrained components.
            for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int c=0;c<3;++c){
                const double v=scalar[4*a+b];mat[12*(3*a+c)+3*b+c]=v;
                load[3*a+c]-=v*rotated[b][c];
            }
            system.add(12,ids.data(),mat.data(),load.data());
        }
    });
    system.constrain(fixed,zero);
    const auto solved=system.solve(o.solver,false);result.linear_iterations=solved.iterations;
    std::vector<Point> direction;
    double move=0.;
    collective::local_stage(comm,"Planar slide displacement reconstruction",[&]{
        if(solved.values.size()!=3*x.size())throw std::runtime_error("Planar slide solution size mismatch");
        direction.resize(x.size());
        for(std::size_t a=0;a<x.size();++a){
            if(modes[a]==0)continue;
            for(int j=0;j<(modes[a]==2?2:3);++j)for(int c=0;c<3;++c)
                direction[a][c]+=basis[j][c]*solved.values[3*a+j];
            if(!std::isfinite(norm(direction[a])))throw std::runtime_error("Nonfinite planar slide displacement");
            if(a<mesh.owned_nodes)move=std::max(move,norm(direction[a]));
        }
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&move,1,MPI_DOUBLE,MPI_MAX,comm));
    const auto energy=[&](const std::vector<Point>& y){
        double value=0.;
        collective::local_stage(comm,"Planar slide energy",[&]{
            for(std::size_t k=0;k<mesh.cells.size();++k){
                const auto z=cell_points(mesh.cells[k],y);const auto& a=stiffness[k];
                for(int i=1;i<4;++i)for(int j=1;j<4;++j)
                    value+=.5*a[4*i+j]*dot(sub(z[i],z[0]),sub(z[j],z[0]));
            }
            if(!std::isfinite(value))throw std::runtime_error("Nonfinite planar slide energy");
        });
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_SUM,comm));
        return value;
    };
    result.objective_before=result.objective_after=energy(x);
    result.status=move<1e-12?"stationary":"quality_stalled";
    for(int k=0;k<o.backtracks&&move>=1e-12;++k){
        const double alpha=std::ldexp(1.,-k);
        std::vector<Point> physical,y;
        std::vector<double> after_region;
        try{
            collective::trial_stage<StepRejected>(comm,"Planar slide trial path",[&]{
                physical=original;after_region.assign(nregions,0.);
                for(std::size_t a=0;a<x.size();++a)if(modes[a]!=0)for(int c=0;c<3;++c)
                    physical[a][c]+=alpha*patch.scale*direction[a][c];
                y=normalize(physical,patch.origin,patch.scale);
                for(std::size_t a=0;a<x.size();++a)if(modes[a]==2&&
                    std::abs(dot(sub(y[a],x[a]),patch.normal))>1e-11)
                    throw StepRejected("Planar slide normal displacement");
                for(const auto& face:mesh.boundary)if(face.physical_tag==tag){
                    const auto n0=area(face,x),n1=area(face,y);
                    if(!(dot(n0,n1)>1e-8*dot(n0,n0)))throw StepRejected("Planar slide face orientation");
                }
                for(std::size_t i=0;i<mesh.cells.size();++i){
                    const auto g=linear_tet_gcl(cell_points(mesh.cells[i],x),
                        cell_points(mesh.cells[i],y),o.min_relative_volume);
                    after_region[region[i]]+=g.after;
                }
            });
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,after_region.data(),nregions,MPI_DOUBLE,MPI_SUM,comm));
            bool volumes=true;
            for(int i=0;i<nregions;++i)if(std::abs(after_region[i]-before_region[i])>1e-10*before_region[i])volumes=false;
            const auto q=quality(comm,mesh,physical);const auto objective=energy(y);
            if(volumes&&q.minimum+1e-13>=result.before.minimum&&q.mean+1e-13>=result.before.mean&&
                q.minimum>=o.min_ratio&&std::abs(q.volume-result.before.volume)<=1e-10*result.before.volume&&
                objective<=result.objective_before+1e-13*std::max(1.,std::abs(result.objective_before))){
                result.coordinates=std::move(physical);result.after=q;result.objective_after=objective;
                result.accepted_steps=1;result.status=k==0?"stationary_solution":"damped_solution";return result;
            }
        }catch(const StepRejected&){}
        ++result.rejected_steps;
    }
    if(result.after.minimum<o.min_ratio)throw StepRejected("Planar slide quality floor");
    return result;
}
}
