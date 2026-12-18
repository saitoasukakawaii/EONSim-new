#include "eonsim/fluid_boundary.hpp"
#include "eonsim/quadrature.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
namespace eonsim {
std::array<QuadSurfacePoint,16> quad_surface_quadrature(const MeshPartition& mesh,const BoundaryFace3D& face)
{
    if(face.vertices!=4) throw std::runtime_error("Hex8 boundary requires Quad4 faces");
    std::array<Point,4> x;
    for(int a=0;a<4;++a) x[a]=mesh.nodes.at(face.nodes[a]).position;
    using Line=GaussLegendre<4>;
    std::array<QuadSurfacePoint,16> rule{};
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
        const double r=Line::points[i],s=Line::points[j];
        auto& q=rule[4*i+j];
        q.value={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};
        Point dr{},ds{};
        // Edge differences keep derivatives independent of a large coordinate offset.
        q.position=x[0];
        for(int c=0;c<3;++c) {
            dr[c]=(1-s)*(x[1][c]-x[0][c])+s*(x[2][c]-x[3][c]);
            ds[c]=(1-r)*(x[3][c]-x[0][c])+r*(x[2][c]-x[1][c]);
            for(int a=1;a<4;++a) q.position[c]+=q.value[a]*(x[a][c]-x[0][c]);
            if(!std::isfinite(q.position[c])) throw std::runtime_error("Nonfinite Quad4 position");
        }
        const Point area{dr[1]*ds[2]-dr[2]*ds[1],dr[2]*ds[0]-dr[0]*ds[2],dr[0]*ds[1]-dr[1]*ds[0]};
        const double measure=std::hypot(area[0],area[1],area[2]);
        q.weight=Line::weights[i]*Line::weights[j]*measure;
        if(!(q.weight>0)||!std::isfinite(q.weight)) throw std::runtime_error("Invalid Quad4 surface measure");
        for(int c=0;c<3;++c) q.normal[c]=area[c]/measure;
    }
    return rule;
}

namespace {
// Both paths expose a physical quadrature rule. Only the first three basis
// values are active on Tri3. The caller consumes one face at a time.
template<class Work>
void visit_surfaces(const MeshPartition& mesh,const std::vector<TriangleGeometry>& surfaces,Work&& work)
{
    if(mesh.general3d) {
        for(const auto& face:mesh.faces3) work(face,quad_surface_quadrature(mesh,face));
        return;
    }
    for(std::size_t f=0;f<mesh.boundary.size();++f) {
        const auto& face=mesh.boundary[f];
        const auto& g=surfaces.at(f);
        std::array<QuadSurfacePoint,BoundaryQuadrature::size> rule{};
        for(int i=0;i<BoundaryQuadrature::size;++i) {
            const auto& q=BoundaryQuadrature::points[i];
            rule[i].weight=g.area*q.weight;
            rule[i].normal=g.normal;
            for(int a=0;a<Tri3Topology::nodes;++a) {
                rule[i].value[a]=q.shape[a];
                for(int c=0;c<3;++c) rule[i].position[c]+=q.shape[a]*mesh.nodes[face.nodes[a]].position[c];
            }
        }
        work(face,rule);
    }
}

Point evaluate(const FluidBoundary& b,const Point& x) {
    Point v=b.value;
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) v[i]+=b.gradient[Space3::index(i,j)]*(x[j]-b.origin[j]);
    for(double value:v) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite evaluated boundary value");
    return v;
}
bool equal(double a,double b) { return std::abs(a-b)<=1e-12*std::max({1.,std::abs(a),std::abs(b)}); }
struct NodalBoundary {
    Space3::Vector<bool> fixed{};
    Point value{},ramp{};
};
NodalBoundary merged_boundary(const MeshPartition& mesh,std::size_t node,const std::vector<FluidBoundary>& boundaries,
                              const std::map<int,std::vector<std::size_t>>& lookup,bool transient) {
    NodalBoundary result;
    for(int tag:mesh.node_boundary_tags[node]) if(!lookup.count(tag))
        throw std::runtime_error("Missing condition for boundary tag "+std::to_string(tag));
    for(int tag:mesh.node_boundary_tags[node]) for(auto index:lookup.at(tag)) {
        const auto& b=boundaries.at(index);
        if(b.type!=FluidBoundary::Type::velocity) continue;
        const auto value=evaluate(b,mesh.nodes[node].position);
        for(int c:b.components) {
            if(result.fixed[c]&&(!equal(value[c],result.value[c])||(transient&&value[c]!=0&&result.ramp[c]!=b.ramp_time)))
                throw std::runtime_error("Conflicting velocity/displacement conditions at mesh node "+std::to_string(mesh.nodes[node].global_id));
            result.fixed[c]=true; result.value[c]=value[c]; result.ramp[c]=b.ramp_time;
        }
    }
    return result;
}
}
double boundary_scale(double ramp_time,double t,bool transient) { return transient&&ramp_time>0?std::min(t/ramp_time,1.):1.; }
FluidBoundaryPlan prepare_vector_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries,const std::vector<TriangleGeometry>& surfaces,
    int stride,bool transient,std::optional<PressureGauge> gauge)
{
    std::map<int,std::vector<std::size_t>> lookup;
    for(std::size_t i=0;i<boundaries.size();++i) lookup[boundaries[i].tag].push_back(i);
    std::vector<int> seen(boundaries.size(),0),all(seen.size());
    std::map<double,std::size_t> ramps;
    if(gauge) for(const auto& b:boundaries) ramps.emplace(transient?b.ramp_time:0,ramps.size());
    std::vector<double> local(2*ramps.size(),0),global(local.size());
    int gauge_count=0,gauge_total=0;
    double free_normal=0,total_free=0;
    FluidBoundaryPlan plan;
    collective::local_stage(comm,"Vector boundary preparation",[&] {
        visit_surfaces(mesh,surfaces,[&](const auto& face,const auto& rule) {
            const auto matches=lookup.find(face.physical_tag);
            if(matches==lookup.end()) throw std::runtime_error("Missing condition for boundary tag "+std::to_string(face.physical_tag));
            const int nodes=static_cast<int>(face.nodes.size());
            if(stride==Tet4Flow::components) for(int a=0;a<nodes;++a) {
                // A shared edge can combine several component constraints. Use
                // the final nodal data to test each independent ramp's net flux.
                const auto b=merged_boundary(mesh,face.nodes[a],boundaries,lookup,transient);
                for(int c=0;c<3;++c) {
                    if(!b.fixed[c]) {
                        for(const auto& q:rule) free_normal+=q.weight*q.normal[c]*q.normal[c];
                    } else if(gauge) {
                        const auto offset=2*ramps.at(transient?b.ramp[c]:0);
                        double flux=0;
                        for(const auto& q:rule) flux+=q.weight*q.value[a]*q.normal[c]*b.value[c];
                        local[offset]+=flux;
                        local[offset+1]+=std::abs(flux);
                    }
                }
            }
            for(auto index:matches->second) {
                seen[index]=1;
                const auto& b=boundaries[index];
                if(b.type==FluidBoundary::Type::velocity) continue;
                SurfaceLoad load{};
                load.boundary_index=index;
                load.dofs=3*nodes;
                for(int a=0;a<nodes;++a) for(int c=0;c<3;++c)
                    load.ids[3*a+c]=layout.local_to_global[stride*face.nodes[a]+c];
                for(const auto& q:rule) {
                    Point traction{};
                    if(b.type==FluidBoundary::Type::pressure) {
                        // Integrate the unit shape for a time-varying pressure.
                        // Its absolute value is supplied at the time integrator stage.
                        const double pressure=b.pressure_time?1.:b.pressure;
                        for(int c=0;c<3;++c) traction[c]=-pressure*q.normal[c];
                    } else traction=evaluate(b,q.position);
                    for(int a=0;a<nodes;++a) for(int c:b.components)
                        load.residual[3*a+c]-=q.weight*q.value[a]*traction[c];
                }
                for(double value:load.residual) if(!std::isfinite(value))
                    throw std::runtime_error("Nonfinite integrated surface load");
                plan.loads.push_back(load);
            }
        });
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const auto b=merged_boundary(mesh,n,boundaries,lookup,transient);
            for(int c=0;c<Space3::dimension;++c) if(b.fixed[c])
                plan.constraints.push_back({layout.local_to_global[stride*n+c],b.value[c],b.ramp[c]});
            if(gauge&&mesh.nodes[n].global_id==gauge->node) {
                ++gauge_count;
                plan.constraints.push_back({layout.local_to_global[Tet4Flow::dof(n,Tet4Flow::pressure)],gauge->value,0});
            }
        }
    });
    MPI_Allreduce(seen.data(),all.data(),static_cast<int>(all.size()),MPI_INT,MPI_MAX,comm);
    for(std::size_t i=0;i<all.size();++i) if(!all[i]) throw std::runtime_error("Configured boundary tag not found: "+std::to_string(boundaries[i].tag));
    if(stride==Tet4Flow::components) {
        MPI_Allreduce(&free_normal,&total_free,1,MPI_DOUBLE,MPI_SUM,comm);
        if(total_free<1e-20&&!gauge) throw std::runtime_error("Closed normal-velocity boundary requires pressure_gauge or mean normalization");
        if(total_free>=1e-20&&gauge) throw std::runtime_error("Pressure gauge conflicts with free normal boundary");
    }
    if(gauge) {
        MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPI_DOUBLE,MPI_SUM,comm);
        for(std::size_t i=0;i<global.size();i+=2)
            if(!std::isfinite(global[i])||!std::isfinite(global[i+1])||std::abs(global[i])>1e-11*std::max(1.,global[i+1]))
                throw std::runtime_error("Incompatible prescribed net boundary flux");
        MPI_Allreduce(&gauge_count,&gauge_total,1,MPI_INT,MPI_SUM,comm);
        if(gauge_total!=1) throw std::runtime_error("Pressure gauge must name exactly one mesh node");
    }
    return plan;
}
FluidBoundaryPlan prepare_fluid_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const FluidConfig& config,const std::vector<TriangleGeometry>& surfaces)
{
    auto gauge=config.pressure_gauge;
    if(config.mean_pressure) {
        GlobalId local=std::numeric_limits<GlobalId>::max(),global;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) local=std::min(local,mesh.nodes[n].global_id);
        MPI_Allreduce(&local,&global,1,MPI_INT64_T,MPI_MIN,comm);
        gauge=PressureGauge{global,0};
    }
    return prepare_vector_boundaries(comm,mesh,layout,config.boundaries,surfaces,Tet4Flow::components,
        config.mode==FluidConfig::Mode::transient,gauge);
}
std::vector<double> fluid_boundary_signature(const FluidConfig& config)
{
    std::vector<double> values{double(config.boundaries.size())};
    for(const auto& b:config.boundaries) {
        values.insert(values.end(),{double(b.tag),double(b.type),b.pressure,b.ramp_time,double(b.components.size())});
        for(int c:b.components) values.push_back(c);
        values.insert(values.end(),b.value.begin(),b.value.end());
        values.insert(values.end(),b.origin.begin(),b.origin.end());
        values.insert(values.end(),b.gradient.begin(),b.gradient.end());
        if(b.pressure_time) {
            const auto& p=*b.pressure_time;
            values.insert(values.end(),{20505.,p.amplitude,p.period,p.ramp_time});
            p.append_sample_signature(values);
        }
    }
    values.push_back(config.mean_pressure?1:0);
    values.push_back(config.pressure_gauge?1:0);
    if(config.pressure_gauge) {
        const auto id=static_cast<std::uint64_t>(config.pressure_gauge->node);
        values.insert(values.end(),{double(id>>32),double(id&0xffffffffULL),config.pressure_gauge->value});
    }
    return values;
}
std::vector<BoundarySummary> summarize_fluid_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const FluidConfig& config,const std::vector<TriangleGeometry>& surfaces,const std::vector<double>& state)
{
    std::map<int,std::size_t> offsets;
    for(const auto& b:config.boundaries) offsets.emplace(b.tag,3*offsets.size());
    std::vector<double> local(3*offsets.size(),0),sum(local.size());
    collective::local_stage(comm,"Fluid boundary diagnostics",[&] {
        visit_surfaces(mesh,surfaces,[&](const auto& face,const auto& rule) {
            const auto i=offsets.at(face.physical_tag);
            for(const auto& q:rule) {
                local[i]+=q.weight;
                for(std::size_t a=0;a<face.nodes.size();++a) {
                    const auto n=face.nodes[a];
                    const double weight=q.weight*q.value[a];
                    for(int c=0;c<3;++c) local[i+1]+=weight*q.normal[c]*state[Tet4Flow::dof(n,c)];
                    local[i+2]+=weight*state[Tet4Flow::dof(n,Tet4Flow::pressure)];
                }
            }
        });
    });
    MPI_Allreduce(local.data(),sum.data(),static_cast<int>(sum.size()),MPI_DOUBLE,MPI_SUM,comm);
    std::vector<BoundarySummary> result;
    for(const auto& [tag,i]:offsets) {
        if(!(sum[i]>0)||!std::isfinite(sum[i])||!std::isfinite(sum[i+1])||!std::isfinite(sum[i+2]))
            throw std::runtime_error("Invalid boundary integral for tag "+std::to_string(tag));
        result.push_back({tag,sum[i],sum[i+1],sum[i+2]/sum[i]});
    }
    return result;
}
}
