#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <sstream>
#include <stdexcept>
namespace eonsim {
namespace {
Point evaluate(const FluidBoundary& b,const Point& x,Point* roundoff=nullptr) {
    Point v=b.value;
    for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j) {
        const double term=b.gradient[Space3::index(i,j)]*(x[j]-b.origin[j]);
        v[i]+=term;
        if(roundoff) (*roundoff)[i]=std::max((*roundoff)[i],std::abs(term));
    }
    for(double value:v) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite evaluated boundary value");
    // Near cancellation, the affine products can be much larger than the
    // result. Allow for their evaluation in compatibility tests only, without
    // changing the prescribed values or adding a floor to constant profiles.
    if(roundoff) for(double& bound:*roundoff) bound*=16*std::numeric_limits<double>::epsilon();
    return v;
}
struct NodalBoundary {
    Space3::Vector<bool> fixed{};
    Point value{},ramp{},roundoff{};
};
NodalBoundary merged_boundary(const MeshPartition& mesh,std::size_t node,const std::vector<FluidBoundary>& boundaries,
                              const std::map<int,std::vector<std::size_t>>& lookup,bool transient,bool fluid) {
    NodalBoundary result;
    for(int tag:mesh.node_boundary_tags[node]) if(!lookup.count(tag))
        throw std::runtime_error("Missing condition for boundary tag "+std::to_string(tag));
    for(int tag:mesh.node_boundary_tags[node]) for(auto index:lookup.at(tag)) {
        const auto& b=boundaries.at(index);
        if(b.type!=FluidBoundary::Type::velocity) continue;
        Point roundoff{};
        const auto value=evaluate(b,mesh.nodes[node].position,fluid?&roundoff:nullptr);
        for(int c:b.components) {
            if(result.fixed[c]) {
                const double scale=std::max({fluid?0.:1.,std::abs(value[c]),std::abs(result.value[c])});
                const double tolerance=1e-12*scale+roundoff[c]+result.roundoff[c];
                const bool nonzero=std::abs(value[c])>roundoff[c]||(fluid&&std::abs(result.value[c])>result.roundoff[c]);
                if(std::abs(value[c]-result.value[c])>tolerance||(transient&&nonzero&&result.ramp[c]!=b.ramp_time))
                    throw std::runtime_error("Conflicting velocity/displacement conditions at mesh node "+std::to_string(mesh.nodes[node].global_id));
            }
            result.fixed[c]=true; result.value[c]=value[c]; result.ramp[c]=b.ramp_time; result.roundoff[c]=roundoff[c];
        }
    }
    return result;
}
}
double boundary_scale(double ramp_time,double t,bool transient) { return transient&&ramp_time>0?std::min(t/ramp_time,1.):1.; }
FluidBoundaryPlan prepare_vector_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries,
    int stride,bool transient,std::optional<PressureGauge> gauge)
{
    std::map<int,std::vector<std::size_t>> lookup;
    for(std::size_t i=0;i<boundaries.size();++i) lookup[boundaries[i].tag].push_back(i);
    std::vector<int> seen(boundaries.size(),0),all(seen.size());
    std::map<double,std::size_t> ramps;
    if(gauge) for(const auto& b:boundaries) ramps.emplace(transient?b.ramp_time:0,ramps.size());
    // Accumulate both signed and absolute contributions for each independent
    // ramp. The compatibility test must not depend on the units of volume flow.
    std::vector<long double> local(3*ramps.size(),0),global(local.size());
    int gauge_count=0,gauge_total=0;
    double free_normal=0,max_free_normal=0;
    FluidBoundaryPlan plan;
    collective::local_stage(comm,"Vector boundary preparation",[&] {
        visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
            const auto matches=lookup.find(face.physical_tag);
            if(matches==lookup.end()) throw std::runtime_error("Missing condition for boundary tag "+std::to_string(face.physical_tag));
            const int nodes=static_cast<int>(face.nodes.size());
            for(int a=0;a<nodes;++a) {
                // A shared edge can combine several component constraints. Use
                // the final nodal data to test each independent ramp's net flux.
                BoundaryMoment moment{face.physical_tag,face.nodes[a]};
                for(const auto& q:rule) {
                    const double w=q.weight*q.value[a];
                    moment.weight+=w;
                    for(int c=0;c<3;++c)moment.outward[c]+=w*q.normal[c];
                }
                plan.moments.push_back(moment);
                if(stride!=FlowNode::components)continue;
                const auto b=merged_boundary(mesh,face.nodes[a],boundaries,lookup,transient,true);
                for(int c=0;c<3;++c) {
                    if(!b.fixed[c]) {
                        for(const auto& q:rule) free_normal=std::max(free_normal,std::abs(q.normal[c]));
                    } else if(gauge) {
                        const auto offset=3*ramps.at(transient?b.ramp[c]:0);
                        const long double weight=moment.outward[c],flux=weight*b.value[c];
                        local[offset]+=flux;
                        local[offset+1]+=std::abs(flux);
                        local[offset+2]+=std::abs(weight)*b.roundoff[c];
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
            const auto b=merged_boundary(mesh,n,boundaries,lookup,transient,stride==FlowNode::components);
            for(int c=0;c<Space3::dimension;++c) if(b.fixed[c])
                plan.constraints.push_back({layout.local_to_global[stride*n+c],b.value[c],b.ramp[c]});
            if(gauge&&mesh.nodes[n].global_id==gauge->node) {
                ++gauge_count;
                plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,FlowNode::pressure)],gauge->value,0});
            }
        }
    });
    MPI_Allreduce(seen.data(),all.data(),static_cast<int>(all.size()),MPI_INT,MPI_MAX,comm);
    for(std::size_t i=0;i<all.size();++i) if(!all[i]) throw std::runtime_error("Configured boundary tag not found: "+std::to_string(boundaries[i].tag));
    if(stride==FlowNode::components) {
        // A free normal component fixes the pressure datum even on a small face.
        // Use unit normals, so uniformly scaling the mesh cannot change the choice.
        collective::check(comm,MPI_Allreduce(&free_normal,&max_free_normal,1,MPI_DOUBLE,MPI_MAX,comm));
        const bool open=max_free_normal>128*std::numeric_limits<double>::epsilon();
        if(!open&&!gauge) throw std::runtime_error("Closed normal-velocity boundary requires pressure_gauge or mean normalization");
        if(open&&gauge) throw std::runtime_error("Pressure gauge conflicts with free normal boundary");
    }
    if(gauge) {
        collective::check(comm,MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPI_LONG_DOUBLE,MPI_SUM,comm));
        for(const auto& [ramp,index]:ramps) {
            const auto net=global[3*index],magnitude=global[3*index+1],roundoff=global[3*index+2];
            if(!std::isfinite(net)||!std::isfinite(magnitude)||!std::isfinite(roundoff)||
               std::abs(net)>1e-11L*magnitude+roundoff) {
                std::ostringstream reason;
                reason<<"Incompatible prescribed net boundary flux: ramp_time="<<ramp
                      <<" net_flux="<<net<<" sum_abs_flux="<<magnitude;
                throw std::runtime_error(reason.str());
            }
        }
        MPI_Allreduce(&gauge_count,&gauge_total,1,MPI_INT,MPI_SUM,comm);
        if(gauge_total!=1) throw std::runtime_error("Pressure gauge must name exactly one mesh node");
    }
    return plan;
}
FluidBoundaryPlan prepare_fluid_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const FluidConfig& config)
{
    auto gauge=config.pressure_gauge;
    if(config.mean_pressure) {
        GlobalId local=std::numeric_limits<GlobalId>::max(),global;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) local=std::min(local,mesh.nodes[n].global_id);
        MPI_Allreduce(&local,&global,1,MPI_INT64_T,MPI_MIN,comm);
        gauge=PressureGauge{global,0};
    }
    return prepare_vector_boundaries(comm,mesh,layout,config.boundaries,FlowNode::components,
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
std::vector<BoundarySummary> summarize_fluid_boundaries(MPI_Comm comm,const FluidBoundaryPlan& plan,
    const FluidConfig& config,const std::vector<double>& state)
{
    std::map<int,std::size_t> offsets;
    for(const auto& b:config.boundaries) offsets.emplace(b.tag,3*offsets.size());
    std::vector<double> local(3*offsets.size(),0),sum(local.size());
    collective::local_stage(comm,"Fluid boundary diagnostics",[&] {
        for(const auto& m:plan.moments) {
            const auto i=offsets.at(m.tag);
            local[i]+=m.weight;
            for(int c=0;c<3;++c)local[i+1]+=m.outward[c]*state[FlowNode::dof(m.node,c)];
            local[i+2]+=m.weight*state[FlowNode::dof(m.node,FlowNode::pressure)];
        }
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
