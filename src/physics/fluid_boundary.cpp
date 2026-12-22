#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
namespace eonsim {
namespace {
Point cross(const Point& a,const Point& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(const Point& a,const Point& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
// Return an area vector at the origin for reference orientation. Only relative
// coordinates enter this test, so neither translation nor the length unit matters.
Point validate_pressure_face(std::array<Point,4> x,int count) {
    double scale=0;
    for(int a=1;a<count;++a) for(double v:x[a]) {
        if(!std::isfinite(v)) throw StepRejected("Nonfinite follower pressure geometry");
        scale=std::max(scale,std::abs(v));
    }
    if(!(scale>0)) throw StepRejected("Collapsed follower pressure face");
    for(int a=1;a<count;++a) for(double& v:x[a]) v/=scale;
    constexpr double tol=128*std::numeric_limits<double>::epsilon();
    const auto normal=cross(x[1],x[count-1]);
    const double norm=std::sqrt(dot(normal,normal));
    if(!(norm>tol)) throw StepRejected("Degenerate follower pressure face");
    if(count==4) {
        // For x=r*u+s*v+r*s*w, A=x_r × x_s is affine and A·w is constant.
        // A nonzero component along w certifies the whole warped patch.
        // On a flat patch all four corner areas must have the same sign.
        Point w{},top{},right{};
        for(int i=0;i<3;++i) {
            top[i]=x[2][i]-x[3][i]; right[i]=x[2][i]-x[1][i];
            w[i]=top[i]-x[1][i];
        }
        if(std::abs(dot(normal,w))<=tol*std::sqrt(dot(w,w)))
            for(auto corner:{cross(x[1],right),cross(top,x[3]),cross(top,right)})
                if(dot(normal,corner)<=tol*norm) throw StepRejected("Folded Quad4 follower pressure face");
    }
    return normal;
}

std::array<double,12> pressure_integral(const FollowerPressureLoad& face,const std::vector<double>& x,
    double factor,std::array<double,144>* tangent,const std::vector<double>* direction)
{
    if(face.dofs!=9&&face.dofs!=12) throw std::runtime_error("Expected Tri3 or Quad4 follower pressure");
    const int count=face.dofs/3;
    const bool quad=count==4;
    const double weight=face.pressure*factor/(quad?4.:6.);
    if(!std::isfinite(weight)) throw std::runtime_error("Nonfinite follower pressure");
    auto current=face.reference;
    std::array<Point,4> change{};
    for(int a=1;a<count;++a) for(int i=0;i<3;++i) {
        const auto slot=3*std::size_t(face.nodes[a])+i,origin=3*std::size_t(face.nodes[0])+i;
        current[a][i]+=x.at(slot)-x.at(origin);
        if(direction) change[a][i]=direction->at(slot)-direction->at(origin);
    }
    validate_pressure_face(current,count);
    std::array<double,12> result{};
    for(int a=0;a<count;++a) {
        // Exact moments: Tri3 area vector is constant. On Quad4 the vector
        // is affine, so its N_a-weighted mean is its value at the N_a centroid.
        const double r=(a==1||a==2)?2./3:1./3,s=a>=2?2./3:1./3;
        using Shape=std::array<double,4>;
        const Shape dr=quad?Shape{s-1,1-s,s,-s}:Shape{-1,1,0,0};
        const Shape ds=quad?Shape{r-1,-r,r,1-r}:Shape{-1,0,1,0};
        Point u{},v{};
        for(int b=1;b<count;++b) for(int i=0;i<3;++i) {
            u[i]+=dr[b]*current[b][i];
            v[i]+=ds[b]*current[b][i];
        }
        if(!direction) {
            const auto area=cross(u,v);
            for(int i=0;i<3;++i) result[3*a+i]=weight*area[i];
        }
        if(tangent||direction) for(int b=0;b<count;++b) for(int k=0;k<3;++k) {
            // Each (test,trial) block maps h_b to h_b × (N_b,r v - N_b,s u).
            // An open pressurized patch generally has a nonsymmetric tangent.
            const double entry=weight*(dr[b]*v[k]-ds[b]*u[k]);
            const int i=(k+1)%3,j=(k+2)%3;
            if(tangent) {
                (*tangent)[(3*a+i)*face.dofs+3*b+j]=entry;
                (*tangent)[(3*a+j)*face.dofs+3*b+i]=-entry;
            }
            if(direction) {
                result[3*a+i]+=entry*change[b][j];
                result[3*a+j]-=entry*change[b][i];
            }
            if(!std::isfinite(entry)) throw std::runtime_error("Nonfinite follower pressure tangent");
        }
    }
    for(double value:result) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite follower pressure integral");
    return result;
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
FollowerPressureResult FollowerPressureLoad::evaluate(const std::vector<double>& x,double factor,bool tangent) const {
    FollowerPressureResult result;
    result.residual=pressure_integral(*this,x,factor,tangent?&result.tangent:nullptr,nullptr);
    return result;
}
std::array<double,12> FollowerPressureLoad::action(const std::vector<double>& x,
    const std::vector<double>& direction,double factor) const {
    return pressure_integral(*this,x,factor,nullptr,&direction);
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
    std::vector<double> local(2*ramps.size(),0),global(local.size());
    int gauge_count=0,gauge_total=0;
    double free_normal=0,total_free=0;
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
                const auto b=merged_boundary(mesh,face.nodes[a],boundaries,lookup,transient);
                for(int c=0;c<3;++c) {
                    if(!b.fixed[c]) {
                        for(const auto& q:rule) free_normal+=q.weight*q.normal[c]*q.normal[c];
                    } else if(gauge) {
                        const auto offset=2*ramps.at(transient?b.ramp[c]:0);
                        const double flux=moment.outward[c]*b.value[c];
                        local[offset]+=flux;
                        local[offset+1]+=std::abs(flux);
                    }
                }
            }
            for(auto index:matches->second) {
                seen[index]=1;
                const auto& b=boundaries[index];
                if(b.type==FluidBoundary::Type::velocity) continue;
                if(b.type==FluidBoundary::Type::follower_pressure) {
                    constexpr std::array<int,3> xyz{0,1,2};
                    if(stride!=3||b.ramp_time!=0||b.pressure_time||!std::isfinite(b.pressure)||
                       !std::is_permutation(b.components.begin(),b.components.end(),xyz.begin(),xyz.end()))
                        throw std::runtime_error("Follower pressure requires a finite constant solid load on all components");
                    FollowerPressureLoad load;
                    load.dofs=3*nodes;
                    load.pressure=b.pressure;
                    std::copy(face.nodes.begin(),face.nodes.end(),load.nodes.begin());
                    const auto& origin=mesh.nodes.at(load.nodes[0]).position;
                    for(int a=1;a<nodes;++a) for(int i=0;i<3;++i)
                        load.reference[a][i]=mesh.nodes.at(load.nodes[a]).position[i]-origin[i];
                    const auto normal=validate_pressure_face(load.reference,nodes);
                    // Legacy Tri3 connectivity can be reversed. Fix its orientation
                    // once from the owner cell, then let the face rotate freely.
                    if(nodes==3&&dot(normal,rule.front().normal)<0) {
                        std::swap(load.nodes[1],load.nodes[2]);
                        std::swap(load.reference[1],load.reference[2]);
                    }
                    for(int a=0;a<nodes;++a) for(int i=0;i<3;++i)
                        load.ids[3*a+i]=layout.local_to_global.at(3*std::size_t(load.nodes[a])+i);
                    plan.followers.push_back(load);
                    continue;
                }
                SurfaceLoad load{};
                load.boundary_index=index;
                load.dofs=3*nodes;
                for(int a=0;a<nodes;++a) for(int c=0;c<3;++c)
                    load.ids[3*a+c]=layout.local_to_global[stride*face.nodes[a]+c];
                // An affine traction has the same interpolation as the face
                // geometry. Subtract its origin at the nodes, before any
                // quadrature interpolation can round a large common offset.
                std::array<Point,4> nodal{};
                if(b.type==FluidBoundary::Type::traction) for(int a=0;a<nodes;++a)
                    nodal[a]=evaluate(b,mesh.nodes[face.nodes[a]].position);
                for(const auto& q:rule) {
                    Point traction{};
                    if(b.type==FluidBoundary::Type::pressure) {
                        // Integrate the unit shape for a time-varying pressure.
                        // Its absolute value is supplied at the time integrator stage.
                        const double pressure=b.pressure_time?1.:b.pressure;
                        for(int c=0;c<3;++c) traction[c]=-pressure*q.normal[c];
                    } else {
                        traction=nodal[0];
                        for(int a=1;a<nodes;++a) for(int c:b.components)
                            traction[c]+=q.value[a]*(nodal[a][c]-nodal[0][c]);
                    }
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
                plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,FlowNode::pressure)],gauge->value,0});
            }
        }
    });
    MPI_Allreduce(seen.data(),all.data(),static_cast<int>(all.size()),MPI_INT,MPI_MAX,comm);
    for(std::size_t i=0;i<all.size();++i) if(!all[i]) throw std::runtime_error("Configured boundary tag not found: "+std::to_string(boundaries[i].tag));
    if(stride==FlowNode::components) {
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
