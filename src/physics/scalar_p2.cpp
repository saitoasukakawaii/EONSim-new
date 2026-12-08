#include "eonsim/scalar_p2_space.hpp"
#include "eonsim/scalar2d.hpp"
#include "eonsim/scalar_space.hpp"
#include "eonsim/scalar_operators.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/checkpoint.hpp"
#include "scalar_assembly.hpp"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <set>
namespace eonsim {
namespace {
struct ExactP2 {double u,dx,dy,lap;std::array<double,3> hessian{};};
ExactP2 spatial_exact_p2(const std::string& kind,const Point& x,bool tensor) {
    if(kind=="sine") {
        const double p=std::acos(-1.),u=std::sin(p*x[0])*std::sin(p*x[1]);
        ExactP2 e{u,p*std::cos(p*x[0])*std::sin(p*x[1]),p*std::sin(p*x[0])*std::cos(p*x[1]),-2*p*p*u};
        if(tensor)e.hessian={-p*p*u,p*p*std::cos(p*x[0])*std::cos(p*x[1]),-p*p*u};
        return e;
    }
    if(kind=="quadratic")return {1+x[0]+2*x[1]+x[0]*x[0]+2*x[1]*x[1],1+2*x[0],2+4*x[1],6,{2,0,4}};
    return {1+x[0]+2*x[1],1,2,0};
}
ExactP2 exact_p2(const Scalar2DConfig& c,const Point& x,double time) {
    auto e=spatial_exact_p2(c.manufactured,x,!c.diffusivity.is_isotropic());
    const double factor=std::exp(c.manufactured_rate*time);
    e.u*=factor;e.dx*=factor;e.dy*=factor;e.lap*=factor;
    if(!c.diffusivity.is_isotropic())for(auto& h:e.hessian)h*=factor;
    if(!std::isfinite(e.u+e.dx+e.dy+e.lap))throw std::runtime_error("Non-finite P2 manufactured data");
    return e;
}
double diffusion_divergence(const ScalarDiffusion2D& material,const ExactP2& e) {
    if(material.is_isotropic())return material.xx()*e.lap;
    return material.xx()*e.hessian[0]+2*material.xy()*e.hessian[1]+material.yy()*e.hessian[2];
}
double evaluate(const ScalarFunction& f,const Point& x,double time) {
    const double v=f.evaluate(x[0],x[1],time);
    if(!std::isfinite(v))throw std::runtime_error("Non-finite P2 input function");
    return v;
}
std::string xml(const std::string& text) {
    std::string result;
    for(char c:text)switch(c){case '&':result+="&amp;";break;case '<':result+="&lt;";break;
        case '>':result+="&gt;";break;case '\"':result+="&quot;";break;case '\'':result+="&apos;";break;default:result+=c;}
    return result;
}
// Extend the geometry signature with exact integer space identities. Casting
// imported IDs to double would alias distinct IDs above 2^53.
std::uint64_t space_signature(std::uint64_t hash,const ScalarP2Space& s) {
    auto bytes=[&](const void* data,std::size_t count){const auto* p=static_cast<const unsigned char*>(data);
        for(std::size_t i=0;i<count;++i){hash^=p[i];hash*=1099511628211ULL;}};
    bytes(&s.global,sizeof(s.global));bytes(&s.begin,sizeof(s.begin));bytes(&s.owned,sizeof(s.owned));
    for(const auto& e:s.entities)bytes(e.data(),sizeof(GlobalId)*e.size());
    for(const auto& p:s.points)bytes(p.data(),sizeof(double)*p.size());
    bytes(s.algebra_ids.data(),sizeof(GlobalId)*s.algebra_ids.size());
    bytes(s.entity_ids.data(),sizeof(GlobalId)*s.entity_ids.size());
    for(const auto& tags:s.boundary_tags){const auto n=tags.size();bytes(&n,sizeof(n));bytes(tags.data(),sizeof(int)*n);}
    bytes(s.owners.data(),sizeof(int)*s.owners.size());
    for(const auto& c:s.cells)bytes(c.data(),sizeof(LocalId)*c.size());
    for(const auto& b:s.boundaries)bytes(b.data(),sizeof(LocalId)*b.size());
    return hash;
}
void write_p2(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& s,const Config& config,const std::vector<double>& u,const std::vector<double>* rate=nullptr) {
    const std::array<std::string,4> names{"u","entity_first","entity_second","owner"};
    scalar_detail::local_stage(comm,"P2 piece write",[&] {
    auto path=config.output;if(mesh.ranks>1)path=path.parent_path()/(path.stem().string()+"_rank"+std::to_string(mesh.rank)+".vtu");
    const auto temporary=path.string()+".tmp";
    std::ofstream out;out.exceptions(std::ios::badbit|std::ios::failbit);out.open(temporary);out<<std::setprecision(17);
    out<<"<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\""<<s.points.size()<<"\" NumberOfCells=\""<<s.cells.size()<<"\"><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for(const auto& p:s.points)out<<p[0]<<' '<<p[1]<<' '<<p[2]<<'\n';
    out<<"</DataArray></Points><Cells><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for(const auto& c:s.cells){for(auto d:c)out<<d<<' ';out<<'\n';}
    out<<"</DataArray><DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";for(std::size_t i=1;i<=s.cells.size();++i)out<<6*i<<' ';
    out<<"</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";for(std::size_t i=0;i<s.cells.size();++i)out<<"22 ";out<<"</DataArray></Cells><PointData>\n";
    for(int k=0;k<4;++k){out<<"<DataArray type=\""<<(k==0?"Float64":"Int64")<<"\" Name=\""<<names[k]<<"\" format=\"ascii\">\n";for(std::size_t i=0;i<u.size();++i){if(k==0)out<<u[i];else if(k<3)out<<s.entities[i][k-1];else out<<s.owners[i];out<<'\n';}out<<"</DataArray>\n";}
    if(rate){out<<"<DataArray type=\"Float64\" Name=\"algorithmic_rate\" format=\"ascii\">\n";
        for(double value:*rate)out<<value<<'\n';
        out<<"</DataArray>\n";}
    out<<"</PointData></Piece></UnstructuredGrid></VTKFile>\n";out.close();std::filesystem::rename(temporary,path);
    });
    scalar_detail::local_stage(comm,"P2 index publication",[&] {
    if(mesh.rank==0&&mesh.ranks>1){auto index=config.output;index.replace_extension(".pvtu");std::ofstream p;p.exceptions(std::ios::badbit|std::ios::failbit);p.open(index.string()+".tmp");
        p<<"<VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><PUnstructuredGrid GhostLevel=\"0\"><PPoints><PDataArray type=\"Float64\" NumberOfComponents=\"3\"/></PPoints><PPointData>";
        for(int k=0;k<4;++k)p<<"<PDataArray type=\""<<(k==0?"Float64":"Int64")<<"\" Name=\""<<names[k]<<"\"/>";
        if(rate)p<<"<PDataArray type=\"Float64\" Name=\"algorithmic_rate\"/>";
        p<<"</PPointData>";for(int r=0;r<mesh.ranks;++r)p<<"<Piece Source=\""<<xml(config.output.stem().string())<<"_rank"<<r<<".vtu\"/>";
        p<<"</PUnstructuredGrid></VTKFile>";p.close();std::filesystem::rename(index.string()+".tmp",index);
    }
    });
}
}
void solve_scalar_p2(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& s,const Config& config) {
    const auto& c=config.scalar2d;
    if(mesh.topological_dimension!=2)throw std::runtime_error("P2 requires two-dimensional Tri3 scalar geometry");
    const ScalarSpace2D space(mesh,s);
    const auto layout=make_scalar_layout(comm,space);
    const auto plan=scalar_detail::prepare_scalar_assembly(comm,space,c);
    const auto& bc=plan.boundaries;const auto& materials=plan.materials;
    const bool nullspace=plan.nullspace;
    scalar_detail::ScalarAssemblyWorkspace workspace(plan);
    const bool bdf=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    std::vector<double> accepted(space.size()),rate(space.size());
    scalar_detail::local_stage(comm,"P2 initial state",[&] {
        for(std::size_t i=0;i<accepted.size();++i)
            accepted[i]=c.manufactured.empty()?evaluate(c.initial,space.point(i),0):exact_p2(c,space.point(i),0).u;
    });
    TimeHistory history(accepted.size());TimeStepper clock(c.dt,c.steps,config.time_control);bool ready=false;
    const bool cubic_data=c.has_cubic_data();
    const bool time_series_data=c.has_time_series_data();
    const bool time_reaction=materials.time_reaction;
    const bool time_robin=plan.time_robin;
    const bool regional_source=!materials.source_regions.empty();
    const bool complete_function_signature=time_robin||time_reaction||time_series_data||regional_source||cubic_data;
    const bool complete_boundary_signature=complete_function_signature||plan.affine_robin;
    std::vector<double> parameters{double(c.transient),c.diffusivity.constant()[0],c.capacity.constant(),c.dt,
        double(config.time_integration.scheme),config.time_integration.rho_infinity,c.manufactured_rate};
    auto append=[&](const ScalarFunction& f) {
        parameters.insert(parameters.end(),f.polynomial.begin(),f.polynomial.end());
        if(complete_function_signature)parameters.insert(parameters.end(),f.cubic.begin(),f.cubic.end());
        parameters.push_back(f.rate);
        if(time_robin||time_reaction||time_series_data) {
            parameters.push_back(f.time_series?f.time_series->size():0);
            if(f.time_series)for(const auto& sample:*f.time_series)
                    parameters.insert(parameters.end(),sample.begin(),sample.end());
        }
    };
    append(c.source);append(c.initial);
    if(time_robin||time_reaction||time_series_data||regional_source) {
        parameters.push_back(materials.source_regions.size());
        for(const auto& entry:materials.source_regions) {
            parameters.push_back(entry.first);append(entry.second);
        }
    }
    if(complete_boundary_signature)parameters.push_back(bc.size());
    for(const auto& item:bc) {
        const auto& coefficient=item.second.robin_coefficient;
        parameters.insert(parameters.end(),{double(item.first),double(item.second.type),coefficient.constant()});
        if(complete_boundary_signature)parameters.insert(parameters.end(),coefficient.gradient().begin(),coefficient.gradient().end());
        if(time_robin) {
            const auto& samples=coefficient.time_series();
            parameters.push_back(samples?samples->size():0);
            if(samples)for(const auto& sample:*samples)
                parameters.insert(parameters.end(),sample.begin(),sample.end());
        }
        append(item.second.value);
    }
    // Uniform kI keeps the old P2 signature. Regional materials are a new P2
    // capability and, like non-isotropic K, receive a complete material domain.
    const bool material_signature=!materials.isotropic||!materials.regions.empty();
    const bool regional_capacity=!materials.capacity_regions.empty();
    const bool reaction_signature=time_reaction||materials.affine_reaction||c.reaction.constant()>0||!materials.reaction_regions.empty();
    if(complete_function_signature||plan.affine_robin||materials.affine_diffusion) {
        scalar_detail::append_scalar_affine_diffusion_signature(parameters,c.diffusivity,materials);
        scalar_detail::append_scalar_affine_capacity_signature(parameters,c.capacity,materials);
        if(time_robin||time_reaction)scalar_detail::append_scalar_time_reaction_signature(parameters,c.reaction,materials);
        else scalar_detail::append_scalar_affine_reaction_signature(parameters,c.reaction,materials);
    } else {
        if(materials.affine_capacity||material_signature||regional_capacity||reaction_signature)scalar_detail::append_scalar_material_signature(parameters,c.diffusivity,materials);
        if(materials.affine_reaction||materials.affine_capacity)scalar_detail::append_scalar_affine_capacity_signature(parameters,c.capacity,materials);
        else if(regional_capacity||reaction_signature)scalar_detail::append_scalar_capacity_signature(parameters,c.capacity,materials);
        if(materials.affine_reaction)scalar_detail::append_scalar_affine_reaction_signature(parameters,c.reaction,materials);
        else if(materials.affine_capacity||reaction_signature)scalar_detail::append_scalar_reaction_signature(parameters,c.reaction,materials);
    }
    parameters.push_back(config.time_control.events.size());parameters.insert(parameters.end(),config.time_control.events.begin(),config.time_control.events.end());
    parameters.push_back(config.time_control.step_sizes.size());parameters.insert(parameters.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    const std::string signature_domain=time_robin?"scalar-p2-time-robin-v1-":
        time_reaction?"scalar-p2-time-reaction-v1-":
        time_series_data?"scalar-p2-time-series-v1-":
        (regional_source?"scalar-p2-source-regions-v1-":
        (cubic_data?"scalar-p2-cubic-data-v1-":
        (plan.affine_robin?"scalar-p2-affine-robin-v1-":
        (materials.affine_diffusion?"scalar-p2-affine-diffusion-v1-":
        (materials.affine_reaction?"scalar-p2-affine-reaction-v1-":
        (materials.affine_capacity?"scalar-p2-affine-capacity-v1-":
        (reaction_signature?"scalar-p2-reaction-v1-":
        (regional_capacity?"scalar-p2-capacity-v1-":(material_signature?"scalar-p2-material-v2-":"scalar-p2-v1-")))))))));
    const auto signature=space_signature(state_signature(mesh,signature_domain+c.manufactured,parameters),s);
    if(!config.restart.empty()) {
        Checkpoint saved;
        scalar_detail::local_stage(comm,"P2 restart",[&] {
            if(!c.transient)throw std::runtime_error("P2 restart requires diffusion");
            std::map<std::string,std::size_t> sizes{{"scalar",accepted.size()}};
            if(bdf)sizes.insert({{"previous",accepted.size()},{"time_metadata",1}});
            if(alpha)sizes.insert({{"rate",accepted.size()},{"time_metadata",1}});
            saved=read_checkpoint(config.restart,mesh,signature,sizes);
            accepted=saved.fields.at("scalar");clock.restore(saved.step,saved.time,saved.next_dt,config.inspect);
            if(bdf){history.previous=saved.fields.at("previous");history.previous_dt=saved.fields.at("time_metadata")[0];
                if(history.previous_dt<0||history.previous_dt>saved.time||(history.previous_dt==0&&!clock.at_event()))throw std::runtime_error("Invalid P2 BDF2 history");}
            if(alpha){rate=saved.fields.at("rate");const double r=saved.fields.at("time_metadata")[0];
                if((r!=0&&r!=1)||(r==0&&!clock.at_event()))throw std::runtime_error("Invalid P2 alpha history");
                ready=r==1;}
        });
        double times[]{double(saved.step),saved.time,saved.next_dt,bdf?history.previous_dt:double(ready)},lo[4],hi[4];
        MPI_Allreduce(times,lo,4,MPI_DOUBLE,MPI_MIN,comm);MPI_Allreduce(times,hi,4,MPI_DOUBLE,MPI_MAX,comm);
        for(int i=0;i<4;++i)if(lo[i]!=hi[i])throw std::runtime_error("Inconsistent P2 restart clock/history across ranks");
    }
    auto series_path=config.output;
    if(!config.restart.empty())series_path=config.output.parent_path()/(config.output.stem().string()+"_restart"+std::to_string(clock.step)+".pvd");
    else series_path.replace_extension(".pvd");
    std::vector<std::pair<double,std::string>> series;
    bool steady_done=false;
    while(c.transient?clock.active(config.stop_after):!steady_done) {
        if(bdf&&history.previous_dt>0)clock.next_dt=std::min(clock.next_dt,2*history.previous_dt);
        const double h=clock.dt(),end=c.transient?clock.time+h:0;
        const bool stage=alpha&&ready&&c.transient;
        const AlphaStep alpha_map(h,config.time_integration.rho_infinity,false);
        const auto derivative=time_derivative(bdf?TimeScheme::bdf2:TimeScheme::backward_euler,h,history.previous_dt);
        const double af=stage?alpha_map.p.alpha_f:1;
        const double effective_dt=stage?alpha_map.effective_dt():derivative.effective_dt;
        const double evaluation_time=c.transient?clock.time+af*h:0;
        auto reference=bdf?history.reference(accepted,derivative):accepted;
        if(stage)for(std::size_t i=0;i<reference.size();++i)reference[i]=alpha_map.reference(accepted[i],rate[i]);
        scalar_detail::evaluate_scalar_assembly(comm,space,plan,workspace,
            effective_dt,c.transient?&reference:nullptr,accepted,stage,af,
            [&](std::size_t ci,const ScalarVolumePoint& point,const ScalarDiffusion2D& material,double capacity,double reaction) {
                const auto e=exact_p2(c,point.position,evaluation_time);
                if(c.manufactured.empty())return evaluate(materials.cell_sources.empty()?c.source:materials.cell_sources[ci],point.position,evaluation_time);
                double source=(c.transient?capacity*c.manufactured_rate*e.u:0)-diffusion_divergence(material,e);
                const auto& divergence=plan.cells[ci].diffusion_divergence;
                if(divergence[0]!=0||divergence[1]!=0)source-=divergence[0]*e.dx+divergence[1]*e.dy;
                if(reaction!=0)source+=reaction*e.u;
                return source;
            },
            [&](std::size_t ei,const ScalarBoundaryPoint& point,const ScalarDiffusion2D& material,double robin) {
                const auto& trace=plan.traces[ei];const auto& data=bc.at(trace.tag);
                const auto& x=trace.endpoints[0];const auto& y=trace.endpoints[1];
                const auto e=exact_p2(c,point.position,evaluation_time);
                if(c.manufactured.empty())return evaluate(data.value,point.position,evaluation_time);
                // Keep P2's original edge-vector arithmetic; the P1/Q1 driver
                // evaluates the equivalent unit-normal expression separately.
                if(material.is_isotropic())
                    return material.xx()*(e.dx*(y[1]-x[1])-e.dy*(y[0]-x[0]))/trace.quadrature.length+robin*e.u;
                const auto flux=material.flux({e.dx,e.dy});
                return (flux[0]*(y[1]-x[1])-flux[1]*(y[0]-x[0]))/trace.quadrature.length+robin*e.u;
            },
            [&](const ScalarBoundary& data,const Point& point) {
                return c.manufactured.empty()?evaluate(data.value,point,end):exact_p2(c,point,end).u;
            },evaluation_time);
        LinearResult solution;
        try {
            LinearSystem system(comm,layout);
            scalar_detail::insert_scalar_assembly(system,plan,workspace);
            if(config.inspect) {scalar_detail::emit_scalar_plan(comm,space,config,plan,layout,evaluation_time,signature);return;}
            solution=system.solve(config.solver,true);
        }catch(const LinearSolveFailure& error) {
            if(!c.transient)throw;
            clock.reject(error.what());
            if(mesh.rank==0)std::cout<<"step_retry="<<clock.retries<<" time="<<clock.time<<" next_dt="<<clock.next_dt<<" reason="<<error.what()<<'\n';
            continue;
        }
        auto next=solution.values,next_rate=rate;
        if(alpha&&c.transient)for(std::size_t i=0;i<next.size();++i) {
            next_rate[i]=stage?alpha_map.endpoint_rate(accepted[i],rate[i],next[i]):(next[i]-accepted[i])/h;
            if(stage)next[i]=alpha_map.endpoint(accepted[i],next[i]);
        }
        scalar_detail::local_stage(comm,"P2 endpoint",[&] {
            for(double x:next)if(!std::isfinite(x))throw std::runtime_error("Non-finite P2 endpoint");
            for(double x:next_rate)if(!std::isfinite(x))throw std::runtime_error("Non-finite P2 rate");
        });
        double moments[3]{},total[3]{};
        for(std::size_t ci=0;ci<space.cell_count();++ci)for(const auto& q:plan.cells[ci].quadrature.points) {
            moments[0]+=q.weight;moments[2]+=q.weight*exact_p2(c,q.position,end).u;
            const auto dofs=space.cell_dofs(ci);
            for(std::size_t i=0;i<dofs.size();++i)moments[1]+=q.weight*q.value[i]*next[dofs[i]];
        }
        MPI_Allreduce(moments,total,3,MPI_DOUBLE,MPI_SUM,comm);
        if(!(total[0]>0))throw std::runtime_error("Empty P2 domain");
        // Transient mass or positive reaction on the connected domain anchors
        // constants. Only unanchored steady Neumann solutions use a physical
        // FE zero mean (never a nodal arithmetic mean).
        const double exact_shift=nullspace?total[2]/total[0]:0;
        if(nullspace)for(auto& u:next)u-=total[1]/total[0];
        double norms[2]{},all_norms[2]{};
        for(std::size_t ci=0;ci<space.cell_count();++ci)for(const auto& q:plan.cells[ci].quadrature.points) {
            const auto dofs=space.cell_dofs(ci);
            double u=0,dx=0,dy=0;for(std::size_t i=0;i<dofs.size();++i){const double v=next[dofs[i]];u+=v*q.value[i];dx+=v*q.gradient[i][0];dy+=v*q.gradient[i][1];}
            const auto e=exact_p2(c,q.position,end);norms[0]+=q.weight*std::pow(u-e.u+exact_shift,2);norms[1]+=q.weight*(std::pow(dx-e.dx,2)+std::pow(dy-e.dy,2));
        }
        MPI_Allreduce(norms,all_norms,2,MPI_DOUBLE,MPI_SUM,comm);
        if(c.transient) {
            if(bdf)history.commit(accepted,h);
            accepted=std::move(next);rate=std::move(next_rate);ready=true;clock.accept();
            if(clock.at_event()){history.previous_dt=0;ready=false;}
        }else {accepted=std::move(next);steady_done=true;}
        if(!config.checkpoint.empty()) {
            Checkpoint saved{clock.step,{{"scalar",accepted}},clock.time,clock.next_dt};
            if(bdf){saved.fields["previous"]=history.previous;saved.fields["time_metadata"]={history.previous_dt};}
            if(alpha){saved.fields["rate"]=rate;saved.fields["time_metadata"]={ready?1.:0.};}
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
        }
        write_p2(comm,mesh,s,config,accepted,alpha?&rate:nullptr);
        if(c.transient) {
            auto output=config;output.output=config.output.parent_path()/(series_path.stem().string()+"_step"+std::to_string(clock.step)+".vtu");
            write_p2(comm,mesh,s,output,accepted,alpha?&rate:nullptr);
            scalar_detail::local_stage(comm,"P2 series publication",[&] {
                if(mesh.rank!=0)return;
                auto index=output.output;if(mesh.ranks>1)index.replace_extension(".pvtu");
                series.push_back({clock.time,index.filename().string()});
                std::ofstream out;out.exceptions(std::ios::badbit|std::ios::failbit);out.open(series_path.string()+".tmp");
                out<<std::setprecision(17)<<"<VTKFile type=\"Collection\" version=\"0.1\"><Collection>\n";
                for(const auto& item:series)out<<"<DataSet timestep=\""<<item.first<<"\" group=\"\" part=\"0\" file=\""<<xml(item.second)<<"\"/>\n";
                out<<"</Collection></VTKFile>\n";out.close();std::filesystem::rename(series_path.string()+".tmp",series_path);
            });
        }
        if(mesh.rank==0) {
            std::cout<<std::setprecision(17)<<"scalar_p2 degree=2 dofs="<<s.global<<" area="<<total[0]<<" integral="<<(nullspace?0:total[1])<<" true_residual="<<solution.true_residual
                <<" scalar_step="<<clock.step<<" time="<<end<<" accepted_dt="<<(c.transient?h:0)<<" evaluation_time="<<evaluation_time<<" time_order="<<(stage?2:derivative.order);
            if(!c.manufactured.empty())std::cout<<" l2_error="<<std::sqrt(all_norms[0])<<" h1_error="<<std::sqrt(all_norms[1]);
            std::cout<<'\n';
        }
    }
    if(config.inspect) {scalar_detail::emit_scalar_plan(comm,space,config,plan,layout,clock.time,signature,false);return;}
    if(mesh.rank==0)std::cout<<"status=success\n";
}
}
