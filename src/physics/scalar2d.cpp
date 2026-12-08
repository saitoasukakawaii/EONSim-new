#include "eonsim/scalar2d.hpp"
#include "eonsim/element2d.hpp"
#include "eonsim/scalar_space.hpp"
#include "eonsim/scalar_operators.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/vtu.hpp"
#include "scalar_assembly.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
namespace eonsim {
namespace {
double value(const ScalarFunction& f,const Point& x,double t) {
    const double v=f.evaluate(x[0],x[1],t);
    if(!std::isfinite(v))throw std::runtime_error("Non-finite scalar function");
    return v;
}
struct Exact {
    double u=0,laplace=0;
    std::array<double,2> gradient{};
    std::array<double,3> hessian{}; // xx, xy, yy in physical coordinates.
};
Exact exact(const Scalar2DConfig& c,const Point& x,double t) {
    Exact e; const double factor=std::exp(c.manufactured_rate*t);
    if(c.manufactured=="sine") {
        const double pi=std::acos(-1.);
        e.u=std::sin(pi*x[0])*std::sin(pi*x[1]); e.laplace=-2*pi*pi*e.u;
        e.gradient={pi*std::cos(pi*x[0])*std::sin(pi*x[1]),pi*std::sin(pi*x[0])*std::cos(pi*x[1])};
        if(!c.diffusivity.is_isotropic())e.hessian={-pi*pi*e.u,pi*pi*std::cos(pi*x[0])*std::cos(pi*x[1]),-pi*pi*e.u};
    } else {
        e.u=1+x[0]+2*x[1]; e.gradient={1,2};
        if(c.manufactured=="quadratic") { e.u+=x[0]*x[0]+2*x[1]*x[1];e.gradient[0]+=2*x[0];e.gradient[1]+=4*x[1];e.laplace=6;e.hessian={2,0,4}; }
    }
    e.u*=factor;e.laplace*=factor;for(auto& g:e.gradient)g*=factor;
    if(!c.diffusivity.is_isotropic())for(auto& h:e.hessian)h*=factor;
    return e;
}
double diffusion_divergence(const ScalarDiffusion2D& material,const Exact& e) {
    if(material.is_isotropic())return material.xx()*e.laplace;
    return material.xx()*e.hessian[0]+2*material.xy()*e.hessian[1]+material.yy()*e.hessian[2];
}
double manufactured_source(const Scalar2DConfig& c,const Exact& e,const ScalarDiffusion2D& material,
                           const std::array<double,2>& divergence,double capacity,double reaction) {
    double source=(c.transient?capacity*c.manufactured_rate*e.u:0)-diffusion_divergence(material,e);
    // div(K grad(u)) also differentiates a spatially varying K. Preserve the
    // historical constant-tensor arithmetic when this derivative is zero.
    if(divergence[0]!=0||divergence[1]!=0)
        source-=divergence[0]*e.gradient[0]+divergence[1]*e.gradient[1];
    if(reaction!=0)source+=reaction*e.u;
    return source;
}
double boundary_value(const Scalar2DConfig& c,const ScalarBoundary& b,const Point& x,
                      const std::array<double,2>& normal,const ScalarDiffusion2D& material,
                      double robin_coefficient,double t) {
    if(c.manufactured.empty())return value(b.value,x,t);
    const auto e=exact(c,x,t);
    if(b.type==ScalarBoundary::Type::dirichlet)return e.u;
    return material.normal_flux(e.gradient,normal)+robin_coefficient*e.u;
}
}
void solve_scalar2d(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    if(mesh.topological_dimension!=2)throw std::runtime_error("scalar2d requires a two-dimensional partition");
    const auto& c=config.scalar2d;
    const ScalarSpace2D space(mesh);
    const auto plan=scalar_detail::prepare_scalar_assembly(comm,space,c);
    const auto& boundaries=plan.boundaries;const auto& materials=plan.materials;
    const auto& geometry=plan.cells;const bool nullspace=plan.nullspace;
    const auto layout=make_scalar_layout(comm,space);
    scalar_detail::ScalarAssemblyWorkspace workspace(plan);
    std::vector<double> accepted(space.size()),rate(space.size());
    scalar_detail::local_stage(comm,"Scalar initial state",[&] {
        for(std::size_t n=0;n<accepted.size();++n)accepted[n]=c.manufactured.empty()?value(c.initial,space.point(n),0):exact(c,space.point(n),0).u;
    });
    const bool bdf=config.time_integration.scheme==TimeScheme::bdf2,alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    bool ready=false;TimeHistory history(accepted.size());TimeStepper clock(c.dt,c.steps,config.time_control);
    const bool cubic_data=c.has_cubic_data();
    const bool time_series_data=c.has_time_series_data();
    const bool time_reaction=materials.time_reaction;
    const bool time_robin=plan.time_robin;
    const bool regional_source=!materials.source_regions.empty();
    const bool complete_function_signature=time_robin||time_reaction||time_series_data||regional_source||cubic_data;
    const bool complete_boundary_signature=complete_function_signature||plan.affine_robin;
    std::vector<double> signature_values{double(c.transient),c.diffusivity.constant()[0],c.capacity.constant(),c.dt,double(config.time_integration.scheme),config.time_integration.rho_infinity,c.manufactured_rate};
    auto append_function=[&](const ScalarFunction& f) {
        signature_values.insert(signature_values.end(),f.polynomial.begin(),f.polynomial.end());
        if(complete_function_signature)signature_values.insert(signature_values.end(),f.cubic.begin(),f.cubic.end());
        signature_values.push_back(f.rate);
        if(time_robin||time_reaction||time_series_data) {
            signature_values.push_back(f.time_series?f.time_series->size():0);
            if(f.time_series)for(const auto& sample:*f.time_series)
                    signature_values.insert(signature_values.end(),sample.begin(),sample.end());
        }
    };
    append_function(c.source);append_function(c.initial);
    if(time_robin||time_reaction||time_series_data||regional_source) {
        signature_values.push_back(materials.source_regions.size());
        for(const auto& entry:materials.source_regions) {
            signature_values.push_back(entry.first);append_function(entry.second);
        }
    }
    if(complete_boundary_signature)signature_values.push_back(boundaries.size());
    for(const auto& p:boundaries) {
        const auto& coefficient=p.second.robin_coefficient;
        signature_values.insert(signature_values.end(),{double(p.first),double(p.second.type),coefficient.constant()});
        if(complete_boundary_signature)signature_values.insert(signature_values.end(),coefficient.gradient().begin(),coefficient.gradient().end());
        if(time_robin) {
            const auto& samples=coefficient.time_series();
            signature_values.push_back(samples?samples->size():0);
            if(samples)for(const auto& sample:*samples)
                signature_values.insert(signature_values.end(),sample.begin(),sample.end());
        }
        append_function(p.second.value);
    }
    // Scalar k and tensor kI retain the historical P1/Q1 signature, including
    // scalar region overrides. A tensor domain records every symmetric entry.
    const bool regional_capacity=!materials.capacity_regions.empty();
    const bool reaction_signature=time_reaction||materials.affine_reaction||c.reaction.constant()>0||!materials.reaction_regions.empty();
    if(complete_function_signature||plan.affine_robin||materials.affine_diffusion) {
        // Each complete domain records all K/c/r laws, including unused
        // defaults. A boundary trace's samples cannot replace its XY identity.
        scalar_detail::append_scalar_affine_diffusion_signature(signature_values,c.diffusivity,materials);
        scalar_detail::append_scalar_affine_capacity_signature(signature_values,c.capacity,materials);
        if(time_robin||time_reaction)scalar_detail::append_scalar_time_reaction_signature(signature_values,c.reaction,materials);
        else scalar_detail::append_scalar_affine_reaction_signature(signature_values,c.reaction,materials);
    } else {
        if(materials.affine_capacity||regional_capacity||reaction_signature) {
            scalar_detail::append_scalar_material_signature(signature_values,c.diffusivity,materials);
            if(materials.affine_reaction||materials.affine_capacity)scalar_detail::append_scalar_affine_capacity_signature(signature_values,c.capacity,materials);
            else scalar_detail::append_scalar_capacity_signature(signature_values,c.capacity,materials);
        } else if(materials.isotropic)for(const auto& p:materials.regions)signature_values.insert(signature_values.end(),{double(p.first),p.second.constant()[0]});
        else scalar_detail::append_scalar_material_signature(signature_values,c.diffusivity,materials);
        if(materials.affine_reaction)scalar_detail::append_scalar_affine_reaction_signature(signature_values,c.reaction,materials);
        else if(materials.affine_capacity||reaction_signature)scalar_detail::append_scalar_reaction_signature(signature_values,c.reaction,materials);
    }
    signature_values.push_back(config.time_control.events.size());signature_values.insert(signature_values.end(),config.time_control.events.begin(),config.time_control.events.end());
    signature_values.push_back(config.time_control.step_sizes.size());signature_values.insert(signature_values.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    const std::string signature_domain=time_robin?"scalar2d-time-robin-v1-":
        time_reaction?"scalar2d-time-reaction-v1-":
        time_series_data?"scalar2d-time-series-v1-":
        (regional_source?"scalar2d-source-regions-v1-":
        (cubic_data?"scalar2d-cubic-data-v1-":
        (plan.affine_robin?"scalar2d-affine-robin-v1-":
        (materials.affine_diffusion?"scalar2d-affine-diffusion-v1-":
        (materials.affine_reaction?"scalar2d-affine-reaction-v1-":
        (materials.affine_capacity?"scalar2d-affine-capacity-v1-":
        (reaction_signature?"scalar2d-reaction-v1-":
        (regional_capacity?"scalar2d-capacity-v1-":(materials.isotropic?"scalar2d-":"scalar2d-material-v2-")))))))));
    const auto signature=state_signature(mesh,signature_domain+c.manufactured,signature_values);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"scalar",accepted.size()}};
        if(bdf)sizes.insert({{"previous",accepted.size()},{"time_metadata",1}});
        if(alpha)sizes.insert({{"rate",rate.size()},{"time_metadata",1}});
        const auto saved=read_checkpoint(config.restart,mesh,signature,sizes);accepted=saved.fields.at("scalar");clock.restore(saved.step,saved.time,saved.next_dt,config.inspect);
        if(bdf) {history.previous=saved.fields.at("previous");history.previous_dt=saved.fields.at("time_metadata")[0];if(history.previous_dt<0||history.previous_dt>saved.time||(history.previous_dt==0&&!clock.at_event()))throw std::runtime_error("Invalid scalar BDF2 history");}
        if(alpha) {rate=saved.fields.at("rate");const double r=saved.fields.at("time_metadata")[0];if((r!=0&&r!=1)||(r==0&&!clock.at_event()))throw std::runtime_error("Invalid scalar alpha history");ready=r==1;}
    }
    std::vector<std::pair<double,std::string>> series;
    auto series_path=config.output;
    if(!config.restart.empty())series_path=config.output.parent_path()/(config.output.stem().string()+"_restart"+std::to_string(clock.step)+".pvd");
    else series_path.replace_extension(".pvd");
    bool steady_done=false;
    while(c.transient?clock.active(config.stop_after):!steady_done) {
        if(bdf&&history.previous_dt>0)clock.next_dt=std::min(clock.next_dt,2*history.previous_dt);
        const double h=clock.dt(),end=c.transient?clock.time+h:0;
        const bool stage=alpha&&ready&&c.transient;
        const AlphaStep alpha_map(h,config.time_integration.rho_infinity,false);
        const auto derivative=time_derivative(bdf?TimeScheme::bdf2:TimeScheme::backward_euler,h,history.previous_dt);
        const double af=stage?alpha_map.p.alpha_f:1,q=stage?alpha_map.effective_dt():derivative.effective_dt,t=clock.time+af*h;
        auto reference=bdf?history.reference(accepted,derivative):accepted;
        if(stage)for(std::size_t i=0;i<reference.size();++i)reference[i]=alpha_map.reference(accepted[i],rate[i]);
        try {
            scalar_detail::evaluate_scalar_assembly(comm,space,plan,workspace,
                q,c.transient?&reference:nullptr,accepted,stage,af,
                [&](std::size_t ci,const ScalarVolumePoint& point,const ScalarDiffusion2D& material,double capacity,double reaction) {
                    const auto e=exact(c,point.position,c.transient?t:0);
                    return c.manufactured.empty()?value(materials.cell_sources.empty()?c.source:materials.cell_sources[ci],point.position,c.transient?t:0):
                        manufactured_source(c,e,material,geometry[ci].diffusion_divergence,capacity,reaction);
                },
                [&](std::size_t ei,const ScalarBoundaryPoint& point,const ScalarDiffusion2D& material,double robin) {
                    const auto& data=plan.traces[ei];
                    return boundary_value(c,boundaries.at(data.tag),point.position,data.quadrature.normal,
                                          material,robin,c.transient?t:0);
                },
                [&](const ScalarBoundary& bc,const Point& point) {
                    return c.manufactured.empty()?value(bc.value,point,end):exact(c,point,end).u;
                },c.transient?t:0);
            LinearSystem system(comm,layout);
            scalar_detail::insert_scalar_assembly(system,plan,workspace);
            if(config.inspect) {scalar_detail::emit_scalar_plan(comm,space,config,plan,layout,c.transient?t:0,signature);return;}
            auto solved=system.solve(config.solver,true);
            auto next=solved.values,next_rate=rate;
            if(alpha&&c.transient)for(std::size_t i=0;i<next.size();++i) {
                next_rate[i]=stage?alpha_map.endpoint_rate(accepted[i],rate[i],next[i]):(next[i]-accepted[i])/h;
                if(stage)next[i]=alpha_map.endpoint(accepted[i],next[i]);
            }
            double mean=0,exact_mean=0,area=0;
            for(std::size_t ci=0;ci<geometry.size();++ci)for(const auto& p:geometry[ci].quadrature.points) {
                area+=p.weight;exact_mean+=p.weight*exact(c,p.position,end).u;
                const auto dofs=space.cell_dofs(ci);
                for(std::size_t i=0;i<dofs.size();++i)mean+=p.weight*p.value[i]*next[dofs[i]];
            }
            double local[3]{area,mean,exact_mean},global[3]{};MPI_Allreduce(local,global,3,MPI_DOUBLE,MPI_SUM,comm);
            if(!(global[0]>0))throw std::runtime_error("Empty scalar domain");
            if(nullspace)for(auto& u:next)u-=global[1]/global[0];
            const double exact_shift=nullspace?global[2]/global[0]:0;
            double norms[2]{},all_norms[2]{};
            for(std::size_t ci=0;ci<geometry.size();++ci)for(const auto& p:geometry[ci].quadrature.points) {
                const auto e=exact(c,p.position,end);double u=0,gx=0,gy=0;
                const auto dofs=space.cell_dofs(ci);
                for(std::size_t i=0;i<dofs.size();++i) {const double v=next[dofs[i]];u+=p.value[i]*v;gx+=p.gradient[i][0]*v;gy+=p.gradient[i][1]*v;}
                norms[0]+=p.weight*std::pow(u-e.u+exact_shift,2);norms[1]+=p.weight*(std::pow(gx-e.gradient[0],2)+std::pow(gy-e.gradient[1],2));
            }
            MPI_Allreduce(norms,all_norms,2,MPI_DOUBLE,MPI_SUM,comm);
            // Independently integrate the FE boundary gradient, rather than
            // calling the assembled residual sum a flux-conservation oracle.
            double balance[4]{},all_balance[4]{};
            for(std::size_t ci=0;ci<geometry.size();++ci)for(std::size_t qi=0;qi<geometry[ci].quadrature.points.size();++qi) {
                const auto& p=geometry[ci].quadrature.points[qi];const double capacity=geometry[ci].capacities[qi];
                const double reaction=workspace.reactions.empty()?geometry[ci].reactions[qi]:workspace.reactions[ci][qi];
                const auto e=exact(c,p.position,c.transient?t:0);
                balance[1]+=p.weight*(c.manufactured.empty()?value(materials.cell_sources.empty()?c.source:materials.cell_sources[ci],p.position,c.transient?t:0):
                    manufactured_source(c,e,geometry[ci].diffusivities[qi],geometry[ci].diffusion_divergence,capacity,reaction));
                const auto dofs=space.cell_dofs(ci);
                if(c.transient)for(std::size_t i=0;i<dofs.size();++i) {
                    const auto node=dofs[i];
                    balance[0]+=p.weight*capacity*p.value[i]*(solved.values[node]-reference[node])/q;
                }
                if(reaction!=0)for(std::size_t i=0;i<dofs.size();++i)
                    balance[3]+=p.weight*reaction*p.value[i]*solved.values[dofs[i]];
            }
            for(std::size_t ei=0;ei<mesh.edges.size();++ei) {
                const auto& edge=mesh.edges[ei];const auto& trace=plan.traces[ei];
                const std::pair<std::size_t,int> adjacent{trace.cell,trace.local_edge};
                const auto& cell=mesh.cells2[adjacent.first];const auto& data=geometry[adjacent.first];
                const auto& x=mesh.nodes[edge.nodes[0]].position;const auto& y=mesh.nodes[edge.nodes[1]].position;
                const std::array<std::array<double,2>,4> vertices=cell.vertices==3?
                    std::array<std::array<double,2>,4>{{{0,0},{1,0},{0,1},{0,0}}}:
                    std::array<std::array<double,2>,4>{{{0,0},{1,0},{1,1},{0,1}}};
                const auto a=vertices[adjacent.second],b=vertices[(adjacent.second+1)%cell.vertices];
                for(int j=0;j<4;++j) {
                    const double s=GaussLegendre<4>::points[j];const auto m=map2d(data.xyz,cell.vertices,(1-s)*a[0]+s*b[0],(1-s)*a[1]+s*b[1]);
                    // Mesh import orients exterior endpoints as the adjacent
                    // CCW cell edge, matching this reference-edge point order.
                    const auto& material=trace.diffusivities[j];
                    for(int i=0;i<cell.vertices;++i) {
                        if(material.is_isotropic())balance[2]+=GaussLegendre<4>::weights[j]*material.xx()*solved.values[cell.nodes[i]]*(m.gradient[i][0]*(y[1]-x[1])-m.gradient[i][1]*(y[0]-x[0]));
                        else {
                            const auto flux=material.flux(m.gradient[i]);
                            balance[2]+=GaussLegendre<4>::weights[j]*solved.values[cell.nodes[i]]*(flux[0]*(y[1]-x[1])-flux[1]*(y[0]-x[0]));
                        }
                    }
                }
            }
            MPI_Allreduce(balance,all_balance,reaction_signature?4:3,MPI_DOUBLE,MPI_SUM,comm);
            if(c.transient) {if(bdf)history.commit(accepted,h);accepted=std::move(next);rate=std::move(next_rate);ready=true;clock.accept();if(clock.at_event()){history.previous_dt=0;ready=false;}}
            else {accepted=std::move(next);steady_done=true;}
            if(!config.checkpoint.empty()) {
                Checkpoint saved{clock.step,{{"scalar",accepted}},clock.time,clock.next_dt};
                if(bdf){saved.fields["previous"]=history.previous;saved.fields["time_metadata"]={history.previous_dt};}
                if(alpha){saved.fields["rate"]=rate;saved.fields["time_metadata"]={ready?1.:0.};}
                write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
            }
            std::vector<PointField> fields{{"u",1,accepted}};
            if(!c.manufactured.empty()) {std::vector<double> oracle(accepted.size());for(std::size_t i=0;i<oracle.size();++i)oracle[i]=exact(c,space.point(i),end).u-exact_shift;fields.push_back({"u_exact",1,std::move(oracle)});}
            if(alpha)fields.push_back({"algorithmic_rate",1,rate});
            write_fields(config.output,mesh,fields);MPI_Barrier(comm);if(mesh.rank==0)write_field_index(config.output,mesh.ranks,fields);
            if(c.transient) {
                const auto path=config.output.parent_path()/(series_path.stem().string()+"_step"+std::to_string(clock.step)+".vtu");
                write_fields(path,mesh,fields);MPI_Barrier(comm);
                if(mesh.rank==0) {
                    write_field_index(path,mesh.ranks,fields);
                    series.push_back({clock.time,output_dataset_path(path,mesh.ranks).filename().string()});
                    write_output_time_series(series_path,series);
                }
            }
            if(mesh.rank==0) {
                std::cout << std::setprecision(17) << "scalar_step=" << clock.step << " time=" << end << " accepted_dt=" << (c.transient?h:0) << " evaluation_time=" << (c.transient?t:0) << " time_order=" << (stage?2:derivative.order)
                          << " area=" << global[0] << " integral=" << (nullspace?0:global[1]) << " true_residual=" << solved.true_residual
                          << " stage_rate_integral=" << all_balance[0] << " stage_source_integral=" << all_balance[1] << " stage_boundary_flux=" << all_balance[2];
                double flux_balance=all_balance[0]-all_balance[1]-all_balance[2];
                if(reaction_signature) {
                    std::cout << " stage_reaction_integral=" << all_balance[3];
                    flux_balance+=all_balance[3];
                }
                std::cout << " stage_flux_balance=" << flux_balance;
                if(!c.manufactured.empty())std::cout << " l2_error=" << std::sqrt(all_norms[0]) << " h1_error=" << std::sqrt(all_norms[1]);
                std::cout << '\n';
            }
        } catch(const LinearSolveFailure& error) {
            if(!c.transient)throw;
            clock.reject(error.what());
            if(mesh.rank==0)std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << " reason=" << error.what() << '\n';
        }
    }
    if(config.inspect) {scalar_detail::emit_scalar_plan(comm,space,config,plan,layout,clock.time,signature,false);return;}
    if(mesh.rank==0)std::cout << "status=success\n";
}
}
