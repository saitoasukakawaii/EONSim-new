#include "eonsim/scalar2d.hpp"
#include "eonsim/element2d.hpp"
#include "eonsim/scalar_space.hpp"
#include "eonsim/scalar_operators.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/vtu.hpp"
#include "scalar_driver.hpp"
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
    std::vector<double> initial(space.size());
    scalar_detail::local_stage(comm,"Scalar initial state",[&] {
        for(std::size_t n=0;n<initial.size();++n)initial[n]=c.manufactured.empty()?value(c.initial,space.point(n),0):exact(c,space.point(n),0).u;
    });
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
    const auto assemble=[&](const scalar_detail::ScalarTrial& trial,const std::vector<double>& accepted,
                            scalar_detail::ScalarAssemblyWorkspace& workspace,bool rhs_only) {
        const double end=trial.end,af=trial.alpha_f;
        const bool stage=trial.stage;
        const auto& reference=trial.reference;
        const double q=trial.effective_dt,t=trial.evaluation_time;
        scalar_detail::evaluate_scalar_assembly(comm,space,plan,workspace,
            q,c.transient?&reference:nullptr,accepted,stage,af,
            [&](std::size_t ci,const ScalarVolumePoint& point,const ScalarDiffusion2D& material,double capacity,double reaction) {
                const auto e=exact(c,point.position,t);
                return c.manufactured.empty()?value(materials.cell_sources.empty()?c.source:materials.cell_sources[ci],point.position,t):
                    manufactured_source(c,e,material,geometry[ci].diffusion_divergence,capacity,reaction);
            },
            [&](std::size_t ei,const ScalarBoundaryPoint& point,const ScalarDiffusion2D& material,double robin) {
                const auto& data=plan.traces[ei];
                return boundary_value(c,boundaries.at(data.tag),point.position,data.quadrature.normal,
                                      material,robin,t);
            },
            [&](const ScalarBoundary& bc,const Point& point) {
                return c.manufactured.empty()?value(bc.value,point,end):exact(c,point,end).u;
            },t,rhs_only);
    };
    const auto sample=[&](const Point& point,double time) {
        const auto e=exact(c,point,time);
        return scalar_detail::ScalarSample{e.u,e.gradient[0],e.gradient[1]};
    };
    double all_balance[4]{};
    const auto measure=[&](const scalar_detail::ScalarTrial& trial,const scalar_detail::ScalarAssemblyWorkspace& workspace) {
        const auto& solved=trial.solved;
        const auto& reference=trial.reference;
        const double q=trial.effective_dt,t=trial.evaluation_time;
        // Independently integrate the FE boundary gradient, rather than
        // calling the assembled residual sum a flux-conservation oracle.
        double balance[4]{};
        for(std::size_t ci=0;ci<geometry.size();++ci)for(std::size_t qi=0;qi<geometry[ci].quadrature.points.size();++qi) {
            const auto& p=geometry[ci].quadrature.points[qi];const double capacity=geometry[ci].capacities[qi];
            const double reaction=workspace.reactions.empty()?geometry[ci].reactions[qi]:workspace.reactions[ci][qi];
            const auto e=exact(c,p.position,t);
            balance[1]+=p.weight*(c.manufactured.empty()?value(materials.cell_sources.empty()?c.source:materials.cell_sources[ci],p.position,t):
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
    };
    const auto publish=[&](const scalar_detail::ScalarState& state,const scalar_detail::ScalarTrial& trial,
                           scalar_detail::ScalarSeries& output_series) {
        const auto& accepted=state.accepted;
        const auto& rate=state.rate;
        const auto& clock=state.clock;
        const auto& series_path=output_series.path;
        auto& series=output_series.entries;
        const bool alpha=state.alpha;
        const double h=trial.h,end=trial.end;
        const auto& all_norms=trial.norms;
        const auto& global=trial.moments;
        const auto& solved=trial.solved;
        const double exact_shift=trial.exact_shift;
        std::vector<PointField> fields{{"u",1,accepted}};
        if(!c.manufactured.empty()) {std::vector<double> oracle(accepted.size());for(std::size_t i=0;i<oracle.size();++i)oracle[i]=exact(c,space.point(i),end).u-exact_shift;fields.push_back({"u_exact",1,std::move(oracle)});}
        if(alpha)fields.push_back({"algorithmic_rate",1,rate});
        const auto write_piece=[&](const std::filesystem::path& path) {
            if(hdf5_output_enabled())write_fields(path,mesh,fields);
            else scalar_detail::local_stage(comm,"Scalar piece write",[&] {write_fields(path,mesh,fields);});
        };
        write_piece(config.output);
        scalar_detail::local_stage(comm,"Scalar index publication",[&] {
            if(mesh.rank==0)write_field_index(config.output,mesh.ranks,fields);
        });
        if(c.transient) {
            const auto path=config.output.parent_path()/(series_path.stem().string()+"_step"+std::to_string(clock.step)+".vtu");
            write_piece(path);
            scalar_detail::local_stage(comm,"Scalar series publication",[&] {
                if(mesh.rank!=0)return;
                write_field_index(path,mesh.ranks,fields);
                series.push_back({clock.time,output_dataset_path(path,mesh.ranks).filename().string()});
                write_output_time_series(series_path,series);
            });
        }
        if(mesh.rank==0&&!config.solver.table_interval) {
            std::cout << std::setprecision(17) << "scalar_step=" << clock.step << " time=" << end << " accepted_dt=" << (c.transient?h:0) << " evaluation_time=" << trial.evaluation_time << " time_order=" << trial.order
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
    };
    scalar_detail::run_scalar_driver(comm,space,config,plan,layout,signature,std::move(initial),
                                     assemble,sample,measure,publish);
}
}
