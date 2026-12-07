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
#include "scalar_material_plan.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
namespace eonsim {
namespace {
double value(const ScalarFunction& f,const Point& x,double t) {
    const auto& c=f.polynomial;
    const double v=(c[0]+c[1]*x[0]+c[2]*x[1]+c[3]*x[0]*x[0]+c[4]*x[0]*x[1]+c[5]*x[1]*x[1])*std::exp(f.rate*t);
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
int tag(const MeshPartition& m,const std::string& name,int dim) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto n=std::stoll(name);if(n>0&&n<=std::numeric_limits<int>::max())return static_cast<int>(n);
    }
    int found=0;
    for(const auto& p:m.physical_names)if(p.first.first==dim&&p.second==name) {
        if(found)throw std::runtime_error("Ambiguous physical name: "+name);
        found=p.first.second;
    }
    if(!found)throw std::runtime_error("Unknown physical region: "+name);
    return found;
}
struct CellData { ScalarCellQuadrature quadrature; std::array<Point,4> xyz{}; };
struct BoundaryData { ScalarBoundaryQuadrature quadrature;std::size_t cell; };
double boundary_value(const Scalar2DConfig& c,const ScalarBoundary& b,const Point& x,
                      const std::array<double,2>& normal,const ScalarDiffusion2D& material,double t) {
    if(c.manufactured.empty())return value(b.value,x,t);
    const auto e=exact(c,x,t);
    if(b.type==ScalarBoundary::Type::dirichlet)return e.u;
    return material.normal_flux(e.gradient,normal)+b.robin_coefficient*e.u;
}
}
void solve_scalar2d(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    if(mesh.topological_dimension!=2)throw std::runtime_error("scalar2d requires a two-dimensional partition");
    const auto& c=config.scalar2d;
    const ScalarSpace2D space(mesh);
    std::map<int,ScalarBoundary> boundaries;
    for(const auto& b:c.boundaries)if(!boundaries.emplace(tag(mesh,b.region,1),b).second)throw std::runtime_error("Duplicate scalar boundary tag/name");
    const auto materials=scalar_detail::prepare_scalar_materials(mesh,c);
    // Every requested region must exist globally; empty local regions are valid.
    for(const auto& p:boundaries) {
        int local=0,global=0;for(const auto& e:mesh.edges)if(e.physical_tag==p.first)local=1;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);if(!global)throw std::runtime_error("Scalar boundary tag absent from mesh");
    }
    scalar_detail::verify_scalar_material_regions(comm,mesh,materials);
    std::vector<CellData> geometry;
    std::map<std::array<LocalId,2>,std::pair<std::size_t,int>> edge_cell;
    for(std::size_t ci=0;ci<space.cell_count();++ci) {
        const auto& cell=mesh.cells2[ci]; CellData data;
        for(int a=0;a<cell.vertices;++a)data.xyz[a]=mesh.nodes[cell.nodes[a]].position;
        data.quadrature=make_scalar_cell_quadrature(data.xyz,space.cell_spec(ci));
        for(int a=0;a<cell.vertices;++a) {
            std::array<LocalId,2> e{cell.nodes[a],cell.nodes[(a+1)%cell.vertices]};std::sort(e.begin(),e.end());edge_cell[e]={ci,a};
        }
        geometry.push_back(std::move(data));
    }
    for(const auto& e:mesh.edges)if(!boundaries.count(e.physical_tag))throw std::runtime_error("Every scalar exterior edge requires a boundary condition");
    std::vector<BoundaryData> boundary_geometry;
    for(const auto& edge:mesh.edges) {
        auto key=edge.nodes;std::sort(key.begin(),key.end());const auto ci=edge_cell.at(key).first;
        const std::array<Point,2> points{mesh.nodes[edge.nodes[0]].position,mesh.nodes[edge.nodes[1]].position};
        boundary_geometry.push_back({make_scalar_boundary_quadrature(points,space.cell_spec(ci)),ci});
    }
    bool anchored=false;for(const auto& p:boundaries)anchored|=p.second.type!=ScalarBoundary::Type::neumann;
    const bool nullspace=!c.transient&&!anchored;
    const auto layout=make_scalar_layout(comm,space);
    std::vector<double> accepted(space.size()),rate(space.size());
    for(std::size_t n=0;n<accepted.size();++n)accepted[n]=c.manufactured.empty()?value(c.initial,space.point(n),0):exact(c,space.point(n),0).u;
    const bool bdf=config.time_integration.scheme==TimeScheme::bdf2,alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    bool ready=false;TimeHistory history(accepted.size());TimeStepper clock(c.dt,c.steps,config.time_control);
    std::vector<double> signature_values{double(c.transient),c.diffusivity.xx(),c.capacity,c.dt,double(config.time_integration.scheme),config.time_integration.rho_infinity,c.manufactured_rate};
    auto append_function=[&](const ScalarFunction& f) { signature_values.insert(signature_values.end(),f.polynomial.begin(),f.polynomial.end());signature_values.push_back(f.rate); };
    append_function(c.source);append_function(c.initial);
    for(const auto& p:boundaries) {signature_values.insert(signature_values.end(),{double(p.first),double(p.second.type),p.second.robin_coefficient});append_function(p.second.value);}
    // Scalar k and tensor kI retain the historical P1/Q1 signature, including
    // scalar region overrides. A tensor domain records every symmetric entry.
    if(materials.isotropic)for(const auto& p:materials.regions)signature_values.insert(signature_values.end(),{double(p.first),p.second.xx()});
    else scalar_detail::append_scalar_material_signature(signature_values,c.diffusivity,materials);
    signature_values.push_back(config.time_control.events.size());signature_values.insert(signature_values.end(),config.time_control.events.begin(),config.time_control.events.end());
    signature_values.push_back(config.time_control.step_sizes.size());signature_values.insert(signature_values.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    const auto signature=state_signature(mesh,(materials.isotropic?"scalar2d-":"scalar2d-material-v2-")+c.manufactured,signature_values);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"scalar",accepted.size()}};
        if(bdf)sizes.insert({{"previous",accepted.size()},{"time_metadata",1}});
        if(alpha)sizes.insert({{"rate",rate.size()},{"time_metadata",1}});
        const auto saved=read_checkpoint(config.restart,mesh,signature,sizes);accepted=saved.fields.at("scalar");clock.restore(saved.step,saved.time,saved.next_dt);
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
            LinearSystem system(comm,layout);
            for(std::size_t ci=0;ci<space.cell_count();++ci) {
                const auto dofs=space.cell_dofs(ci);ScalarLocalSystem element(static_cast<int>(dofs.size()));
                std::array<PetscInt,6> ids{};std::array<double,6> local_reference{};
                for(std::size_t i=0;i<dofs.size();++i) {ids[i]=space.algebra_id(dofs[i]);if(c.transient)local_reference[i]=reference[dofs[i]];}
                for(const auto& point:geometry[ci].quadrature.points) {
                    const auto& material=materials.cells[ci];
                    const auto e=exact(c,point.position,c.transient?t:0);
                    const double source=c.manufactured.empty()?value(c.source,point.position,c.transient?t:0):((c.transient?c.capacity*c.manufactured_rate*e.u:0)-diffusion_divergence(material,e));
                    add_scalar_volume_point(element,point,material,c.transient?c.capacity/q:0,source,c.transient?local_reference.data():nullptr);
                }
                system.add(element.dofs,ids.data(),element.matrix.data(),element.rhs.data());
            }
            for(std::size_t ei=0;ei<space.boundary_count();++ei) {
                const auto& edge=mesh.edges[ei];
                const auto& bc=boundaries.at(edge.physical_tag);if(bc.type==ScalarBoundary::Type::dirichlet)continue;
                const auto& data=boundary_geometry[ei];const auto dofs=space.boundary_dofs(ei);
                ScalarLocalSystem element(static_cast<int>(dofs.size()));std::array<PetscInt,3> ids{};
                for(std::size_t i=0;i<dofs.size();++i)ids[i]=space.algebra_id(dofs[i]);
                for(const auto& point:data.quadrature.points) {
                    const double g=boundary_value(c,bc,point.position,data.quadrature.normal,materials.cells[data.cell],c.transient?t:0);
                    add_scalar_boundary_point(element,point,g,bc.robin_coefficient);
                }
                system.add(element.dofs,ids.data(),element.matrix.data(),element.rhs.data());
            }
            std::vector<PetscInt> constraints;std::vector<double> values;
            for(std::size_t i=0;i<space.owned_size();++i) {
                bool prescribed=false;double g=0;
                for(int boundary:space.boundary_tags(i)) {
                    const auto& bc=boundaries.at(boundary);if(bc.type!=ScalarBoundary::Type::dirichlet)continue;
                    double next=boundary_value(c,bc,space.point(i),{},c.diffusivity,end);
                    if(prescribed&&std::abs(g-next)>1e-12*std::max({1.,std::abs(g),std::abs(next)}))throw std::runtime_error("Conflicting Dirichlet corner values");
                    prescribed=true;g=next;
                }
                if(prescribed) {constraints.push_back(space.algebra_id(i));values.push_back(stage?(1-af)*accepted[i]+af*g:g);}
            }
            system.constrain(constraints,values);
            if(nullspace)system.constant_nullspace(1e-11);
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
            double balance[3]{},all_balance[3]{};
            for(std::size_t ci=0;ci<geometry.size();++ci)for(const auto& p:geometry[ci].quadrature.points) {
                const auto e=exact(c,p.position,c.transient?t:0);
                balance[1]+=p.weight*(c.manufactured.empty()?value(c.source,p.position,c.transient?t:0):((c.transient?c.capacity*c.manufactured_rate*e.u:0)-diffusion_divergence(materials.cells[ci],e)));
                const auto dofs=space.cell_dofs(ci);
                if(c.transient)for(std::size_t i=0;i<dofs.size();++i) {
                    const auto node=dofs[i];
                    balance[0]+=p.weight*c.capacity*p.value[i]*(solved.values[node]-reference[node])/q;
                }
            }
            for(const auto& edge:mesh.edges) {
                auto key=edge.nodes;std::sort(key.begin(),key.end());const auto adjacent=edge_cell.at(key);
                const auto& cell=mesh.cells2[adjacent.first];const auto& data=geometry[adjacent.first];
                const auto& material=materials.cells[adjacent.first];
                const auto& x=mesh.nodes[edge.nodes[0]].position;const auto& y=mesh.nodes[edge.nodes[1]].position;
                const std::array<std::array<double,2>,4> vertices=cell.vertices==3?
                    std::array<std::array<double,2>,4>{{{0,0},{1,0},{0,1},{0,0}}}:
                    std::array<std::array<double,2>,4>{{{0,0},{1,0},{1,1},{0,1}}};
                const auto a=vertices[adjacent.second],b=vertices[(adjacent.second+1)%cell.vertices];
                for(int j=0;j<4;++j) {
                    const double s=GaussLegendre<4>::points[j];const auto m=map2d(data.xyz,cell.vertices,(1-s)*a[0]+s*b[0],(1-s)*a[1]+s*b[1]);
                    for(int i=0;i<cell.vertices;++i) {
                        if(material.is_isotropic())balance[2]+=GaussLegendre<4>::weights[j]*material.xx()*solved.values[cell.nodes[i]]*(m.gradient[i][0]*(y[1]-x[1])-m.gradient[i][1]*(y[0]-x[0]));
                        else {
                            const auto flux=material.flux(m.gradient[i]);
                            balance[2]+=GaussLegendre<4>::weights[j]*solved.values[cell.nodes[i]]*(flux[0]*(y[1]-x[1])-flux[1]*(y[0]-x[0]));
                        }
                    }
                }
            }
            MPI_Allreduce(balance,all_balance,3,MPI_DOUBLE,MPI_SUM,comm);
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
                          << " stage_rate_integral=" << all_balance[0] << " stage_source_integral=" << all_balance[1] << " stage_boundary_flux=" << all_balance[2]
                          << " stage_flux_balance=" << all_balance[0]-all_balance[1]-all_balance[2];
                if(!c.manufactured.empty())std::cout << " l2_error=" << std::sqrt(all_norms[0]) << " h1_error=" << std::sqrt(all_norms[1]);
                std::cout << '\n';
            }
        } catch(const LinearSolveFailure& error) {
            if(!c.transient)throw;
            clock.reject(error.what());
            if(mesh.rank==0)std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << " reason=" << error.what() << '\n';
        }
    }
    if(mesh.rank==0)std::cout << "status=success\n";
}
}
