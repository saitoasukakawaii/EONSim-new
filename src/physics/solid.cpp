#include "eonsim/solid.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/regions.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/checkpoint.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/solid_integrand.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
namespace eonsim {
namespace {
// Only accepted equilibria advance this path. Its parameter is dimensionless
// and independent of physical time, time integration history and checkpoints.
class StaticLoadPath {
    const SolidLoadControl& options;
    double accepted=0,increment;
    int count=0,retries=0;
public:
    explicit StaticLoadPath(const SolidLoadControl& control)
        :options(control),increment(control.initial_increment) {}
    double trial() const {
        if(count>=options.max_increments) throw StepRejected("Solid load_control exhausted max_increments before full load");
        const double target=accepted+increment;
        if(!(target>accepted)) throw StepRejected("Solid load increment cannot advance");
        return target>=1-32*std::numeric_limits<double>::epsilon()?1:target;
    }
    void accept(double factor,const NonlinearResult& result,double energy,bool log) {
        ++count;
        if(log) std::cout<<std::setprecision(16)<<"solid_load_step="<<count<<" load_factor="<<factor
            <<" increment="<<factor-accepted<<" load_energy="<<energy<<" iterations="<<result.iterations<<" residual="<<result.residual_norm<<'\n';
        accepted=factor;
        increment=std::min(options.maximum_increment,increment*options.growth);
        retries=0;
    }
    void reject(double factor,const StepRejected& error,bool log) {
        const double reduced=std::max(options.minimum_increment,(factor-accepted)*options.reduction);
        if(retries>=options.max_retries||!(accepted+reduced<factor&&accepted+reduced>accepted)) {
            std::ostringstream msg;
            msg<<std::setprecision(16)<<"Solid load retries exhausted (accepted_factor="<<accepted
               <<" attempted_factor="<<factor<<" retries="<<retries<<"): "<<error.what();
            throw StepRejected(msg.str());
        }
        increment=reduced;
        ++retries;
        if(log) std::cout<<std::setprecision(16)<<"solid_load_retry="<<retries<<" accepted_factor="<<accepted
            <<" attempted_factor="<<factor<<" next_increment="<<increment<<'\n';
    }
};
}

SolidResult solve_solid(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    constexpr int components=Space3::dimension;
    const auto& s=config.solid;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    bool alpha_ready=false;
    if(bdf2&&!s.transient) throw std::runtime_error("BDF2 requires transient solid");
    if(alpha&&!s.transient) throw std::runtime_error("generalized_alpha requires transient solid");
    const bool tagged=!s.boundaries.empty();
    // Resolve tags once. Keep one coefficient set per region, even for a large mesh.
    const SolidMaterial fallback{s.young,s.poisson,s.density,s.law,s.coefficients};
    std::map<int,const SolidMaterial*> regions;
    for(const auto& r:s.regions) regions.emplace(r.first,&r.second);
    const auto materials=cell_materials(comm,mesh,regions,&fallback);
    const auto layout=make_field_layout(mesh,components,{{"structure",{0,1,2}}});
    MechanicsCells<SolidGeometry> batches;
    collective::local_stage(comm,"Solid reference geometry",[&] {
        batches.prepare(mesh,[](auto tag,const auto& xyz) {
            return make_solid_geometry<decltype(tag)>(xyz);
        });
    });
    // Connectivity and the original material index stay together when a
    // mixed mesh is partitioned into batches. Gather only the requested field.
    const auto visit_cells=[&](auto&& work) {
        batches.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
            using L=NodalLayout<decltype(tag),components>;
            const auto gather=[&](const auto& field) {
                using Value=typename std::decay_t<decltype(field)>::value_type;
                typename L::template State<Value> values;
                for(int a=0;a<L::nodes;++a) for(int c=0;c<components;++c)
                    values[L::dof(a,c)]=field[L::dof(nodes[a],c)];
                return values;
            };
            work(L{},geometry,*materials[e],gather,e);
        });
    };
    const auto parameters=[](const SolidMaterial& m,double rate_dt=0,double displacement_dt=0) {
        return SolidParameters{m.young,m.poisson,m.density,rate_dt,
            m.law,displacement_dt,&m.coefficients};
    };
    const auto boundary_plan=tagged?prepare_vector_boundaries(comm,mesh,layout,s.boundaries,components,false):FluidBoundaryPlan{};
    // Finite-strain laws already validate their deformed volumes. With a
    // current-area load even a small-strain cell needs a valid orientation:
    // the loaded face can translate through its opposite face without folding.
    const bool has_linear_follower=std::any_of(s.boundaries.begin(),s.boundaries.end(),[](const auto& b) {
        return b.type==FluidBoundary::Type::follower_pressure;
    })&&std::any_of(materials.begin(),materials.end(),[](const auto* m){return m->law==SolidLaw::linear;});
    const auto check_linear_volumes=[&](const std::vector<double>& d) {
        batches.visit([&](auto tag,std::size_t e,const auto& nodes,const auto&) {
            if(materials[e]->law!=SolidLaw::linear) return;
            using T=decltype(tag);
            std::array<Point,T::nodes> current{};
            for(int a=1;a<T::nodes;++a) for(int c=0;c<components;++c)
                current[a][c]=(mesh.nodes[nodes[a]].position[c]-mesh.nodes[nodes[0]].position[c])
                    +(d[components*nodes[a]+c]-d[components*nodes[0]+c]);
            try { validate_volume_geometry<T>(current); }
            catch(const std::runtime_error& error) {
                throw StepRejected(std::string("Invalid solid volume under follower pressure: ")+error.what());
            }
        });
    };
    std::vector<std::pair<PetscInt,double>> traction;
    std::vector<PetscInt> bc;
    if(!tagged) for(std::size_t n=0;n<mesh.owned_nodes;++n) for(int c=0;c<Space3::dimension;++c) {
        if(std::abs(mesh.nodes[n].position[c])<1e-12) bc.push_back(layout.local_to_global[components*n+c]);
    }
    std::vector<double> prescribed(bc.size(),0),displacement(layout.local_to_global.size(),0),velocity(displacement),acceleration(displacement);
    if(tagged) { for(const auto& c:boundary_plan.constraints) { bc.push_back(c.id); prescribed.push_back(c.value); } }
    if(!tagged) {
        int tags[6]{},global_tags[6]{};
        collective::local_stage(comm,"Solid block boundaries",[&] {
            visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
                const int t=face.physical_tag;
                if(t<1 || t>6) throw std::runtime_error("Solid block requires unit-cube tags 1..6");
                tags[t-1]=1;
                for(auto n:face.nodes) if(std::abs(mesh.nodes[n].position[(t-1)/2]-(t-1)%2)>1e-12)
                    throw std::runtime_error("Solid boundary tag/geometry mismatch");
                if(t!=2) return;
                for(std::size_t a=0;a<face.nodes.size();++a) {
                    double load=0;
                    for(const auto& q:rule) load-=s.traction*q.weight*q.value[a];
                    traction.emplace_back(layout.local_to_global[components*face.nodes[a]],load);
                }
            });
        });
        collective::check(comm,MPI_Allreduce(tags,global_tags,6,MPI_INT,MPI_MAX,comm));
        for(int v:global_tags) if(!v) throw std::runtime_error("Solid boundary missing");
    }
    SolidResult result;
    TimeHistory displacement_history(bdf2?displacement.size():0),velocity_history(bdf2?velocity.size():0);
    double previous_energy=0;
    std::vector<double> signature_parameters{double(s.law),s.young,s.poisson,s.density,s.traction,s.dt};
    append_solid_coefficients(signature_parameters,s.law,s.coefficients);
    for(const auto& [tag,m]:s.regions) {
        signature_parameters.insert(signature_parameters.end(),{double(tag),m.young,m.poisson,m.density,double(m.law)});
        append_solid_coefficients(signature_parameters,m.law,m.coefficients);
    }
    if(tagged) { FluidConfig f; f.boundaries=s.boundaries; const auto values=fluid_boundary_signature(f); signature_parameters.insert(signature_parameters.end(),values.begin(),values.end()); }
    if(bdf2) signature_parameters.insert(signature_parameters.end(),{20501.,2.});
    if(alpha) signature_parameters.insert(signature_parameters.end(),{20501.,3.,config.time_integration.rho_infinity});
    if(!config.time_control.events.empty()) {
        signature_parameters.push_back(20502.);
        signature_parameters.insert(signature_parameters.end(),config.time_control.events.begin(),config.time_control.events.end());
    }
    if(!config.time_control.step_sizes.empty()) {
        signature_parameters.insert(signature_parameters.end(),{20504.,double(config.time_control.step_sizes.size())});
        signature_parameters.insert(signature_parameters.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    }
    const auto signature=state_signature(mesh,tagged?"solid_tagged":"solid",signature_parameters);
    int first=0;
    TimeStepper clock(s.dt,s.steps,config.time_control);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"displacement",displacement.size()},
            {"velocity",velocity.size()},{"acceleration",acceleration.size()},{"energy",1}};
        if(bdf2) { sizes["previous_displacement"]=displacement.size(); sizes["previous_velocity"]=velocity.size(); sizes["time_metadata"]=1; }
        if(alpha) sizes["time_metadata"]=1;
        const auto saved=read_standalone_checkpoint(comm,config.time_integration.scheme,true,[&] {
            return read_checkpoint(config.restart,mesh,signature,sizes);
        });
        displacement=saved.fields.at("displacement"); velocity=saved.fields.at("velocity");
        acceleration=saved.fields.at("acceleration"); previous_energy=saved.fields.at("energy")[0]; first=saved.step+1;
        clock.restore(saved.step,saved.time,saved.next_dt,false,saved.time_correction);
        if(bdf2) {
            displacement_history.previous=saved.fields.at("previous_displacement");
            velocity_history.previous=saved.fields.at("previous_velocity");
            const double previous_dt=saved.fields.at("time_metadata")[0];
            if(previous_dt<0||previous_dt>saved.time||(previous_dt==0&&saved.step>0&&!clock.at_event()))
                throw std::runtime_error("Invalid BDF2 solid checkpoint history step");
            displacement_history.previous_dt=velocity_history.previous_dt=previous_dt;
        }
        if(alpha) {
            const double ready=saved.fields.at("time_metadata")[0];
            if((ready!=0&&ready!=1)||(ready==0&&saved.step>0&&!clock.at_event())) throw std::runtime_error("Invalid alpha solid checkpoint history");
            alpha_ready=ready==1;
        }
        if(!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");
    }
    int step=first;
    NonlinearSystem system(comm,layout);
    console::StepTable table(config,clock,mesh.rank);
    std::optional<StaticLoadPath> loading;
    if(s.load_control) loading.emplace(*s.load_control);
    const bool log_load=mesh.rank==0&&!table.enabled();
    while(step==0 || (s.transient&&clock.active(config.stop_after))) {
        const double factor=step==0&&loading?loading->trial():1;
        if(bdf2&&velocity_history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*velocity_history.previous_dt);
        const double dt=step?clock.dt():0,time=clock.time+dt;
        const auto derivative=step?time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,velocity_history.previous_dt):TimeDerivative{};
        const bool alpha_step=alpha&&alpha_ready&&step;
        const AlphaStep alpha_map(step?dt:s.dt,config.time_integration.rho_infinity,true);
        const double integration_dt=alpha_step?alpha_map.effective_dt():derivative.effective_dt;
        const double displacement_dt=alpha_step?alpha_map.displacement_dt():integration_dt;
        auto effective_d=bdf2&&step?displacement_history.reference(displacement,derivative):std::vector<double>{};
        auto effective_v=bdf2&&step?velocity_history.reference(velocity,derivative):std::vector<double>{};
        if(alpha_step) {
            effective_d=displacement; effective_v=velocity;
            for(std::size_t i=0;i<displacement.size();++i) {
                effective_d[i]=alpha_map.displacement_reference(displacement[i],velocity[i],acceleration[i]);
                effective_v[i]=alpha_map.reference(velocity[i],acceleration[i]);
            }
        }
        const auto& reference_d=(bdf2&&step)||alpha_step?effective_d:displacement;
        const auto& reference_v=(bdf2&&step)||alpha_step?effective_v:velocity;
        try {
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
            if(step==0&&has_linear_follower) check_linear_volumes(x);
            const auto assemble_cells=[&](auto with_tangent) {
                constexpr bool tangent=decltype(with_tangent)::value;
                visit_cells([&](auto layout_tag,const auto& geometry,const auto& material,const auto& gather,std::size_t) {
                    using L=decltype(layout_tag);
                    using State=typename L::template State<double>;
                    const auto ids=gather(layout.local_to_global);
                    const auto local=solid_detail::evaluate<typename L::Topology,tangent>(
                        geometry,parameters(material,integration_dt,displacement_dt),gather(x),
                        step?gather(reference_d):State{},step?gather(reference_v):State{});
                    EONSIM_PETSC(VecSetValues(r,L::dofs,ids.data(),local.residual.data(),ADD_VALUES));
                    if constexpr(tangent)
                        EONSIM_PETSC(MatSetValues(j,L::dofs,ids.data(),L::dofs,ids.data(),local.tangent.data(),ADD_VALUES));
                });
            };
            if(j) assemble_cells(std::true_type{});
            else assemble_cells(std::false_type{});
            if(step==0) for(const auto& [id,load]:traction)
                EONSIM_PETSC(VecSetValue(r,id,factor*load,ADD_VALUES));
            if(step==0) for(const auto& load:boundary_plan.loads) {
                auto residual=load.residual;
                for(int i=0;i<load.dofs;++i) residual[i]*=factor;
                EONSIM_PETSC(VecSetValues(r,load.dofs,load.ids.data(),residual.data(),ADD_VALUES));
            }
            if(step==0) for(const auto& load:boundary_plan.followers) {
                const auto pressure=load.evaluate(x,factor,j!=nullptr);
                EONSIM_PETSC(VecSetValues(r,load.dofs,load.ids.data(),pressure.residual.data(),ADD_VALUES));
                if(j) EONSIM_PETSC(MatSetValues(j,load.dofs,load.ids.data(),load.dofs,load.ids.data(),pressure.tangent.data(),ADD_VALUES));
            }
        };
        NonlinearAssemblyPhases phases;
        if(s.matrix_free) phases.jacobian_action=[&](const auto& x,const auto& direction,Vec y) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t) {
                using L=decltype(layout_tag);
                using State=typename L::template State<double>;
                const auto ids=gather(layout.local_to_global);
                const auto action=solid_element_action(geometry,parameters(m,integration_dt,displacement_dt),
                    gather(x),gather(direction),step?gather(reference_d):State{});
                EONSIM_PETSC(VecSetValues(y,L::dofs,ids.data(),action.data(),ADD_VALUES));
            });
            if(step==0) for(const auto& load:boundary_plan.followers) {
                const auto action=load.action(x,direction,factor);
                EONSIM_PETSC(VecSetValues(y,load.dofs,load.ids.data(),action.data(),ADD_VALUES));
            }
        };
        auto step_values=step?std::vector<double>(prescribed.size(),0):prescribed;
        if(factor!=1) for(auto& value:step_values) value*=factor;
        result.nonlinear=system.solve(config.solver,step?velocity:displacement,bc,step_values,assemble,phases);
        // 所有未知量收敛后统一接受；回调从不修改这些历史。
        auto next_d=displacement,next_v=velocity,next_a=acceleration;
        if(step) {
            for(std::size_t n=0;n<displacement.size();++n) {
                const double stage=result.nonlinear.values[n];
                next_a[n]=alpha_step?alpha_map.endpoint_rate(velocity[n],acceleration[n],stage):(stage-reference_v[n])/integration_dt;
                const double stage_d=reference_d[n]+displacement_dt*stage;
                next_d[n]=alpha_step?alpha_map.endpoint(displacement[n],stage_d):stage_d;
                next_v[n]=alpha_step?alpha_map.endpoint(velocity[n],stage):stage;
            }
        } else next_d=result.nonlinear.values;
        double local[2]{},energy[2]{};
        collective::trial_stage<StepRejected>(comm,"Solid endpoint energy",[&] {
            if(step&&has_linear_follower) check_linear_volumes(next_d);
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t) {
                using L=decltype(layout_tag);
                local[0]+=solid_detail::evaluate<typename L::Topology,false>(geometry,parameters(m),gather(next_d),{},{}).strain_energy;
                const auto v=gather(next_v);
                double kinetic=0;
                for(int a=0;a<L::nodes;++a) for(int i=0;i<components;++i) for(int b=0;b<L::nodes;++b)
                    kinetic+=.5*solid_mass(geometry,m.density,a,b)*v[L::dof(a,i)]*v[L::dof(b,i)];
                local[1]+=kinetic;
            });
        });
        collective::check(comm,MPI_Allreduce(local,energy,2,MPI_DOUBLE,MPI_SUM,comm));
        result.strain_energy=energy[0]; result.kinetic_energy=energy[1];
        const double total=energy[0]+energy[1];
        if(!std::isfinite(total)||energy[0]<-1e-12||energy[1]<-1e-12) throw StepRejected("Invalid solid energy");
        // BE has monotone physical energy for the unloaded problem. BDF2's
        // stability is in a history-dependent norm, not this instantaneous sum.
        if(step && !bdf2 && !alpha && total>previous_energy+1e-9*std::max(1.,previous_energy))
            throw StepRejected("Unloaded BE solid gained energy");
        if(step==0&&loading) {
            loading->accept(factor,result.nonlinear,energy[0],log_load);
            if(factor<1) {
                displacement=std::move(next_d);
                continue;
            }
        }
        if(bdf2&&step) { displacement_history.commit(displacement,dt); velocity_history.commit(velocity,dt); }
        displacement=std::move(next_d); velocity=std::move(next_v); acceleration=std::move(next_a);
        if(alpha&&step) alpha_ready=true;
        previous_energy=total;
        if(step) clock.accept();
        if(bdf2&&clock.at_event()) displacement_history.previous_dt=velocity_history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        if(!config.checkpoint.empty()) {
            Checkpoint saved{step,{{"displacement",displacement},{"velocity",velocity},{"acceleration",acceleration},{"energy",{total}}},clock.time,clock.next_dt,clock.correction()};
            if(bdf2) {
                saved.fields["previous_displacement"]=displacement_history.previous;
                saved.fields["previous_velocity"]=velocity_history.previous;
                saved.fields["time_metadata"]={velocity_history.previous_dt};
            }
            if(alpha) saved.fields["time_metadata"]={alpha_ready?1.:0.};
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
        }
        if(table.enabled())
            table.row(dt,
                {result.nonlinear.iterations,result.nonlinear.linear_iterations,result.nonlinear.residual_norm},
                {{"Strain E",energy[0]},{"Kinetic E",energy[1]}});
        else if(mesh.rank==0) std::cout << std::setprecision(16) << "solid_step=" << step << " time=" << time
            << " evaluation_time=" << (alpha_step?time-(1-alpha_map.p.alpha_f)*dt:time)
            << " strain_energy=" << energy[0] << " kinetic_energy=" << energy[1]
            << " total_energy=" << total << " residual=" << result.nonlinear.residual_norm
            << " time_order=" << (step?(alpha_step?2:derivative.order):0) << '\n';
        step=clock.step+1;
        } catch(const StepRejected& error) {
            if(step==0) {
                if(!loading) throw;
                loading->reject(factor,error,log_load);
                continue;
            }
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
        }
    }
    const auto stage_residual=result.nonlinear.raw_residual;
    auto output_acceleration=acceleration;
    if(alpha) {
        // The generalized-alpha history acceleration is algorithmic; for
        // gamma!=1/2 it is not a second-order endpoint physical acceleration.
        // Recover the latter from M*a+f_int(d)=0 at the accepted endpoint.
        const auto assemble_acceleration=[&](const std::vector<double>& x,Vec r,Mat j) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t) {
                using L=decltype(layout_tag);
                const auto ids=gather(layout.local_to_global);
                const auto trial=gather(x);
                auto residual=solid_detail::evaluate<typename L::Topology,false>(geometry,parameters(m),gather(displacement),{},{}).residual;
                typename L::template Matrix<double> matrix{};
                for(int a=0;a<L::nodes;++a) for(int b=0;b<L::nodes;++b) for(int c=0;c<components;++c) {
                    const double mass=solid_mass(geometry,m.density,a,b);
                    const auto row=L::dof(a,c),col=L::dof(b,c);
                    residual[row]+=mass*trial[col];
                    matrix[L::matrix(row,col)]+=mass;
                }
                EONSIM_PETSC(VecSetValues(r,L::dofs,ids.data(),residual.data(),ADD_VALUES));
                if(j) EONSIM_PETSC(MatSetValues(j,L::dofs,ids.data(),L::dofs,ids.data(),matrix.data(),ADD_VALUES));
            });
        };
        NonlinearAssemblyPhases phases;
        if(s.matrix_free) phases.jacobian_action=[&](const auto&,const auto& direction,Vec y) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t) {
                using L=decltype(layout_tag);
                const auto ids=gather(layout.local_to_global);
                const auto v=gather(direction);
                typename L::template State<double> action{};
                for(int a=0;a<L::nodes;++a) for(int b=0;b<L::nodes;++b) {
                    const double mass=solid_mass(geometry,m.density,a,b);
                    for(int c=0;c<components;++c) action[L::dof(a,c)]+=mass*v[L::dof(b,c)];
                }
                EONSIM_PETSC(VecSetValues(y,L::dofs,ids.data(),action.data(),ADD_VALUES));
            });
        };
        const auto endpoint=system.solve(config.solver,acceleration,bc,std::vector<double>(bc.size(),0),assemble_acceleration,phases);
        output_acceleration=endpoint.values;
        result.nonlinear.raw_residual=endpoint.raw_residual;
    }
    if(tagged) {
        // 每标签依次存面积、位移积分、速度积分、反力；尾部为去重后的总支座反力。
        constexpr int width=1+3*Space3::dimension;
        const auto total_offset=width*s.boundaries.size();
        std::vector<double> local(total_offset+Space3::dimension,0),global(local.size());
        for(std::size_t i=0;i<s.boundaries.size();++i) {
            const auto& b=s.boundaries[i];
            auto* sum=local.data()+width*i;
            // Reuse the exact reference-face moments prepared with the loads.
            for(const auto& m:boundary_plan.moments) if(m.tag==b.tag) {
                sum[0]+=m.weight;
                for(int c=0;c<components;++c) {
                    const auto dof=components*m.node+c;
                    sum[1+c]+=m.weight*displacement[dof];
                    sum[1+components+c]+=m.weight*velocity[dof];
                }
            }
            // 面由单元 owner 积分；反力由节点 owner 求和，不能沿面遍历重复计边缘节点。
            if(b.type==FluidBoundary::Type::velocity) for(std::size_t n=0;n<mesh.owned_nodes;++n) {
                const auto& tags=mesh.node_boundary_tags[n];
                if(std::find(tags.begin(),tags.end(),b.tag)!=tags.end()) for(int c:b.components)
                    sum[1+2*Space3::dimension+c]+=result.nonlinear.raw_residual[components*n+c];
            }
        }
        for(const auto& c:boundary_plan.constraints) {
            const auto dof=c.id-layout.begin;
            local[total_offset+dof%Space3::dimension]+=result.nonlinear.raw_residual[dof];
        }
        collective::check(comm,MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPI_DOUBLE,MPI_SUM,comm));
        for(double v:global) if(!std::isfinite(v)) throw std::runtime_error("Nonfinite solid boundary diagnostic");
        for(std::size_t i=0;i<s.boundaries.size();++i) {
            const auto& b=s.boundaries[i];
            const auto* sum=global.data()+width*i;
            if(!(sum[0]>0)) throw std::runtime_error("Invalid solid boundary area");
            SolidBoundarySummary summary;
            summary.tag=b.tag; summary.reference_area=sum[0];
            for(int c=0;c<Space3::dimension;++c) {
                summary.mean_displacement[c]=sum[1+c]/sum[0];
                summary.mean_velocity[c]=sum[1+Space3::dimension+c]/sum[0];
                summary.reaction[c]=sum[1+2*Space3::dimension+c];
            }
            if(b.type==FluidBoundary::Type::velocity) for(int c:b.components) summary.constrained[c]=true;
            result.boundaries.push_back(summary);
        }
        for(int c=0;c<Space3::dimension;++c) result.support_reaction[c]=global[total_offset+c];
    } else {
    double local[3]{},global[3]{};
    double tip=0,global_tip=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n) {
        for(int c=0;c<Space3::dimension;++c) {
            const double exact=s.traction/s.young*(c==0?1:-s.poisson)*mesh.nodes[n].position[c];
            local[0]=std::max(local[0],std::abs(displacement[components*n+c]-exact));
        }
        if(std::abs(mesh.nodes[n].position[0])<1e-12) local[1]+=result.nonlinear.raw_residual[components*n];
        if(std::abs(mesh.nodes[n].position[0]-1)<1e-12) { tip+=displacement[components*n]; local[2]+=1; }
    }
    MPI_Allreduce(local,global,1,MPI_DOUBLE,MPI_MAX,comm);
    MPI_Allreduce(local+1,global+1,2,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(&tip,&global_tip,1,MPI_DOUBLE,MPI_SUM,comm);
    result.displacement_error=global[0]; result.reaction_x=global[1]; result.tip_displacement=global[2]>0?global_tip/global[2]:0;
    }
    result.fields={{"displacement",Space3::dimension,displacement},{"velocity",Space3::dimension,velocity},{"acceleration",Space3::dimension,output_acceleration},
                   {"momentum_residual",Space3::dimension,result.nonlinear.raw_residual}};
    if(alpha) {
        result.fields.push_back({"algorithmic_acceleration",Space3::dimension,acceleration});
        result.fields.push_back({"stage_momentum_residual",Space3::dimension,stage_residual});
    }
    if(s.cell_fields) collective::local_stage(comm,"Solid cell field recovery",[&] {
        auto& fields=result.cell_fields;
        fields={{"cauchy_stress",9,{}},{"strain",9,{}},{"von_mises",1,{}},{"jacobian",1,{}},
                {"min_jacobian",1,{}},{"strain_energy_density",1,{}}};
        for(auto& f:fields) f.values.resize(batches.size()*f.components);
        visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t e) {
            using L=decltype(layout_tag);
            const auto q=solid_detail::cell_response<typename L::Topology>(geometry,parameters(m),gather(displacement));
            std::copy(q.stress.begin(),q.stress.end(),fields[0].values.begin()+9*e);
            std::copy(q.strain.begin(),q.strain.end(),fields[1].values.begin()+9*e);
            fields[2].values[e]=q.von_mises;
            fields[3].values[e]=q.jacobian;
            fields[4].values[e]=q.min_jacobian;
            fields[5].values[e]=q.energy;
        });
    });
    return result;
}
} // namespace eonsim
