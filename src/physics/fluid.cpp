#include "eonsim/fluid.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/regions.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/checkpoint.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/fluid_element.hpp"
#include "eonsim/hex_fluid_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <type_traits>
namespace eonsim {
namespace {
template<bool Hex>
FluidResult solve_fixed_fluid(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    using Flow=std::conditional_t<Hex,Hex8Flow,Tet4Flow>;
    using Geometry=std::conditional_t<Hex,HexFluidGeometry,Tet4Geometry>;
    const auto& cells=[&]() -> const auto& {
        if constexpr(Hex)return mesh.cells3;
        else return mesh.cells;
    }();
    const auto& faces=[&]() -> const auto& {
        if constexpr(Hex)return mesh.faces3;
        else return mesh.boundary;
    }();
    const auto& f=config.fluid;
    PetscBool element_report=PETSC_FALSE,coo=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_element_report",&element_report,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_coo",&coo,nullptr));
    PetscBool boundary_history=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_boundary_history",&boundary_history,nullptr));
    const bool tagged=!f.boundaries.empty();
    const bool transient=f.mode==FluidConfig::Mode::transient;
    if(boundary_history&&(!tagged||!transient))
        throw std::runtime_error("-fluid_boundary_history requires transient fluid with tagged boundaries");
    const auto materials=cell_materials(comm,mesh,f.regions,FluidMaterial{f.density,f.viscosity});
    const auto layout=make_field_layout(mesh,Flow::components,{{"velocity",{0,1,2}},{"pressure",{Flow::pressure}}},
        {{DofDomain::fluid,DofQuantity::velocity,0},{DofDomain::fluid,DofQuantity::velocity,1},
         {DofDomain::fluid,DofQuantity::velocity,2},{DofDomain::fluid,DofQuantity::pressure,0}});
    std::vector<TriangleGeometry> surfaces;
    std::vector<Geometry> geometry;
    // The pressure mean and the reaction shift use physical integrals. Q1
    // moments need not be V/8 on a trilinear map. Cache only when requested.
    struct Moments { std::array<double,Flow::nodes> weights{}; std::array<Point,Flow::nodes> gradients{}; };
    std::vector<Moments> moments;
    collective::local_stage(comm,"Fixed fluid geometry",[&] {
        if constexpr(Hex)require_hex8_mesh(mesh);
        else {
            const auto facets=build_boundary_facets(mesh);
            for(std::size_t i=0;i<facets.size();++i)surfaces.push_back(boundary_geometry(mesh,i,facets[i]));
        }
        geometry.reserve(cells.size());
        if(f.mean_pressure)moments.resize(cells.size());
        for(std::size_t e=0;e<cells.size();++e) {
            std::array<Point,Flow::nodes> coordinates;
            for(int a=0;a<Flow::nodes;++a)coordinates[a]=mesh.nodes[cells[e].nodes[a]].position;
            if constexpr(Hex) {
                geometry.push_back(make_hex_fluid_geometry(coordinates));
                if(!f.mean_pressure)continue;
                const auto rule=make_scalar3d_quadrature(coordinates,8);
                for(const auto& q:rule.points)for(int a=0;a<Flow::nodes;++a) {
                    moments[e].weights[a]+=q.weight*q.value[a];
                    for(int c=0;c<3;++c)moments[e].gradients[a][c]+=q.weight*q.gradient[a][c];
                }
            } else {
                geometry.push_back(tet4_geometry(coordinates));
                if(!f.mean_pressure)continue;
                for(int a=0;a<Flow::nodes;++a) {
                    moments[e].weights[a]=geometry[e].volume*Tet4Topology::mean_weight;
                    for(int c=0;c<3;++c)moments[e].gradients[a][c]=geometry[e].volume*geometry[e].gradients[a][c];
                }
            }
        }
    });
    if(!tagged) {
        int seen[6]{},all[6]{};
        double flux[2]{},total[2]{};
        collective::local_stage(comm,"Channel topology",[&] {
            for(const auto& node:mesh.nodes)for(double v:node.position)
                if(v < -1e-12 || v>1+1e-12)throw std::runtime_error("Channel requires unit cube geometry");
            for(const auto& face:faces) {
                if(face.physical_tag<1 || face.physical_tag>6)throw std::runtime_error("Channel requires boundary tags 1..6");
                const int axis=(face.physical_tag-1)/2,side=(face.physical_tag-1)%2;
                for(auto n:face.nodes)if(std::abs(mesh.nodes[n].position[axis]-side)>1e-12)
                    throw std::runtime_error("Channel tag does not match its coordinate plane");
                seen[face.physical_tag-1]=1;
                // Different end meshes need not interpolate y(1-y) to the same
                // integral. Do not let a pressure pin hide incompatible fluxes.
                if constexpr(Hex)if(axis==0&&!f.traction_outlet)
                    for(const auto& q:quad_surface_quadrature(mesh,face))for(int a=0;a<4;++a) {
                        const double y=mesh.nodes[face.nodes[a]].position[1];
                        flux[side]+=q.weight*q.value[a]*y*(1-y);
                    }
            }
        });
        collective::check(comm,MPI_Allreduce(seen,all,6,MPI_INT,MPI_MAX,comm));
        for(int v:all) if(!v) throw std::runtime_error("Channel boundary tag missing");
        if constexpr(Hex)if(!f.traction_outlet && f.pressure_drop!=0) {
            collective::check(comm,MPI_Allreduce(flux,total,2,MPI_DOUBLE,MPI_SUM,comm));
            if(std::abs(total[1]-total[0])>1e-11*std::max(total[0],total[1]))
                throw std::runtime_error("Incompatible Hex8 channel end fluxes; use matching end grids or outlet: traction");
        }
    }
    const auto boundary_plan=tagged?prepare_fluid_boundaries(comm,mesh,layout,f,surfaces):FluidBoundaryPlan{};
    std::vector<double> accepted(layout.local_to_global.size(),0);
    FluidResult result;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    if(alpha&&!transient) throw std::runtime_error("generalized_alpha requires transient fluid");
    std::vector<double> accepted_rate(alpha?accepted.size():0,0);
    bool alpha_ready=false;
    if(bdf2&&!transient) throw std::runtime_error("BDF2 requires transient fluid");
    TimeHistory history(bdf2?accepted.size():0);
    const int steps=transient ? f.steps : 1;
    std::vector<double> signature_parameters{double(f.mode),f.density,f.viscosity,f.pressure_drop,f.dt,f.ramp_time,double(f.traction_outlet)};
    if(tagged) {
        const auto boundary_parameters=fluid_boundary_signature(f);
        signature_parameters.insert(signature_parameters.end(),boundary_parameters.begin(),boundary_parameters.end());
    }
    for(const auto& r:f.regions) signature_parameters.insert(signature_parameters.end(),{double(r.first),r.second.density,r.second.viscosity});
    if(bdf2) signature_parameters.insert(signature_parameters.end(),{20501.,2.});
    if(alpha) signature_parameters.insert(signature_parameters.end(),{20501.,3.,config.time_integration.rho_infinity});
    if(f.stabilization_time_scale) signature_parameters.insert(signature_parameters.end(),{20505.,*f.stabilization_time_scale});
    if(f.stabilization_tau) signature_parameters.insert(signature_parameters.end(),{20503.,*f.stabilization_tau});
    if(f.grad_div_viscosity>0) signature_parameters.insert(signature_parameters.end(),{20509.,f.grad_div_viscosity});
    if(!config.time_control.events.empty()) {
        signature_parameters.push_back(20502.);
        signature_parameters.insert(signature_parameters.end(),config.time_control.events.begin(),config.time_control.events.end());
    }
    if(!config.time_control.step_sizes.empty()) {
        signature_parameters.insert(signature_parameters.end(),{20504.,double(config.time_control.step_sizes.size())});
        signature_parameters.insert(signature_parameters.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    }
    const auto signature=state_signature(mesh,tagged?"fluid_tagged":"fluid",signature_parameters);
    TimeStepper clock(f.dt,steps,config.time_control);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"fluid",accepted.size()}};
        if(bdf2) { sizes["time_previous"]=accepted.size(); sizes["time_metadata"]=1; }
        if(alpha) { sizes["time_rate"]=accepted.size(); sizes["time_metadata"]=1; }
        const auto saved=read_standalone_checkpoint(comm,config.time_integration.scheme,false,[&] {
            return read_checkpoint(config.restart,mesh,signature,sizes);
        });
        accepted=saved.fields.at("fluid"); clock.restore(saved.step,saved.time,saved.next_dt,false,saved.time_correction);
        if(bdf2) {
            history.previous=saved.fields.at("time_previous"); history.previous_dt=saved.fields.at("time_metadata")[0];
            if(history.previous_dt<0||history.previous_dt>saved.time||
               (history.previous_dt==0&&!clock.at_event()))
                throw std::runtime_error("Invalid BDF2 checkpoint history step");
        }
        if(alpha) {
            accepted_rate=saved.fields.at("time_rate");
            const double ready=saved.fields.at("time_metadata")[0];
            if((ready!=0&&ready!=1)||(ready==0&&!clock.at_event())) throw std::runtime_error("Invalid alpha checkpoint history");
            alpha_ready=ready==1;
        }
        if(!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");
    }
    NonlinearSystem system(comm,layout);
    if(coo) {
        const auto begin=std::chrono::steady_clock::now();
        std::vector<PetscInt> rows,columns;
        // One immutable local-cell contribution order, reused across Newton steps and retries.
        // Duplicate and off-process row contributions are summed by PETSc's COO plan.
        for(const auto& cell:cells) {
            typename Flow::template State<PetscInt> ids;
            for(int a=0;a<Flow::nodes;++a) for(int c=0;c<Flow::components;++c)
                ids[Flow::dof(a,c)]=layout.local_to_global[Flow::dof(cell.nodes[a],c)];
            for(auto row:ids) for(auto column:ids) { rows.push_back(row); columns.push_back(column); }
        }
        system.set_jacobian_coo(rows,columns);
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "fluid_coo_plan rank=%d local_cells=%zu entries=%zu value_bytes=%zu setup_seconds=%.17g\n",
            mesh.rank,cells.size(),rows.size(),(rows.size()+static_cast<std::size_t>(layout.owned))*sizeof(PetscScalar),seconds));
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    while(clock.active(config.stop_after)) {
        if(bdf2&&history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*history.previous_dt);
        const int step=clock.step+1; const double dt=clock.dt(),time=clock.time+dt;
        const auto derivative=time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,history.previous_dt);
        const bool alpha_step=alpha&&alpha_ready;
        const AlphaStep alpha_map(dt,config.time_integration.rho_infinity,false);
        const double af=alpha_step?alpha_map.p.alpha_f:1;
        const double evaluation_time=clock.time+af*dt;
        auto effective_previous=bdf2?history.reference(accepted,derivative):std::vector<double>{};
        if(alpha_step) {
            effective_previous=accepted;
            for(std::size_t i=0;i<accepted.size();++i) effective_previous[i]=alpha_map.reference(accepted[i],accepted_rate[i]);
        }
        const auto& previous=bdf2||alpha_step?effective_previous:accepted;
        const double integration_dt=alpha_step?alpha_map.effective_dt():derivative.effective_dt;
        try {
        const double scale=transient ? std::min(evaluation_time/f.ramp_time,1.0) : 1;
        const double constraint_scale=transient ? (1-af)*std::min(clock.time/f.ramp_time,1.0)+af*std::min(time/f.ramp_time,1.0) : 1;
        std::vector<PetscInt> bc;
        std::vector<double> prescribed;
        std::vector<double> load_scales;
        if(tagged) {
            for(const auto& b:f.boundaries)
                load_scales.push_back(b.pressure_time?b.pressure_time->value_at(b.pressure,evaluation_time):
                    boundary_scale(b.ramp_time,evaluation_time,transient));
            for(const auto& c:boundary_plan.constraints) {
                bc.push_back(c.id); prescribed.push_back(c.value*((1-af)*boundary_scale(c.ramp_time,clock.time,transient)+af*boundary_scale(c.ramp_time,time,transient)));
            }
        } else {
            int gauge=0,total_gauge=0;
            for(std::size_t n=0;n<mesh.owned_nodes;++n) {
                const auto& tags=mesh.node_boundary_tags[n];
                auto has=[&](int tag){return std::find(tags.begin(),tags.end(),tag)!=tags.end();};
                const auto& xyz=mesh.nodes[n].position;
                for(int c=0;c<Space3::dimension;++c) if(has(1)||(has(2)&&!f.traction_outlet)||has(3)||has(4)||(c==2&&(has(5)||has(6)))) {
                    bc.push_back(layout.local_to_global[Flow::components*n+c]);
                    prescribed.push_back(c==0 ? constraint_scale*f.pressure_drop/(2*f.viscosity)*xyz[1]*(1-xyz[1]) : 0);
                }
                if(!f.traction_outlet && std::abs(xyz[0])+std::abs(xyz[1])+std::abs(xyz[2])<1e-12) {
                    bc.push_back(layout.local_to_global[Flow::dof(n,Flow::pressure)]); prescribed.push_back(constraint_scale*f.pressure_drop); ++gauge;
                }
            }
            MPI_Allreduce(&gauge,&total_gauge,1,MPI_INT,MPI_SUM,comm);
            if(total_gauge!=(f.traction_outlet?0:1)) throw std::runtime_error("Channel needs exactly one pressure gauge at origin");
        }
        std::vector<FluidParameters> parameters;
        for(std::size_t e=0;e<cells.size();++e) {
            const auto& material=materials[e];
            Point velocity{};
            for(int c=0;c<3;++c)for(auto n:cells[e].nodes)
                velocity[c]+=accepted[Flow::dof(n,c)]*(1.0/Flow::nodes);
            const double time=transient ? 2*material.density/f.stabilization_time_scale.value_or(integration_dt) : 0;
            double adv=0,visc=0;
            if constexpr(Hex) {
                // On a rectangular brick the diffusion rates add over the
                // three directions. Advection uses the actual flow direction.
                const auto& G=geometry[e].metric;
                double transport2=0;
                for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                    transport2+=velocity[i]*G[i][j]*velocity[j];
                if(f.mode!=FluidConfig::Mode::stokes)
                    adv=2*material.density*std::sqrt(std::max(0.,transport2));
                visc=4*material.viscosity*(G[0][0]+G[1][1]+G[2][2]);
            } else {
                double speed2=0;
                for(double u:velocity)speed2+=u*u;
                const double h=std::cbrt(Tet4Topology::jacobian_scale*geometry[e].volume);
                if(f.mode!=FluidConfig::Mode::stokes)adv=2*material.density*std::sqrt(speed2)/h;
                visc=4*material.viscosity/(h*h);
            }
            parameters.push_back({material.density,material.viscosity,transient?integration_dt:0,
                f.stabilization_tau.value_or(1/std::sqrt(time*time+adv*adv+visc*visc)),f.mode!=FluidConfig::Mode::stokes,f.grad_div_viscosity});
        }
        using Timer=std::chrono::steady_clock;
        double kernel_seconds=0,insert_seconds=0;
        PetscInt residual_elements=0,jacobian_elements=0;
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
            for(std::size_t e=0;e<cells.size();++e) {
                typename Flow::template State<double> state,old;
                typename Flow::template State<PetscInt> ids;
                for(int a=0;a<Flow::nodes;++a) for(int c=0;c<Flow::components;++c) {
                    const auto local=Flow::components*cells[e].nodes[a]+c;
                    state[Flow::components*a+c]=x[local]; old[Flow::components*a+c]=previous[local]; ids[Flow::components*a+c]=layout.local_to_global[local];
                }
                const auto kernel_begin=element_report?Timer::now():Timer::time_point{};
                const auto element=[&] {
                    if constexpr(Hex)return hex_fluid_element(geometry[e],parameters[e],state,old,j!=nullptr);
                    else return fluid_element(geometry[e],parameters[e],state,old,{},j!=nullptr);
                }();
                const auto insert_begin=element_report?Timer::now():Timer::time_point{};
                EONSIM_PETSC(VecSetValues(r,Flow::dofs,ids.data(),element.residual.data(),ADD_VALUES));
                if(j) {
                    if(coo) std::copy(element.tangent.begin(),element.tangent.end(),
                        system.jacobian_coo_values()+e*Flow::dofs*Flow::dofs);
                    else EONSIM_PETSC(MatSetValues(j,Flow::dofs,ids.data(),Flow::dofs,ids.data(),element.tangent.data(),ADD_VALUES));
                }
                if(element_report) {
                    const auto insert_end=Timer::now();
                    kernel_seconds+=std::chrono::duration<double>(insert_begin-kernel_begin).count();
                    insert_seconds+=std::chrono::duration<double>(insert_end-insert_begin).count();
                    if(j) ++jacobian_elements; else ++residual_elements;
                }
            }
            // x=1 处解析通道牵引 sigma*n=(0, mu*du_x/dy, 0)，压力基准由此确定。
            // Integrate the prescribed linear shear with the actual trace basis.
            if(!tagged&&f.traction_outlet) for(const auto& face:faces) if(face.physical_tag==2) {
                std::array<double,Hex?4:3> loads{};
                if constexpr(Hex) {
                    for(const auto& q:quad_surface_quadrature(mesh,face))
                        for(int i=0;i<4;++i)loads[i]+=q.weight*q.value[i]*scale*f.pressure_drop/2*(1-2*q.position[1]);
                } else {
                    const double area=surfaces[&face-faces.data()].area;
                    for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                        loads[i]+=area*Tri3Topology::mass_weight(i,k)*scale*f.pressure_drop/2
                            *(1-2*mesh.nodes[face.nodes[k]].position[1]);
                }
                for(std::size_t i=0;i<loads.size();++i) {
                    const auto id=layout.local_to_global[Flow::dof(face.nodes[i],1)];
                    EONSIM_PETSC(VecSetValue(r,id,-loads[i],ADD_VALUES));
                }
            }
            for(const auto& load:boundary_plan.loads) {
                auto residual=load.residual;
                for(double& value:residual) value*=load_scales[load.boundary_index];
                EONSIM_PETSC(VecSetValues(r,load.dofs,load.ids.data(),residual.data(),ADD_VALUES));
            }
        };
        // A new effective derivative or stage map invalidates an adaptive PC
        // even if diagonal drift alone would permit retaining the factor.
        NonlinearAssemblyPhases phases;
        if(transient) phases.preconditioner_context={dt,integration_dt,af,
            f.stabilization_time_scale.value_or(integration_dt)};
        result.nonlinear=system.solve(config.solver,accepted,bc,prescribed,assemble,phases);
        if(element_report) {
            // Rank-local totals for this completed solve, including final acceptance/reaction callbacks.
            EONSIM_PETSC(PetscSynchronizedPrintf(comm,
                "fluid_element_report rank=%d step=%d local_cells=%zu residual_elements=%" PetscInt_FMT
                " jacobian_elements=%" PetscInt_FMT " kernel_seconds=%.17g insert_seconds=%.17g\n",
                mesh.rank,step,cells.size(),residual_elements,jacobian_elements,kernel_seconds,insert_seconds));
            EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
        }
        if(bdf2) history.commit(accepted,dt);
        if(alpha) {
            auto next_rate=accepted_rate;
            for(std::size_t i=0;i<accepted.size();++i) {
                const double stage=result.nonlinear.values[i];
                next_rate[i]=i%Flow::components==Flow::pressure?0:
                    (alpha_step?alpha_map.endpoint_rate(accepted[i],accepted_rate[i],stage):(stage-accepted[i])/dt);
                if(alpha_step) result.nonlinear.values[i]=alpha_map.endpoint(accepted[i],stage);
            }
            accepted_rate=std::move(next_rate); alpha_ready=true;
        }
        accepted=result.nonlinear.values;
        if(f.mean_pressure) {
            double local[2]{},global[2]{};
            for(std::size_t e=0;e<cells.size();++e) {
                local[1]+=geometry[e].volume;
                for(int a=0;a<Flow::nodes;++a)
                    local[0]+=moments[e].weights[a]*accepted[Flow::dof(cells[e].nodes[a],Flow::pressure)];
            }
            MPI_Allreduce(local,global,2,MPI_DOUBLE,MPI_SUM,comm);
            const double mean=global[0]/global[1];
            for(std::size_t n=0;n<mesh.nodes.size();++n) accepted[Flow::dof(n,Flow::pressure)]-=mean;
            // 压力平移也改变受约束动量行的反力：ΔR_ai = mean * ∫ grad(Na)_i。
            // 远程单元贡献先装配到 owner，再同步 ghost，使反力与输出压力基准一致。
            PetscOwner<Vec,VecDestroy> reaction;
            const auto ghosts=layout.local_to_global.size()-layout.owned;
            EONSIM_PETSC(VecCreateGhost(comm,layout.owned,layout.global,ghosts,layout.local_to_global.data()+layout.owned,reaction.put()));
            PetscScalar* values;
            EONSIM_PETSC(VecGetArray(reaction.get(),&values));
            std::copy_n(result.nonlinear.raw_residual.begin(),layout.owned,values);
            EONSIM_PETSC(VecRestoreArray(reaction.get(),&values));
            for(std::size_t e=0;e<cells.size();++e) for(int a=0;a<Flow::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
                const auto id=layout.local_to_global[Flow::dof(cells[e].nodes[a],c)];
                const double delta=af*mean*moments[e].gradients[a][c];
                EONSIM_PETSC(VecSetValue(reaction.get(),id,delta,ADD_VALUES));
            }
            EONSIM_PETSC(VecAssemblyBegin(reaction.get())); EONSIM_PETSC(VecAssemblyEnd(reaction.get()));
            EONSIM_PETSC(VecGhostUpdateBegin(reaction.get(),INSERT_VALUES,SCATTER_FORWARD)); EONSIM_PETSC(VecGhostUpdateEnd(reaction.get(),INSERT_VALUES,SCATTER_FORWARD));
            Vec local_reaction; const PetscScalar* raw;
            EONSIM_PETSC(VecGhostGetLocalForm(reaction.get(),&local_reaction)); EONSIM_PETSC(VecGetArrayRead(local_reaction,&raw));
            result.nonlinear.raw_residual.assign(raw,raw+layout.local_to_global.size());
            EONSIM_PETSC(VecRestoreArrayRead(local_reaction,&raw)); EONSIM_PETSC(VecGhostRestoreLocalForm(reaction.get(),&local_reaction));
            result.nonlinear.values=accepted;
        }
        clock.accept();
        if(bdf2&&clock.at_event()) history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        if(!config.checkpoint.empty()&&(step%f.checkpoint_interval==0||!clock.active(config.stop_after))) {
            Checkpoint saved{step,{{"fluid",accepted}},clock.time,clock.next_dt,clock.correction()};
            if(bdf2) { saved.fields["time_previous"]=history.previous; saved.fields["time_metadata"]={history.previous_dt}; }
            if(alpha) { saved.fields["time_rate"]=accepted_rate; saved.fields["time_metadata"]={alpha_ready?1.:0.}; }
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
        }
        if(boundary_history) {
            result.boundaries=summarize_fluid_boundaries(comm,mesh,f,surfaces,accepted);
            if(mesh.rank==0) for(const auto& b:result.boundaries)
                std::cout << std::setprecision(17) << "fluid_boundary_step=" << step << " time=" << clock.time
                    << " tag=" << b.tag << " area=" << b.area << " outward_flow=" << b.flow
                    << " mean_pressure=" << b.pressure << '\n';
        }
        if(mesh.rank==0) std::cout << std::setprecision(16) << "fluid_step=" << step << " time=" << (transient?time:0)
            << " snes_iterations=" << result.nonlinear.iterations << " residual=" << result.nonlinear.residual_norm
            << " time_order=" << (alpha_step?2:derivative.order) << " evaluation_time=" << evaluation_time << '\n';
        } catch(const StepRejected& error) {
            if(!transient) throw;
            clock.reject(error.what());
            if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
        }
    }
    result.fields={{"velocity",Space3::dimension,{}},{"pressure",1,{}},{alpha?"stage_momentum_residual":"momentum_residual",Space3::dimension,{}}};
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
        for(int c=0;c<Space3::dimension;++c) {
            result.fields[0].values.push_back(accepted[Flow::components*n+c]);
            result.fields[2].values.push_back(result.nonlinear.raw_residual[Flow::components*n+c]);
        }
        result.fields[1].values.push_back(accepted[Flow::dof(n,Flow::pressure)]);
    }
    double metrics[8]{},global[8]{};
    if(!tagged)for(const auto& face:faces)if(face.physical_tag<=2) {
        const int side=face.physical_tag-1;
        const auto add=[&](LocalId n,double weight) {
            metrics[side]+=weight*accepted[Flow::dof(n)];
            metrics[2+side]+=weight*accepted[Flow::dof(n,Flow::pressure)];
        };
        if constexpr(Hex) {
            for(const auto& q:quad_surface_quadrature(mesh,face)) {
                metrics[4+side]+=q.weight;
                for(int a=0;a<4;++a)add(face.nodes[a],q.weight*q.value[a]);
            }
        } else {
            const double area=surfaces[&face-faces.data()].area;
            metrics[4+side]+=area;
            for(auto n:face.nodes)add(n,area*Tri3Topology::mean_weight);
        }
    }
    for(std::size_t e=0;e<cells.size();++e) {
        const auto evaluate=[&](double weight,const auto& shape,const auto& gradients) {
            double div=0,y=0; Point u{};
            for(int a=0;a<Flow::nodes;++a) {
                const auto n=cells[e].nodes[a];
                for(int c=0;c<3;++c)div+=accepted[Flow::dof(n,c)]*gradients[a][c];
                if(tagged)continue;
                y+=shape[a]*mesh.nodes[n].position[1];
                for(int c=0;c<3;++c)u[c]+=shape[a]*accepted[Flow::dof(n,c)];
            }
            metrics[7]+=weight*div*div;
            if(tagged)return;
            u[0]-=f.pressure_drop/(2*f.viscosity)*y*(1-y);
            for(double v:u)metrics[6]+=weight*v*v;
        };
        if constexpr(Hex) {
            const auto rule=make_scalar3d_quadrature(geometry[e].coordinates,8);
            for(const auto& q:rule.points)evaluate(q.weight,q.value,q.gradient);
        } else for(const auto& q:FluidQuadrature::points)
            evaluate(geometry[e].volume*q.weight,q.shape,geometry[e].gradients);
    }
    MPI_Allreduce(metrics,global,8,MPI_DOUBLE,MPI_SUM,comm);
    result.inlet_flow=global[0]; result.outlet_flow=global[1];
    if(!tagged) result.pressure_drop=global[2]/global[4]-global[3]/global[5];
    else if(!boundary_history) result.boundaries=summarize_fluid_boundaries(comm,mesh,f,surfaces,accepted);
    result.velocity_error=std::sqrt(global[6]); result.divergence=std::sqrt(global[7]);
    return result;
}
} // namespace
FluidResult solve_fluid(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    if(mesh.general3d)return solve_fixed_fluid<true>(comm,mesh,config);
    return solve_fixed_fluid<false>(comm,mesh,config);
}
} // namespace eonsim
