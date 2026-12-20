#include "eonsim/ale.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/checkpoint.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/motion.hpp"
#include "eonsim/fluid_element.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/volume_fe.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <type_traits>
namespace eonsim {
namespace {
constexpr int pressure=AleComponents::pressure;
constexpr int flow_components=AleComponents::mesh_offset;

// Reference geometry has already passed the extension solve. A folded or
// uncertifiable trial cell on one rank rejects the same time step everywhere.
void prepare_trial_cells(MPI_Comm comm,MechanicsCells<>& cells,const MeshPartition& mesh,const char* reason) {
    collective::trial_stage<StepRejected>(comm,reason,[&] {
        cells.prepare(mesh,[](auto tag,const auto& coordinates) {
            try {
                return make_volume_geometry<decltype(tag)>(coordinates);
            } catch(const std::runtime_error& error) {
                throw StepRejected(error.what());
            }
        });
    });
}
} // namespace

AleResult solve_ale(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    const auto& m=config.motion;
    if(m.mode==MotionConfig::Mode::rigid) throw std::runtime_error("Rigid ODE is not an ALE fluid case");
    const bool shear=m.mode==MotionConfig::Mode::shear;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    bool alpha_ready=false;
    const auto layout=make_field_layout(mesh,flow_components,{{"velocity",{0,1,2}},{"pressure",{pressure}}});
    const auto ml=make_field_layout(mesh,Space3::dimension,{{"mesh",{0,1,2}}});
    std::vector<double> accepted(layout.local_to_global.size(),0),dn(mesh.nodes.size()*Space3::dimension,0),w(dn);
    for(std::size_t n=0;n<mesh.nodes.size();++n) accepted[flow_components*n]=m.speed*(shear?mesh.nodes[n].position[1]:1);
    std::vector<double> fluid_rate(alpha?dn.size():0,0),mesh_rate(fluid_rate),mesh_acceleration(fluid_rate);
    if(alpha&&config.restart.empty()) {
        std::vector<PetscInt> ids; std::vector<double> values;
        int anchors=0,all_anchors=0;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const auto& xyz=mesh.nodes[n].position;
            const bool center=std::abs(xyz[0]-.5)+std::abs(xyz[1]-.5)+std::abs(xyz[2]-.5)<1e-12;
            if(center) ++anchors;
            if(!mesh.node_boundary_tags[n].empty()||(!shear&&center)) for(int c=0;c<Space3::dimension;++c) {
                ids.push_back(ml.local_to_global[Space3::dimension*n+c]);
                values.push_back(c==0?(shear?m.speed*xyz[1]:(center?m.amplitude:0)):0);
            }
        }
        MPI_Allreduce(&anchors,&all_anchors,1,MPI_INT,MPI_SUM,comm);
        if(!shear&&all_anchors!=1) throw std::runtime_error("ALE cube needs center anchor");
        // Initial prescribed motion has a nonzero derivative even though d(0)=0.
        mesh_rate=extend_mesh(comm,mesh,ids,values,config.solver);
    }
    AleResult result; result.current_mesh=mesh;
    TimeStepper clock(m.dt,m.steps,config.time_control);
    TimeHistory fluid_history(bdf2?accepted.size():0),mesh_history(bdf2?dn.size():0);
    std::vector<double> signature_values{double(m.mode),m.speed,m.amplitude,m.dt,double(config.time_integration.scheme),double(config.time_control.events.size())};
    signature_values.insert(signature_values.end(),config.time_control.events.begin(),config.time_control.events.end());
    signature_values.push_back(config.time_control.step_sizes.size());
    signature_values.insert(signature_values.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    if(alpha) signature_values.insert(signature_values.end(),{20501.,config.time_integration.rho_infinity});
    const auto signature=state_signature(mesh,"ale",signature_values);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"fluid",accepted.size()},{"mesh",dn.size()}};
        if(bdf2) { sizes["previous_fluid"]=accepted.size(); sizes["previous_mesh"]=dn.size(); sizes["time_metadata"]=1; }
        if(alpha) { sizes["fluid_rate"]=fluid_rate.size(); sizes["mesh_velocity"]=mesh_rate.size(); sizes["mesh_acceleration"]=mesh_acceleration.size(); sizes["time_metadata"]=1; }
        const auto saved=read_standalone_checkpoint(comm,config.time_integration.scheme,false,[&] {
            return read_checkpoint(config.restart,mesh,signature,sizes);
        });
        accepted=saved.fields.at("fluid"); dn=saved.fields.at("mesh");
        clock.restore(saved.step,saved.time,saved.next_dt,false,saved.time_correction);
        if(bdf2) {
            fluid_history.previous=saved.fields.at("previous_fluid"); mesh_history.previous=saved.fields.at("previous_mesh");
            const double previous_dt=saved.fields.at("time_metadata")[0];
            if(previous_dt<0||previous_dt>saved.time||(previous_dt==0&&!clock.at_event())) throw std::runtime_error("Invalid BDF2 ALE history step");
            fluid_history.previous_dt=mesh_history.previous_dt=previous_dt;
        }
        if(alpha) {
            fluid_rate=saved.fields.at("fluid_rate"); mesh_rate=saved.fields.at("mesh_velocity"); mesh_acceleration=saved.fields.at("mesh_acceleration");
            const double ready=saved.fields.at("time_metadata")[0];
            if((ready!=0&&ready!=1)||(ready==0&&!clock.at_event())) throw std::runtime_error("Invalid alpha ALE checkpoint history");
            alpha_ready=ready==1;
        }
        if(!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");
    }
    NonlinearSystem system(comm,layout);
    MechanicsCells<> geometry;
    console::StepTable table(config,clock,mesh.rank);
    while(clock.active(config.stop_after)) {
        if(bdf2&&fluid_history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*fluid_history.previous_dt);
        const int step=clock.step+1; const double dt=clock.dt(),time=clock.time+dt;
        const auto derivative=time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,fluid_history.previous_dt);
        const bool alpha_step=alpha&&alpha_ready;
        const AlphaStep fluid_map(dt,config.time_integration.rho_infinity,false),mesh_map(dt,config.time_integration.rho_infinity,true);
        const double af=alpha_step?fluid_map.p.alpha_f:1;
        const double integration_dt=alpha_step?fluid_map.effective_dt():derivative.effective_dt;
        const double mesh_dt=alpha_step?mesh_map.displacement_dt():derivative.effective_dt;
        auto effective_fluid=bdf2?fluid_history.reference(accepted,derivative):std::vector<double>{};
        auto effective_mesh=bdf2?mesh_history.reference(dn,derivative):std::vector<double>{};
        if(alpha_step) {
            effective_fluid=accepted; effective_mesh=dn;
            for(std::size_t n=0;n<mesh.nodes.size();++n) for(int c=0;c<Space3::dimension;++c) {
                const auto vector=Space3::dimension*n+c,flow=flow_components*n+c;
                effective_fluid[flow]=fluid_map.reference(accepted[flow],fluid_rate[vector]);
                effective_mesh[vector]=mesh_map.displacement_reference(dn[vector],mesh_rate[vector],mesh_acceleration[vector]);
            }
        }
        const auto& reference_fluid=bdf2||alpha_step?effective_fluid:accepted;
        const auto& reference_mesh=bdf2||alpha_step?effective_mesh:dn;
        try {
        std::vector<PetscInt> mesh_bc,fluid_bc;
        std::vector<double> mesh_values,fluid_values;
        int anchor=0,all_anchor=0,gauge=0,all_gauge=0;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const auto& xyz=mesh.nodes[n].position;
            const bool boundary=!mesh.node_boundary_tags[n].empty();
            const bool center=std::abs(xyz[0]-.5)+std::abs(xyz[1]-.5)+std::abs(xyz[2]-.5)<1e-12;
            if(center) ++anchor;
            if(boundary||(!shear&&center)) for(int c=0;c<Space3::dimension;++c) {
                mesh_bc.push_back(ml.local_to_global[Space3::dimension*n+c]);
                const double dx=shear?m.speed*time*xyz[1]:(center?m.amplitude*std::sin(time):0);
                mesh_values.push_back(c==0?dx:0);
            }
            if(boundary) for(int c=0;c<Space3::dimension;++c) {
                fluid_bc.push_back(layout.local_to_global[flow_components*n+c]);
                fluid_values.push_back(c==0?m.speed*(shear?xyz[1]:1):0);
            }
            if(std::abs(xyz[0])+std::abs(xyz[1])+std::abs(xyz[2])<1e-12) {
                fluid_bc.push_back(layout.local_to_global[flow_components*n+pressure]); fluid_values.push_back(0); ++gauge;
            }
        }
        MPI_Allreduce(&anchor,&all_anchor,1,MPI_INT,MPI_SUM,comm);
        MPI_Allreduce(&gauge,&all_gauge,1,MPI_INT,MPI_SUM,comm);
        if((!shear&&all_anchor!=1)||all_gauge!=1) throw std::runtime_error("ALE cube needs center anchor and origin pressure gauge");
        PetscInt mesh_iterations=0;
        const auto d=extend_mesh(comm,mesh,mesh_bc,mesh_values,config.solver,&mesh_iterations);
        for(std::size_t n=0;n<mesh.nodes.size();++n) for(int c=0;c<Space3::dimension;++c) {
            const auto i=Space3::dimension*n+c;
            const double stage_d=alpha_step?dn[i]+af*(d[i]-dn[i]):d[i];
            result.current_mesh.nodes[n].position[c]=mesh.nodes[n].position[c]+stage_d;
            w[i]=(stage_d-reference_mesh[i])/mesh_dt;
        }
        prepare_trial_cells(comm,geometry,result.current_mesh,"Invalid trial ALE geometry");
        const auto assemble_cells=[&](const std::vector<double>& x,Vec r,Mat j,auto with_tangent) {
            constexpr bool tangent=decltype(with_tangent)::value;
            geometry.visit([&](auto tag,std::size_t,const auto& nodes,const auto& g) {
                using T=decltype(tag);
                using Flow=FluidLayout<T>;
                typename Flow::template State<double> state,old;
                typename Flow::template State<PetscInt> ids;
                std::array<Point,T::nodes> mesh_velocity;
                for(int a=0;a<T::nodes;++a) {
                    const std::size_t n=nodes[a];
                    for(int c=0;c<Flow::components;++c) {
                        const auto i=Flow::dof(a,c);
                        const auto local=Flow::dof(n,c);
                        state[i]=x[local];
                        old[i]=reference_fluid[local];
                        ids[i]=layout.local_to_global[local];
                    }
                    for(int c=0;c<Space3::dimension;++c)
                        mesh_velocity[a][c]=w[Space3::dimension*n+c];
                }
                // The benchmark fixes the stabilization speed for the whole
                // Newton solve. The advective residual uses the actual u-w.
                const double spatial=volume_inverse_time<T>(g,Point{m.speed,0,0},1.,1.,true);
                const double tau=1/std::hypot(2/integration_dt,spatial);
                const auto element=fluid_detail::VolumeKernel<T,tangent>::evaluate(
                    g,{1,1,integration_dt,tau,true},state,old,mesh_velocity);
                EONSIM_PETSC(VecSetValues(r,Flow::dofs,ids.data(),element.residual.data(),ADD_VALUES));
                if constexpr(tangent)
                    EONSIM_PETSC(MatSetValues(j,Flow::dofs,ids.data(),Flow::dofs,ids.data(),element.tangent.data(),ADD_VALUES));
            });
        };
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
            if(j) assemble_cells(x,r,j,std::true_type{});
            else assemble_cells(x,r,j,std::false_type{});
        };
        auto solved=system.solve(config.solver,accepted,fluid_bc,fluid_values,assemble);
        if(alpha_step) {
            // Validate the endpoint before committing either history. The
            // admissible intermediate stage alone cannot guarantee this.
            for(std::size_t n=0;n<mesh.nodes.size();++n) for(int c=0;c<Space3::dimension;++c)
                result.current_mesh.nodes[n].position[c]=mesh.nodes[n].position[c]+d[Space3::dimension*n+c];
            prepare_trial_cells(comm,geometry,result.current_mesh,"Invalid generalized-alpha ALE endpoint geometry");
        }
        if(alpha) {
            auto next_fluid_rate=fluid_rate,next_mesh_rate=mesh_rate,next_mesh_acceleration=mesh_acceleration;
            for(std::size_t n=0;n<mesh.nodes.size();++n) for(int c=0;c<Space3::dimension;++c) {
                const auto vector=Space3::dimension*n+c,flow=flow_components*n+c;
                next_fluid_rate[vector]=alpha_step?fluid_map.endpoint_rate(accepted[flow],fluid_rate[vector],solved.values[flow]):(solved.values[flow]-accepted[flow])/dt;
                next_mesh_rate[vector]=alpha_step?mesh_map.endpoint(mesh_rate[vector],w[vector]):w[vector];
                next_mesh_acceleration[vector]=alpha_step?mesh_map.endpoint_rate(mesh_rate[vector],mesh_acceleration[vector],w[vector]):(w[vector]-mesh_rate[vector])/dt;
            }
            if(alpha_step) for(std::size_t i=0;i<accepted.size();++i) solved.values[i]=fluid_map.endpoint(accepted[i],solved.values[i]);
            fluid_rate=std::move(next_fluid_rate); mesh_rate=std::move(next_mesh_rate); mesh_acceleration=std::move(next_mesh_acceleration);
            w=mesh_rate; alpha_ready=true;
        }
        if(bdf2) { fluid_history.commit(accepted,dt); mesh_history.commit(dn,dt); }
        accepted=std::move(solved.values); dn=d; clock.accept();
        if(bdf2&&clock.at_event()) fluid_history.previous_dt=mesh_history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        if(!config.checkpoint.empty()) {
            Checkpoint saved{step,{{"fluid",accepted},{"mesh",dn}},clock.time,clock.next_dt,clock.correction()};
            if(bdf2) { saved.fields["previous_fluid"]=fluid_history.previous; saved.fields["previous_mesh"]=mesh_history.previous; saved.fields["time_metadata"]={fluid_history.previous_dt}; }
            if(alpha) { saved.fields["fluid_rate"]=fluid_rate; saved.fields["mesh_velocity"]=mesh_rate; saved.fields["mesh_acceleration"]=mesh_acceleration; saved.fields["time_metadata"]={alpha_ready?1.:0.}; }
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
        }
        // Geometry validation, history and checkpoint publication are complete.
        // These diagnostics are consumed only by the log and the final AleResult.
        if(!table.sampled()) continue;
        double error=0,mesh_error=0,min_volume=std::numeric_limits<double>::max();
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            for(int c=0;c<Space3::dimension;++c) error=std::max(error,std::abs(accepted[flow_components*n+c]-(c==0?m.speed*(shear?mesh.nodes[n].position[1]:1):0)));
            if(shear) mesh_error=std::max(mesh_error,std::abs(dn[Space3::dimension*n]-m.speed*time*mesh.nodes[n].position[1]));
        }
        geometry.visit([&](auto,std::size_t,const auto&,const auto& g) {
            min_volume=std::min(min_volume,g.volume);
        });
        const double local[]{error,mesh_error,-min_volume};
        double global[3];
        collective::check(comm,MPI_Allreduce(local,global,3,MPI_DOUBLE,MPI_MAX,comm));
        result.velocity_error=global[0];
        result.mesh_error=global[1];
        result.min_volume=-global[2];
        if(table.enabled())
            table.row(dt,
                {solved.iterations,solved.linear_iterations,solved.residual_norm,mesh_iterations},
                {{"Vel max err",result.velocity_error},{"Min volume",result.min_volume}});
        else if(mesh.rank==0) std::cout << std::setprecision(16) << "ale_step=" << step << " time=" << time
            << " velocity_max_error=" << result.velocity_error << " mesh_max_error=" << result.mesh_error
            << " min_volume=" << result.min_volume << " time_order=" << (alpha_step?2:derivative.order) << " evaluation_time=" << time-(1-af)*dt << '\n';
        } catch(const StepRejected& error) {
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << " reason=" << error.what() << '\n';
        }
    }
    result.fields={{"velocity",Space3::dimension,{}},{"pressure",1,{}},{"mesh_displacement",Space3::dimension,dn},{"mesh_velocity",Space3::dimension,w}};
    if(alpha) {
        result.fields.push_back({"fluid_algorithmic_acceleration",Space3::dimension,fluid_rate});
        result.fields.push_back({"mesh_algorithmic_acceleration",Space3::dimension,mesh_acceleration});
    }
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
        for(int c=0;c<Space3::dimension;++c) result.fields[0].values.push_back(accepted[flow_components*n+c]);
        result.fields[1].values.push_back(accepted[flow_components*n+pressure]);
    }
    return result;
}
}
