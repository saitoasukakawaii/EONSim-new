#include "state.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <limits>

namespace eonsim::fsi_detail {

FsiAcceptedState::FsiAcceptedState(const MeshPartition& mesh,const ReducedLayout& reduced,
    const FsiConfig& f,bool Elastic,bool bdf2,bool alpha)
    : accepted(reduced.algebra.local_to_global.size(),0),physical(mesh.nodes.size()*reduced.components,0),
      solid_d(mesh.nodes.size()*Tet4Vector::components,0),
      fluid_rate(alpha?solid_d.size():0,0),mesh_velocity(fluid_rate),mesh_acceleration(fluid_rate),
      solid_acceleration(alpha&&Elastic?solid_d.size():0,0),alpha_ready(f.svfsi_time_integration),
      physical_history(bdf2?physical.size():0),displacement_history(bdf2?solid_d.size():0),body_history(bdf2?2:0) {
    const auto& outlets=f.domains.rcr_outlets;
    for(std::size_t i=0;i<outlets.size();++i) {
        const double initial=outlets[i].initial_capacitor_pressure;
        outlet_state.push_back({initial,initial,0});
        accepted[reduced.outlets[i].local]=initial;
    }

}

template<bool Elastic>
FsiTrialState<Elastic>::FsiTrialState(const FsiAcceptedState& state,TimeScheme scheme)
    : bdf2(scheme==TimeScheme::bdf2),alpha(scheme==TimeScheme::generalized_alpha),
      alpha_endpoint(alpha?state.physical.size():0),alpha_reduced(alpha?state.accepted.size():0),
      next_solid(Elastic?state.solid_d.size():0),next_fluid_rate(state.fluid_rate.size()),
      next_mesh_velocity(state.mesh_velocity.size()),next_mesh_acceleration(state.mesh_acceleration.size()),
      next_solid_acceleration(state.solid_acceleration.size()) {}

template<bool Elastic>
void FsiTrialState<Elastic>::prepare(const FsiAcceptedState& state,const std::vector<bool>& interface,
    const TimeDerivative& derivative,const FsiKinematics& maps) {
    const bool bdf_history=derivative.order==2;
    if(bdf_history) {
        state.physical_history.reference_into(state.physical,derivative,effective_physical);
        if constexpr(Elastic) state.displacement_history.reference_into(state.solid_d,derivative,effective_d);
    }
    if(maps.alpha_step) {
        effective_physical.resize(state.physical.size());
        if constexpr(Elastic) effective_d.resize(state.solid_d.size());
        for(std::size_t n=0;n<interface.size();++n) {
            const auto pressure_slot=Layout::dof(n,Layout::pressure);
            effective_physical[pressure_slot]=state.physical[pressure_slot];
            const auto& grid_map=interface[n]?maps.solid_map:maps.interior_mesh_map;
            for(int c=0;c<Space3::dimension;++c) {
                const auto vector=Tet4Vector::dof(n,c),flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
                effective_physical[flow]=maps.fluid_map.reference(state.physical[flow],state.fluid_rate[vector]);
                effective_physical[grid]=grid_map.displacement_reference(state.physical[grid],state.mesh_velocity[vector],state.mesh_acceleration[vector]);
                if constexpr(Elastic) {
                    const auto structure=Layout::dof(n,Layout::structure_offset+c);
                    effective_physical[structure]=maps.solid_map.reference(state.physical[structure],state.solid_acceleration[vector]);
                    effective_d[vector]=maps.solid_map.displacement_reference(state.solid_d[vector],state.physical[structure],state.solid_acceleration[vector]);
                }
            }
        }
    }
    const auto& body=state.body;
    reference_body=body;
    if(derivative.order==2) {
        const auto& previous=state.body_history.previous;
        reference_body={derivative.reference(body.position,previous[0]),derivative.reference(body.velocity,previous[1])};
    }
    if(maps.alpha_step) reference_body={
        maps.solid_map.displacement_reference(body.position,body.velocity,state.body_acceleration),
        maps.solid_map.reference(body.velocity,state.body_acceleration)};
}

template<bool Elastic>
void FsiTrialState<Elastic>::recover_endpoint(const FsiAcceptedState& state,const ReducedLayout& reduced,
    const FsiKinematics& maps,const std::vector<double>& reference_d,
    const std::vector<double>& next,const std::vector<double>& solution) {
    const auto& interface=reduced.interface_nodes;
    const auto& reference_physical=maps.alpha_step?effective_physical:state.physical;
    next_body_acceleration=state.body_acceleration;
    next_body=state.body;
    if(maps.alpha_step) {
        for(std::size_t i=0;i<alpha_endpoint.size();++i) alpha_endpoint[i]=maps.fluid_map.endpoint(state.physical[i],next[i]);
        for(std::size_t i=0;i<alpha_reduced.size();++i) alpha_reduced[i]=maps.fluid_map.endpoint(state.accepted[i],solution[i]);
    }
    for(std::size_t n=0;n<interface.size();++n) for(int c=0;c<Space3::dimension;++c) {
        const auto vector=Tet4Vector::dof(n,c),flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
        if(Elastic) {
            const auto structure=Layout::dof(n,Layout::structure_offset+c);
            const double stage_d=reference_d[vector]+maps.mesh_dt*next[structure];
            next_solid[vector]=maps.alpha_step?maps.solid_map.endpoint(state.solid_d[vector],stage_d):stage_d;
            if(alpha) next_solid_acceleration[vector]=maps.alpha_step?maps.solid_map.endpoint_rate(state.physical[structure],state.solid_acceleration[vector],next[structure]):(next[structure]-state.physical[structure])/maps.dt;
        }
        if(alpha) {
            next_fluid_rate[vector]=maps.alpha_step?maps.fluid_map.endpoint_rate(state.physical[flow],state.fluid_rate[vector],next[flow]):(next[flow]-state.physical[flow])/maps.dt;
            // The shared trace is already a velocity unknown. Recovering it
            // by subtracting two displacements loses digits on small retries.
            const double stage_w=interface[n]?
                (Elastic?next[Layout::dof(n,Layout::structure_offset+c)]:(c==0?solution[reduced.body_local]:0)):
                (next[grid]-reference_physical[grid])/maps.interior_mesh_dt;
            const auto& grid_map=interface[n]?maps.solid_map:maps.interior_mesh_map;
            next_mesh_velocity[vector]=maps.alpha_step?grid_map.endpoint(state.mesh_velocity[vector],stage_w):stage_w;
            next_mesh_acceleration[vector]=maps.alpha_step?grid_map.endpoint_rate(state.mesh_velocity[vector],state.mesh_acceleration[vector],stage_w):(stage_w-state.mesh_velocity[vector])/maps.dt;
        }
    }
    if constexpr(!Elastic) {
        const double v=solution[reduced.body_local],stage_position=reference_body.position+maps.mesh_dt*v;
        next_body={maps.alpha_step?maps.solid_map.endpoint(state.body.position,stage_position):stage_position,maps.alpha_step?maps.solid_map.endpoint(state.body.velocity,v):v};
        if(alpha) next_body_acceleration=maps.alpha_step?maps.solid_map.endpoint_rate(state.body.velocity,state.body_acceleration,v):(v-state.body.velocity)/maps.dt;
    }
}

template<bool Elastic>
std::array<double,4> FsiTrialState<Elastic>::validate_geometry(MPI_Comm comm,const MeshPartition& mesh,
    const FsiConfig& f,const std::vector<bool>& fluid_cell,const std::vector<bool>& solid_cell,
    const std::vector<double>& reference_d,double mesh_dt,const std::vector<double>& next,
    const std::vector<double>& next_physical) const {
    const bool dual=!f.domains.solid_mesh.empty();
    // The last MIN lane carries severity: 0 valid, -1/-2 retry, -3 fatal.
    // One reduction gives both an agreed decision and the quality statistics.
    double quality[5]{};
    std::fill_n(quality,4,std::numeric_limits<double>::infinity());
    bool checking_endpoint=false;
    std::exception_ptr fatal;
    try {
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            Tet4Topology::Nodal<Point> ref,stage_xyz,end_xyz;
            const auto& cell=mesh.cells[e];
            if(fluid_cell[e]) {
                for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
                    const auto n=cell.nodes[a]; ref[a][c]=mesh.nodes[n].position[c];
                    stage_xyz[a][c]=ref[a][c]+next[Layout::dof(n,Layout::mesh_offset+c)];
                    end_xyz[a][c]=ref[a][c]+next_physical[Layout::dof(n,Layout::mesh_offset+c)];
                }
                checking_endpoint=false;
                quality[0]=std::min(quality[0],fsi_volume_ratio(ref,stage_xyz));
                checking_endpoint=true;
                quality[2]=std::min(quality[2],fsi_volume_ratio(ref,end_xyz));
            }
            if(solid_cell[e]) {
                for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
                    const auto n=cell.nodes[a];
                    ref[a][c]=(!dual&&c==0?1+f.thickness*(1-mesh.nodes[n].position[0]):mesh.nodes[n].position[c]);
                    stage_xyz[a][c]=ref[a][c]+reference_d[3*n+c]+mesh_dt*next[Layout::dof(n,Layout::structure_offset+c)];
                    end_xyz[a][c]=ref[a][c]+next_solid[3*n+c];
                }
                if(!dual) {std::swap(ref[1],ref[2]);std::swap(stage_xyz[1],stage_xyz[2]);std::swap(end_xyz[1],end_xyz[2]);}
                checking_endpoint=false;
                quality[1]=std::min(quality[1],fsi_volume_ratio(ref,stage_xyz));
                checking_endpoint=true;
                quality[3]=std::min(quality[3],fsi_volume_ratio(ref,end_xyz));
            }
        }
    } catch(const StepRejected&) {quality[4]=checking_endpoint?-2.:-1.;}
    catch(...) {fatal=std::current_exception();quality[4]=-3.;}
    if(!Elastic) quality[1]=quality[3]=1;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,quality,5,MPI_DOUBLE,MPI_MIN,comm));
    if(quality[4]==-3.) collective::local_stage(comm,"FSI geometry",[&] {if(fatal) std::rethrow_exception(fatal);});
    if(quality[4]<0) throw StepRejected(quality[4]==-2.?"Invalid FSI endpoint geometry":"Invalid FSI stage geometry");
    return {quality[0],quality[1],quality[2],quality[3]};
}

template<bool Elastic>
void FsiTrialState<Elastic>::commit(FsiAcceptedState& state,TimeStepper& clock,
    std::vector<double>& next_reduced,std::vector<double>& next_physical,
    std::vector<OutletState>& next_outlet_state) {
    const double dt=clock.dt();
    // TimeStepper checks progress before mutating its clock. All field and
    // history updates below use preallocated storage and cannot reject a step.
    clock.accept();
    const bool event=clock.at_event();
    if(bdf2) {
        // Rotate [previous,accepted,candidate] instead of copying full fields.
        state.physical_history.previous.swap(state.physical);
        if constexpr(Elastic) state.displacement_history.previous.swap(state.solid_d);
        else std::copy(state.solid_d.begin(),state.solid_d.end(),state.displacement_history.previous.begin());
        state.body_history.previous[0]=state.body.position;
        state.body_history.previous[1]=state.body.velocity;
        state.physical_history.previous_dt=state.displacement_history.previous_dt=state.body_history.previous_dt=event?0.:dt;
    }
    state.accepted.swap(next_reduced);
    state.physical.swap(next_physical);
    if constexpr(Elastic) state.solid_d.swap(next_solid);
    state.body=next_body;
    state.outlet_state.swap(next_outlet_state);
    if(alpha) {
        state.fluid_rate.swap(next_fluid_rate);
        state.mesh_velocity.swap(next_mesh_velocity);
        state.mesh_acceleration.swap(next_mesh_acceleration);
        state.solid_acceleration.swap(next_solid_acceleration);
        state.body_acceleration=next_body_acceleration;
        state.alpha_ready=!event;
    }
}

template struct FsiTrialState<false>;
template struct FsiTrialState<true>;

std::uint64_t fsi_state_signature(const MeshPartition& mesh,const Config& config,bool Elastic) {
    const auto& f=config.fsi;
    const bool dual=!f.domains.solid_mesh.empty();
    const bool coupled_mesh=f.mesh_elasticity_poisson.has_value();
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    const auto& outlets=f.domains.rcr_outlets;
    const auto& supports=f.domains.wall_supports;
    std::vector<double> signature_values{double(Elastic),double(f.solid_law),f.dt,f.mass,f.damping,
        f.stiffness,f.pressure,f.density,f.viscosity,f.young,f.poisson,f.solid_density,f.thickness};
    if(!f.young_groups.empty()){
        signature_values.insert(signature_values.end(),{20531.,double(f.young_groups.size())});
        for(const auto& g:f.young_groups){
            signature_values.insert(signature_values.end(),{g.value,double(g.cells.size())});
            for(auto id:g.cells){
                const auto key=static_cast<std::uint64_t>(id);
                // Preserve every bit of the stable ID in the double signature.
                signature_values.push_back(double(key>>32));signature_values.push_back(double(key&0xffffffffULL));
            }
        }
    }
    if(dual) {
        signature_values.insert(signature_values.end(),{double(f.domains.fluid_region),double(f.domains.solid_region)});
        for(int t:f.domains.pressure_tags) signature_values.push_back(t);
        for(const auto* list:{&f.domains.fluid_constraints,&f.domains.mesh_constraints,&f.domains.solid_constraints}) {
            signature_values.push_back(list->size());
            for(const auto& bc:*list) { signature_values.push_back(bc.tag); signature_values.push_back(bc.components.size()); for(int c:bc.components) signature_values.push_back(c); }
        }
        if(f.domains.mesh_interface_overrides_constraints) signature_values.push_back(20517.);
        if(f.domains.reference_projection)signature_values.insert(signature_values.end(),
            {20520.,double(f.domains.fluid_interface),double(f.domains.solid_interface),f.domains.match_tolerance});
    }
    if(bdf2) signature_values.insert(signature_values.end(),{20501.,2.});
    if(alpha) signature_values.insert(signature_values.end(),{20501.,3.,config.time_integration.rho_infinity});
    if(f.svfsi_time_integration) signature_values.push_back(20520.);
    if(f.stabilization_tau) signature_values.insert(signature_values.end(),{20503.,*f.stabilization_tau});
    if(f.stabilization_time_scale) signature_values.insert(signature_values.end(),{20512.,*f.stabilization_time_scale});
    if(f.regular_tet_stabilization) signature_values.insert(signature_values.end(),{20514.,1.});
    if(coupled_mesh) signature_values.insert(signature_values.end(),{20518.,*f.mesh_elasticity_poisson});
    if(f.mesh_diffusion_power)signature_values.insert(signature_values.end(),{20541.,*f.mesh_diffusion_power});
    if(f.mesh_diffusion_tensor){signature_values.push_back(20542.);signature_values.insert(signature_values.end(),f.mesh_diffusion_tensor->begin(),f.mesh_diffusion_tensor->end());}
    if(f.backflow_stabilization>0) signature_values.insert(signature_values.end(),{20519.,f.backflow_stabilization});
    if(f.grad_div_viscosity>0) signature_values.insert(signature_values.end(),{20509.,f.grad_div_viscosity});
    for(const auto& outlet:outlets) signature_values.insert(signature_values.end(),{20511.,double(outlet.tag),outlet.proximal_resistance,
        outlet.distal_resistance,outlet.compliance,outlet.distal_pressure,outlet.initial_capacitor_pressure});
    for(const auto& outlet:outlets) if(outlet.moving_plane_axis>=0)
        signature_values.insert(signature_values.end(),{20515.,double(outlet.tag),double(outlet.moving_plane_axis)});
    for(const auto& outlet:outlets) if(outlet.distal_pressure_time) {
        const auto& wave=*outlet.distal_pressure_time;
        signature_values.insert(signature_values.end(),{20516.,double(outlet.tag),wave.amplitude,wave.period,wave.ramp_time});
        wave.append_sample_signature(signature_values);
    }
    for(const auto& [tag,support]:supports)
        if(support.stiffness>0||support.damping>0)
            signature_values.insert(signature_values.end(),{20510.,double(tag),support.stiffness,support.damping});
    if(!config.time_control.events.empty()) {
        signature_values.push_back(20502.);
        signature_values.insert(signature_values.end(),config.time_control.events.begin(),config.time_control.events.end());
    }
    if(!config.time_control.step_sizes.empty()) {
        signature_values.insert(signature_values.end(),{20504.,double(config.time_control.step_sizes.size())});
        signature_values.insert(signature_values.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    }
    if(f.pressure_time) {
        const auto& wave=*f.pressure_time;
        signature_values.insert(signature_values.end(),{20505.,wave.amplitude,wave.period,wave.ramp_time});
        wave.append_sample_signature(signature_values);
    }
    if(f.inlet) {
        signature_values.insert(signature_values.end(),{20506.,double(f.inlet->tag),f.inlet->ramp_time});
        for(const auto& a:{std::vector<double>(f.inlet->value.begin(),f.inlet->value.end()),std::vector<double>(f.inlet->origin.begin(),f.inlet->origin.end()),std::vector<double>(f.inlet->gradient.begin(),f.inlet->gradient.end())}) signature_values.insert(signature_values.end(),a.begin(),a.end());
    }
    if(f.inlet_flow) {
        const auto& q=*f.inlet_flow;
        signature_values.insert(signature_values.end(),{20507.,q.mean,q.amplitude,q.period,double(q.axis)});
        signature_values.insert(signature_values.end(),q.lower.begin(),q.lower.end());
        signature_values.insert(signature_values.end(),q.upper.begin(),q.upper.end());
        if(!q.samples.empty()) {
            signature_values.insert(signature_values.end(),{20513.,double(q.samples.size())});
            for(const auto& knot:q.samples) signature_values.insert(signature_values.end(),knot.begin(),knot.end());
        }
        // Preserve old rectangle checkpoint signatures; circle geometry is additional physics.
        if(q.circular) {
            signature_values.insert(signature_values.end(),{20508.,q.radius});
            signature_values.insert(signature_values.end(),q.center.begin(),q.center.end());
        }
    }
    return state_signature(mesh,mesh.reference_projection?"fsi_reference_projection_v1":(dual?"fsi_dual":"fsi"),signature_values);
}

void FsiAcceptedState::restore(const Config& config,const MeshPartition& mesh,std::uint64_t signature,
    TimeStepper& clock,bool Elastic) {
    const auto& outlets=config.fsi.domains.rcr_outlets;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    std::map<std::string,std::size_t> sizes{{"reduced",accepted.size()},
        {"physical",physical.size()},{"solid_displacement",solid_d.size()},{"rigid",2}};
    if(!outlets.empty()) sizes["rcr_capacitor"]=3*outlets.size();
    if(bdf2) { sizes["previous_physical"]=physical.size(); sizes["previous_displacement"]=solid_d.size(); sizes["previous_rigid"]=2; sizes["time_metadata"]=1; }
    if(alpha) {
        sizes["fluid_rate"]=fluid_rate.size(); sizes["mesh_velocity"]=mesh_velocity.size(); sizes["mesh_acceleration"]=mesh_acceleration.size(); sizes["time_metadata"]=2;
        if(Elastic) sizes["solid_acceleration"]=solid_acceleration.size();
    }
    const auto saved=read_checkpoint(config.restart,mesh,signature,sizes);
    accepted=saved.fields.at("reduced"); physical=saved.fields.at("physical"); solid_d=saved.fields.at("solid_displacement");
    if(!outlets.empty()) {
        const auto& values=saved.fields.at("rcr_capacitor");
        for(std::size_t i=0;i<outlets.size();++i) outlet_state[i]={values[3*i],values[3*i+1],values[3*i+2]};
    }
    body={saved.fields.at("rigid")[0],saved.fields.at("rigid")[1]}; clock.restore(saved.step,saved.time,saved.next_dt,config.inspect);
    if(bdf2) {
        physical_history.previous=saved.fields.at("previous_physical");
        displacement_history.previous=saved.fields.at("previous_displacement");
        body_history.previous=saved.fields.at("previous_rigid");
        const double previous_dt=saved.fields.at("time_metadata")[0];
        if(previous_dt<0||previous_dt>saved.time||(previous_dt==0&&!clock.at_event())) throw std::runtime_error("Invalid BDF2 FSI history step");
        physical_history.previous_dt=displacement_history.previous_dt=body_history.previous_dt=previous_dt;
    }
    if(alpha) {
        fluid_rate=saved.fields.at("fluid_rate"); mesh_velocity=saved.fields.at("mesh_velocity"); mesh_acceleration=saved.fields.at("mesh_acceleration");
        if(Elastic) solid_acceleration=saved.fields.at("solid_acceleration");
        const auto& metadata=saved.fields.at("time_metadata");
        if((metadata[0]!=0&&metadata[0]!=1)||(metadata[0]==0&&!clock.at_event())) throw std::runtime_error("Invalid alpha FSI checkpoint history");
        alpha_ready=metadata[0]==1; body_acceleration=metadata[1];
    }
    if(!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");

}

void FsiAcceptedState::checkpoint(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
    std::uint64_t signature,const TimeStepper& clock,int step,bool Elastic) const {
    const auto& outlets=config.fsi.domains.rcr_outlets;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    Checkpoint saved{step,{{"reduced",accepted},{"physical",physical},{"solid_displacement",solid_d},{"rigid",{body.position,body.velocity}}},clock.time,clock.next_dt};
    if(!outlets.empty()) {
        auto& values=saved.fields["rcr_capacitor"];
        for(const auto& state:outlet_state) values.insert(values.end(),{state.capacitor,state.previous,state.rate});
    }
    if(bdf2) {
        saved.fields["previous_physical"]=physical_history.previous;
        saved.fields["previous_displacement"]=displacement_history.previous;
        saved.fields["previous_rigid"]=body_history.previous;
        saved.fields["time_metadata"]={physical_history.previous_dt};
    }
    if(alpha) {
        saved.fields["fluid_rate"]=fluid_rate; saved.fields["mesh_velocity"]=mesh_velocity; saved.fields["mesh_acceleration"]=mesh_acceleration;
        if(Elastic) saved.fields["solid_acceleration"]=solid_acceleration;
        saved.fields["time_metadata"]={alpha_ready?1.:0.,body_acceleration};
    }
    write_checkpoint(comm,config.checkpoint,mesh,signature,saved);

}

} // namespace eonsim::fsi_detail
