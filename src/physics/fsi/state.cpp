#include "state.hpp"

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
