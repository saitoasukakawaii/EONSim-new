#include "state.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/volume_view.hpp"
#include "eonsim/volume_fe.hpp"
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
                const auto vector=Space3::dimension*n+c,flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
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
        const auto vector=Space3::dimension*n+c,flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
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
        for(std::size_t e=0;e<volume_size(mesh);++e) {
            const auto cell=volume_cell(mesh,e);
            if(cell.nodes.size()!=4) {
                on_volume(cell.nodes.size(),[&](auto tag) {
                    using T=decltype(tag);
                    if constexpr(!T::affine) {
                        const auto check=[&](bool wall) {
                            std::array<Point,T::nodes> ref,stage,end;
                            for(int a=0;a<T::nodes;++a)for(int c=0;c<3;++c) {
                                const int n=cell.nodes[wall&&!dual?reflected_vertex(T::nodes,a):a];
                                const double x=mesh.nodes[n].position[c];
                                ref[a][c]=wall&&!dual&&!c?1.+f.thickness*(1.-x):x;
                                const auto i=Layout::dof(n,(wall?Layout::structure_offset:Layout::mesh_offset)+c);
                                stage[a][c]=ref[a][c]+(wall?reference_d[3*n+c]+mesh_dt*next[i]:next[i]);
                                end[a][c]=ref[a][c]+(wall?next_solid[3*n+c]:next_physical[i]);
                            }
                            const auto ratio=[&](const auto& xyz) {
                                // The complete map must be admissible, not just its sampled volume.
                                try {validate_volume_geometry<T>(xyz);}
                                catch(const std::runtime_error& ex){throw StepRejected(ex.what());}
                                double reference=0,current=0;
                                for(const auto& q:fe_detail::reference_rule<T,true>()) {
                                    Scalar3DPoint p;
                                    reference+=q.weight*map_volume_basis(ref,T::nodes,q.basis,p,nullptr,nullptr);
                                    current+=q.weight*map_volume_basis(xyz,T::nodes,q.basis,p,nullptr,nullptr);
                                }
                                return current/reference;
                            };
                            checking_endpoint=false;
                            const double a=ratio(stage);
                            quality[wall]=std::min(quality[wall],a);
                            checking_endpoint=true;
                            quality[2+wall]=std::min(quality[2+wall],stage==end?a:ratio(end));
                        };
                        if(fluid_cell[e])check(false);
                        if(solid_cell[e])check(true);
                    }
                });
                continue;
            }
            Tet4Topology::Nodal<Point> ref,stage_xyz,end_xyz;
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

static std::vector<double> fsi_signature_values(const Config& config,bool Elastic) {
    const auto& f=config.fsi;
    const bool dual=!f.domains.solid_mesh.empty();
    const bool coupled_mesh=f.mesh_elasticity_poisson.has_value();
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    const auto& outlets=f.domains.rcr_outlets;
    const auto& supports=f.domains.wall_supports;
    std::vector<double> signature_values{double(Elastic),double(f.solid_law),f.dt,f.mass,f.damping,
        f.stiffness,f.pressure,f.density,f.viscosity,f.young,f.poisson,f.solid_density,f.thickness};
    append_solid_coefficients(signature_values,f.solid_law,f.solid_coefficients);
    if(!f.young_groups.empty()){
        signature_values.insert(signature_values.end(),{20531.,double(f.young_groups.size())});
        for(const auto& g:f.young_groups){
            signature_values.insert(signature_values.end(),{g.value,double(g.cells.size())});
            if(g.density||g.poisson||g.law)
                signature_values.insert(signature_values.end(),{-2.,g.density.value_or(-1.),
                    g.poisson.value_or(-2.),g.law?double(*g.law):-1.});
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
    if(f.svfsi_grad_div) signature_values.push_back(20521.);
    if(f.endpoint_rcr) signature_values.push_back(20532.);
    if(f.residual_vms) signature_values.push_back(20533.);
    if(f.stabilization_tau) signature_values.insert(signature_values.end(),{20503.,*f.stabilization_tau});
    if(f.stabilization_time_scale) signature_values.insert(signature_values.end(),{20512.,*f.stabilization_time_scale});
    if(f.regular_tet_stabilization) signature_values.insert(signature_values.end(),{20514.,1.});
    if(coupled_mesh) signature_values.insert(signature_values.end(),{20518.,*f.mesh_elasticity_poisson});
    if(f.mesh_hyperelastic){const auto& m=*f.mesh_hyperelastic;
        signature_values.insert(signature_values.end(),{20543.,m.poisson,m.weight_power,m.min_relative_volume,m.min_mean_ratio});
        if(m.linear_path_guard) signature_values.insert(signature_values.end(),{20544.,1.});
        if(m.soft_min_mean_ratio>0) signature_values.insert(signature_values.end(),{20545.,m.soft_min_mean_ratio,m.quality_step_reduction});}
    if(f.mesh_diffusion_power)signature_values.insert(signature_values.end(),{20541.,*f.mesh_diffusion_power});
    if(f.mesh_diffusion_tensor){signature_values.push_back(20542.);signature_values.insert(signature_values.end(),f.mesh_diffusion_tensor->begin(),f.mesh_diffusion_tensor->end());}
    if(f.backflow_stabilization>0) signature_values.insert(signature_values.end(),{20519.,f.backflow_stabilization});
    if(f.backflow_on_rcr&&f.backflow_stabilization>0&&!f.domains.rcr_outlets.empty())
        signature_values.push_back(20529.);
    append_rheology_signature(signature_values,f.rheology);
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
            signature_values.insert(signature_values.end(),{support.normal_only?20510.:20528.,double(tag),support.stiffness,support.damping});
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
    return signature_values;
}
std::uint64_t fsi_state_signature(const MeshPartition& mesh,const Config& config,bool Elastic) {
    const bool dual=!config.fsi.domains.solid_mesh.empty();
    return state_signature(mesh,mesh.reference_projection?"fsi_reference_projection_v1":(dual?"fsi_dual":"fsi"),
                           fsi_signature_values(config,Elastic));
}
std::uint64_t fsi_transfer_signature(const Config& config) {
    auto values=fsi_signature_values(config,true);
    const auto& f=config.fsi;const auto& tc=config.time_control;
    values.insert(values.end(),{double(f.steps),double(f.domains.fluid_interface),double(f.domains.solid_interface),
        f.domains.match_tolerance,double(tc.max_retries),tc.minimum_dt,tc.reduction});
    return state_signature(MeshPartition{},"fsi_conforming_transfer_v1",values);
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
    body={saved.fields.at("rigid")[0],saved.fields.at("rigid")[1]}; clock.restore(saved.step,saved.time,saved.next_dt,config.inspect,saved.time_correction);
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

namespace {
bool transfer_close(double a,double b) {
    return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=1e-10*std::max({1.,std::abs(a),std::abs(b)});
}
// Owner/ghost equality is checked with the native nodal algebra, not a
// full mesh/state gather. Use one vector per physical/history field.
void transfer_ghost_check(MPI_Comm comm,const MeshPartition& mesh,const std::vector<double>& values,int width) {
    std::vector<PetscInt> ghosts;
    collective::local_stage(comm,"FSI transfer ghost layout",[&] {
        if(mesh.global_nodes>std::numeric_limits<PetscInt>::max()/width||
           values.size()!=mesh.nodes.size()*width)
            throw std::runtime_error("FSI transfer nodal field size exceeds PETSc range");
        for(std::size_t n=mesh.owned_nodes;n<mesh.nodes.size();++n)
            for(int c=0;c<width;++c)ghosts.push_back(width*mesh.algebra_ids[n]+c);
    });
    PetscOwner<Vec,VecDestroy> vector;
    EONSIM_PETSC(VecCreateGhost(comm,static_cast<PetscInt>(mesh.owned_nodes*width),
        static_cast<PetscInt>(mesh.global_nodes*width),static_cast<PetscInt>(ghosts.size()),ghosts.data(),vector.put()));
    PetscScalar* data=nullptr;EONSIM_PETSC(VecGetArray(vector.get(),&data));
    for(std::size_t i=0;i<mesh.owned_nodes*width;++i)data[i]=values[i];
    EONSIM_PETSC(VecRestoreArray(vector.get(),&data));
    EONSIM_PETSC(VecGhostUpdateBegin(vector.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(vector.get(),INSERT_VALUES,SCATTER_FORWARD));
    Vec local=nullptr;const PetscScalar* got=nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(vector.get(),&local));EONSIM_PETSC(VecGetArrayRead(local,&got));
    bool equal=true;
    for(std::size_t i=0;i<values.size();++i)equal=equal&&transfer_close(values[i],PetscRealPart(got[i]));
    EONSIM_PETSC(VecRestoreArrayRead(local,&got));EONSIM_PETSC(VecGhostRestoreLocalForm(vector.get(),&local));
    collective::local_stage(comm,"FSI transfer ghost values",[&] {
        if(!equal)throw std::runtime_error("FSI transfer owner/ghost state mismatch");
    });
}
}
void FsiAcceptedState::import_transfer(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
    const ReducedLayout& reduced,TimeStepper& clock,const std::vector<bool>& inlet_nodes,
    const std::vector<Point>& inlet_values,const std::function<double(double)>& inlet_scale) {
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    Checkpoint saved;
    const auto& outlets=config.fsi.domains.rcr_outlets;
    std::map<std::string,std::size_t> sizes{{"physical",physical.size()},{"solid_displacement",solid_d.size()},{"rigid",2}};
    if(!outlets.empty()) {
        sizes["rcr_capacitor"]=3*outlets.size();
        sizes["transfer_rcr_ports"]=2*outlets.size();
    }
    if(bdf2) {
        sizes["previous_physical"]=physical.size();sizes["previous_displacement"]=solid_d.size();
        sizes["previous_rigid"]=2;sizes["time_metadata"]=1;
    }
    if(alpha) {
        sizes["fluid_rate"]=fluid_rate.size();sizes["mesh_velocity"]=mesh_velocity.size();
        sizes["mesh_acceleration"]=mesh_acceleration.size();sizes["solid_acceleration"]=solid_acceleration.size();
        sizes["time_metadata"]=2;
    }
    collective::local_stage(comm,"FSI transfer input",[&] {
        if(reduced.components!=10||mesh.reference_projection||reduced.outlets.size()!=outlets.size()||outlet_state.size()!=outlets.size())
            throw std::runtime_error("Unsupported neutral FSI transfer layout");
        saved=read_fsi_transfer(config.fsi_import_state,mesh,fsi_transfer_signature(config),sizes);
        clock.restore(saved.step,saved.time,saved.next_dt,false);
        if(!clock.active(config.stop_after))throw std::runtime_error("FSI transfer must precede requested final step");
        physical=saved.fields.at("physical");solid_d=saved.fields.at("solid_displacement");
        body={saved.fields.at("rigid")[0],saved.fields.at("rigid")[1]};
        if(bdf2) {
            physical_history.previous=saved.fields.at("previous_physical");
            displacement_history.previous=saved.fields.at("previous_displacement");
            body_history.previous=saved.fields.at("previous_rigid");
            const double dt=saved.fields.at("time_metadata")[0];
            // Event-reset histories are not yet qualified by the transfer contract.
            if(!(dt>0)||dt>saved.time)throw std::runtime_error("Invalid or reset BDF2 FSI transfer history");
            physical_history.previous_dt=displacement_history.previous_dt=body_history.previous_dt=dt;
        }
        if(alpha) {
            fluid_rate=saved.fields.at("fluid_rate");mesh_velocity=saved.fields.at("mesh_velocity");
            mesh_acceleration=saved.fields.at("mesh_acceleration");solid_acceleration=saved.fields.at("solid_acceleration");
            const auto& meta=saved.fields.at("time_metadata");
            if(meta[0]!=1)throw std::runtime_error("FSI transfer requires ready generalized-alpha history");
            alpha_ready=true;body_acceleration=meta[1];
        }
        const auto validate=[&](const std::vector<double>& x,const std::vector<double>& d,double time) {
            const double scale=inlet_scale(time);
            for(std::size_t n=0;n<mesh.nodes.size();++n) {
                for(int c=0;c<10;++c) {
                    const auto i=10*n+c;
                    if(reduced.local[i]<0) {
                        const double expected=c<3&&inlet_nodes[n]?scale*inlet_values[n][c]:0.;
                        if(!transfer_close(x[i],expected))
                            throw std::runtime_error("FSI transfer violates prescribed/inactive slot");
                    }
                }
                if(reduced.interface_nodes[n])for(int c=0;c<3;++c)
                    if(!transfer_close(x[10*n+c],x[10*n+7+c])||
                       !transfer_close(x[10*n+4+c],d[3*n+c]))
                        throw std::runtime_error("FSI transfer violates conforming endpoint trace");
                for(int c=0;c<3;++c)if(reduced.local[10*n+7+c]<0&&!transfer_close(d[3*n+c],0.))
                    throw std::runtime_error("FSI transfer violates fixed solid displacement");
            }
            for(std::size_t e=0;e<volume_size(mesh);++e) {
                const auto cell=volume_cell(mesh,e);
                std::array<Point,8> xyz{};
                for(int a=0;a<cell.nodes.size();++a) {
                    const auto n=cell.nodes[a];xyz[a]=mesh.nodes[n].position;
                    for(int c=0;c<3;++c)xyz[a][c]+=cell.physical_tag==config.fsi.domains.fluid_region?x[10*n+4+c]:d[3*n+c];
                }
                if(cell.nodes.size()==4)(void)tet4_geometry({xyz[0],xyz[1],xyz[2],xyz[3]});
                else validate_scalar3d_geometry(xyz,cell.nodes.size());
            }
        };
        validate(physical,solid_d,clock.time);
        if(bdf2)validate(physical_history.previous,displacement_history.previous,clock.time-physical_history.previous_dt);
        std::vector<unsigned char> seen(accepted.size(),0);
        for(std::size_t i=0;i<physical.size();++i) {
            const auto j=reduced.local[i];
            // Grid displacement at the interface is a lifted trial slot:
            // its endpoint value is not the shared reduced velocity.
            if(j<0||reduced.is_mesh_trace(i))continue;
            if(seen.at(j)&&!transfer_close(accepted[j],physical[i]))
                throw std::runtime_error("FSI transfer inconsistent reduced aliases");
            accepted[j]=physical[i];seen[j]=1;
        }
        // Independent port pressure lives in reduced, not in the nodal
        // pressure slots. Preserve the accepted pressure explicitly along
        // with capacitor, previous capacitor, and algorithmic rate.
        if(!outlets.empty()) {
            const auto& history=saved.fields.at("rcr_capacitor");
            const auto& ports=saved.fields.at("transfer_rcr_ports");
            for(std::size_t i=0;i<outlets.size();++i) {
                if(ports[2*i]!=static_cast<double>(outlets[i].tag))
                    throw std::runtime_error("FSI transfer RCR port tag/order mismatch");
                const auto local=reduced.outlets[i].local;
                if(local<0||static_cast<std::size_t>(local)>=seen.size()||seen[local])
                    throw std::runtime_error("FSI transfer RCR reduced representative conflict");
                outlet_state[i]={history[3*i],history[3*i+1],history[3*i+2]};
                accepted[local]=ports[2*i+1];seen[local]=1;
            }
        }
        if(std::find(seen.begin(),seen.end(),0)!=seen.end())
            throw std::runtime_error("FSI transfer incomplete reduced representatives");
    });
    // Agree on global histories and clock before any rank advances.
    std::vector<double> global{double(clock.step),clock.time,clock.next_dt,body.position,body.velocity};
    if(bdf2)global.insert(global.end(),{physical_history.previous_dt,body_history.previous[0],body_history.previous[1]});
    if(alpha)global.insert(global.end(),{double(alpha_ready),body_acceleration});
    for(const auto& state:outlet_state)
        global.insert(global.end(),{state.capacitor,state.previous,state.rate});
    for(const auto& port:reduced.outlets)global.push_back(accepted.at(port.local));
    std::vector<double> low(global.size()),high(global.size());
    collective::check(comm,MPI_Allreduce(global.data(),low.data(),static_cast<int>(global.size()),MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(global.data(),high.data(),static_cast<int>(global.size()),MPI_DOUBLE,MPI_MAX,comm));
    if(low!=high)throw std::runtime_error("FSI transfer global clock/history differs between ranks");
    transfer_ghost_check(comm,mesh,physical,10);transfer_ghost_check(comm,mesh,solid_d,3);
    if(bdf2) {
        transfer_ghost_check(comm,mesh,physical_history.previous,10);
        transfer_ghost_check(comm,mesh,displacement_history.previous,3);
    }
    if(alpha) {
        transfer_ghost_check(comm,mesh,fluid_rate,3);transfer_ghost_check(comm,mesh,mesh_velocity,3);
        transfer_ghost_check(comm,mesh,mesh_acceleration,3);transfer_ghost_check(comm,mesh,solid_acceleration,3);
    }
    EONSIM_PETSC(PetscPrintf(comm,"fsi_transfer_import accepted_step=%d time=%.17g reduced_rebuilt=1\n",clock.step,clock.time));
}

void FsiAcceptedState::checkpoint(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
    const ReducedLayout& reduced,std::uint64_t signature,const TimeStepper& clock,int step,bool Elastic) const {
    const auto& outlets=config.fsi.domains.rcr_outlets;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    Checkpoint saved{step,{{"reduced",accepted},{"physical",physical},{"solid_displacement",solid_d},{"rigid",{body.position,body.velocity}}},clock.time,clock.next_dt,clock.correction()};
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
    if(config.fsi_transfer_export) {
        const auto id=fsi_transfer_signature(config);
        // Two exactly representable 32-bit limbs. Native v3 readers ignore
        // this optional export field; existing checkpoint signatures stay unchanged.
        saved.fields["transfer_physics_signature"]={double(id>>32),double(id&0xffffffffULL)};
        if(!outlets.empty()) {
            auto& ports=saved.fields["transfer_rcr_ports"];
            if(reduced.outlets.size()!=outlets.size())throw std::runtime_error("FSI export RCR layout differs");
            for(std::size_t i=0;i<outlets.size();++i)
                ports.insert(ports.end(),{static_cast<double>(outlets[i].tag),accepted.at(reduced.outlets[i].local)});
        }
    }
    write_checkpoint(comm,config.checkpoint,mesh,signature,saved);

}

} // namespace eonsim::fsi_detail
