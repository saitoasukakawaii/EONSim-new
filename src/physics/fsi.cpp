#include "eonsim/fsi.hpp"
#include "fsi/assembly.hpp"
#include "fsi/power_audit.hpp"
#include "fsi/state.hpp"
#include "fsi/snapshot.hpp"
#include "fsi_output_stage.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/fsi_element.hpp"
#include "eonsim/fsi_pressure_operators.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include "eonsim/reduced_layout.hpp"
#include "eonsim/form_graph.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/motion.hpp"
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace eonsim {
using namespace fsi_detail;
using fsi_output_detail::output_stage;
double fsi_pressure(const FsiConfig& config,double time) {
    return config.pressure_time?config.pressure_time->value_at(config.pressure,time):config.pressure;
}
template<bool Elastic>
FsiResult solve_fsi_impl(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    if(config.inspect && !mesh.reference_projection)
        throw std::runtime_error("FSI inspect requires the reference_projection interface");
    const auto& f=config.fsi;
    const bool coupled_mesh=f.mesh_elasticity_poisson.has_value();
    const auto& outlets=f.domains.rcr_outlets;
    const bool moving_port=std::any_of(outlets.begin(),outlets.end(),[](const auto& outlet){return outlet.moving_plane_axis>=0;});
    std::map<int,std::size_t> outlet_by_tag;
    for(std::size_t i=0;i<outlets.size();++i) outlet_by_tag.emplace(outlets[i].tag,i);
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    if(mesh.reference_projection&&(!Elastic||bdf2||alpha))throw std::runtime_error("Reference projection FSI requires elastic backward Euler");
    PetscBool finite_difference=PETSC_FALSE,coo=PETSC_FALSE,assembly_report=PETSC_FALSE,residual_coo=PETSC_TRUE;
    PetscBool overlap=PETSC_FALSE,matrix_free=PETSC_FALSE,reduced_pc=PETSC_FALSE;
    PetscBool partial_assembly=PETSC_FALSE,action_simd=PETSC_FALSE,action_overlap=PETSC_FALSE;
    PetscBool verify_projection_action=PETSC_FALSE;
    PetscInt threads=1;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_fd_tangent",&finite_difference,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_coo",&coo,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_assembly_report",&assembly_report,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_residual_coo",&residual_coo,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_overlap",&overlap,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matrix_free",&matrix_free,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_reduced_pc",&reduced_pc,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_partial_assembly",&partial_assembly,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-verify_reference_projection_action",&verify_projection_action,nullptr));
    if(verify_projection_action&&(!matrix_free||!mesh.reference_projection))throw std::runtime_error("Projected action verification requires projected exact matrix-free FSI");
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matrix_free_simd",&action_simd,nullptr));
    action_overlap=overlap;
    PetscBool action_overlap_set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matrix_free_overlap",&action_overlap,&action_overlap_set));
    PetscInt power_audit_step=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_power_audit_step",&power_audit_step,nullptr));
    PetscInt action_options[]{matrix_free,reduced_pc,partial_assembly,action_simd,action_overlap,power_audit_step};
    PetscInt action_min[6]{},action_max[6]{};
    MPI_Allreduce(action_options,action_min,6,MPIU_INT,MPI_MIN,comm);
    MPI_Allreduce(action_options,action_max,6,MPIU_INT,MPI_MAX,comm);
    for(int i=0;i<5;++i) if(action_min[i]!=action_max[i]) throw std::runtime_error("FSI matrix-free execution options differ between ranks");
    if(action_min[5]!=action_max[5]||power_audit_step< -1)
        throw std::runtime_error("-fsi_power_audit_step must agree on all ranks (-1 all, 0 off, positive accepted step)");
    if(power_audit_step&&(!Elastic||mesh.reference_projection))
        throw std::runtime_error("Signed interface power audit requires conforming elastic FSI");
    int action_bad=(matrix_free&&finite_difference)||(!matrix_free&&(reduced_pc||partial_assembly||action_simd||(action_overlap_set&&action_overlap)))||(action_simd&&!partial_assembly),any_action_bad=0;
    MPI_Allreduce(&action_bad,&any_action_bad,1,MPI_INT,MPI_MAX,comm);
    if(any_action_bad) throw std::runtime_error("FSI reduced PC/partial assembly/SIMD require exact matrix-free; SIMD requires partial assembly, and FD tangent is incompatible");
    if(coupled_mesh||f.backflow_stabilization>0) {
        int unsupported=0,any_unsupported=0;
        for(const char* option:{"-snes_mf","-snes_mf_operator"}) {
            PetscBool enabled=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,option,&enabled,nullptr));
            unsupported|=int(enabled);
        }
        MPI_Allreduce(&unsupported,&any_unsupported,1,MPI_INT,MPI_MAX,comm);
        if(any_unsupported) throw std::runtime_error("Use -fsi_matrix_free for exact mesh elasticity and pressure-face backflow actions");
    }
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_threads",&threads,nullptr));
    if(threads<1||threads>256) throw std::runtime_error("-fsi_threads must be between 1 and 256");
    char batch_failure_name[32]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-verify_fsi_batch_failure",batch_failure_name,sizeof(batch_failure_name),nullptr));
    const std::string failure_name(batch_failure_name);
    FsiBatchFailure batch_failure=FsiBatchFailure::none;
    if(failure_name=="worker") batch_failure=FsiBatchFailure::worker;
    else if(failure_name=="insert") batch_failure=FsiBatchFailure::insert;
    else if(failure_name=="worker_fatal") batch_failure=FsiBatchFailure::worker_fatal;
    else if(failure_name=="insert_fatal") batch_failure=FsiBatchFailure::insert_fatal;
    else if(!failure_name.empty()) throw std::runtime_error("Unknown -verify_fsi_batch_failure mode");
    if(batch_failure!=FsiBatchFailure::none&&threads==1)
        throw std::runtime_error("-verify_fsi_batch_failure requires multiple FSI threads");
#ifndef _OPENMP
    if(threads!=1) throw std::runtime_error("-fsi_threads > 1 requires an OpenMP-enabled build");
#endif
    if(threads>1) {
        int provided; MPI_Query_thread(&provided);
        if(provided<MPI_THREAD_FUNNELED) throw std::runtime_error("FSI threads require MPI_THREAD_FUNNELED");
    }
    const bool dual=!f.domains.solid_mesh.empty();
    auto domains=f.domains;
    if(f.inlet) {
        domains.fluid_constraints.push_back({f.inlet->tag,{0,1,2}});
        domains.mesh_constraints.push_back({f.inlet->tag,{0,1,2}});
    }
    const double pattern_start=MPI_Wtime();
    const auto cell_blocks=fsi_blocks(reduced_pc,coupled_mesh);
    auto reduced=dual?make_dual_fsi_layout(comm,mesh,domains,!coo,reduced_pc,coupled_mesh):
        Elastic?make_elastic_fsi_layout(comm,mesh,!coo,reduced_pc,coupled_mesh):
        make_rigid_fsi_layout(comm,mesh,!coo,reduced_pc,coupled_mesh);
    if constexpr(Elastic) if(!dual) {
        // The legacy example shares a logical mesh, but its solid occupies
        // [1,1+thickness]. Coarse rotations use the same physical reference
        // positions as the solid element kernel, never the mirrored fluid x.
        for(std::size_t i=0;i<reduced.algebra.owned_semantics.size();++i) {
            const auto& key=reduced.algebra.owned_semantics[i];
            if(key.domain==DofDomain::solid&&key.kind==DofEntity::vertex) {
                auto& point=reduced.algebra.owned_reference_coordinates[i];
                point[0]=1+f.thickness*(1-point[0]);
            }
        }
    }
    const double pattern_seconds=MPI_Wtime()-pattern_start;
    using Layout=CoupledLayout<Tet4Topology,Elastic>;
    constexpr int nc=Layout::components;
    const auto& layout=reduced.algebra;
    std::map<Tri3Topology::Nodal<LocalId>,int> boundary;
    for(const auto& face:mesh.boundary) {
        auto key=face.nodes; std::sort(key.begin(),key.end()); boundary[key]=face.physical_tag;
        const int tag=face.physical_tag;
        if(!dual&&(tag<1||tag>6)) throw std::runtime_error("FSI requires unit-cube fluid tags 1..6");
        if(!dual) for(auto n:face.nodes) if(std::abs(mesh.nodes[n].position[(tag-1)/2]-(tag-1)%2)>1e-12)
            throw std::runtime_error("FSI reference boundary mismatch");
    }
    const auto& interface=reduced.interface_nodes;
    std::vector<Point> inlet_values(mesh.nodes.size());
    std::vector<bool> inlet_nodes(mesh.nodes.size());
    output_stage(comm,"inlet validation",[&] {
        if(!f.inlet) return;
        for(std::size_t n=0;n<mesh.nodes.size();++n) {
            const auto& tags=mesh.node_boundary_tags[n];
            const auto has=[&](int t){return std::find(tags.begin(),tags.end(),t)!=tags.end();};
            if(!has(f.inlet->tag)) continue;
            if(!node_in_region(mesh,n,f.domains.fluid_region)) throw std::runtime_error("FSI inlet must belong to fluid");
            inlet_nodes[n]=true;
            const double shape=f.inlet_flow ? inlet_profile(*f.inlet_flow,mesh.nodes[n].position,f.inlet->value) : 1.;
            for(int c=0;c<3;++c) {
                double value=f.inlet->value[c];
                for(int j=0;j<3;++j) value+=f.inlet->gradient[3*c+j]*(mesh.nodes[n].position[j]-f.inlet->origin[j]);
                value*=shape;
                if(!std::isfinite(value)) throw std::runtime_error("Nonfinite FSI inlet value");
                bool zero=interface[n];
                for(const auto& bc:f.domains.fluid_constraints)
                    if(has(bc.tag)&&std::find(bc.components.begin(),bc.components.end(),c)!=bc.components.end()) zero=true;
                if(zero&&std::abs(value)>1e-12) throw std::runtime_error("FSI inlet conflicts with homogeneous/interface constraint");
                inlet_values[n][c]=zero?0:value;
            }
        }
    });
    if(f.inlet_flow) {
        double local=0,total=0;
        output_stage(comm,"flow normalization",[&] {
            for(const auto& cell:mesh.cells) if(cell.physical_tag==f.domains.fluid_region)
                for(int skip=0;skip<4;++skip) {
                    Tri3Topology::Nodal<LocalId> nodes,key; int k=0;
                    for(int a=0;a<4;++a) if(a!=skip) nodes[k++]=cell.nodes[a];
                    key=nodes; std::sort(key.begin(),key.end());
                    if(!boundary.count(key)||boundary.at(key)!=f.inlet->tag) continue;
                    Tri3Topology::Nodal<Point> xyz;
                    for(int a=0;a<3;++a) xyz[a]=mesh.nodes[nodes[a]].position;
                    const auto g=triangle_geometry(xyz,mesh.nodes[cell.nodes[skip]].position);
                    double dot=0;
                    for(int c=0;c<3;++c) dot+=g.normal[c]*f.inlet->value[c];
                    if(std::abs(dot+1)>1e-10) throw std::runtime_error("FSI flow inlet direction must oppose the outward normal");
                    for(auto n:nodes) for(int c=0;c<3;++c) local-=g.area*g.normal[c]*inlet_values[n][c]/3;
                }
        });
        MPI_Allreduce(&local,&total,1,MPI_DOUBLE,MPI_SUM,comm);
        if(!(total>0)||!std::isfinite(total)) throw std::runtime_error("FSI flow inlet has zero discrete profile flux; refine inlet mesh");
        for(auto& value:inlet_values) for(auto& c:value) c/=total;
    }
    const auto inlet_scale=[&](double t) {
        const double x=f.inlet&&f.inlet->ramp_time>0?std::clamp(t/f.inlet->ramp_time,0.,1.):1.;
        double scale=x*x*x*(10+x*(-15+6*x));
        if(f.inlet_flow) scale*=f.inlet_flow->value_at(t);
        if(!std::isfinite(scale)) throw std::runtime_error("Nonfinite FSI inlet waveform");
        return scale;
    };
    const auto interface_faces=fsi_interface_faces(comm,mesh,interface,dual?f.domains.fluid_region:0,
        mesh.reference_projection?f.domains.fluid_interface:0);
    const bool mass_history=f.inlet_flow&&f.output_interval>0;
    enum MassFace : unsigned char { interior=0, inward_inlet=1, outward_outlet=2, outward_wall=3 };
    std::vector<std::array<MassFace,4>> mass_faces(mass_history?mesh.cells.size():0);
    std::set<Tri3Topology::Nodal<LocalId>> interface_keys;
    if(mass_history) for(auto face:interface_faces) {std::sort(face.begin(),face.end());interface_keys.insert(face);}
    std::vector<bool> fluid_cell,solid_cell;
    std::vector<FsiElementData> data;
    std::vector<Tet4Geometry> solid_geometry;
    fluid_cell.reserve(mesh.cells.size());
    solid_cell.reserve(mesh.cells.size());
    data.reserve(mesh.cells.size());
    solid_geometry.reserve(mesh.cells.size());
    const std::vector<int> pressure_tags=dual?f.domains.pressure_tags:std::vector<int>{1};
    std::vector<TaggedPressureFace> pressure_faces;
    const auto& supports=domains.wall_supports;
    std::vector<std::size_t> support_offsets;
    std::vector<CellWallSupport> support_faces;
    std::set<int> local_support_tags;
    bool support_on_fluid=false;
    if(!supports.empty()) support_offsets.reserve(mesh.cells.size()+1);
    for(const auto& cell:mesh.cells) {
        const auto element=data.size();
        if(!supports.empty()) support_offsets.push_back(support_faces.size());
        fluid_cell.push_back(!dual||cell.physical_tag==f.domains.fluid_region);
        solid_cell.push_back(Elastic&&(!dual||cell.physical_tag==f.domains.solid_region));
        Tet4Topology::Nodal<Point> reference,solid_xyz;
        for(int a=0;a<Tet4Topology::nodes;++a) {
            reference[a]=mesh.nodes[cell.nodes[a]].position;
            solid_xyz[a]=reference[a]; if(!dual) solid_xyz[a][0]=1+f.thickness*(1-solid_xyz[a][0]);
        }
        auto& e=data.emplace_back(reference);
        // 两网格拥有同一逻辑拓扑；固体位于 [1,1+thickness]，界面逻辑 x=1 共形。
        // x 反射改变定向，交换两个顶点求几何后恢复原局部梯度顺序。
        if(solid_cell.back()) {
            if(!dual) std::swap(solid_xyz[1],solid_xyz[2]);
            auto g=tet4_geometry(solid_xyz); if(!dual) std::swap(g.gradients[1],g.gradients[2]); solid_geometry.push_back(g);
        } else solid_geometry.push_back({});
        for(int skip=0;skip<Tet4Topology::nodes;++skip) {
            Tri3Topology::Nodal<int> face; Tri3Topology::Nodal<LocalId> key; int i=0;
            for(int a=0;a<Tet4Topology::nodes;++a) if(a!=skip) { face[i]=a; key[i++]=cell.nodes[a]; }
            std::sort(key.begin(),key.end());
            const auto boundary_face=boundary.find(key);
            if(mass_history&&fluid_cell.back()&&(boundary_face!=boundary.end()||interface_keys.count(key))) {
                const int tag=boundary_face==boundary.end()?0:boundary_face->second;
                auto& role=mass_faces[element][skip];
                if(f.inlet&&tag==f.inlet->tag) role=inward_inlet;
                else if(std::find(f.domains.pressure_tags.begin(),f.domains.pressure_tags.end(),tag)!=f.domains.pressure_tags.end()) role=outward_outlet;
                else role=outward_wall;
            }
            if(boundary_face==boundary.end()) continue;
            if(!supports.empty()) {
                const auto support=supports.find(boundary_face->second);
                if(support!=supports.end()) {
                    if(!solid_cell.back()) support_on_fluid=true;
                    else {
                        local_support_tags.insert(support->first);
                        Tri3Topology::Nodal<Point> points;
                        for(int a=0;a<Tri3Topology::nodes;++a) points[a]=reference[face[a]];
                        support_faces.push_back({element,{face,triangle_geometry(points,reference[skip]),
                                                            support->second.stiffness,support->second.damping}});
                    }
                }
            }
            if(!fluid_cell.back()) continue;
            const auto tag=std::find(pressure_tags.begin(),pressure_tags.end(),boundary_face->second);
            if(tag==pressure_tags.end()) continue;
            if(!outlet_by_tag.count(*tag)) e.inlet_faces.push_back(face);
            if(f.pressure_face_history)
                pressure_faces.push_back({element,static_cast<std::size_t>(tag-pressure_tags.begin()),skip});
        }
        e.inlet_pressure=f.pressure;
        if(!e.inlet_faces.empty()) e.backflow_stabilization=f.backflow_stabilization;
    }
    if(!supports.empty()) {
        support_offsets.push_back(support_faces.size());
        std::vector<int> local{int(support_on_fluid)};
        for(const auto& support:supports) local.push_back(local_support_tags.count(support.first)?1:0);
        std::vector<int> global(local.size());
        MPI_Allreduce(local.data(),global.data(),static_cast<int>(local.size()),MPI_INT,MPI_MAX,comm);
        if(global[0]||std::find(global.begin()+1,global.end(),0)!=global.end())
            throw std::runtime_error("FSI wall support requires a solid exterior tag on the partition");
    }
    FsiAcceptedState accepted_state(mesh,reduced,f,Elastic,bdf2,alpha);
    auto& accepted=accepted_state.accepted;
    auto& physical=accepted_state.physical;
    auto& solid_d=accepted_state.solid_d;
    auto& outlet_state=accepted_state.outlet_state;
    auto& body=accepted_state.body;
    auto& fluid_rate=accepted_state.fluid_rate;
    auto& mesh_velocity=accepted_state.mesh_velocity;
    auto& mesh_acceleration=accepted_state.mesh_acceleration;
    auto& solid_acceleration=accepted_state.solid_acceleration;
    auto& body_acceleration=accepted_state.body_acceleration;
    auto& alpha_ready=accepted_state.alpha_ready;
    auto& physical_history=accepted_state.physical_history;
    auto& displacement_history=accepted_state.displacement_history;
    auto& body_history=accepted_state.body_history;
    // A zero-ramp inlet is present in the initial physical state as well.
    const double initial_inlet_scale=inlet_scale(0);
    for(std::size_t n=0;n<mesh.nodes.size();++n) if(inlet_nodes[n])
        for(int c=0;c<3;++c) physical[nc*n+c]=initial_inlet_scale*inlet_values[n][c];
    FsiResult result;
    // Diagnostics use local owned cells and current geometry. Surface flux and
    // volume divergence are independently integrated; no global fields gathered.
    const auto local_mass_observation=[&](const std::vector<double>& state) {
        std::array<double,5> local{}; // volume, inward inlet, outward outlet/wall, div(u)
        for(std::size_t e=0;e<mesh.cells.size();++e) if(fluid_cell[e]) {
            const auto& cell=mesh.cells[e];
            Tet4Topology::Nodal<Point> xyz,u;
            for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
                const auto n=cell.nodes[a];
                xyz[a][c]=mesh.nodes[n].position[c]+state[Layout::dof(n,Layout::mesh_offset+c)];
                u[a][c]=state[Layout::dof(n,c)];
            }
            const auto values=fsi_tet_mass_observation(xyz,u);
            local[0]+=values[0];
            local[4]+=values[1];
            for(int skip=0;skip<Tet4Topology::nodes;++skip) {
                const auto role=mass_faces[e][skip];
                if(role!=interior) local[role]+=role==inward_inlet?-values[2+skip]:values[2+skip];
            }
        }
        return local;
    };
    const auto signature=fsi_state_signature(mesh,config,Elastic);
    TimeStepper clock(f.dt,f.steps,config.time_control);
    if(!config.restart.empty()) accepted_state.restore(config,mesh,signature,clock,Elastic);
    if(mesh.reference_projection&&!config.restart.empty())output_stage(comm,"reference projection restart trace",[&] {
        for(const auto& row:mesh.trace_projection)for(int c=0;c<3;++c) {
            double displacement=0,velocity=0;
            for(int a=0;a<3;++a) {
                displacement+=row.weights[a]*solid_d[3*row.masters[a]+c];
                velocity+=row.weights[a]*physical[nc*row.masters[a]+Layout::structure_offset+c];
            }
            const auto close=[](double a,double b){return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=1e-10*std::max({1.,std::abs(a),std::abs(b)});};
            if(!close(displacement,solid_d[3*row.slave+c])||!close(displacement,physical[nc*row.slave+Layout::mesh_offset+c])||
               !close(velocity,physical[nc*row.slave+c])||!close(velocity,physical[nc*row.slave+Layout::structure_offset+c]))
                throw std::runtime_error("Checkpoint violates reference projection kinematics");
        }
    });
    int snapshot_step=-1;
    const auto snapshot=[&] {
        extract_snapshot<Elastic>(mesh,f,alpha,accepted_state,result);
        snapshot_step=clock.step;
    };
    const std::string history_stem=config.output.stem().string()+(config.restart.empty()?"":"_restart"+std::to_string(clock.step));
    const auto history_path=[&](const std::string& suffix) {return config.output.parent_path()/(history_stem+suffix);};
    std::ofstream history;
    std::ofstream pressure_history;
    std::vector<std::pair<double,std::string>> fluid_series,solid_series;
    if(!config.inspect&&(f.output_interval>0||f.pressure_face_history)) output_stage(comm,"history open",[&] {
        if(mesh.rank!=0) return;
        if(!config.output.parent_path().empty()) std::filesystem::create_directories(config.output.parent_path());
        if(f.pressure_face_history) {
            pressure_history.exceptions(std::ios::badbit|std::ios::failbit);
            pressure_history.open(history_path("_pressure_faces.csv"));
            pressure_history<<std::setprecision(17)<<"step,time,accepted_dt,evaluation_time,tag";
            for(const auto* sample:{"stage","endpoint"})
                for(const auto* name:{"area","mean_pressure","mean_normal_traction","outward_flow","prescribed_pressure","pressure_power"})
                    pressure_history<<','<<sample<<'_'<<name;
            pressure_history<<'\n';
        }
        if(f.output_interval==0) return;
        history.exceptions(std::ios::badbit|std::ios::failbit);
        history.open(history_path(".csv")); history<<std::setprecision(17);
        history<<"step,time,accepted_dt,evaluation_time,applied_pressure,endpoint_position,endpoint_velocity,evaluation_fluid_force,evaluation_body_balance,evaluation_interface_power,evaluation_body_power,evaluation_power_balance,snes_iterations,residual,time_order,reference_interface_area,current_interface_area,area_displacement_x,area_displacement_y,area_displacement_z,area_velocity_x,area_velocity_y,area_velocity_z,stage_min_fluid_j,stage_min_solid_j,endpoint_min_fluid_j,endpoint_min_solid_j";
        if(f.inlet_flow) history<<",stage_volume,stage_inlet_flow,stage_outlet_flow,stage_wall_flux,stage_divergence,endpoint_volume,endpoint_inlet_flow,endpoint_outlet_flow,endpoint_wall_flux,endpoint_divergence,volume_secant_rate,stage_mass_residual,secant_mass_residual,target_endpoint_flow";
        if(!supports.empty()) history<<",stage_support_spring_energy,stage_support_dissipation,stage_support_power,endpoint_support_spring_energy,step_support_work";
        for(const auto& outlet:outlets) {
            const auto suffix=outlets.size()==1?std::string{}:"_"+std::to_string(outlet.tag);
            for(const char* key:{"rcr_tag","stage_rcr_flow","stage_rcr_pressure","stage_capacitor_pressure",
                                 "stage_capacitor_rate","endpoint_rcr_flow","endpoint_rcr_pressure","endpoint_capacitor_pressure"})
                history<<','<<key<<suffix;
            if(outlet.distal_pressure_time) history<<",stage_distal_pressure"<<suffix<<",endpoint_distal_pressure"<<suffix;
        }
        history<<'\n';
        history.flush();
    });
    const double plan_start=MPI_Wtime();
    std::vector<PetscInt> coo_rows,coo_columns,residual_rows;
    std::optional<FsiAssemblyPlan> plan_storage;
    output_stage(comm,"assembly plan",[&] {
        plan_storage.emplace(mesh,reduced,dual?&domains:nullptr,coo,cell_blocks,coo_rows,coo_columns,
                             residual_coo?&residual_rows:nullptr);
    });
    const auto& assembly_plan=*plan_storage;
    std::vector<std::size_t> owned_cells,halo_cells,halo_slots;
    if(overlap||(matrix_free&&action_overlap)) for(std::size_t i=0;i<reduced.local.size();++i)
        if(reduced.needs_ghost(i)) halo_slots.push_back(i);
    if(overlap||(matrix_free&&action_overlap)) for(std::size_t e=0;e<mesh.cells.size();++e) {
        // Classification follows reduced trial aliases, not mesh-node owners:
        // interface and rigid-body slots can depend on a different rank.
        const auto active=assembly_plan.cells[e].active;
        bool owned=true;
        for(auto node:mesh.cells[e].nodes)
            for(int c=active.first;c<active.first+active.count;++c)
                if(reduced.needs_ghost(Layout::dof(node,c))) owned=false;
        (owned?owned_cells:halo_cells).push_back(e);
    }
    const double plan_seconds=MPI_Wtime()-plan_start;
    const double system_start=MPI_Wtime();
    char pressure_approximation[32]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_schur_approx",pressure_approximation,sizeof(pressure_approximation),nullptr));
    int pcd_local=std::string(pressure_approximation)=="pcd",pcd_min=0,pcd_max=0;
    MPI_Allreduce(&pcd_local,&pcd_min,1,MPI_INT,MPI_MIN,comm);
    MPI_Allreduce(&pcd_local,&pcd_max,1,MPI_INT,MPI_MAX,comm);
    if(pcd_min!=pcd_max) throw std::runtime_error("PCD auxiliary assembly selection differs between ranks");
    if(pcd_local&&mesh.reference_projection)throw std::runtime_error("Reference projection FSI does not yet support PCD pressure auxiliary operators");
    if(config.inspect) {
        std::uint64_t counts[3]{};
        for(const auto& row:mesh.trace_projection) {
            counts[0]+=static_cast<std::size_t>(row.slave)<mesh.owned_nodes;
            for(int a=0;a<3;++a)counts[1]+=row.weights[a]!=0&&mesh.owners[row.masters[a]]!=mesh.rank;
        }
        if(coo)counts[2]=assembly_plan.coo_entries;
        else for(std::size_t i=0;i<layout.diagonal.size();++i)counts[2]+=layout.diagonal[i]+layout.off_diagonal[i];
        MPI_Allreduce(MPI_IN_PLACE,counts,3,MPI_UINT64_T,MPI_SUM,comm);
        EONSIM_PETSC(PetscPrintf(comm,"reference_projection_plan independent_dofs=%lld owned_trace_rows=%llu remote_stencil_entries=%llu graph_entries=%llu graph_representation=%s state_advanced=0\n",
            static_cast<long long>(layout.global),static_cast<unsigned long long>(counts[0]),static_cast<unsigned long long>(counts[1]),
            static_cast<unsigned long long>(counts[2]),coo?"local_coo_coordinates":"owned_aij_nonzeros"));
        ProblemPlan plan;plan.model="fsi";plan.native_entry="solve_fsi";
        plan.operator_kind=matrix_free?(reduced_pc?"exact_matrix_free_with_reduced_preconditioner":"exact_matrix_free"):"assembled";
        plan.preconditioner=config.solver.pc_recipe.empty()?"native_default":config.solver.pc_recipe;
        plan.time_scheme="backward_euler";plan.restart_supported=true;plan.restart_signature=std::to_string(signature);
        plan.evaluation_time=clock.time;plan.events=config.time_control.events;plan.output=config.output;
        plan.relative_tolerance=config.solver.relative_tolerance;plan.absolute_tolerance=config.solver.absolute_tolerance;
        for(const auto& field:layout.fields)
            plan.fields.push_back({field.first,field.first=="pressure"?"P1":"P1_with_weighted_trace",field.first=="pressure"?1:3,static_cast<GlobalId>(field.second.size())});
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const bool fluid=node_in_region(mesh,n,domains.fluid_region),solid=node_in_region(mesh,n,domains.solid_region);
            for(int c=0;c<nc;++c)if((fluid&&c<Layout::structure_offset)||(solid&&c>=Layout::structure_offset)) {
                const auto slot=nc*n+c;
                plan.owned_constraints+=reduced.weighted_slots[slot]||reduced.global[slot]<0;
            }
        }
        if(coo) {
            std::vector<FormSupport> forms;
            for(std::size_t i=0;i<coo_rows.size();++i) {
                if(forms.empty()||forms.back().rows.front()!=coo_rows[i])forms.push_back({{coo_rows[i]}, {}});
                forms.back().columns.push_back(coo_columns[i]);
            }
            const auto graph=build_form_graph(comm,layout,forms);
            for(std::size_t i=0;i<graph.diagonal.size();++i)plan.owned_graph_entries+=graph.diagonal[i]+graph.off_diagonal[i];
        } else for(std::size_t i=0;i<layout.diagonal.size();++i)plan.owned_graph_entries+=layout.diagonal[i]+layout.off_diagonal[i];
        (void)fsi_pressure(f,clock.time);
        emit_problem_plan(comm,mesh,plan);
        result.current_mesh=mesh;
        return result;
    }
    std::unique_ptr<FsiPressureOperators> pressure_operators;
    if(pcd_local) pressure_operators=std::make_unique<FsiPressureOperators>(comm,mesh,reduced,fluid_cell,pressure_tags,
        f.inlet?std::vector<int>{f.inlet->tag}:std::vector<int>{});
    NonlinearSystem system(comm,layout,std::move(reduced.jacobian_pattern));
    if(coo) system.set_jacobian_coo(coo_rows,coo_columns);
    if(residual_coo) system.set_residual_coo(residual_rows);
    // PETSc owns the communication/summation plan; coordinate copies are setup-only.
    std::vector<PetscInt>().swap(coo_rows); std::vector<PetscInt>().swap(coo_columns);
    std::vector<PetscInt>().swap(residual_rows);
    const double system_seconds=MPI_Wtime()-system_start;
    if(assembly_report) {
        EONSIM_PETSC(PetscPrintf(comm,"fsi_preconditioner reduced=%d stores_full_jacobian=%d\n",int(reduced_pc),int(!reduced_pc)));
        unsigned long long local_overlap[]{static_cast<unsigned long long>(owned_cells.size()),
            static_cast<unsigned long long>(halo_cells.size())},total_overlap[2]{};
        MPI_Reduce(local_overlap,total_overlap,2,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        EONSIM_PETSC(PetscPrintf(comm,"fsi_overlap_plan enabled=%d owned_cells=%llu halo_cells=%llu\n",
            int(overlap),total_overlap[0],total_overlap[1]));
        const double local_times[]{pattern_seconds,plan_seconds,system_seconds,pattern_seconds+plan_seconds+system_seconds};
        double times[4]{};
        MPI_Reduce(local_times,times,4,MPI_DOUBLE,MPI_MAX,0,comm);
        const unsigned long long local_counts[]{static_cast<unsigned long long>(mesh.cells.size()),
            static_cast<unsigned long long>(assembly_plan.interface_cells.size()),
            static_cast<unsigned long long>(assembly_plan.coo_entries),
            coo?static_cast<unsigned long long>((assembly_plan.coo_entries+layout.owned)*sizeof(PetscScalar)):0};
        unsigned long long counts[4]{},max_value_bytes=0;
        MPI_Reduce(local_counts,counts,4,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        MPI_Reduce(local_counts+3,&max_value_bytes,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,0,comm);
        EONSIM_PETSC(PetscPrintf(comm,"fsi_assembly_plan coo=%d cells=%llu interface_cells=%llu coo_entries=%llu coo_value_bytes=%llu coo_value_bytes_max=%llu pattern_seconds=%.9g plan_seconds=%.9g system_seconds=%.9g setup_seconds=%.9g\n",
            int(coo),counts[0],counts[1],counts[2],counts[3],max_value_bytes,times[0],times[1],times[2],times[3]));
    }
    const FsiExecutionOptions execution{finite_difference,coo,residual_coo,matrix_free,reduced_pc,
        partial_assembly,action_simd,threads,batch_failure,failure_name};
    FsiAssemblyWorkspace workspace(comm,mesh,reduced,fluid_cell,solid_cell,assembly_plan,execution,assembly_report);
    std::optional<double> accepted_mass_volume;
    PetscBool step_timing=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_step_timing",&step_timing,nullptr));
    const bool time_rank_zero=step_timing&&mesh.rank==0;
    const auto phase_clock=[&] { return time_rank_zero?MPI_Wtime():0.; };
    const double loop_start=phase_clock();
    double last_accept=loop_start;
    std::vector<FsiStepMeshElasticity> step_mesh;
    // Attempt-local values keep their storage across retries. The assembler's
    // full-state buffer also holds the converged stage through diagnostics.
    std::vector<double> effective_physical,effective_d;
    std::vector<double> alpha_endpoint(alpha?physical.size():0),alpha_reduced(alpha?accepted.size():0);
    std::vector<double> next_solid(Elastic?solid_d.size():0);
    std::vector<double> next_fluid_rate(fluid_rate.size()),next_mesh_velocity(mesh_velocity.size()),
        next_mesh_acceleration(mesh_acceleration.size()),next_solid_acceleration(solid_acceleration.size());
    int prepared_mesh_step=0;
    while(clock.active(config.stop_after)) {
        const double attempt_start=phase_clock();
        if(bdf2&&physical_history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*physical_history.previous_dt);
        const int step=clock.step+1; const double dt=clock.dt(),time=clock.time+dt;
        const auto derivative=time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,physical_history.previous_dt);
        const bool alpha_step=alpha&&alpha_ready;
        const double rho=config.time_integration.rho_infinity;
        const AlphaStep fluid_map(dt,rho,false),interior_mesh_map(dt,rho,true);
        const auto solid_map=f.svfsi_time_integration?AlphaStep::svfsi_wall(dt,rho):interior_mesh_map;
        const double af=alpha_step?fluid_map.p.alpha_f:1;
        const double evaluation_time=clock.time+af*dt;
        const double endpoint_inlet_scale=inlet_scale(time);
        const double stage_inlet_scale=(1-af)*inlet_scale(clock.time)+af*endpoint_inlet_scale;
        const double pressure=fsi_pressure(f,evaluation_time);
        const double integration_dt=alpha_step?fluid_map.effective_dt():derivative.effective_dt;
        const double stabilization_dt=f.stabilization_time_scale.value_or(f.regular_tet_stabilization?dt:integration_dt);
        const double solid_dt=alpha_step?solid_map.effective_dt():derivative.effective_dt;
        const double mesh_dt=alpha_step?solid_map.displacement_dt():derivative.effective_dt;
        const double interior_mesh_dt=alpha_step?interior_mesh_map.displacement_dt():derivative.effective_dt;
        const auto outlet_stages=rcr_stages(outlets,outlet_state,alpha_step,fluid_map,derivative,integration_dt,evaluation_time);
        const bool bdf_history=derivative.order==2;
        if(bdf_history) {
            physical_history.reference_into(physical,derivative,effective_physical);
            if constexpr(Elastic) displacement_history.reference_into(solid_d,derivative,effective_d);
        }
        if(alpha_step) {
            effective_physical.resize(physical.size());
            if constexpr(Elastic) effective_d.resize(solid_d.size());
            for(std::size_t n=0;n<mesh.nodes.size();++n) {
                const auto pressure_slot=Layout::dof(n,Layout::pressure);
                effective_physical[pressure_slot]=physical[pressure_slot];
                const auto& grid_map=interface[n]?solid_map:interior_mesh_map;
                for(int c=0;c<Space3::dimension;++c) {
                    const auto vector=Tet4Vector::dof(n,c),flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
                    effective_physical[flow]=fluid_map.reference(physical[flow],fluid_rate[vector]);
                    effective_physical[grid]=grid_map.displacement_reference(physical[grid],mesh_velocity[vector],mesh_acceleration[vector]);
                    if constexpr(Elastic) {
                        const auto structure=Layout::dof(n,Layout::structure_offset+c);
                        effective_physical[structure]=solid_map.reference(physical[structure],solid_acceleration[vector]);
                        effective_d[vector]=solid_map.displacement_reference(solid_d[vector],physical[structure],solid_acceleration[vector]);
                    }
                }
            }
        }
        const auto& reference_physical=bdf_history||alpha_step?effective_physical:physical;
        const auto& reference_d=Elastic&&(bdf_history||alpha_step)?effective_d:solid_d;
        RigidState reference_body=body;
        if(bdf2) {
            const auto state=body_history.reference({body.position,body.velocity},derivative);
            reference_body={state[0],state[1]};
        }
        if(alpha_step) reference_body={solid_map.displacement_reference(body.position,body.velocity,body_acceleration),solid_map.reference(body.velocity,body_acceleration)};
        FsiStepAssembly<Elastic> assembly{mesh,reduced,f,fluid_cell,solid_cell,data,solid_geometry,
            support_offsets,support_faces,assembly_plan,cell_blocks,halo_slots,inlet_values,inlet_nodes,
            reference_d,reference_physical,reference_body,outlet_stages,stage_inlet_scale,mesh_dt,solid_dt,
            execution,system,workspace};
        try {
        if(coupled_mesh&&prepared_mesh_step!=step) {
            output_stage(comm,"accepted mesh elasticity setup",[&] {
                if(step_mesh.empty()) step_mesh.reserve(std::count(fluid_cell.begin(),fluid_cell.end(),true));
                step_mesh.clear();
                for(std::size_t e=0;e<data.size();++e) {
                    if(!fluid_cell[e]) continue;
                    Tet4Vector::State<double> accepted_displacement;
                    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
                        accepted_displacement[Tet4Vector::dof(a,c)]=physical[Layout::dof(mesh.cells[e].nodes[a],Layout::mesh_offset+c)];
                    step_mesh.emplace_back(data[e].reference,accepted_displacement,*f.mesh_elasticity_poisson);
                    data[e].step_mesh_elasticity=&step_mesh.back();
                }
            });
            prepared_mesh_step=step;
        }
        for(std::size_t e=0;e<data.size();++e) {
            if(!fluid_cell[e]) continue;
            for(int a=0;a<Tet4Topology::nodes;++a) {
                const auto n=mesh.cells[e].nodes[a];
                data[e].node_mesh_dt[a]=interface[n]?mesh_dt:interior_mesh_dt;
                for(int c=0;c<Tet4Flow::components;++c) data[e].previous_fluid[Tet4Flow::components*a+c]=reference_physical[nc*n+c];
                for(int c=0;c<Space3::dimension;++c) data[e].previous_mesh[a][c]=reference_physical[Layout::dof(n,Layout::mesh_offset+c)];
            }
            data[e].fluid={f.density,f.viscosity,integration_dt,0.,true,f.grad_div_viscosity};
            if(f.regular_tet_stabilization) {
                data[e].regular_metric_dt=stabilization_dt;
            } else if(f.stabilization_tau) {
                data[e].fluid.tau=*f.stabilization_tau;
            } else {
                double speed2=0;
                for(auto n:mesh.cells[e].nodes) for(int c=0;c<Space3::dimension;++c)
                    speed2+=physical[nc*n+c]*physical[nc*n+c]*Tet4Topology::mean_weight;
                const double h=std::cbrt(Tet4Topology::jacobian_scale*data[e].reference_geometry.volume);
                data[e].fluid.tau=1/std::sqrt(4*f.density*f.density/(stabilization_dt*stabilization_dt)
                    +4*f.density*f.density*speed2/(h*h)+16*f.viscosity*f.viscosity/(h*h*h*h));
            }
            data[e].mesh_dt=mesh_dt;
            data[e].inlet_pressure=pressure;
        }
        // 相同局部残量同时用于 SNES 装配和收敛后界面力检查。
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
            assembly.assemble_phase(x,r,j,nullptr,false);
        };
        NonlinearAssemblyPhases phases;
        phases.step=step;
        phases.attempt=clock.retries+1;
        phases.prediction_context=std::array<double,5>{double(derivative.order),derivative.older_weight,
            double(alpha_step),interior_mesh_dt,stage_inlet_scale};
        phases.preconditioner_context={dt,integration_dt,solid_dt,mesh_dt,stabilization_dt,af};
        workspace.prepared_action_cells=workspace.cached_action_cells=workspace.simd_action_batches=0;
        workspace.action_ready=false;
        if(matrix_free) phases.prepare_jacobian_action=[&](const std::vector<double>& x) {
            assembly.prepare_action(x);
        };
        if(matrix_free) {
            phases.jacobian_action=[&](const std::vector<double>&,const std::vector<double>& direction,Vec result) {
                assembly.action_phase(direction,result,nullptr,false);
            };
            if(action_overlap) {
                phases.jacobian_action_owned=[&](const std::vector<double>&,const std::vector<double>& direction,Vec result) {
                    assembly.action_phase(direction,result,&owned_cells,true);
                };
                phases.jacobian_action_halo=[&](const std::vector<double>&,const std::vector<double>& direction,Vec result) {
                    assembly.action_phase(direction,result,&halo_cells,false);
                };
            }
        }
        if(pressure_operators) phases.after_jacobian=[&](const std::vector<double>& x,Mat jacobian) {
            // Successful physical assembly has completed all halo exchanges.
            // Reconstruct the same stage state, including interface aliases and
            // nonzero inlet lifting, before publishing auxiliary operators.
            assembly.expand_into(x,workspace.assembly_state);
            pressure_operators->update(workspace.assembly_state,data,jacobian);
        };
        if(overlap) {
            phases.owned=[&](const std::vector<double>& x,Vec r,Mat j) {
                assembly.assemble_phase(x,r,j,&owned_cells,true);
            };
            phases.halo=[&](const std::vector<double>& x,Vec r,Mat j) {
                assembly.assemble_phase(x,r,j,&halo_cells,false);
            };
        }
        const double solve_start=phase_clock();
        auto solved=system.solve(config.solver,accepted,{}, {},assemble,phases);
        const double solve_end=phase_clock();
        if(verify_projection_action) {
            for(const std::string field:{"all","velocity","pressure","mesh","structure","interface"}) {
                const auto errors=assembly.verify_projected_action(comm,solved.values,field);
                EONSIM_PETSC(PetscPrintf(comm,"reference_projection_action field=%s norm=%.17g assembled_relative=%.17g central_relative=%.17g\n",
                    field.c_str(),errors[0],errors[1],errors[2]));
            }
        }
        if(matrix_free&&assembly_report) {
            unsigned long long cache_bytes=workspace.fluid_action_cache.capacity()*sizeof(FsiElementLinearization)+workspace.solid_action_cache.capacity()*sizeof(SolidElementLinearization);
            for(const auto& cache:workspace.fluid_action_cache) {
                cache_bytes+=cache.faces.capacity()*sizeof(FsiElementLinearization::Face);
                for(const auto& face:cache.faces)
                    cache_bytes+=face.backflow.capacity()*sizeof(FsiElementLinearization::BackflowPoint);
            }
            const unsigned long long local_counts[]{workspace.prepared_action_cells,workspace.cached_action_cells,workspace.simd_action_batches,
                static_cast<unsigned long long>(owned_cells.size()),static_cast<unsigned long long>(halo_cells.size()),cache_bytes};
            unsigned long long global_counts[6]{};
            MPI_Reduce(local_counts,global_counts,6,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
            EONSIM_PETSC(PetscPrintf(comm,"fsi_action_report partial_assembly=%d simd=%d overlap=%d prepared_cells=%llu cached_actions=%llu simd_batches=%llu owned_cells=%llu halo_cells=%llu cache_bytes=%llu\n",
                int(partial_assembly),int(action_simd),int(action_overlap),global_counts[0],global_counts[1],global_counts[2],global_counts[3],global_counts[4],global_counts[5]));
        }
        assembly.expand_into(solved.values,workspace.assembly_state);
        const auto& next=workspace.assembly_state;
        double local[4]{},global[4]{};
        const bool audit_power=power_audit_step==-1||power_audit_step==step;
        std::vector<PowerOperands> power_terms;
        if(audit_power) output_stage(comm,"power audit allocation",[&] {
            // Reserve before the replay so allocation failures propagate collectively.
            auto capacity=assembly_plan.interface_cells.size()*Tet4Topology::nodes*Space3::dimension;
            for(const auto& port:reduced.outlets)
                capacity+=port.flux_weights.size()+Tri3Topology::nodes*port.moving_faces.size();
            power_terms.reserve(capacity);
        });
        measured(workspace.events.force_replay,[&] {
            std::vector<double> r,j;
            r.reserve(Layout::dofs);
            for(const auto e:assembly_plan.interface_cells) {
                assembly.local_residual(e,next,false,{0,nc},r,j,workspace.unmeasured);
                if(mesh.reference_projection) {
                    for(int a=0;a<Tet4Topology::nodes;++a) {
                        const auto n=mesh.cells[e].nodes[a];if(!interface[n])continue;
                        if(fluid_cell[e]) {
                            local[0]-=r[nc*a];
                            reduced.slot(nc*n,1.).test([&](PetscInt,double w){local[1]+=w*r[nc*a];});
                            for(int c=0;c<3;++c)local[2]-=r[nc*a+c]*next[nc*n+c];
                        }
                        if(solid_cell[e]) {
                            reduced.slot(nc*n+Layout::structure_offset,1.).test([&](PetscInt,double w){local[1]+=w*r[nc*a+Layout::structure_offset];});
                            for(int c=0;c<3;++c)local[3]+=r[nc*a+Layout::structure_offset+c]*next[nc*n+Layout::structure_offset+c];
                        }
                    }
                    continue;
                }
                for(int a=0;a<Tet4Topology::nodes;++a) if(interface[mesh.cells[e].nodes[a]]) {
                    local[0]-=r[nc*a];
                    if(Elastic&&reduced.global[Layout::dof(mesh.cells[e].nodes[a],Layout::structure_offset)]>=0)
                        local[1]+=r[nc*a]+r[Layout::dof(a,Layout::structure_offset)];
                    for(int c=0;c<Space3::dimension;++c) {
                        const auto n=mesh.cells[e].nodes[a];
                        const double velocity=next[Layout::dof(n,c)];
                        local[2]-=r[Layout::dof(a,c)]*velocity;
                        if(Elastic) local[3]+=r[Layout::dof(a,Layout::structure_offset+c)]*velocity;
                        if(audit_power) power_terms.push_back({mesh.cells[e].global_id,mesh.nodes[n].global_id,c,false,
                            velocity,r[Layout::dof(a,c)],r[Layout::dof(a,Layout::structure_offset+c)]});
                    }
                }
            }
        });
        for(const auto& port:reduced.outlets)
            outlet_weights(port,next,nc,[&](std::size_t slot,double weight) {
                if(!interface[slot/nc]) return;
                const double force=weight*solved.values[port.local];
                if(slot%nc==0) local[0]-=force;
                local[2]-=force*next[slot];
                if(audit_power) power_terms.push_back({port.pressure,mesh.nodes[slot/nc].global_id,
                    static_cast<int>(slot%nc),true,next[slot],force,0.});
            });
        MPI_Allreduce(local,global,4,MPI_DOUBLE,MPI_SUM,comm);
        result.fluid_force=global[0];
        // BE and BDF2 solve directly for the endpoint. A distinct endpoint is
        // needed only on a generalized-alpha stage, including for pressure output.
        auto& next_physical=alpha_step?alpha_endpoint:workspace.assembly_state;
        auto& next_reduced=alpha_step?alpha_reduced:solved.values;
        double next_body_acceleration=body_acceleration;
        RigidState next_body=body;
        if(alpha_step) {
            for(std::size_t i=0;i<next_physical.size();++i) next_physical[i]=fluid_map.endpoint(physical[i],next[i]);
            for(std::size_t i=0;i<next_reduced.size();++i) next_reduced[i]=fluid_map.endpoint(accepted[i],solved.values[i]);
        }
        for(std::size_t n=0;n<mesh.nodes.size();++n) for(int c=0;c<Space3::dimension;++c) {
            const auto vector=Tet4Vector::dof(n,c),flow=Layout::dof(n,c),grid=Layout::dof(n,Layout::mesh_offset+c);
            if(Elastic) {
                const auto structure=Layout::dof(n,Layout::structure_offset+c);
                const double stage_d=reference_d[vector]+mesh_dt*next[structure];
                next_solid[vector]=alpha_step?solid_map.endpoint(solid_d[vector],stage_d):stage_d;
                if(alpha) next_solid_acceleration[vector]=alpha_step?solid_map.endpoint_rate(physical[structure],solid_acceleration[vector],next[structure]):(next[structure]-physical[structure])/dt;
            }
            if(alpha) {
                next_fluid_rate[vector]=alpha_step?fluid_map.endpoint_rate(physical[flow],fluid_rate[vector],next[flow]):(next[flow]-physical[flow])/dt;
                // The shared trace is already a velocity unknown. Recovering it
                // by subtracting two displacements loses digits on small retries.
                const double stage_w=interface[n]?
                    (Elastic?next[Layout::dof(n,Layout::structure_offset+c)]:(c==0?solved.values[reduced.body_local]:0)):
                    (next[grid]-reference_physical[grid])/interior_mesh_dt;
                const auto& grid_map=interface[n]?solid_map:interior_mesh_map;
                next_mesh_velocity[vector]=alpha_step?grid_map.endpoint(mesh_velocity[vector],stage_w):stage_w;
                next_mesh_acceleration[vector]=alpha_step?grid_map.endpoint_rate(mesh_velocity[vector],mesh_acceleration[vector],stage_w):(stage_w-mesh_velocity[vector])/dt;
            }
        }
        if(!Elastic) {
            const double v=solved.values[reduced.body_local],position=reference_body.position+mesh_dt*v;
            result.balance=rigid_residual({f.mass,f.damping,f.stiffness},reference_body,solid_dt,v,result.fluid_force,mesh_dt);
            next_body={alpha_step?solid_map.endpoint(body.position,position):position,alpha_step?solid_map.endpoint(body.velocity,v):v};
            if(alpha) next_body_acceleration=alpha_step?solid_map.endpoint_rate(body.velocity,body_acceleration,v):(v-body.velocity)/dt;
        }
        // Both stage and extrapolated endpoint must be valid before any history commit.
        double quality[4]; std::fill(std::begin(quality),std::end(quality),std::numeric_limits<double>::infinity());
        int invalid=0,any_invalid=0; bool checking_endpoint=false;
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
        } catch(const StepRejected&) {invalid=checking_endpoint?2:1;}
        MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,comm);
        if(any_invalid) throw StepRejected(any_invalid==2?"Invalid FSI endpoint geometry":"Invalid FSI stage geometry");
        if(!Elastic) quality[1]=quality[3]=1;
        double min_quality[4]; MPI_Allreduce(quality,min_quality,4,MPI_DOUBLE,MPI_MIN,comm);
        double local_surface[8]{},surface[8]{};
        output_stage(comm,"interface observation",[&] {
            for(const auto& face:interface_faces) {
                Tri3Topology::Nodal<Point> ref,current,displacement,velocity;
                for(int a=0;a<3;++a) for(int c=0;c<3;++c) {
                    const auto n=face[a]; ref[a][c]=mesh.nodes[n].position[c];
                    displacement[a][c]=next_physical[Layout::dof(n,Layout::mesh_offset+c)];
                    velocity[a][c]=next_physical[Layout::dof(n,c)]; current[a][c]=ref[a][c]+displacement[a][c];
                }
                const auto obs=fsi_surface_observation(ref,current,displacement,velocity);
                for(int i=0;i<8;++i) local_surface[i]+=obs[i];
            }
        });
        MPI_Allreduce(local_surface,surface,8,MPI_DOUBLE,MPI_SUM,comm);
        if(!(surface[0]>0)) throw std::runtime_error("Empty FSI observation interface");
        for(int i=2;i<8;++i) surface[i]/=surface[0];
        if(Elastic) {
            result.balance=global[1];
            if(mesh.reference_projection) {
                result.position=surface[2];
                result.velocity=surface[5];
            } else {
                double average[3]{},sum[3]{};
                for(std::size_t n=0;n<mesh.owned_nodes;++n) if(interface[n]) {
                    average[0]+=next_solid[Tet4Vector::components*n];
                    average[1]+=next_physical[Layout::dof(n,Layout::structure_offset)];
                    average[2]+=1;
                }
                MPI_Allreduce(average,sum,3,MPI_DOUBLE,MPI_SUM,comm);
                result.position=sum[0]/sum[2];
                result.velocity=sum[1]/sum[2];
            }
        } else {
            result.position=next_body.position; result.velocity=next_body.velocity;
        }
        std::array<double,5> stage_mass{},endpoint_mass{};
        double old_volume=0;
        auto rcr_trial=evaluate_rcr_trial(comm,reduced,f,outlet_state,outlet_stages,solved.values,
            next,next_physical,next_reduced,alpha_step,fluid_map,dt,moving_port);
        auto& outlet_flow=rcr_trial.flow;
        auto& port_values=rcr_trial.observations;
        auto& next_outlet_state=rcr_trial.state;
        if(mass_history) measured(workspace.events.mass_observe,[&] {
            // Reduce both observed states together. Restart from the physical
            // checkpoint and reuse an endpoint only after the step is accepted.
            std::array<double,11> values{};
            output_stage(comm,"mass observation",[&] {
                const auto stage=local_mass_observation(next);
                std::copy(stage.begin(),stage.end(),values.begin());
                if(alpha_step) {
                    const auto endpoint=local_mass_observation(next_physical);
                    std::copy(endpoint.begin(),endpoint.end(),values.begin()+5);
                }
                if(!accepted_mass_volume) values[10]=local_mass_observation(physical)[0];
            });
            MPI_Allreduce(MPI_IN_PLACE,values.data(),static_cast<int>(values.size()),MPI_DOUBLE,MPI_SUM,comm);
            std::copy_n(values.begin(),5,stage_mass.begin());
            if(alpha_step) std::copy_n(values.begin()+5,5,endpoint_mass.begin());
            else endpoint_mass=stage_mass;
            old_volume=accepted_mass_volume.value_or(values[10]);
        });
        std::array<double,5> support_history{};
        if(!supports.empty()&&f.output_interval>0) {
            std::array<double,5> local_work{};
            for(const auto& face:support_faces) {
                const auto stage=observe_wall_support<Layout>(mesh,face,reference_d,next,mesh_dt);
                const auto old=observe_wall_support<Layout>(mesh,face,solid_d,physical,0);
                const auto end=observe_wall_support<Layout>(mesh,face,next_solid,next_physical,0);
                local_work[0]+=stage.spring_energy;
                local_work[1]+=stage.dissipation;
                local_work[2]+=stage.power_on_wall;
                local_work[3]+=end.spring_energy;
                local_work[4]+=old.spring_energy-end.spring_energy-dt*stage.dissipation;
            }
            MPI_Allreduce(local_work.data(),support_history.data(),5,MPI_DOUBLE,MPI_SUM,comm);
            for(double value:support_history) if(!std::isfinite(value))
                throw std::runtime_error("Nonfinite FSI wall support history");
        }
        const double body_power=Elastic?global[3]:(result.balance+result.fluid_force)*solved.values[reduced.body_local];
        if(bdf2) { physical_history.commit(physical,dt); displacement_history.commit(solid_d,dt); body_history.commit({body.position,body.velocity},dt); }
        accepted.swap(next_reduced);
        physical.swap(next_physical);
        if constexpr(Elastic) solid_d.swap(next_solid);
        body=next_body;
        outlet_state=std::move(next_outlet_state);
        if(alpha) {
            fluid_rate.swap(next_fluid_rate);
            mesh_velocity.swap(next_mesh_velocity);
            mesh_acceleration.swap(next_mesh_acceleration);
            solid_acceleration.swap(next_solid_acceleration);
            body_acceleration=next_body_acceleration;
            alpha_ready=true;
        }
        clock.accept();
        if(mass_history) accepted_mass_volume=endpoint_mass[0];
        if(bdf2&&clock.at_event()) physical_history.previous_dt=displacement_history.previous_dt=body_history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        const double commit_end=phase_clock();
        if(!config.checkpoint.empty()&&(step%f.checkpoint_interval==0||!clock.active(config.stop_after)))
            accepted_state.checkpoint(comm,config,mesh,signature,clock,step,Elastic);
        const double checkpoint_end=phase_clock();
        if(audit_power) output_stage(comm,"signed interface power audit",[&] {
            const auto prefix=history_path("_power_step"+std::to_string(step)+"_rank"+std::to_string(mesh.rank));
            write_power_audit(prefix,step,time,dt,evaluation_time,mesh.rank,mesh.ranks,power_terms,local,global);
        });
        const double applied=outlets.size()==1&&pressure_tags.size()==1?port_values.front().stage_pressure:pressure;
        if(f.output_interval>0) {
            if(step%f.output_interval==0||!clock.active(config.stop_after)) {
                output_stage(comm,"snapshot extraction",snapshot);
                const auto path=history_path("_step"+std::to_string(step)+".vtu");
                write_fsi_fields(comm,path,result);
                output_stage(comm,"series publication",[&] {
                    if(mesh.rank!=0) return;
                    fluid_series.emplace_back(time,output_dataset_path(path,mesh.ranks).filename().string());
                    write_output_time_series(history_path(".pvd"),fluid_series);
                    if(Elastic) {
                        const auto solid_path=path.parent_path()/(path.stem().string()+"_solid.vtu");
                        solid_series.emplace_back(time,output_dataset_path(solid_path,mesh.ranks).filename().string());
                        write_output_time_series(history_path("_solid.pvd"),solid_series);
                    }
                });
            }
            output_stage(comm,"history row",[&] {
                if(mesh.rank!=0) return;
                history<<step<<','<<time<<','<<dt<<','<<evaluation_time<<','<<applied<<','<<result.position<<','<<result.velocity<<','
                    <<result.fluid_force<<','<<result.balance<<','<<global[2]<<','<<body_power<<','<<body_power-global[2]<<','
                    <<solved.iterations<<','<<solved.residual_norm<<','<<(alpha_step?2:derivative.order);
                for(double value:surface) history<<','<<value;
                for(double value:min_quality) history<<','<<value;
                if(f.inlet_flow) {
                    for(double v:stage_mass) history<<','<<v;
                    for(double v:endpoint_mass) history<<','<<v;
                    const double rate=(endpoint_mass[0]-old_volume)/dt;
                    history<<','<<rate<<','<<stage_mass[1]-stage_mass[2]-stage_mass[3]
                        <<','<<stage_mass[1]-stage_mass[2]-rate<<','<<endpoint_inlet_scale;
                }
                if(!supports.empty()) for(double value:support_history) history<<','<<value;
                for(std::size_t i=0;i<outlets.size();++i) {
                    const auto& v=port_values[i];
                    history<<','<<outlets[i].tag<<','<<outlet_flow[2*i]<<','<<v.stage_pressure<<','<<v.stage_capacitor
                           <<','<<v.stage_rate<<','<<outlet_flow[2*i+1]<<','<<v.endpoint_pressure<<','<<outlet_state[i].capacitor;
                    if(outlets[i].distal_pressure_time)
                        history<<','<<outlets[i].distal_pressure_at(evaluation_time)<<','<<outlets[i].distal_pressure_at(time);
                }
                history<<'\n';
                history.flush();
            });
        }
        if(f.pressure_face_history) {
            std::vector<std::array<double,2>> loads(pressure_tags.size(),{pressure,fsi_pressure(f,time)});
            for(std::size_t i=0;i<pressure_tags.size();++i) {
                const auto found=outlet_by_tag.find(pressure_tags[i]);
                if(found==outlet_by_tag.end()) continue;
                const auto& port=port_values[found->second];
                loads[i]={port.stage_pressure,port.endpoint_pressure};
            }
            write_pressure_faces<Layout>(comm,mesh,pressure_tags,pressure_faces,alpha_step?next:physical,physical,alpha_step,f.viscosity,
                step,time,dt,evaluation_time,loads,pressure_history);
        }
        const std::string stage=alpha?"stage_":"";
        if(mesh.rank==0) std::cout << std::setprecision(17) << "fsi_step=" << step << " time=" << time << " accepted_dt=" << dt << " evaluation_time=" << evaluation_time << " applied_pressure=" << applied
            << " position=" << result.position << " velocity=" << result.velocity << " " << stage << "fluid_force=" << result.fluid_force
            << " " << stage << "body_balance=" << result.balance << " snes_iterations=" << solved.iterations
            << " " << stage << "interface_power=" << global[2] << " " << stage << "body_power=" << body_power << " " << stage << "power_balance=" << body_power-global[2]
            << " area_displacement_x=" << surface[2] << " area_displacement_y=" << surface[3]
            << " endpoint_min_fluid_j=" << min_quality[2] << " endpoint_min_solid_j=" << min_quality[3]
            << " residual=" << solved.residual_norm << " time_order=" << (alpha_step?2:derivative.order) << '\n';
        if(time_rank_zero) {
            const double now=MPI_Wtime();
            std::cout << "fsi_step_timing step=" << step << " elapsed=" << now-loop_start
                      << " step_seconds=" << now-last_accept
                      << " before_attempt_seconds=" << attempt_start-last_accept
                      << " prepare_seconds=" << solve_start-attempt_start
                      << " nonlinear_seconds=" << solve_end-solve_start
                      << " observe_commit_seconds=" << commit_end-solve_end
                      << " checkpoint_seconds=" << checkpoint_end-commit_end
                      << " output_report_seconds=" << now-checkpoint_end << '\n';
            last_accept=now;
        }
        } catch(const StepRejected& error) {
            clock.reject(error.what());
            if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
        }
    }
    if(f.output_interval>0||f.pressure_face_history) output_stage(comm,"history close",[&] {
        if(history.is_open()) history.close();
        if(pressure_history.is_open()) pressure_history.close();
    });
    if(snapshot_step!=clock.step) output_stage(comm,"final snapshot",snapshot);
    return result;
}
FsiResult solve_fsi(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    return config.fsi.elastic?solve_fsi_impl<true>(comm,mesh,config):solve_fsi_impl<false>(comm,mesh,config);
}
}
