#include "eonsim/fsi.hpp"
#include "eonsim/action_lanes.hpp"
#include "eonsim/solve_progress.hpp"
#include "../core/solve_log.hpp"
#include "fsi/assembly.hpp"
#include "fsi/power_audit.hpp"
#include "fsi/state.hpp"
#include "fsi/periodic_rcr.hpp"
#include "fsi/initial_motion.hpp"
#include "fsi/snapshot.hpp"
#include "fsi_output_stage.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/meshopt_gcl.hpp"
#include "eonsim/fsi_element.hpp"
#include "eonsim/fsi_pressure_operators.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include "eonsim/reduced_layout.hpp"
#include "eonsim/form_graph.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/motion.hpp"
#include "eonsim/meshopt_kernels.hpp"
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
#include <sstream>
#include <limits>
#include <locale>
#include <filesystem>
#include <stdexcept>
#include <exception>
namespace eonsim {
using namespace fsi_detail;
using fsi_output_detail::output_stage;
namespace {
using InitialField=std::vector<std::array<double,5>>;
// Parse once. A rank retains only the rows for its own nodes and their ghosts.
InitialField initial_field(MPI_Comm comm,const MeshPartition& mesh,const FsiConfig& f) {
    if(f.initial_field_file.empty()) return {};
    using Row=std::array<double,8>;
    const auto point=[](const Row& r){return Point{r[0],r[1],r[2]};};
    std::vector<Row> rows;
    InitialField field;
    std::int64_t local=0,count=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n) local+=node_in_region(mesh,n,f.domains.fluid_region);
    collective::check(comm,MPI_Allreduce(&local,&count,1,MPI_INT64_T,MPI_SUM,comm));
    collective::local_stage(comm,"FSI initial field input",[&]{
        if(count<=0||count>std::numeric_limits<int>::max()/8)
            throw std::runtime_error("FSI initial field size out of range");
        field.resize(mesh.nodes.size());
        rows.resize(count);
        if(mesh.rank!=0) return;
        std::ifstream input(f.initial_field_file);
        if(!input) throw std::runtime_error("Cannot open FSI initial field file");
        std::string line;
        std::istringstream row;
        row.imbue(std::locale::classic());
        std::size_t i=0;
        while(std::getline(input,line)) {
            if(line.find_first_not_of(" \t\r")==std::string::npos) continue;
            if(i==rows.size()) throw std::runtime_error("Extra FSI initial field row");
            row.clear(); row.str(line);
            for(auto& x:rows[i]) if(!(row>>x)||!std::isfinite(x))
                throw std::runtime_error("Invalid FSI initial field value");
            if(!(row>>std::ws).eof()||rows[i][7]<0)
                throw std::runtime_error("Invalid FSI initial field profile or trailing column");
            ++i;
        }
        if(input.bad()||i!=rows.size()) throw std::runtime_error("Incomplete FSI initial field");
        std::sort(rows.begin(),rows.end());
        for(i=1;i<rows.size();++i) if(point(rows[i])==point(rows[i-1]))
            throw std::runtime_error("Duplicate FSI initial field coordinate");
    });
    static_assert(sizeof(Row)==8*sizeof(double));
    collective::check(comm,MPI_Bcast(rows.data(),static_cast<int>(8*count),MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"FSI initial field mapping",[&]{
        for(std::size_t n=0;n<field.size();++n) if(node_in_region(mesh,n,f.domains.fluid_region)) {
            const auto& x=mesh.nodes[n].position;
            const auto it=std::lower_bound(rows.begin(),rows.end(),x,
                [&](const Row& r,const Point& p){return point(r)<p;});
            if(it==rows.end()||point(*it)!=x) throw std::runtime_error("Missing FSI initial field coordinate");
            std::copy(it->begin()+3,it->end(),field[n].begin());
        }
    });
    return field;
}

// All Newton solves in an attempt share these inputs. Export only owned nodes and
// cells, using joined-mesh IDs for connectivity (including remote vertices).
// This local stage runs before SNES, so even a rejected solve has its predecessor.
void write_weak_form_inputs(const FsiStepAssembly<true>& assembly,const FsiAcceptedState& state,
    const FsiKinematics& maps,const TimeStepper& clock,std::uint64_t signature,
    const std::map<VolumeFaceKey,int>& boundary,double evaluation_time,
    double pressure,double stabilization_dt) {
    const auto& mesh=assembly.mesh;
    const auto& reduced=assembly.reduced;
    const auto& f=assembly.f;
    if(!maps.alpha_step||stabilization_dt!=maps.dt)
        throw std::runtime_error("Independent weak form requires an alpha stage and physical stabilization dt");
    const int step=clock.step+1,attempt=clock.retries+1;
    const auto prefix=assembly.options.weak_form_prefix+".step-"+std::to_string(step)+
        ".attempt-"+std::to_string(attempt)+".rank-"+std::to_string(mesh.rank)+".";
    // Publish meta last. A partial shard must never look like a completed export.
    const auto write=[&](const char* suffix,const auto& rows) {
        const auto path=prefix+suffix;
        const auto partial=path+".partial";
        if(std::filesystem::exists(path)||std::filesystem::exists(partial))
            throw std::runtime_error("Weak-form evidence already exists for "+path);
        std::ofstream out;
        out.exceptions(std::ios::failbit|std::ios::badbit);
        out.imbue(std::locale::classic());
        out.open(partial);
        out<<std::setprecision(std::numeric_limits<double>::max_digits10);
        rows(out);
        out.close();
        std::filesystem::rename(partial,path);
    };
    write("nodes.csv",[&](std::ostream& out) {
        constexpr int nc=FsiStepAssembly<true>::nc;
        static_assert(nc==10);
        out<<"node,algebra_id,x,y,z,interface";
        for(const char* field:{"free_row","previous"})
            for(int c=0;c<nc;++c) out<<','<<field<<'_'<<c;
        for(const char* field:{"fluid_rate","solid_displacement","solid_acceleration","mesh_velocity","mesh_acceleration"})
            for(int c=0;c<3;++c) out<<','<<field<<'_'<<c;
        out<<'\n';
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            out<<mesh.nodes[n].global_id<<','<<mesh.algebra_ids[n];
            for(double x:mesh.nodes[n].position) out<<','<<x;
            out<<','<<reduced.interface_nodes[n];
            // Trial roots retain the wall aliases. The verifier drops the ALE trace test row.
            for(int c=0;c<nc;++c) out<<','<<reduced.global[nc*n+c];
            for(int c=0;c<nc;++c) out<<','<<state.physical[nc*n+c];
            for(const auto* field:{&state.fluid_rate,&state.solid_d,&state.solid_acceleration,
                                  &state.mesh_velocity,&state.mesh_acceleration})
                for(int c=0;c<3;++c) out<<','<<(*field)[3*n+c];
            out<<'\n';
        }
    });
    write("cells.csv",[&](std::ostream& out) {
        out<<"cell,tag,n0,n1,n2,n3\n";
        for(const auto& cell:mesh.cells) {
            out<<cell.global_id<<','<<cell.physical_tag;
            for(auto n:cell.nodes) out<<','<<mesh.nodes[n].global_id;
            out<<'\n';
        }
    });
    std::size_t face_count=0;
    write("faces.csv",[&](std::ostream& out) {
        out<<"parent,tag,n0,n1,n2\n";
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& cell=mesh.cells[e];
            for(const auto& face:assembly.data[e].inlet_faces) {
                Tri3Topology::Nodal<LocalId> key{};
                for(int a=0;a<3;++a) key[a]=cell.nodes[face[a]];
                std::sort(key.begin(),key.end());
                out<<cell.global_id<<','<<boundary.at(volume_face_key({key.data(),3}));
                for(auto a:face) out<<','<<mesh.nodes[cell.nodes[a]].global_id;
                out<<'\n';
                ++face_count;
            }
        }
    });
    write("meta.csv",[&](std::ostream& out) {
        const auto& rows=reduced.algebra;
        const auto& fluid=maps.fluid_map.p;
        const auto& wall=maps.solid_map.p;
        const auto& ale=maps.interior_mesh_map.p;
        out<<"step,attempt,rank,ranks,previous_step,previous_time,evaluation_time,mesh_fingerprint,state_signature,"
              "owned_nodes,owned_cells,owned_pressure_faces,row_begin,owned_rows,free_rows,fluid_region,solid_region,"
              "dt,alpha_f,alpha_m,gamma,wall_beta_over_gamma,internal_ale_beta_over_gamma,density,viscosity,"
              "solid_density,solid_young,solid_poisson,mesh_young,mesh_poisson,pressure,backflow\n"
           <<step<<','<<attempt<<','<<mesh.rank<<','<<mesh.ranks<<','<<clock.step<<','<<clock.time<<','
           <<evaluation_time<<','<<mesh.fingerprint<<','<<signature<<','<<mesh.owned_nodes<<','<<mesh.cells.size()
           <<','<<face_count<<','<<rows.begin<<','<<rows.owned<<','<<rows.global<<','<<f.domains.fluid_region
           <<','<<f.domains.solid_region<<','<<maps.dt<<','<<fluid.alpha_f<<','<<fluid.alpha_m<<','<<fluid.gamma
           <<','<<wall.beta/wall.gamma<<','<<ale.beta/ale.gamma<<','<<f.density<<','<<f.viscosity<<','<<f.solid_density
           <<','<<f.young<<','<<f.poisson<<",1,"<<*f.mesh_elasticity_poisson<<','<<pressure<<','<<f.backflow_stabilization<<'\n';
    });
}

// A numerical domain failure during local replay must remain retryable on
// every rank. Only the failure path broadcasts the diagnostic and origin.
template<class Work> void trial_observation(MPI_Comm comm,const char* phase,Work&& work) {
    std::exception_ptr error;
    int severity=0;
    try {work();}
    catch(const StepRejected&) {severity=1;error=std::current_exception();}
    catch(...) {severity=2;error=std::current_exception();}
    int worst=0;
    collective::check(comm,MPI_Allreduce(&severity,&worst,1,MPI_INT,MPI_MAX,comm));
    if(!worst) return;
    try {
        output_stage(comm,phase,[&] {if(severity==worst) std::rethrow_exception(error);});
    } catch(const std::runtime_error& failure) {
        if(worst==1) throw StepRejected(failure.what());
        throw;
    }
}
} // namespace
double fsi_pressure(const FsiConfig& config,double time) {
    return config.pressure_time?config.pressure_time->value_at(config.pressure,time):config.pressure;
}
template<bool Elastic>
FsiResult solve_fsi_impl(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
    const FsiStageObserver* observer=nullptr,PetscInt max_dofs=20000,bool history_mode=false,bool local_actions=false,bool recompute=false,
    const std::vector<OwnedYoungCell>* owned_young=nullptr)
{
    // The neutral mesh-transfer identity is configuration-only; it cannot
    // certify a cell-ID material field on another mesh. Imported initial
    // histories are not differentiated by the fixed-schedule observer.
    collective::local_stage(comm,"FSI transfer and derivative compatibility",[&]{
        const bool transfer=config.fsi_transfer_export||!config.fsi_import_state.empty();
        if(mesh.general3d&&observer)
            throw std::runtime_error("FSI stage and history sensitivity observers currently require native Tet4");
        if(transfer&&!config.fsi.initial_field_file.empty())
            throw std::runtime_error("FSI initial field is incompatible with neutral state transfer");
        if(transfer&&(owned_young||!config.fsi.young_groups.empty()))
            throw std::runtime_error("Neutral FSI transfer does not support owned or grouped Young material fields");
        if(observer&&!config.fsi_import_state.empty())
            throw std::runtime_error("FSI derivative observers do not support neutral imported initial histories");
    });
    const auto execution=read_fsi_execution(comm,mesh,config);
    const auto& f=config.fsi;
    const bool coupled_mesh=f.mesh_elasticity_poisson.has_value()||f.mesh_hyperelastic.has_value();
    const auto& outlets=f.domains.rcr_outlets;
    const bool moving_port=std::any_of(outlets.begin(),outlets.end(),[](const auto& outlet){return outlet.moving_plane_axis>=0;});
    collective::local_stage(comm,"FSI closure compatibility",[&]{
        if((f.endpoint_rcr||f.residual_vms)&&(history_mode||execution.weak_form_step))
            throw std::runtime_error("Endpoint RCR and residual VMS do not support history sensitivities or weak-form export");
        if(f.residual_vms&&!f.regular_tet_stabilization)
            throw std::runtime_error("Residual VMS requires a positive metric time step");
        if(f.endpoint_rcr&&(moving_port||outlets.empty()||!f.svfsi_time_integration))
            throw std::runtime_error("Endpoint RCR requires fixed outlets and svfsi_time_integration");
    });
    std::map<int,std::size_t> outlet_by_tag;
    for(std::size_t i=0;i<outlets.size();++i) outlet_by_tag.emplace(outlets[i].tag,i);
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    if(mesh.reference_projection&&(!Elastic||bdf2||alpha))throw std::runtime_error("Reference projection FSI requires elastic backward Euler");
    const bool dual=!f.domains.solid_mesh.empty();
    auto domains=f.domains;
    if(f.inlet) {
        domains.fluid_constraints.push_back({f.inlet->tag,{0,1,2}});
        domains.mesh_constraints.push_back({f.inlet->tag,{0,1,2}});
    }
    const double pattern_start=MPI_Wtime();
    const auto cell_blocks=fsi_blocks(execution.reduced_pc,coupled_mesh);
    auto reduced=dual?make_dual_fsi_layout(comm,mesh,domains,!execution.coo,execution.reduced_pc,coupled_mesh):
        Elastic?make_elastic_fsi_layout(comm,mesh,!execution.coo,execution.reduced_pc,coupled_mesh):
        make_rigid_fsi_layout(comm,mesh,!execution.coo,execution.reduced_pc,coupled_mesh);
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
    using Layout=CoupledComponents<Space3::dimension,Elastic>;
    constexpr int nc=Layout::components;
    const auto& layout=reduced.algebra;
    if(observer&&(execution.finite_difference||layout.global>max_dofs))
        throw std::runtime_error("Stage sensitivity requires exact state tangents and a reduced layout within max_dofs");
    std::map<VolumeFaceKey,int> boundary;
    output_stage(comm,"boundary validation",[&] {
        for(std::size_t i=0;i<exterior_size(mesh);++i) {
            const auto face=exterior_face(mesh,i);
            boundary[volume_face_key(face.nodes)]=face.physical_tag;
            const int tag=face.physical_tag;
            if(!dual&&(tag<1||tag>6)) throw std::runtime_error("FSI requires unit-cube fluid tags 1..6");
            if(!dual) for(auto n:face.nodes) if(std::abs(mesh.nodes[n].position[(tag-1)/2]-(tag-1)%2)>1e-12)
                throw std::runtime_error("FSI reference boundary mismatch");
        }
    });
    const auto& interface=reduced.interface_nodes;
    auto initial=initial_field(comm,mesh,f);
    auto motion=read_motion(comm,mesh,Elastic&&dual&&alpha&&f.svfsi_time_integration&&
        f.inlet&&!f.initial_field_file.empty()&&!observer);
    std::vector<Point> inlet_values(mesh.nodes.size());
    std::vector<bool> inlet_nodes(mesh.nodes.size());
    output_stage(comm,"inlet validation",[&] {
        if(!f.inlet) return;
        for(std::size_t n=0;n<mesh.nodes.size();++n) {
            const auto& tags=mesh.node_boundary_tags[n];
            const auto has=[&](int t){return std::find(tags.begin(),tags.end(),t)!=tags.end();};
            // Moving traces are checked against their solid and ALE histories below.
            if(!initial.empty()) for(int c=0;c<3;++c) if(initial[n][c]!=0.) {
                if(interface[n]&&motion.empty()) throw std::runtime_error("FSI initial field conflicts with stationary interface");
                for(const auto& bc:f.domains.fluid_constraints)
                    if(has(bc.tag)&&std::find(bc.components.begin(),bc.components.end(),c)!=bc.components.end())
                        throw std::runtime_error("FSI initial field conflicts with homogeneous constraint");
            }
            if(!has(f.inlet->tag)) continue;
            if(!node_in_region(mesh,n,f.domains.fluid_region)) throw std::runtime_error("FSI inlet must belong to fluid");
            inlet_nodes[n]=true;
            const double shape=!initial.empty()?initial[n][4]:
                (f.inlet_flow ? inlet_profile(*f.inlet_flow,mesh.nodes[n].position,f.inlet->value) : 1.);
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
            visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
                if(face.physical_tag!=f.inlet->tag)return;
                for(const auto& q:rule) {
                    if(std::abs(volume_dot(q.normal,f.inlet->value)+1)>1.e-10)
                        throw std::runtime_error("FSI flow inlet direction must oppose the outward normal");
                    for(std::size_t a=0;a<face.nodes.size();++a)
                        local-=q.weight*q.value[a]*volume_dot(q.normal,inlet_values[face.nodes[a]]);
                }
            });
        });
        collective::check(comm,MPI_Allreduce(&local,&total,1,MPI_DOUBLE,MPI_SUM,comm));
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
    const auto interface_faces=fsi_interface_surfaces(comm,mesh,interface,dual?f.domains.fluid_region:0,
        mesh.reference_projection?f.domains.fluid_interface:0);
    auto* progress=config.solver.progress;
    const bool log_physics=progress&&progress->physics();
    const bool mass_history=f.inlet_flow&&(f.output_interval>0||log_physics);
    const auto cell_count=volume_size(mesh);
    std::vector<MassFaces> mass_faces(mass_history?cell_count:0);
    std::set<VolumeFaceKey> interface_keys;
    if(mass_history)for(const auto& face:interface_faces)interface_keys.insert(volume_face_key(face));
    std::vector<bool> fluid_cell,solid_cell;
    std::vector<FsiElementData> data;
    std::vector<Tet4Geometry> solid_geometry;
    FsiVolumeStorage volumes;
    fluid_cell.reserve(cell_count);
    solid_cell.reserve(cell_count);
    const auto tet_count=mesh.general3d?std::size_t(volume_counts(mesh)[0]):cell_count;
    data.reserve(tet_count);
    solid_geometry.reserve(tet_count);
    const std::vector<int> pressure_tags=dual?f.domains.pressure_tags:std::vector<int>{1};
    std::vector<TaggedPressureFace> pressure_faces;
    const auto& supports=domains.wall_supports;
    std::vector<std::size_t> support_offsets;
    std::vector<CellWallSupport> support_faces;
    std::set<int> local_support_tags;
    bool support_on_fluid=false;
    if(!supports.empty()) support_offsets.reserve(cell_count+1);
    // The mesh PDE is part of the original monolithic residual, not an
    // additional mesh solve. Its coefficients are fixed on the reference
    // fluid domain and do not depend on Newton iterates.
    const bool weighted_diffusion=f.mesh_diffusion_power||f.mesh_diffusion_tensor;
    const auto mesh_metric=f.mesh_diffusion_tensor.value_or(Space3::Tensor<double>{{1,0,0,0,1,0,0,0,1}});
    double mean_mesh_volume=1;
    if(weighted_diffusion) {
        double local_volume=0;GlobalId count=0;
        output_stage(comm,"mesh diffusion reference volume",[&] {
            for(std::size_t e=0;e<cell_count;++e) {
                const auto cell=volume_cell(mesh,e);
                if(dual&&cell.physical_tag!=f.domains.fluid_region)continue;
                on_volume(cell.nodes.size(),[&](auto tag) {
                    using T=decltype(tag);
                    std::array<Point,T::nodes> x;
                    for(int a=0;a<T::nodes;++a)x[a]=mesh.nodes[cell.nodes[a]].position;
                    local_volume+=make_volume_geometry<T>(x).volume;
                });
                ++count;
            }
        });
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&local_volume,1,MPI_DOUBLE,MPI_SUM,comm));
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT64_T,MPI_SUM,comm));
        if(count<=0||!(local_volume>0)||!std::isfinite(local_volume))
            throw std::runtime_error("Invalid reference fluid volume for mesh diffusion");
        mean_mesh_volume=local_volume/count;
    }
    output_stage(comm,"reference geometry",[&] {
        volumes.reserve(mesh,f);
        for(std::size_t element=0;element<cell_count;++element) {
            const auto cell=volume_cell(mesh,element);
            if(!supports.empty())support_offsets.push_back(support_faces.size());
            fluid_cell.push_back(!dual||cell.physical_tag==f.domains.fluid_region);
            solid_cell.push_back(Elastic&&(!dual||cell.physical_tag==f.domains.solid_region));
            const bool affine=cell.nodes.size()==Tet4Topology::nodes;
            const auto& top=cell_topology3d(cell.nodes.size());
            unsigned traction=0,backflow=0;
            if(affine) {
                if(mesh.general3d)volumes.offsets[element]={data.size(),data.size()};
                Tet4Topology::Nodal<Point> reference,solid_xyz;
                for(int a=0;a<Tet4Topology::nodes;++a) {
                    reference[a]=mesh.nodes[cell.nodes[a]].position;
                    solid_xyz[a]=reference[a]; if(!dual)solid_xyz[a][0]=1+f.thickness*(1-solid_xyz[a][0]);
                }
                if(weighted_diffusion&&fluid_cell.back()) {
                    const auto g=tet4_geometry(reference);
                    const auto weight=std::pow(mean_mesh_volume/g.volume,f.mesh_diffusion_power.value_or(0.));
                    data.emplace_back(reference,mesh_metric,weight);
                } else data.emplace_back(reference);
                if(solid_cell.back()) {
                    if(!dual)std::swap(solid_xyz[1],solid_xyz[2]);
                    auto g=tet4_geometry(solid_xyz);
                    if(!dual)std::swap(g.gradients[1],g.gradients[2]);
                    solid_geometry.push_back(g);
                } else solid_geometry.push_back({});
            }
            for(int face=0;face<top.faces;++face) {
                const auto key=volume_face_key(volume_face(cell,face));
                const auto boundary_face=boundary.find(key);
                if(mass_history&&fluid_cell.back()&&(boundary_face!=boundary.end()||interface_keys.count(key))) {
                    const int tag=boundary_face==boundary.end()?0:boundary_face->second;
                    auto& role=mass_faces[element][face];
                    if(f.inlet&&tag==f.inlet->tag)role=inward_inlet;
                    else if(std::find(pressure_tags.begin(),pressure_tags.end(),tag)!=pressure_tags.end())role=outward_outlet;
                    else role=outward_wall;
                }
                if(boundary_face==boundary.end())continue;
                // Keep the original affine summation order (ascending local vertices).
                Tri3Topology::Nodal<int> tri{};
                if(affine)for(int a=0,i=0;a<4;++a)if(a!=face)tri[i++]=a;
                if(!supports.empty()) {
                    const auto support=supports.find(boundary_face->second);
                    if(support!=supports.end()) {
                        if(!solid_cell.back())support_on_fluid=true;
                        else {
                            local_support_tags.insert(support->first);
                            if(affine) {
                                const auto& reference=data.back().reference;
                                Tri3Topology::Nodal<Point> points;
                                for(int a=0;a<3;++a)points[a]=reference[tri[a]];
                                support_faces.push_back({element,{tri,triangle_geometry(points,reference[face]),
                                    support->second.stiffness,support->second.damping,support->second.normal_only}});
                            } else support_faces.push_back({element,{},
                                std::make_shared<MappedWall>(mesh,cell,face,support->second)});
                        }
                    }
                }
                if(!fluid_cell.back())continue;
                const auto tag=std::find(pressure_tags.begin(),pressure_tags.end(),boundary_face->second);
                if(tag==pressure_tags.end())continue;
                if(!outlet_by_tag.count(*tag)) {
                    if(affine)data.back().inlet_faces.push_back(tri);
                    else traction|=1u<<face;
                } else if(f.backflow_on_rcr&&f.backflow_stabilization>0) {
                    if(affine)data.back().rcr_backflow_faces.push_back(tri);
                    else backflow|=1u<<face;
                }
                if(f.pressure_face_history)
                    pressure_faces.push_back({element,static_cast<std::size_t>(tag-pressure_tags.begin()),face});
            }
            if(affine) {
                auto& d=data.back();
                d.inlet_pressure=f.pressure;
                if(!d.inlet_faces.empty()||!d.rcr_backflow_faces.empty())d.backflow_stabilization=f.backflow_stabilization;
            } else volumes.add(element,mesh,f,fluid_cell.back(),solid_cell.back(),mesh_metric,mean_mesh_volume,
                               execution.high_order,traction,backflow);
        }
    });
    if(!supports.empty()) {
        support_offsets.push_back(support_faces.size());
        std::vector<int> local{int(support_on_fluid)};
        for(const auto& support:supports) local.push_back(local_support_tags.count(support.first)?1:0);
        std::vector<int> global(local.size());
        collective::check(comm,MPI_Allreduce(local.data(),global.data(),static_cast<int>(local.size()),MPI_INT,MPI_MAX,comm));
        if(global[0]||std::find(global.begin()+1,global.end(),0)!=global.end())
            throw std::runtime_error("FSI wall support requires a solid exterior tag on the partition");
    }
    // Validate replicated, bounded configuration BEFORE any nonlinear
    // collective. The local kernel lookup is dense and branch-light.
    // Each specified joined cell must have exactly one owned solid cell.
    std::vector<double> local_young;
    collective::local_stage(comm,"FSI owned material field setup",[&]{
        if(!owned_young)return;
        if(!Elastic||!dual||(observer&&(!history_mode||!local_actions))||!f.young_groups.empty()||execution.weak_form_step!=0)
            throw std::runtime_error("Owned Young field requires dual elastic FSI without replicated groups or weak-form export; observers require history actions");
        std::vector<std::int64_t> ids;
        for(std::size_t e=0;e<cell_count;++e)if(solid_cell[e])ids.push_back(volume_cell(mesh,e).global_id);
        auto values=bind_owned_young(ids,*owned_young);
        local_young.assign(cell_count,f.young);
        std::size_t j=0;
        for(std::size_t e=0;e<cell_count;++e)if(solid_cell[e])local_young[e]=values[j++];
    });
    std::vector<int> young_group;
    std::vector<std::int64_t> group_ids;
    std::vector<int> group_index,local_matches;
    std::vector<double> group_values;
    collective::local_stage(comm,"FSI material basis setup",[&]{
        if(f.young_groups.empty())return;
        if(!Elastic||!dual||f.young_groups.size()>4096||execution.weak_form_step!=0)
            throw std::runtime_error("Young groups require dual elastic FSI; scalar weak-form evidence is unsupported");
        std::map<std::int64_t,int> lookup;
        for(std::size_t i=0;i<f.young_groups.size();++i){
            const auto& g=f.young_groups[i];
            if(!(g.value>0)||!std::isfinite(g.value)||g.cells.empty()||!std::is_sorted(g.cells.begin(),g.cells.end()))
                throw std::runtime_error("Invalid Young group value or cell IDs (must be sorted)");
            g.validate_overrides();
            group_values.insert(group_values.end(),{g.value,g.density.value_or(-1.),
                g.poisson.value_or(-2.),g.law?double(*g.law):-1.});
            for(auto id:g.cells)if(id<0||!lookup.emplace(id,static_cast<int>(i)).second)
                throw std::runtime_error("Negative or duplicate Young group cell ID");
            if(lookup.size()>100000)throw std::runtime_error("Young material basis exceeds 100000 mapped cells");
        }
        young_group.assign(cell_count,-1);
        for(const auto& [id,g]:lookup){group_ids.push_back(id);group_index.push_back(g);}
        local_matches.assign(group_ids.size(),0);
        for(std::size_t e=0;e<cell_count;++e){
            auto it=lookup.find(volume_cell(mesh,e).global_id);
            if(it==lookup.end())continue;
            if(!solid_cell[e])throw std::runtime_error("Young group mapped a non-solid cell");
            young_group[e]=it->second;auto j=std::lower_bound(group_ids.begin(),group_ids.end(),it->first)-group_ids.begin();++local_matches[j];
        }
    });
    int shape[2]{static_cast<int>(group_ids.size()),static_cast<int>(group_values.size())},lo_shape[2],hi_shape[2];
    collective::check(comm,MPI_Allreduce(shape,lo_shape,2,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(shape,hi_shape,2,MPI_INT,MPI_MAX,comm));
    if(!std::equal(lo_shape,lo_shape+2,hi_shape))throw std::runtime_error("Young group configuration shape differs across ranks");
    if(shape[0]){
        std::vector<std::int64_t> min_id,max_id;std::vector<int> min_group,max_group,matches;
        std::vector<double> min_values,max_values;
        collective::local_stage(comm,"FSI material basis agreement scratch",[&]{
            min_id.resize(shape[0]);max_id.resize(shape[0]);min_group.resize(shape[0]);max_group.resize(shape[0]);matches.resize(shape[0]);
            min_values.resize(shape[1]);max_values.resize(shape[1]);
        });
        collective::check(comm,MPI_Allreduce(group_ids.data(),min_id.data(),shape[0],MPI_INT64_T,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(group_ids.data(),max_id.data(),shape[0],MPI_INT64_T,MPI_MAX,comm));
        collective::check(comm,MPI_Allreduce(group_index.data(),min_group.data(),shape[0],MPI_INT,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(group_index.data(),max_group.data(),shape[0],MPI_INT,MPI_MAX,comm));
        collective::check(comm,MPI_Allreduce(group_values.data(),min_values.data(),shape[1],MPI_DOUBLE,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(group_values.data(),max_values.data(),shape[1],MPI_DOUBLE,MPI_MAX,comm));
        collective::check(comm,MPI_Allreduce(local_matches.data(),matches.data(),shape[0],MPI_INT,MPI_SUM,comm));
        if(min_id!=max_id||min_group!=max_group||min_values!=max_values||
            std::any_of(matches.begin(),matches.end(),[](int n){return n!=1;}))
            throw std::runtime_error("Young group basis disagrees across ranks or references missing/duplicate cells");
    }
    FsiAcceptedState accepted_state(mesh,reduced,f,Elastic,bdf2,alpha);
    auto& accepted=accepted_state.accepted;
    auto& physical=accepted_state.physical;
    auto& solid_d=accepted_state.solid_d;
    auto& outlet_state=accepted_state.outlet_state;
    auto& alpha_ready=accepted_state.alpha_ready;
    auto& physical_history=accepted_state.physical_history;
    for(std::size_t n=0;n<initial.size();++n) if(node_in_region(mesh,n,f.domains.fluid_region))
        for(int c=0;c<4;++c) {
            const auto i=nc*n+c;
            physical[i]=initial[n][c];
            const auto j=reduced.local[i];
            if(j>=0) accepted[j]=physical[i];
        }
    // A zero-ramp inlet is present in the initial physical state as well.
    const double initial_inlet_scale=inlet_scale(0);
    for(std::size_t n=0;n<mesh.nodes.size();++n) if(inlet_nodes[n])
        for(int c=0;c<3;++c) physical[nc*n+c]=initial_inlet_scale*inlet_values[n][c];
    if constexpr(Elastic) initialize_motion<Layout>(comm,mesh,f,reduced,motion,accepted_state);
    FsiResult result;
    // Diagnostics use local owned cells and current geometry. Surface flux and
    // volume divergence are independently integrated; no global fields gathered.
    const auto local_mass_observation=[&](const std::vector<double>& state) {
        std::array<double,5> local{}; // volume, inward inlet, outward outlet/wall, div(u)
        for(std::size_t e=0;e<cell_count;++e) if(fluid_cell[e]) {
            const auto cell=volume_cell(mesh,e);
            if(cell.nodes.size()!=4) {
                add_mapped_mass(mesh,cell,nc,state,mass_history?&mass_faces[e]:nullptr,local);
                continue;
            }
            Tet4Topology::Nodal<Point> xyz,u;
            for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
                const auto n=cell.nodes[a];
                xyz[a][c]=mesh.nodes[n].position[c]+state[Layout::dof(n,Layout::mesh_offset+c)];
                u[a][c]=state[Layout::dof(n,c)];
            }
            // Without a prescribed flow, inlet/outlet tags need not identify a
            // complete flux partition. Integrate div(u) on the stage domain.
            if(!mass_history) {
                const auto g=tet4_geometry(xyz);
                for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
                    local[4]+=g.volume*g.gradients[a][c]*u[a][c];
                continue;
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
    auto signature=fsi_state_signature(mesh,config,Elastic);
    if(mesh.general3d&&execution.high_order)
        signature=state_signature(mesh,"fsi_mapped_gauss4_v1",{double(signature>>32),double(signature&0xffffffffULL)});
    if(!f.initial_field_file.empty()) collective::local_stage(comm,"FSI initial field signature",[&]{
        std::vector<double> values{double(signature>>32),double(signature&0xffffffffULL)};
        values.reserve(2+5*initial.size());
        for(const auto& row:initial) values.insert(values.end(),row.begin(),row.end());
        signature=state_signature(mesh,"fsi_initial_field_v1",values);
        InitialField{}.swap(initial);
    });
    if(!motion.empty())collective::local_stage(comm,"FSI initial motion signature",[&]{
        std::vector<double> values{double(signature>>32),double(signature&0xffffffffULL)};
        for(const auto& row:motion) values.insert(values.end(),row.begin(),row.end());
        signature=state_signature(mesh,"fsi_initial_motion_v1",values);
        MotionField{}.swap(motion);
    });
    if(owned_young)collective::local_stage(comm,"FSI owned material checkpoint signature",[&]{
        // Existing native checkpoint hashes are per-partition. Canonical
        // mesh order preserves caller-row permutation invariance and binds
        // all local material values to their exact joined cell IDs.
        std::vector<double> values{double(signature>>32),double(signature&0xffffffffULL)};
        for(std::size_t e=0;e<cell_count;++e)if(solid_cell[e]){
            const auto id=static_cast<std::uint64_t>(volume_cell(mesh,e).global_id);
            values.insert(values.end(),{double(id>>32),double(id&0xffffffffULL),local_young[e]});
        }
        signature=state_signature(mesh,"fsi_owned_young_v1",values);
    });
    TimeStepper clock(f.dt,f.steps,config.time_control);
    if(!config.fsi_import_state.empty()) {
        accepted_state.import_transfer(comm,config,mesh,reduced,clock,inlet_nodes,inlet_values,inlet_scale);
    }
    if(!config.restart.empty()) {
        output_stage(comm,"checkpoint restore",[&] {
            accepted_state.restore(config,mesh,signature,clock,Elastic);
        });
        // A locally valid shard can still have a different time level.
        const double local[]{double(clock.step),clock.time,clock.next_dt,physical_history.previous_dt,double(alpha_ready),clock.correction()};
        double low[6],high[6];
        collective::check(comm,MPI_Allreduce(local,low,6,MPI_DOUBLE,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(local,high,6,MPI_DOUBLE,MPI_MAX,comm));
        if(!std::equal(low,low+6,high)) throw std::runtime_error("FSI checkpoint clocks or integration histories differ between ranks");
    }
    apply_periodic_rcr(comm,mesh.rank,config,clock,reduced,accepted_state,observer!=nullptr);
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
    const std::string history_stem=config.output.stem().string()+(config.restart.empty()&&config.fsi_import_state.empty()?"":"_restart"+std::to_string(clock.step));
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
        plan_storage.emplace(mesh,reduced,dual?&domains:nullptr,execution.coo,cell_blocks,coo_rows,coo_columns,
                             execution.residual_coo?&residual_rows:nullptr,execution.coo_runs);
        PetscInt features=0;
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_fsi_accel",&features,nullptr));
        plan_storage->packed_cells=features&1024;
        plan_storage->direct_batch=(features&4096)&&plan_storage->run_scatter;
        if(plan_storage->direct_batch) plan_storage->coalesce_runs();
    });
    const auto& assembly_plan=*plan_storage;
    if(assembly_plan.direct_batch&&execution.assembly_report)
        EONSIM_PETSC(PetscPrintf(comm,"p0_coo direct=1 segments_rank0=%llu\n",
            static_cast<unsigned long long>(assembly_plan.runs.size())));
    std::vector<std::size_t> owned_cells,halo_cells,halo_slots;
    if(execution.overlap||(execution.matrix_free&&execution.action_overlap)) for(std::size_t i=0;i<reduced.local.size();++i)
        if(reduced.needs_ghost(i)) halo_slots.push_back(i);
    if(execution.overlap||(execution.matrix_free&&execution.action_overlap)) for(std::size_t e=0;e<cell_count;++e) {
        // Classification follows reduced trial aliases, not mesh-node owners:
        // interface and rigid-body slots can depend on a different rank.
        const auto active=assembly_plan.cells[e].active;
        bool owned=true;
        for(auto node:volume_cell(mesh,e).nodes)
            for(int c=active.first;c<active.first+active.count;++c)
                if(reduced.needs_ghost(Layout::dof(node,c))) owned=false;
        (owned?owned_cells:halo_cells).push_back(e);
    }
    const double plan_seconds=MPI_Wtime()-plan_start;
    const double system_start=MPI_Wtime();
    if(config.inspect) {
        std::uint64_t counts[3]{};
        for(const auto& row:mesh.trace_projection) {
            counts[0]+=static_cast<std::size_t>(row.slave)<mesh.owned_nodes;
            for(int a=0;a<3;++a)counts[1]+=row.weights[a]!=0&&mesh.owners[row.masters[a]]!=mesh.rank;
        }
        if(execution.coo)counts[2]=assembly_plan.coo_entries;
        else {
            // The AIJ preallocator retains the filled structural pattern.
            // Its owner-local row counts need not be duplicated in layout.
            MatInfo info{};
            EONSIM_PETSC(MatGetInfo(reduced.jacobian_pattern.get(),MAT_LOCAL,&info));
            counts[2]=static_cast<std::uint64_t>(info.nz_used);
        }
        const auto owned_entries=static_cast<GlobalId>(counts[2]);
        if(mesh.reference_projection) {
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,counts,3,MPI_UINT64_T,MPI_SUM,comm));
            EONSIM_PETSC(PetscPrintf(comm,"reference_projection_plan independent_dofs=%lld owned_trace_rows=%llu remote_stencil_entries=%llu graph_entries=%llu graph_representation=%s state_advanced=0\n",
                static_cast<long long>(layout.global),static_cast<unsigned long long>(counts[0]),static_cast<unsigned long long>(counts[1]),
                static_cast<unsigned long long>(counts[2]),execution.coo?"local_coo_coordinates":"owned_aij_nonzeros"));
        }
        ProblemPlan plan;plan.model="fsi";plan.native_entry="solve_fsi";
        plan.operator_kind=execution.matrix_free?(execution.reduced_pc?"exact_matrix_free_with_reduced_preconditioner":"exact_matrix_free"):"assembled";
        plan.preconditioner=config.solver.pc_recipe.empty()?"native_default":config.solver.pc_recipe;
        plan.time_scheme=alpha?"generalized_alpha":(bdf2?"bdf2":"backward_euler");
        plan.restart_supported=true;plan.restart_signature=std::to_string(signature);
        plan.evaluation_time=clock.time;plan.events=config.time_control.events;plan.output=config.output;
        plan.relative_tolerance=config.solver.relative_tolerance;plan.absolute_tolerance=config.solver.absolute_tolerance;
        // A wall can have a different family of cells from the fluid. Report
        // each physical field's actual support, including empty local ranks.
        unsigned present[2]{};
        for(std::size_t e=0;e<cell_count;++e) {
            const auto bit=1u<<volume_cell(mesh,e).nodes.size();
            if(fluid_cell[e])present[0]|=bit;
            if(solid_cell[e])present[1]|=bit;
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,present,2,MPI_UNSIGNED,MPI_BOR,comm));
        for(const auto& field:layout.fields) {
            const auto& name=field.first;
            std::string basis;
            if(mesh.reference_projection)basis=name=="pressure"?"P1":"P1_with_weighted_trace";
            else if(name=="rigid")basis="rigid_body";
            else {
                for(const auto& type:volume_types)if(present[name=="structure"]&(1u<<type.vertices)) {
                    if(!basis.empty())basis+=", ";
                    basis+=type.basis;
                }
                if(name=="pressure"&&!outlets.empty())basis+=", RCR";
            }
            plan.fields.push_back({name,basis,name=="pressure"||name=="rigid"?1:3,static_cast<GlobalId>(field.second.size())});
        }
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const bool fluid=!dual||node_in_region(mesh,n,domains.fluid_region);
            const bool solid=Elastic&&(!dual||node_in_region(mesh,n,domains.solid_region));
            for(int c=0;c<nc;++c)if((fluid&&c<Layout::structure_offset)||(solid&&c>=Layout::structure_offset)) {
                const auto slot=nc*n+c;
                const bool dependent=mesh.reference_projection?bool(reduced.weighted_slots[slot]):
                    (interface[n]&&(c<3||Layout::is_mesh(c)));
                plan.owned_constraints+=dependent||reduced.global[slot]<0;
            }
        }
        if(execution.coo) {
            std::vector<FormSupport> forms;
            for(std::size_t i=0;i<coo_rows.size();++i) {
                if(forms.empty()||forms.back().rows.front()!=coo_rows[i])forms.push_back({{coo_rows[i]}, {}});
                forms.back().columns.push_back(coo_columns[i]);
            }
            const auto graph=build_form_graph(comm,layout,forms);
            for(std::size_t i=0;i<graph.diagonal.size();++i)plan.owned_graph_entries+=graph.diagonal[i]+graph.off_diagonal[i];
        } else plan.owned_graph_entries=owned_entries;
        (void)fsi_pressure(f,clock.time);
        emit_problem_plan(comm,mesh,plan);
        result.current_mesh=mesh;
        return result;
    }
    std::unique_ptr<FsiPressureOperators> pressure_operators;
    if(execution.pcd) pressure_operators=std::make_unique<FsiPressureOperators>(comm,mesh,reduced,fluid_cell,pressure_tags,
        f.inlet?std::vector<int>{f.inlet->tag}:std::vector<int>{});
    NonlinearSystem system(comm,layout,std::move(reduced.jacobian_pattern));
    if(execution.coo) system.set_jacobian_coo(coo_rows,coo_columns,
        [&](const auto& destination) { plan_storage->route_leaves(destination); });
    if(execution.residual_coo) system.set_residual_coo(residual_rows);
    // PETSc owns the communication/summation plan; coordinate copies are setup-only.
    std::vector<PetscInt>().swap(coo_rows); std::vector<PetscInt>().swap(coo_columns);
    std::vector<PetscInt>().swap(residual_rows);
    const double system_seconds=MPI_Wtime()-system_start;
    if(execution.assembly_report) {
        PetscInt nest_mode=0;
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&nest_mode,nullptr));
        EONSIM_PETSC(PetscPrintf(comm,"fsi_preconditioner reduced=%d stores_full_jacobian=%d root_aij=%d\n",
            int(execution.reduced_pc),int(!execution.reduced_pc),int(nest_mode!=5)));
        unsigned long long local_overlap[]{static_cast<unsigned long long>(owned_cells.size()),
            static_cast<unsigned long long>(halo_cells.size())},total_overlap[2]{};
        MPI_Reduce(local_overlap,total_overlap,2,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        EONSIM_PETSC(PetscPrintf(comm,"fsi_overlap_plan enabled=%d owned_cells=%llu halo_cells=%llu\n",
            int(execution.overlap),total_overlap[0],total_overlap[1]));
        const double local_times[]{pattern_seconds,plan_seconds,system_seconds,pattern_seconds+plan_seconds+system_seconds};
        double times[4]{};
        MPI_Reduce(local_times,times,4,MPI_DOUBLE,MPI_MAX,0,comm);
        const unsigned long long local_counts[]{static_cast<unsigned long long>(cell_count),
            static_cast<unsigned long long>(assembly_plan.interface_cells.size()),
            static_cast<unsigned long long>(assembly_plan.coo_entries),
            execution.coo?static_cast<unsigned long long>((assembly_plan.coo_entries+layout.owned)*sizeof(PetscScalar)):0};
        unsigned long long counts[4]{},max_value_bytes=0;
        MPI_Reduce(local_counts,counts,4,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        MPI_Reduce(local_counts+3,&max_value_bytes,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,0,comm);
        EONSIM_PETSC(PetscPrintf(comm,"fsi_assembly_plan coo=%d cells=%llu interface_cells=%llu coo_entries=%llu coo_value_bytes=%llu coo_value_bytes_max=%llu pattern_seconds=%.9g plan_seconds=%.9g system_seconds=%.9g setup_seconds=%.9g\n",
            int(execution.coo),counts[0],counts[1],counts[2],counts[3],max_value_bytes,times[0],times[1],times[2],times[3]));
    }
    FsiAssemblyWorkspace workspace(comm,mesh,reduced,fluid_cell,solid_cell,assembly_plan,execution,execution.assembly_report);
    const bool profile=progress&&progress->profiling();
    if(profile) workspace.events.register_for_log_view(true);
    std::optional<double> accepted_mass_volume;
    const bool time_rank_zero=execution.step_timing&&mesh.rank==0;
    const auto phase_clock=[&] { return time_rank_zero?MPI_Wtime():0.; };
    const double loop_start=phase_clock();
    double last_accept=loop_start;
    std::vector<FsiStepMeshElasticity> step_mesh;
    std::vector<FsiStepMeshHyperelastic> step_mesh_hyperelastic;
    FsiTrialState<Elastic> trial(accepted_state,config.time_integration.scheme);
    int prepared_mesh_step=0;
    console::StepTable table(config,clock,mesh.rank);
    while(clock.active(config.stop_after)) {
        const double attempt_start=phase_clock();
        if(bdf2&&physical_history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*physical_history.previous_dt);
        const int step=clock.step+1; const double dt=clock.dt(),time=clock.time+dt;
        if(progress) progress->begin(step,dt);
        const auto before_elements=profile?workspace.events.times():std::array<double,3>{};
        const auto record_elements=[&] {
            if(!profile) return;
            const auto after=workspace.events.times();
            progress->elements(after[0]-before_elements[0],after[1]-before_elements[1],after[2]-before_elements[2]);
        };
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
        auto outlet_stages=rcr_stages(outlets,outlet_state,alpha_step,fluid_map,derivative,integration_dt,evaluation_time);
        if(f.endpoint_rcr) {
            if(!alpha_step) throw std::runtime_error("Endpoint RCR requires an active generalized-alpha stage");
            // Always rebuild from accepted fields, including retries and restart.
            std::vector<double> q0(outlets.size());
            for(std::size_t i=0;i<outlets.size();++i)
                q0[i]=outlet_flux(reduced.outlets[i],physical,reduced.components);
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,q0.data(),static_cast<int>(q0.size()),MPI_DOUBLE,MPI_SUM,comm));
            for(std::size_t i=0;i<outlets.size();++i)
                outlet_stages[i].use_endpoint(outlets[i],outlet_state[i].capacitor,q0[i],dt,fluid_map.p.alpha_f);
        }
        const FsiKinematics maps{fluid_map,solid_map,interior_mesh_map,alpha_step,dt,mesh_dt,interior_mesh_dt};
        trial.prepare(accepted_state,interface,derivative,maps);
        const bool use_reference=derivative.order==2||alpha_step;
        const auto& reference_physical=use_reference?trial.effective_physical:physical;
        const auto& reference_d=Elastic&&use_reference?trial.effective_d:solid_d;
        const auto& reference_body=trial.reference_body;
        FsiStepAssembly<Elastic> assembly{mesh,reduced,f,fluid_cell,solid_cell,data,solid_geometry,volumes,
            support_offsets,support_faces,assembly_plan,cell_blocks,halo_slots,inlet_values,inlet_nodes,
            reference_d,reference_physical,reference_body,outlet_stages,stage_inlet_scale,mesh_dt,solid_dt,
            execution,system,workspace,accepted_state,maps,young_group,owned_young?&local_young:nullptr};
        const bool rebuild_elasticity=coupled_mesh&&prepared_mesh_step!=step;
        if(rebuild_elasticity) {
            output_stage(comm,"accepted mesh elasticity setup",[&] {
                std::size_t count=0;
                for(std::size_t e=0;e<cell_count;++e)
                    count+=fluid_cell[e]&&volume_cell(mesh,e).nodes.size()==4;
                if(f.mesh_hyperelastic) {
                    step_mesh_hyperelastic.clear();step_mesh_hyperelastic.reserve(count);
                }else {
                    step_mesh.clear();step_mesh.reserve(count);
                }
                for(std::size_t e=0;e<cell_count;++e) {
                    if(!fluid_cell[e]) continue;
                    const auto cell=volume_cell(mesh,e);
                    if(cell.nodes.size()!=4) {
                        volumes.prepare_elasticity(e,cell,nc,physical,*f.mesh_elasticity_poisson);
                        continue;
                    }
                    auto& d=data[volumes.tet_slot(e)];
                    Tet4Vector::State<double> accepted_displacement;
                    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
                        accepted_displacement[Tet4Vector::dof(a,c)]=physical[Layout::dof(cell.nodes[a],Layout::mesh_offset+c)];
                    if(f.mesh_hyperelastic) {
                        const auto& m=*f.mesh_hyperelastic;
                        step_mesh_hyperelastic.emplace_back(d.reference,accepted_displacement,
                                                           m.poisson,m.weight_power,m.min_relative_volume);
                        d.step_mesh_hyperelastic=&step_mesh_hyperelastic.back();
                    }else {
                        step_mesh.emplace_back(d.reference,accepted_displacement,*f.mesh_elasticity_poisson);
                        d.step_mesh_elasticity=&step_mesh.back();
                    }
                }
            });
            prepared_mesh_step=step;
        }
        for(std::size_t e=0;e<cell_count;++e) {
            if(!fluid_cell[e]) continue;
            const auto cell=volume_cell(mesh,e);
            if(cell.nodes.size()!=4) {
                volumes.prepare_step(e,mesh,f,nc,interface,reference_physical,physical,mesh_dt,interior_mesh_dt,
                                     integration_dt,stabilization_dt,dt,pressure);
                continue;
            }
            auto& d=data[volumes.tet_slot(e)];
            for(int a=0;a<Tet4Topology::nodes;++a) {
                const auto n=cell.nodes[a];
                d.node_mesh_dt[a]=interface[n]?mesh_dt:interior_mesh_dt;
                for(int c=0;c<Tet4Flow::components;++c) d.previous_fluid[Tet4Flow::components*a+c]=reference_physical[nc*n+c];
                for(int c=0;c<Space3::dimension;++c) d.previous_mesh[a][c]=reference_physical[Layout::dof(n,Layout::mesh_offset+c)];
            }
            d.fluid={f.density,f.viscosity,integration_dt,0.,true,f.grad_div_viscosity};
            if(f.regular_tet_stabilization) {
                d.regular_metric_dt=stabilization_dt;
                d.svfsi_grad_div_dt=f.svfsi_grad_div?dt:0.;
                d.residual_vms=f.residual_vms;
            } else if(f.stabilization_tau) {
                d.fluid.tau=*f.stabilization_tau;
            } else {
                double speed2=0;
                for(auto n:cell.nodes) for(int c=0;c<Space3::dimension;++c)
                    speed2+=physical[nc*n+c]*physical[nc*n+c]*Tet4Topology::mean_weight;
                const double h=std::cbrt(Tet4Topology::jacobian_scale*d.reference_geometry.volume);
                d.fluid.tau=1/std::sqrt(4*f.density*f.density/(stabilization_dt*stabilization_dt)
                    +4*f.density*f.density*speed2/(h*h)+16*f.viscosity*f.viscosity/(h*h*h*h));
            }
            d.mesh_dt=mesh_dt;
            d.inlet_pressure=pressure;
        }
        if(execution.direct_vms&&execution.assembly_report&&!workspace.direct_reported) {
            unsigned long long cells=0;
            for(std::size_t e=0;e<cell_count;++e) {
                if(!fluid_cell[e]||volume_cell(mesh,e).nodes.size()!=4)continue;
                const auto& d=data[volumes.tet_slot(e)];
                cells+=d.residual_vms&&d.regular_metric_dt>0&&
                    d.inlet_faces.empty()&&d.rcr_backflow_faces.empty();
            }
            EONSIM_PETSC(MPI_Allreduce(MPI_IN_PLACE,&cells,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm));
            EONSIM_PETSC(PetscPrintf(comm,"vms_packets interior=%llu lanes=4\n",cells));
            workspace.direct_reported=true;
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
        workspace.prepared_action_cells=workspace.cached_action_cells=0;
        workspace.simd_action_batches=workspace.full_action_batches=workspace.mapped_action_packets=0;
        workspace.action_ready=false;
        if(execution.matrix_free) phases.prepare_jacobian_action=[&](const std::vector<double>& x) {
            assembly.prepare_action(x);
        };
        if(execution.matrix_free) {
            phases.jacobian_action=[&](const std::vector<double>&,const std::vector<double>& direction,Vec result) {
                assembly.action_phase(direction,result,nullptr,false);
            };
            if(execution.action_overlap) {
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
            pressure_operators->update(workspace.assembly_state,data,jacobian,&volumes);
        };
        if(execution.overlap) {
            phases.owned=[&](const std::vector<double>& x,Vec r,Mat j) {
                assembly.assemble_phase(x,r,j,&owned_cells,true);
            };
            phases.halo=[&](const std::vector<double>& x,Vec r,Mat j) {
                assembly.assemble_phase(x,r,j,&halo_cells,false);
            };
        }
        NonlinearResult solved;
        const auto& next=workspace.assembly_state;
        auto& next_physical=alpha_step?trial.alpha_endpoint:workspace.assembly_state;
        auto& next_reduced=alpha_step?trial.alpha_reduced:solved.values;
        double local[4]{},global[4]{},surface[8]{},old_volume=0,body_power=0,solve_end=0;
        std::array<double,4> min_quality{};
        double mesh_shape_min=1.;
        std::array<double,5> stage_mass{},endpoint_mass{},support_history{};
        RcrTrial rcr_trial;
        const bool audit_power=execution.power_audit_step==-1||execution.power_audit_step==step;
        std::vector<PowerOperands> power_terms;
        if constexpr(Elastic) {
            if(execution.weak_form_step==-1||execution.weak_form_step==step)
                output_stage(comm,"weak-form evidence",[&] {
                    write_weak_form_inputs(assembly,accepted_state,maps,clock,signature,boundary,
                        evaluation_time,pressure,stabilization_dt);
                });
        }
        const double solve_start=phase_clock();
        try {
            if(progress) progress->stage("nonlinear solve");
            solved=system.solve(config.solver,accepted,{}, {},assemble,phases);
            solve_end=phase_clock();
            if(progress) progress->stage("observe");
            if(execution.verify_projection_action) {
                for(const std::string field:{"all","velocity","pressure","mesh","structure","interface"}) {
                    const auto errors=assembly.verify_projected_action(comm,solved.values,field);
                    EONSIM_PETSC(PetscPrintf(comm,"reference_projection_action field=%s norm=%.17g assembled_relative=%.17g central_relative=%.17g\n",
                        field.c_str(),errors[0],errors[1],errors[2]));
                }
            }
            if(execution.assembly_report&&execution.threads>1&&workspace.actual_team>0) {
                const int sizes[]={workspace.actual_team,-workspace.actual_team};
                int extremes[2];
                collective::check(comm,MPI_Allreduce(sizes,extremes,2,MPI_INT,MPI_MAX,comm));
                EONSIM_PETSC(PetscPrintf(comm,"fsi_team requested=%d min=%d max=%d\n",
                    int(execution.threads),-extremes[1],extremes[0]));
                workspace.actual_team=0;
                workspace.team_reported=true;
            }
            if(execution.matrix_free&&execution.assembly_report) {
                unsigned long long cache_bytes=workspace.mapped_bytes()+workspace.fluid_action_cache.capacity()*sizeof(FsiElementLinearization)
                    +workspace.solid_action_cache.capacity()*sizeof(SolidElementLinearization);
                // A rank freezes at most one coefficient set for the entire wall.
                if(!workspace.solid_action_cache.empty() && workspace.solid_action_cache.front().material)
                    cache_bytes+=sizeof(SolidCoefficients);
                for(const auto& cache:workspace.fluid_action_cache) {
                    cache_bytes+=cache.faces.capacity()*sizeof(FsiElementLinearization::Face);
                    for(const auto& face:cache.faces)
                        cache_bytes+=face.backflow.capacity()*sizeof(FsiElementLinearization::BackflowPoint);
                }
                const unsigned long long local_counts[]{workspace.prepared_action_cells,workspace.cached_action_cells,workspace.simd_action_batches,
                    static_cast<unsigned long long>(owned_cells.size()),static_cast<unsigned long long>(halo_cells.size()),cache_bytes,
                    workspace.full_action_batches,workspace.mapped_action_packets};
                unsigned long long global_counts[8]{};
                MPI_Reduce(local_counts,global_counts,8,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
                EONSIM_PETSC(PetscPrintf(comm,"fsi_action_report partial_assembly=%d simd=%d overlap=%d prepared_cells=%llu cached_actions=%llu simd_batches=%llu owned_cells=%llu halo_cells=%llu cache_bytes=%llu pack_width=%d full_batches=%llu mapped_point_batches=%llu\n",
                    int(execution.partial_assembly),int(execution.action_simd),int(execution.action_overlap),global_counts[0],global_counts[1],global_counts[2],global_counts[3],global_counts[4],global_counts[5],
                    execution.action_simd?int(ActionLanes::width):1,global_counts[6],global_counts[7]));
            }
            trial_observation(comm,"interface force replay",[&] {
                assembly.expand_into(solved.values,workspace.assembly_state);
                if(audit_power) {
                    auto capacity=assembly_plan.interface_cells.size()*Hex8Topology::nodes*Space3::dimension;
                    for(const auto& port:reduced.outlets)
                        capacity+=port.flux_weights.size()+Tri3Topology::nodes*port.moving_faces.size()+4*port.moving_quads.size();
                    power_terms.reserve(capacity);
                }
                measured(workspace.events.force_replay,[&] {
                    auto& r=workspace.element_residual;
                    auto& j=workspace.element_tangent;
                    for(const auto e:assembly_plan.interface_cells) {
                        const auto cell=volume_cell(mesh,e);
                        assembly.local_residual(e,next,false,{0,nc,std::size_t(cell.nodes.size())},r,j,workspace.unmeasured);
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
                        for(int a=0;a<cell.nodes.size();++a) if(interface[cell.nodes[a]]) {
                            local[0]-=r[nc*a];
                            if(Elastic&&reduced.global[Layout::dof(cell.nodes[a],Layout::structure_offset)]>=0)
                                local[1]+=r[nc*a]+r[Layout::dof(a,Layout::structure_offset)];
                            for(int c=0;c<Space3::dimension;++c) {
                                const auto n=cell.nodes[a];
                                const double velocity=next[Layout::dof(n,c)];
                                local[2]-=r[Layout::dof(a,c)]*velocity;
                                if(Elastic) local[3]+=r[Layout::dof(a,Layout::structure_offset+c)]*velocity;
                                if(audit_power) power_terms.push_back({volume_cell(mesh,e).global_id,mesh.nodes[n].global_id,c,false,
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
            });
            collective::check(comm,MPI_Allreduce(local,global,4,MPI_DOUBLE,MPI_SUM,comm));
            trial.fluid_force=global[0];
            trial.recover_endpoint(accepted_state,reduced,maps,reference_d,next,solved.values);
            if constexpr(!Elastic) trial.balance=rigid_residual({f.mass,f.damping,f.stiffness},reference_body,solid_dt,
                solved.values[reduced.body_local],trial.fluid_force,mesh_dt);
            // Stage and recovered endpoint must both satisfy accepted-volume
            // and shape floors before time/history/checkpoint publication.
            if(f.mesh_hyperelastic)trial_observation(comm,"nonlinear ALE quality",[&] {
                const auto& m=*f.mesh_hyperelastic;
                for(std::size_t e=0;e<data.size();++e)if(fluid_cell[e]) {
                    const auto& g=data[e].step_mesh_hyperelastic->accepted_geometry;
                    auto old=data[e].reference;
                    if(m.linear_path_guard)for(int a=0;a<4;++a)for(int c=0;c<3;++c)
                        old[a][c]+=physical[Layout::dof(mesh.cells[e].nodes[a],Layout::mesh_offset+c)];
                    for(const auto* state:{&next,static_cast<const std::vector<double>*>(&next_physical)}) {
                        auto x=data[e].reference;
                        for(int a=0;a<4;++a)for(int c=0;c<3;++c) {
                            x[a][c]+=(*state)[Layout::dof(mesh.cells[e].nodes[a],Layout::mesh_offset+c)];
                            if(!std::isfinite(x[a][c]))throw StepRejected("Nonfinite nonlinear ALE trial coordinate");
                        }
                        double edges=0;
                        for(int a=0;a<4;++a)for(int b=a+1;b<4;++b)
                            for(int c=0;c<3;++c){const auto d=x[a][c]-x[b][c];edges+=d*d;}
                        if(!(edges>0)||!std::isfinite(edges))throw StepRejected("Collapsed nonlinear ALE trial");
                        const auto volume=tet4_geometry(x).volume;
                        const auto ratio=12*std::pow(3*volume,2./3.)/edges;
                        if(volume<g.volume*m.min_relative_volume||!(ratio>=m.min_mean_ratio))
                            throw StepRejected("Nonlinear ALE geometry quality floor");
                        mesh_shape_min=std::min(mesh_shape_min,ratio);
                        if(m.linear_path_guard)(void)meshopt::linear_tet_gcl(old,x,m.min_relative_volume);
                    }
                }
            });
            if(f.mesh_hyperelastic&&f.mesh_hyperelastic->soft_min_mean_ratio>0)
                collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&mesh_shape_min,1,MPI_DOUBLE,MPI_MIN,comm));
            min_quality=trial.validate_geometry(comm,mesh,f,fluid_cell,solid_cell,reference_d,mesh_dt,next,next_physical);
            // Piggyback the optional volume integral on the surface reduction.
            // Flow-rate inlets already have an independent balance below.
            double local_surface[9]{};
            output_stage(comm,"interface observation",[&] {
                for(const auto& face:interface_faces) {
                    if(face.vertices==4) {add_quad_observation(mesh,face,nc,next_physical,local_surface);continue;}
                    Tri3Topology::Nodal<Point> ref,current,displacement,velocity;
                    for(int a=0;a<3;++a) for(int c=0;c<3;++c) {
                        const auto n=face.nodes[a]; ref[a][c]=mesh.nodes[n].position[c];
                        displacement[a][c]=next_physical[Layout::dof(n,Layout::mesh_offset+c)];
                        velocity[a][c]=next_physical[Layout::dof(n,c)]; current[a][c]=ref[a][c]+displacement[a][c];
                    }
                    const auto obs=fsi_surface_observation(ref,current,displacement,velocity);
                    for(int i=0;i<8;++i) local_surface[i]+=obs[i];
                }
                if(log_physics&&!mass_history) local_surface[8]=local_mass_observation(next)[4];
            });
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,local_surface,log_physics&&!mass_history?9:8,MPI_DOUBLE,MPI_SUM,comm));
            std::copy_n(local_surface,8,surface);
            stage_mass[4]=local_surface[8];
            if(!(surface[0]>0)) throw std::runtime_error("Empty FSI observation interface");
            for(int i=2;i<8;++i) surface[i]/=surface[0];
            if(Elastic) {
                trial.balance=global[1];
                if(mesh.reference_projection) {
                    trial.position=surface[2];
                    trial.velocity=surface[5];
                } else {
                    double average[3]{},sum[3]{};
                    for(std::size_t n=0;n<mesh.owned_nodes;++n) if(interface[n]) {
                        average[0]+=trial.next_solid[Tet4Vector::components*n];
                        average[1]+=next_physical[Layout::dof(n,Layout::structure_offset)];
                        average[2]+=1;
                    }
                    collective::check(comm,MPI_Allreduce(average,sum,3,MPI_DOUBLE,MPI_SUM,comm));
                    trial.position=sum[0]/sum[2];
                    trial.velocity=sum[1]/sum[2];
                }
            } else {
                trial.position=trial.next_body.position; trial.velocity=trial.next_body.velocity;
            }
            rcr_trial=evaluate_rcr_trial(comm,reduced,f,outlet_state,outlet_stages,solved.values,
                next,next_physical,next_reduced,alpha_step,fluid_map,dt,moving_port);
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
                collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,values.data(),
                    static_cast<int>(values.size()),MPI_DOUBLE,MPI_SUM,comm));
                std::copy_n(values.begin(),5,stage_mass.begin());
                if(alpha_step) std::copy_n(values.begin()+5,5,endpoint_mass.begin());
                else endpoint_mass=stage_mass;
                old_volume=accepted_mass_volume.value_or(values[10]);
            });
            if(!supports.empty()&&f.output_interval>0) {
                std::array<double,5> local_work{};
                trial_observation(comm,"wall support observation",[&] {
                    for(const auto& face:support_faces) {
                        const auto stage=observe_wall_support<Layout>(mesh,face,reference_d,next,mesh_dt);
                        const auto old=observe_wall_support<Layout>(mesh,face,solid_d,physical,0);
                        const auto end=observe_wall_support<Layout>(mesh,face,trial.next_solid,next_physical,0);
                        local_work[0]+=stage.spring_energy;
                        local_work[1]+=stage.dissipation;
                        local_work[2]+=stage.power_on_wall;
                        local_work[3]+=end.spring_energy;
                        local_work[4]+=old.spring_energy-end.spring_energy-dt*stage.dissipation;
                    }
                });
                collective::check(comm,MPI_Allreduce(local_work.data(),support_history.data(),5,MPI_DOUBLE,MPI_SUM,comm));
                for(double value:support_history) if(!std::isfinite(value))
                    throw std::runtime_error("Nonfinite FSI wall support history");
            }
            body_power=Elastic?global[3]:(trial.balance+trial.fluid_force)*solved.values[reduced.body_local];
        } catch(const StepRejected& error) {
            record_elements();
            if(progress) progress->reject(error.what());
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
            continue;
        }
        // No retry scope spans observer publication, commit, checkpoint or I/O.
        // The stage and its accepted predecessor remain alive here. An observer
        // must never see a failed/rejected candidate or a mutated history.
        if constexpr(Elastic) if(observer){
            const FsiHistoryInputs inputs{derivative,trial,next_physical,rcr_trial.state,local_actions,recompute};
            observe_stage_linearization(comm,assembly,solved.values,step,clock.retries+1,
                evaluation_time,dt,pressure,*observer,history_mode?&inputs:nullptr);
        }
        trial.commit(accepted_state,clock,next_reduced,next_physical,rcr_trial.state);
        if(f.mesh_hyperelastic&&f.mesh_hyperelastic->soft_min_mean_ratio>0&&
           mesh_shape_min<f.mesh_hyperelastic->soft_min_mean_ratio) {
            const double cap=std::max(config.time_control.minimum_dt,dt*f.mesh_hyperelastic->quality_step_reduction);
            clock.next_dt=std::min(clock.next_dt,cap);
            if(table.enabled()) console::summary("Mesh at step "+std::to_string(step),
                {{"Next dt cap",clock.next_dt},{"Min mean ratio",mesh_shape_min}});
            else if(mesh.rank==0)std::cout << "mesh_quality_dt_cap=" << clock.next_dt
                << " mesh_mean_ratio_min=" << mesh_shape_min << '\n';
        }
        result.fluid_force=trial.fluid_force;
        result.balance=trial.balance;
        result.position=trial.position;
        result.velocity=trial.velocity;
        if(mass_history) accepted_mass_volume=endpoint_mass[0];
        const auto& outlet_flow=rcr_trial.flow;
        const auto& port_values=rcr_trial.observations;
        const double commit_end=phase_clock();
        if(!config.checkpoint.empty()&&(step%f.checkpoint_interval==0||!clock.active(config.stop_after))) {
            if(progress) progress->stage("checkpoint");
            accepted_state.checkpoint(comm,config,mesh,reduced,signature,clock,step,Elastic);
        }
        const double checkpoint_end=phase_clock();
        if(progress) progress->stage("output");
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
        if(progress) progress->stage("report");
        if(table.enabled())
            table.row(dt,
                {solved.iterations,solved.linear_iterations,solved.residual_norm},
                {{Elastic?"Mean dx":"Position",result.position},{alpha?"Stage Fx":"Fluid Fx",result.fluid_force}});
        if(mesh.rank==0) {
            // Signed net inflow (volume / time). The volume secant is a
            // separate check and generally differs from the stage wall flux.
            const double net=mass_history?stage_mass[1]-stage_mass[2]-stage_mass[3]:-stage_mass[4];
            const auto write_step=[&](std::ostream& out) {
                const auto stage=alpha?"stage_":"";
                out << std::setprecision(17) << "fsi_step=" << step << " time=" << time << " accepted_dt=" << dt
                    << " evaluation_time=" << evaluation_time << " applied_pressure=" << applied
                    << " position=" << result.position << " velocity=" << result.velocity << " " << stage << "fluid_force=" << result.fluid_force
                    << " " << stage << "body_balance=" << result.balance << " snes_iterations=" << solved.iterations
                    << " " << stage << "interface_power=" << global[2] << " " << stage << "body_power=" << body_power << " " << stage << "power_balance=" << body_power-global[2]
                    << " area_displacement_x=" << surface[2] << " area_displacement_y=" << surface[3]
                    << " endpoint_min_fluid_j=" << min_quality[2] << " endpoint_min_solid_j=" << min_quality[3]
                    << " residual=" << solved.residual_norm << " time_order=" << (alpha_step?2:derivative.order) << '\n';
                if(!log_physics) return;
                out << "fsi_physics step=" << step << " time=" << time << " evaluation_time=" << evaluation_time
                    << " area_displacement_x=" << surface[2] << " area_displacement_y=" << surface[3]
                    << " area_displacement_z=" << surface[4] << " endpoint_min_fluid_j=" << min_quality[2];
                if constexpr(Elastic) out << " endpoint_min_solid_j=" << min_quality[3];
                out << " mass_source=" << (mass_history?"flux":"divergence")
                    << " stage_divergence=" << stage_mass[4] << " stage_mass_residual=" << net;
                if(mass_history) {
                    const double rate=(endpoint_mass[0]-old_volume)/dt;
                    out << " stage_inlet_flow=" << stage_mass[1] << " stage_outlet_flow=" << stage_mass[2]
                        << " stage_wall_flux=" << stage_mass[3] << " volume_secant_rate=" << rate
                        << " secant_mass_residual=" << stage_mass[1]-stage_mass[2]-rate;
                }
                out << '\n';
            };
            if(!table.enabled()) write_step(std::cout);
            if(progress&&progress->file()) write_step(*progress->file());
            if(log_physics&&table.enabled()&&table.sampled()) {
                console::summary("Interface",{{"Area dx",surface[2]},{"Area dy",surface[3]},{"Area dz",surface[4]}});
                if constexpr(Elastic)
                    console::summary("FSI",{{"Min fluid J",min_quality[2]},{"Min solid J",min_quality[3]},{"Stage net inflow",net}});
                else
                    console::summary("FSI",{{"Min fluid J",min_quality[2]},{"Stage net inflow",net}});
            }
        }
        record_elements();
        if(progress) progress->accepted(comm,clock.time,solved.iterations,solved.linear_iterations,solved.residual_norm,table.sampled());
        if(time_rank_zero) {
            const double now=MPI_Wtime();
            std::cout << std::setprecision(17) << "fsi_step_timing step=" << step << " elapsed=" << now-loop_start
                      << " step_seconds=" << now-last_accept
                      << " before_attempt_seconds=" << attempt_start-last_accept
                      << " prepare_seconds=" << solve_start-attempt_start
                      << " nonlinear_seconds=" << solve_end-solve_start
                      << " observe_commit_seconds=" << commit_end-solve_end
                      << " checkpoint_seconds=" << checkpoint_end-commit_end
                      << " output_report_seconds=" << now-checkpoint_end << '\n';
            last_accept=now;
        }
    }
    if(progress) progress->stage("output");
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
FsiResult solve_fsi_with_owned_young(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
        const std::vector<OwnedYoungCell>& field) {
    collective::local_stage(comm,"FSI owned Young API",[&]{
        if(!config.fsi.elastic||config.fsi.domains.solid_mesh.empty()||!config.fsi.young_groups.empty())
            throw std::runtime_error("Owned Young API requires elastic dual-domain FSI without young_groups");
    });
    return solve_fsi_impl<true>(comm,mesh,config,nullptr,20000,false,false,false,&field);
}
FsiResult solve_fsi_linearized(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
        const FsiStageObserver& observer,PetscInt max_dofs) {
    collective::local_stage(comm,"FSI stage observer setup",[&]{
        if(!observer||!config.fsi.elastic||config.inspect||max_dofs<=0)
            throw std::runtime_error("Stage observer requires elastic FSI, a callback and positive max_dofs");
    });
    PetscInt minimum=0,maximum=0;
    collective::check(comm,MPI_Allreduce(&max_dofs,&minimum,1,MPIU_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&max_dofs,&maximum,1,MPIU_INT,MPI_MAX,comm));
    if(minimum!=maximum)throw std::runtime_error("Stage observer max_dofs differs across ranks");
    return solve_fsi_impl<true>(comm,mesh,config,&observer,max_dofs);
}
static FsiResult solve_fsi_history_mode(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
        const FsiStageObserver& observer,PetscInt max_dofs,bool local_actions,bool recompute=false,
        const std::vector<OwnedYoungCell>* owned_young=nullptr){
    collective::local_stage(comm,"FSI history observer setup",[&]{
        if(!observer||!config.fsi.elastic||config.inspect||max_dofs<=0||
           config.time_control.max_retries!=0||config.fsi.pressure_time||
           mesh.global_nodes>(std::numeric_limits<PetscInt>::max()-3*static_cast<long long>(config.fsi.domains.rcr_outlets.size()))/38||
           mesh.global_nodes>static_cast<long long>(max_dofs)*8)
            throw std::runtime_error("History derivative reference requires bounded elastic FSI, fixed accepted schedule and constant applied pressure");
    });
    PetscInt minimum=0,maximum=0;
    collective::check(comm,MPI_Allreduce(&max_dofs,&minimum,1,MPIU_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&max_dofs,&maximum,1,MPIU_INT,MPI_MAX,comm));
    if(minimum!=maximum)throw std::runtime_error("History observer max_dofs differs across ranks");
    int mode=recompute?2:(local_actions?1:0),min_mode=0,max_mode=0;
    collective::check(comm,MPI_Allreduce(&mode,&min_mode,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&mode,&max_mode,1,MPI_INT,MPI_MAX,comm));
    if(min_mode!=max_mode)throw std::runtime_error("History action mode differs across ranks");
    return solve_fsi_impl<true>(comm,mesh,config,&observer,max_dofs,true,local_actions,recompute,owned_young);
}
FsiResult solve_fsi_history_linearized(MPI_Comm comm,const MeshPartition& mesh,const Config& config,const FsiStageObserver& observer,PetscInt max_dofs){
    return solve_fsi_history_mode(comm,mesh,config,observer,max_dofs,false);
}
FsiResult solve_fsi_history_actions(MPI_Comm comm,const MeshPartition& mesh,const Config& config,const FsiStageObserver& observer,PetscInt max_dofs){
    return solve_fsi_history_mode(comm,mesh,config,observer,max_dofs,true);
}
FsiResult solve_fsi_history_recomputed_actions(MPI_Comm comm,const MeshPartition& mesh,const Config& config,const FsiStageObserver& observer,PetscInt max_dofs){
    return solve_fsi_history_mode(comm,mesh,config,observer,max_dofs,true,true);
}
FsiResult solve_fsi_owned_young_history_actions(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
        const std::vector<OwnedYoungCell>& field,const FsiStageObserver& observer,bool regenerate,PetscInt max_dofs){
    collective::local_stage(comm,"FSI owned Young history API",[&]{
        if(!config.fsi.elastic||config.fsi.domains.solid_mesh.empty()||!config.fsi.young_groups.empty())
            throw std::runtime_error("Owned Young history requires elastic dual-domain FSI without young_groups");
    });
    return solve_fsi_history_mode(comm,mesh,config,observer,max_dofs,true,regenerate,&field);
}

}
