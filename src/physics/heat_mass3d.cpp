#include "eonsim/heat_mass3d.hpp"
#include "eonsim/heat_mass3d_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/sampled_output.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "../core/collective_stage.hpp"
#include "../core/solve_log.hpp"
#include "scalar3d_boundary.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>

namespace eonsim {
namespace {
using BC=ScalarBoundary3D;
using BoundaryMap=std::map<int,const BC*>;
using FaceKey=std::array<LocalId,4>;
using collective::local_stage;

struct CellData {
    HeatMassElement op;
    std::array<PetscInt,16> ids{};
};

struct TransportPlan {
    AlgebraLayout layout;
    std::vector<CellData> cells;
    std::vector<PetscInt> fixed;
    std::vector<double> prescribed;
    std::vector<double> weights; // Local contributions to the physical integral of each basis function.
};

const BC& condition(const BoundaryMap& data,int tag) {
    const auto it=data.find(tag);
    if(it==data.end())throw std::runtime_error("Missing heat_mass3d boundary condition for tag "+std::to_string(tag));
    return *it->second;
}

void prepare_constraints(TransportPlan& plan,const MeshPartition& mesh,const std::array<BoundaryMap,2>& data) {
    for(std::size_t i=0;i<mesh.owned_nodes;++i)for(int field=0;field<2;++field) {
        std::optional<double> value;
        for(int tag:mesh.node_boundary_tags[i]) {
            const auto& bc=condition(data[field],tag);
            if(bc.type!=BC::Type::dirichlet)continue;
            const double next=bc.value.evaluate(mesh.nodes[i].position);
            if(!std::isfinite(next))throw std::runtime_error("Non-finite heat_mass3d Dirichlet value");
            if(value&&std::abs(next-*value)>1e-12*std::max({1.,std::abs(next),std::abs(*value)}))
                throw std::runtime_error("Conflicting heat_mass3d Dirichlet values on intersecting boundaries");
            value=next;
        }
        if(value) {
            plan.fixed.push_back(plan.layout.local_to_global[2*i+field]);
            plan.prescribed.push_back(*value);
        }
    }
}

void prepare_cells(TransportPlan& plan,const MeshPartition& mesh,const HeatMass3DConfig& config,
                   const std::array<BoundaryMap,2>& data,std::set<int>& present) {
    // Index only exterior faces. The matching cell supplies the outward normal
    // and local shape functions regardless of the input boundary ordering.
    std::map<FaceKey,int> surface;
    for(const auto& face:mesh.faces3) {
        if(face.vertices!=3&&face.vertices!=4)throw std::runtime_error("Invalid heat_mass3d boundary topology");
        FaceKey key=face.nodes;
        if(face.vertices==3)key[3]=-1;
        std::sort(key.begin(),key.end());
        if(!surface.emplace(key,face.physical_tag).second)throw std::runtime_error("Duplicate heat_mass3d boundary face");
        present.insert(face.physical_tag);
    }
    plan.weights.resize(mesh.nodes.size());
    plan.cells.resize(mesh.cells3.size());
    for(std::size_t index=0;index<mesh.cells3.size();++index) {
        const auto& cell=mesh.cells3[index];
        const int n=cell.vertices;
        const auto& topology=cell_topology3d(n);
        auto& local=plan.cells[index];
        std::array<Point,8> xyz{};
        for(int a=0;a<n;++a) {
            const auto node=cell.nodes[a];
            xyz[a]=mesh.nodes.at(node).position;
            for(int j=0;j<2;++j)local.ids[2*a+j]=plan.layout.local_to_global[2*std::size_t(node)+j];
        }
        // Keep the time-independent load separate from the accepted history.
        local.op=heat_mass_volume(config,xyz,n,{});
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)plan.weights[cell.nodes[i]]+=local.op.mass[i*n+j];
        for(int f=0;f<topology.faces;++f) {
            FaceKey key{{-1,-1,-1,-1}};
            for(int a=0;a<topology.face_vertices[f];++a)key[a]=cell.nodes[topology.face_nodes[f][a]];
            std::sort(key.begin(),key.end());
            const auto found=surface.find(key);
            if(found==surface.end())continue;
            for(int j=0;j<2;++j)
                add_heat_mass_boundary(local.op,xyz,n,f,j,condition(data[j],found->second));
            surface.erase(found);
        }
    }
    if(!surface.empty())throw std::runtime_error("A heat_mass3d boundary face has no local cell");
}

TransportPlan prepare(MPI_Comm comm,const MeshPartition& mesh,const HeatMass3DConfig& config) {
    TransportPlan plan;
    std::set<int> present;
    std::array<BoundaryMap,2> data;
    std::vector<int> seen;
    local_stage(comm,"Heat/mass setup",[&] {
        if(!mesh.general3d||mesh.topological_dimension!=3||mesh.disjoint_volumes)
            throw std::runtime_error("heat_mass3d requires a connected first-order general3d mesh");
        if(hdf5_output_enabled())throw std::runtime_error("heat_mass3d requires VTU output");
        if(config.transient&&(config.steps<1||!(config.dt>0)||!std::isfinite(config.dt*config.steps)))
            throw std::runtime_error("Invalid heat_mass3d time grid");
        bool anchored[2]{};
        for(int j=0;j<2;++j) {
            for(const auto& bc:j==0?config.temperature_boundaries:config.concentration_boundaries) {
                const int tag=scalar_detail::resolve_boundary(mesh,bc.region);
                if(!data[j].emplace(tag,&bc).second)throw std::runtime_error("Duplicate heat_mass3d boundary tag or alias");
                anchored[j]|=bc.type!=BC::Type::neumann;
            }
        }
        // A positive reaction can remove the unanchored component's constant
        // mode, but cannot fix both constants in a closed steady domain.
        if(!config.transient&&((!anchored[0]&&!anchored[1])||
            (!anchored[1]&&config.rate==0)||
            (!anchored[0]&&(config.rate==0||config.heat_release==0||config.equilibrium_slope==0))))
            throw std::runtime_error("Steady heat_mass3d requires Dirichlet or Robin data to remove free constant modes");
        plan.layout=make_field_layout(mesh,2,{{"temperature",{0}},{"concentration",{1}}},
            {{DofDomain::scalar,DofQuantity::scalar_value,0,4},{DofDomain::scalar,DofQuantity::scalar_value,1,4}});
        prepare_constraints(plan,mesh,data);
        prepare_cells(plan,mesh,config,data,present);
        for(const auto& field:data)for(const auto& item:field)seen.push_back(present.count(item.first)!=0);
        if(seen.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Too many heat_mass3d boundaries");
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,seen.data(),static_cast<int>(seen.size()),MPI_INT,MPI_MAX,comm));
    if(std::find(seen.begin(),seen.end(),0)!=seen.end())throw std::runtime_error("Configured heat_mass3d boundary absent from mesh");
    return plan;
}

void report_plan(MPI_Comm comm,const MeshPartition& mesh,const TransportPlan& data,const HeatMass3DConfig& config,
                 const SolverConfig& solver,const std::filesystem::path& output) {
    ProblemPlan plan;
    plan.model="heat_mass3d";
    plan.native_entry="solve_heat_mass3d";
    for(const auto* name:{"temperature","concentration"})
        plan.fields.push_back({name,"",1,static_cast<GlobalId>(mesh.owned_nodes),true});
    plan.owned_constraints=data.fixed.size();
    for(std::size_t i=0;i<data.layout.diagonal.size();++i)
        plan.owned_graph_entries+=data.layout.diagonal[i]+data.layout.off_diagonal[i];
    plan.preconditioner="GMRES/Jacobi defaults with native PETSc options";
    plan.time_scheme=config.transient?"backward_euler":"steady";
    plan.evaluation_time=config.transient?config.dt:0;
    plan.stages_evaluated=1;
    plan.relative_tolerance=solver.relative_tolerance;
    plan.absolute_tolerance=solver.absolute_tolerance;
    plan.output=output;
    emit_problem_plan(comm,mesh,plan);
}

void publish(MPI_Comm comm,const MeshPartition& mesh,const std::vector<double>& state,
             const HeatMass3DConfig& config,const std::filesystem::path& output) {
    SampledGrid grid;
    std::vector<PointField> fields;
    local_stage(comm,"Heat/mass output samples",[&] {
        fields={{"temperature",1,{}},{"concentration",1,{}},{"reaction_rate",1,{}}};
        for(auto& field:fields)field.values.reserve(mesh.nodes.size());
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const double t=state[2*i],c=state[2*i+1];
            const double r=config.rate*(c-config.equilibrium_offset-config.equilibrium_slope*t);
            if(!std::isfinite(r))throw std::runtime_error("Non-finite heat_mass3d reaction rate");
            fields[0].values.push_back(t);
            fields[1].values.push_back(c);
            fields[2].values.push_back(r);
        }
        grid.points=mesh.nodes;
        grid.owners=mesh.owners;
        grid.integer_fields.push_back({"algebra_node_id",1,mesh.algebra_ids});
        grid.cells.reserve(mesh.cells3.size());
        for(const auto& cell:mesh.cells3)grid.cells.push_back({cell.global_id,cell.physical_tag,
            vtk_volume_type(cell.vertices),{cell.nodes.begin(),cell.nodes.begin()+cell.vertices}});
    });
    write_sampled_fields(comm,output,grid,fields);
}
} // namespace

void solve_heat_mass3d(MPI_Comm comm,const MeshPartition& mesh,const HeatMass3DConfig& config,
                       const SolverConfig& solver,const std::filesystem::path& output,bool inspect) {
    const auto plan=prepare(comm,mesh,config);
    LinearResult accepted;
    if(config.transient)local_stage(comm,"Heat/mass initial fields",[&] {
        accepted.values.reserve(2*mesh.nodes.size());
        for(const auto& node:mesh.nodes) {
            const double t=config.initial_temperature.evaluate(node.position);
            const double c=config.initial_concentration.evaluate(node.position);
            if(!std::isfinite(t)||!std::isfinite(c))throw std::runtime_error("Non-finite heat_mass3d initial field");
            accepted.values.push_back(t);
            accepted.values.push_back(c);
        }
    });
    LinearSystem system(comm,plan.layout,LinearSystem::OperatorKind::general);
    const int steps=config.transient?config.steps:1;
    int reuses=0;
    for(int k=0;k<steps;++k) {
        const bool reused=steps>1&&system.begin_assembly(LinearSystem::Assembly::reuse,plan.fixed);
        if(reused)++reuses;
        local_stage(comm,"Heat/mass assembly",[&] {
            for(std::size_t i=0;i<mesh.cells3.size();++i) {
                const auto& cell=mesh.cells3[i];
                const auto& local=plan.cells[i];
                auto load=local.op.rhs;
                if(config.transient) {
                    std::array<double,16> previous{};
                    for(int a=0;a<cell.vertices;++a) {
                        const auto offset=2*std::size_t(cell.nodes[a]);
                        previous[2*a]=accepted.values[offset];
                        previous[2*a+1]=accepted.values[offset+1];
                    }
                    add_heat_mass_history(config,cell.vertices,previous,local.op.mass,load);
                }
                system.add(2*cell.vertices,local.ids.data(),reused?nullptr:local.op.matrix.data(),load.data());
            }
        });
        system.constrain(plan.fixed,plan.prescribed);
        if(inspect) {
            report_plan(comm,mesh,plan,config,solver,output);
            return;
        }
        // LinearSystem checks convergence, physical residual and synchronized
        // ghost values before either component becomes the next history.
        accepted=system.solve(solver,true);
        if(mesh.rank==0&&solver.table_interval&&((k+1)%solver.table_interval==0||k+1==steps))
            console::linear(plan.layout.global,accepted.iterations,accepted.true_residual);
    }

    // Summing cell contributions to integral weights includes remote vertices
    // exactly once per supporting cell. No replicated global field is needed.
    std::array<double,3> totals{};
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
        totals[0]+=plan.weights[i];
        totals[1]+=plan.weights[i]*accepted.values[2*i];
        totals[2]+=plan.weights[i]*accepted.values[2*i+1];
    }
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,totals.data(),3,MPI_DOUBLE,MPI_SUM,comm));
    const double reaction=config.rate*(totals[2]-config.equilibrium_offset*totals[0]-config.equilibrium_slope*totals[1]);
    if(!(totals[0]>0)||!std::isfinite(totals[0])||!std::isfinite(totals[1])||!std::isfinite(totals[2])||!std::isfinite(reaction))
        throw std::runtime_error("Invalid heat_mass3d global integral");
    if(!output.empty())publish(comm,mesh,accepted.values,config,output);
    if(mesh.rank==0&&solver.table_interval) {
        console::summary("Integrals",{{"Temperature",totals[1]},{"Concentration",totals[2]},{"Reaction",reaction}});
    } else if(mesh.rank==0) {
        std::cout<<std::setprecision(17)<<"heat_mass3d steps="<<steps<<" time="<<(config.transient?config.dt*steps:0)
                 <<" volume="<<totals[0]<<" temperature_integral="<<totals[1]<<" concentration_integral="<<totals[2]
                 <<" reaction_integral="<<reaction<<" true_residual="<<accepted.true_residual
                 <<" rhs_norm="<<accepted.rhs_norm<<" operator_reuses="<<reuses<<" ksp="<<accepted.ksp_type<<" pc="<<accepted.pc_type<<'\n';
    }
}
} // namespace eonsim
