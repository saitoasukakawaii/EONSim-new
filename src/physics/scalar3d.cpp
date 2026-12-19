#include "eonsim/scalar3d.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/vtu.hpp"
#include "eonsim/sampled_output.hpp"
#include "scalar_assembly.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>

namespace eonsim {
namespace {
using scalar_detail::local_stage;
int resolve_boundary(const MeshPartition& mesh,const std::string& name) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto value=std::stoll(name);
        if(value>0&&value<=std::numeric_limits<int>::max())return static_cast<int>(value);
    }
    int result=0;
    for(const auto& entry:mesh.physical_names)if(entry.first.first==2&&entry.second==name) {
        if(result)throw std::runtime_error("Ambiguous scalar 3D boundary name: "+name);
        result=entry.first.second;
    }
    if(!result)throw std::runtime_error("Unknown scalar 3D boundary: "+name);
    return result;
}
ScalarFunction3D manufactured_function(const std::string& name) {
    ScalarFunction3D f;
    if(name.empty())return f;
    if(name!="linear"&&name!="quadratic")throw std::runtime_error("Scalar 3D manufactured solution must be linear or quadratic");
    f.polynomial={1,1,2,3,0,0,0,0,0,0};
    if(name=="quadratic")f.polynomial[4]=f.polynomial[7]=f.polynomial[9]=1;
    return f;
}
double dot(const Point& a,const Point& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
void finite(double value,const char* message) {if(!std::isfinite(value))throw std::runtime_error(message);}
struct Contribution {
    int dofs=0;
    std::array<PetscInt,8> ids{};
    std::array<double,64> matrix{};
    std::array<double,8> rhs{};
};
struct Trace {std::size_t cell=0;int face=0,tag=0;};

// Keep each consecutive run of like cells together. Even interleaved input
// retains its original floating-point reduction and PETSc insertion order.
template<class Work> void visit_volume_cells(const std::vector<Cell3D>& cells,Work work) {
    std::size_t ci=0;
    const auto batch=[&](auto tag) {
        using T=decltype(tag);
        const auto& rule=Scalar3DVolumeRule<T>::get();
        do {
            work(tag,ci,cells[ci],rule);
            ++ci;
        } while(ci<cells.size()&&cells[ci].vertices==T::nodes);
    };
    while(ci<cells.size()) {
        switch(cells[ci].vertices) {
        case 4:batch(Tet4Topology{});break;
        case 5:batch(Pyramid5Topology{});break;
        case 6:batch(Prism6Topology{});break;
        case 8:batch(Hex8Topology{});break;
        default:throw std::runtime_error("Scalar 3D supports Tet4, Pyramid5, Prism6 and Hex8 only");
        }
    }
}
} // namespace

void solve_scalar3d(MPI_Comm comm,const MeshPartition& mesh,const Scalar3DConfig& config,
                    const SolverConfig& solver,const std::filesystem::path& output,bool inspect) {
    std::map<int,ScalarBoundary3D> boundaries;
    std::vector<std::array<Point,8>> coordinates;
    std::vector<Contribution> contributions;
    std::vector<Trace> traces;
    std::vector<PetscInt> fixed;
    std::vector<double> prescribed;
    ScalarFunction3D exact;
    bool nullspace=true;
    double local_volume=0,local_source=0;
    AlgebraLayout layout;
    local_stage(comm,"Scalar 3D geometry and data",[&] {
        if(config.degree!=1||config.assembly!=Scalar3DAssembly::assembled)
            throw std::runtime_error("Mixed-cell scalar3d requires degree one assembled execution; use solve_scalar_hex for Q2/Q3");
        if(!mesh.general3d||mesh.topological_dimension!=3)throw std::runtime_error("Scalar 3D requires its general3d mesh/partition");
        if(hdf5_output_enabled())throw std::runtime_error("Scalar 3D currently requires VTU output");
        if(!(config.diffusivity>0)||!std::isfinite(config.diffusivity))throw std::runtime_error("Scalar 3D diffusivity must be positive and finite");
        exact=manufactured_function(config.manufactured);
        for(double value:config.source.polynomial)finite(value,"Non-finite scalar 3D source coefficient");
        for(const auto& bc:config.boundaries) {
            const int tag=resolve_boundary(mesh,bc.region);
            if(!boundaries.emplace(tag,bc).second)throw std::runtime_error("Duplicate scalar 3D boundary tag/name");
            for(double value:bc.value.polynomial)finite(value,"Non-finite scalar 3D boundary coefficient");
            if(bc.type==ScalarBoundary3D::Type::robin&&(!(bc.coefficient>0)||!std::isfinite(bc.coefficient)))
                throw std::runtime_error("Scalar 3D Robin coefficient must be positive and finite");
            nullspace&=bc.type==ScalarBoundary3D::Type::neumann;
        }
        layout=make_field_layout(mesh,1,{{"scalar",{0}}},{{DofDomain::scalar,DofQuantity::scalar_value,0,4}});
        coordinates.resize(mesh.cells3.size());contributions.reserve(mesh.cells3.size()+mesh.faces3.size());
        std::map<std::vector<LocalId>,std::pair<std::size_t,int>> adjacent;
        visit_volume_cells(mesh.cells3,[&](auto tag,std::size_t ci,const Cell3D& cell,const auto& rule) {
            constexpr int N=decltype(tag)::nodes;
            const auto& topology=cell_topology3d(N);
            auto& xyz=coordinates[ci];Contribution contribution;contribution.dofs=N;
            for(int a=0;a<N;++a) {
                if(cell.nodes[a]<0||static_cast<std::size_t>(cell.nodes[a])>=mesh.nodes.size()||
                   std::find(cell.nodes.begin(),cell.nodes.begin()+a,cell.nodes[a])!=cell.nodes.begin()+a)
                    throw std::runtime_error("Invalid scalar 3D cell connectivity");
                xyz[a]=mesh.nodes[cell.nodes[a]].position;contribution.ids[a]=mesh.algebra_ids[cell.nodes[a]];
            }
            validate_scalar3d_geometry(xyz,N);
            rule.visit_validated(xyz,[&](const Scalar3DPoint& point) {
                const double source=config.manufactured.empty()?config.source.evaluate(point.position):-config.diffusivity*exact.laplacian();
                finite(source,"Non-finite scalar 3D source value");
                local_volume+=point.weight;local_source+=point.weight*source;
                for(int a=0;a<N;++a) {
                    contribution.rhs[a]+=point.weight*point.value[a]*source;
                    for(int b=0;b<N;++b)
                        contribution.matrix[a*N+b]+=point.weight*config.diffusivity*dot(point.gradient[a],point.gradient[b]);
                }
            });
            contributions.push_back(contribution);
            for(int f=0;f<topology.faces;++f) {
                std::vector<LocalId> key;
                for(int a=0;a<topology.face_vertices[f];++a)key.push_back(cell.nodes[topology.face_nodes[f][a]]);
                std::sort(key.begin(),key.end());adjacent[key]={ci,f};
            }
        });
        std::set<std::vector<LocalId>> seen_faces;
        for(const auto& face:mesh.faces3) {
            if(face.vertices!=3&&face.vertices!=4)throw std::runtime_error("Invalid scalar 3D face topology");
            std::vector<LocalId> key(face.nodes.begin(),face.nodes.begin()+face.vertices);std::sort(key.begin(),key.end());
            if(!seen_faces.insert(key).second)throw std::runtime_error("Duplicate scalar 3D exterior face");
            const auto found=adjacent.find(key);
            if(found==adjacent.end())throw std::runtime_error("Scalar 3D exterior face has no local adjacent cell");
            const auto boundary=boundaries.find(face.physical_tag);
            if(boundary==boundaries.end())throw std::runtime_error("Every scalar 3D exterior face needs a boundary condition");
            const auto& bc=boundary->second;const auto ci=found->second.first;const int f=found->second.second;
            traces.push_back({ci,f,face.physical_tag});
            if(bc.type==ScalarBoundary3D::Type::dirichlet)continue;
            const auto& cell=mesh.cells3[ci];Contribution contribution;contribution.dofs=cell.vertices;
            for(int a=0;a<cell.vertices;++a)contribution.ids[a]=mesh.algebra_ids[cell.nodes[a]];
            const auto quadrature=make_scalar3d_trace_quadrature(coordinates[ci],cell.vertices,f);
            const double robin=bc.type==ScalarBoundary3D::Type::robin?bc.coefficient:0;
            for(const auto& point:quadrature.points) {
                const double value=config.manufactured.empty()?bc.value.evaluate(point.position):
                    config.diffusivity*dot(exact.gradient(point.position),point.normal)+robin*exact.evaluate(point.position);
                finite(value,"Non-finite scalar 3D natural boundary data");
                for(int a=0;a<cell.vertices;++a) {
                    contribution.rhs[a]+=point.weight*point.value[a]*value;
                    if(robin!=0)for(int b=0;b<cell.vertices;++b)
                        contribution.matrix[a*cell.vertices+b]+=point.weight*robin*point.value[a]*point.value[b];
                }
            }
            contributions.push_back(contribution);
        }
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            bool have_value=false;double value=0;
            for(int tag:mesh.node_boundary_tags[n]) {
                const auto found=boundaries.find(tag);
                if(found==boundaries.end())throw std::runtime_error("Unknown scalar 3D owned boundary tag");
                const auto& bc=found->second;
                if(bc.type!=ScalarBoundary3D::Type::dirichlet)continue;
                const double next=config.manufactured.empty()?bc.value.evaluate(mesh.nodes[n].position):exact.evaluate(mesh.nodes[n].position);
                finite(next,"Non-finite scalar 3D Dirichlet data");
                if(have_value&&std::abs(next-value)>1e-12*std::max({1.,std::abs(next),std::abs(value)}))
                    throw std::runtime_error("Conflicting scalar 3D Dirichlet corner values");
                value=next;have_value=true;
            }
            if(have_value) {fixed.push_back(mesh.algebra_ids[n]);prescribed.push_back(value);}
        }
        for(const auto& contribution:contributions) {
            for(double value:contribution.matrix)finite(value,"Non-finite scalar 3D local matrix");
            for(double value:contribution.rhs)finite(value,"Non-finite scalar 3D local load");
        }
        finite(local_volume,"Non-finite scalar 3D volume");finite(local_source,"Non-finite scalar 3D source integral");
    });
    for(const auto& boundary:boundaries) {
        int local=0,global=0;for(const auto& face:mesh.faces3)local|=face.physical_tag==boundary.first;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
        if(!global)throw std::runtime_error("Scalar 3D configured boundary is absent from the mesh");
    }
    const std::array<double,2> local_totals{{local_volume,local_source}};
    std::array<double,2> totals{};
    MPI_Allreduce(local_totals.data(),totals.data(),totals.size(),MPI_DOUBLE,MPI_SUM,comm);
    for(double value:totals)finite(value,"Non-finite global scalar 3D volume or source integral");
    if(!(totals[0]>0))throw std::runtime_error("Scalar 3D total volume must be positive");
    LinearSystem system(comm,layout);
    for(const auto& contribution:contributions)
        system.add(contribution.dofs,contribution.ids.data(),contribution.matrix.data(),contribution.rhs.data());
    system.constrain(fixed,prescribed);
    if(nullspace)system.constant_nullspace(1e-11);
    if(inspect) {
        ProblemPlan plan;plan.model="scalar3d";plan.native_entry="solve_scalar3d";
        plan.fields={{"scalar","",1,static_cast<GlobalId>(mesh.owned_nodes),true}};
        plan.owned_constraints=fixed.size();
        for(std::size_t i=0;i<layout.diagonal.size();++i)plan.owned_graph_entries+=layout.diagonal[i]+layout.off_diagonal[i];
        plan.preconditioner="Jacobi default; native PETSc options apply at solve";
        plan.gauge=nullspace?"physical scalar integral zero":"none";plan.output=output;
        plan.stages_evaluated=1;
        plan.relative_tolerance=solver.relative_tolerance;plan.absolute_tolerance=solver.absolute_tolerance;
        emit_problem_plan(comm,mesh,plan);return;
    }
    auto solved=system.solve(solver,true);
    // Physical means use the same volume measure, not algebra-node averages.
    std::array<double,3> local_moments{{local_volume,0,0}},moments{};
    local_stage(comm,"Scalar 3D mean",[&] {
        visit_volume_cells(mesh.cells3,[&](auto tag,std::size_t ci,const Cell3D& cell,const auto& rule) {
            constexpr int N=decltype(tag)::nodes;
            rule.visit_validated(coordinates[ci],[&](const Scalar3DPoint& point) {
                double u=0;for(int a=0;a<N;++a)u+=point.value[a]*solved.values[cell.nodes[a]];
                local_moments[1]+=point.weight*u;
                if(!config.manufactured.empty())local_moments[2]+=point.weight*exact.evaluate(point.position);
            });
        });
        for(double value:local_moments)finite(value,"Non-finite scalar 3D mean integral");
    });
    MPI_Allreduce(local_moments.data(),moments.data(),moments.size(),MPI_DOUBLE,MPI_SUM,comm);
    for(double value:moments)finite(value,"Non-finite global scalar 3D mean integral");
    if(!(moments[0]>0)||!std::isfinite(moments[0]))throw std::runtime_error("Scalar 3D total volume must be positive and finite");
    const double shift=nullspace?moments[1]/moments[0]:0,exact_shift=nullspace?moments[2]/moments[0]:0;
    if(nullspace)for(auto& value:solved.values)value-=shift;
    std::array<double,5> local_metrics{{0,0,0,0,local_source}},metrics{};
    double local_max_error=0,max_error=0;
    local_stage(comm,"Scalar 3D diagnostics",[&] {
        visit_volume_cells(mesh.cells3,[&](auto tag,std::size_t ci,const Cell3D& cell,const auto& rule) {
            constexpr int N=decltype(tag)::nodes;
            rule.visit_validated(coordinates[ci],[&](const Scalar3DPoint& point) {
                double u=0;Point gradient{};
                for(int a=0;a<N;++a) {
                    const double coefficient=solved.values[cell.nodes[a]];u+=point.value[a]*coefficient;
                    for(int d=0;d<3;++d)gradient[d]+=point.gradient[a][d]*coefficient;
                }
                local_metrics[0]+=point.weight*u;
                if(!config.manufactured.empty()) {
                    const double error=u-exact.evaluate(point.position)+exact_shift;
                    const auto expected=exact.gradient(point.position);
                    for(int d=0;d<3;++d)gradient[d]-=expected[d];
                    local_metrics[1]+=point.weight*error*error;local_metrics[2]+=point.weight*dot(gradient,gradient);
                }
            });
        });
        for(const auto& trace:traces) {
            const auto& cell=mesh.cells3[trace.cell];
            const auto quadrature=make_scalar3d_trace_quadrature(coordinates[trace.cell],cell.vertices,trace.face);
            for(const auto& point:quadrature.points) {
                Point gradient{};
                for(int a=0;a<cell.vertices;++a)for(int d=0;d<3;++d)
                    gradient[d]+=point.gradient[a][d]*solved.values[cell.nodes[a]];
                local_metrics[3]+=point.weight*config.diffusivity*dot(gradient,point.normal);
            }
        }
        if(!config.manufactured.empty())for(std::size_t n=0;n<mesh.owned_nodes;++n)
            local_max_error=std::max(local_max_error,std::abs(solved.values[n]-exact.evaluate(mesh.nodes[n].position)+exact_shift));
        for(double value:local_metrics)finite(value,"Non-finite scalar 3D diagnostic");
    });
    MPI_Allreduce(local_metrics.data(),metrics.data(),metrics.size(),MPI_DOUBLE,MPI_SUM,comm);
    for(double value:metrics)finite(value,"Non-finite global scalar 3D diagnostic");
    MPI_Allreduce(&local_max_error,&max_error,1,MPI_DOUBLE,MPI_MAX,comm);
    if(!output.empty()) {
        std::vector<PointField> fields{{"u",1,solved.values}};
        if(!config.manufactured.empty()) {
            PointField expected{"u_exact",1,{}},error{"nodal_error",1,{}};
            expected.values.reserve(mesh.nodes.size());error.values.reserve(mesh.nodes.size());
            for(std::size_t n=0;n<mesh.nodes.size();++n) {
                const double value=exact.evaluate(mesh.nodes[n].position)-exact_shift;
                expected.values.push_back(value);error.values.push_back(solved.values[n]-value);
            }
            fields.push_back(std::move(expected));fields.push_back(std::move(error));
        }
        SampledGrid grid;grid.points=mesh.nodes;grid.owners=mesh.owners;
        grid.integer_fields.push_back({"algebra_node_id",1,mesh.algebra_ids});
        grid.cells.reserve(mesh.cells3.size());
        for(const auto& cell:mesh.cells3)grid.cells.push_back({cell.global_id,cell.physical_tag,
            vtk_volume_type(cell.vertices),
            {cell.nodes.begin(),cell.nodes.begin()+cell.vertices}});
        // This writer owns schema agreement, piece failure synchronization and
        // atomic publication. Do not put its collectives inside a local stage.
        write_sampled_fields(comm,output,grid,fields);
    }
    if(mesh.rank==0&&solver.table_interval) {
        console::linear(mesh.global_nodes,solved.iterations,solved.true_residual);
        console::summary("Scalar",{{"Integral",metrics[0]},{"Flux balance",metrics[3]+metrics[4]}});
        if(!config.manufactured.empty()) console::summary("Error",{{"L2",std::sqrt(metrics[1])},{"H1 seminorm",std::sqrt(metrics[2])}});
    } else if(mesh.rank==0) {
        std::cout<<std::setprecision(17)<<"scalar3d cells="<<mesh.global_cells<<" dofs="<<mesh.global_nodes
                 <<" volume="<<moments[0]<<" integral="<<metrics[0]<<" boundary_flux="<<metrics[3]
                 <<" source_integral="<<metrics[4]<<" flux_balance="<<metrics[3]+metrics[4]
                 <<" true_residual="<<solved.true_residual<<" nullspace="<<nullspace;
        if(!config.manufactured.empty())std::cout<<" nodal_error="<<max_error<<" l2_error="<<std::sqrt(metrics[1])<<" h1_error="<<std::sqrt(metrics[2]);
        std::cout<<"\nstatus=success\n";
    }
}
} // namespace eonsim
