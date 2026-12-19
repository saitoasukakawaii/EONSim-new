#include "eonsim/poisson.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/problem_plan.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim {
namespace {
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point begin) { return std::chrono::duration<double>(Clock::now()-begin).count(); }

double exact_value(ExactSolution solution, const Point& x)
{
    double value = 1.0 + x[0] + 2.0*x[1] + 3.0*x[2];
    if (solution == ExactSolution::quadratic) value += x[0]*x[0] + 2.0*x[1]*x[1] + 3.0*x[2]*x[2];
    return value;
}
Point exact_gradient(ExactSolution solution, const Point& x)
{
    if (solution == ExactSolution::quadratic) return {1.0+2.0*x[0], 2.0+4.0*x[1], 3.0+6.0*x[2]};
    return {1.0, 2.0, 3.0};
}

ScalarDofMap make_dofs(MPI_Comm comm, const MeshPartition& mesh, const Config& config)
{
    ScalarDofMap dofs;
    std::vector<int> available(config.dirichlet_tags.size(),0),global(available.size());
    collective::local_stage(comm,"Poisson Dirichlet data",[&] {
        if(mesh.nodes.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()))
            throw std::runtime_error("Mesh exceeds the index range of this PETSc build");
        dofs.local_to_algebra=mesh.algebra_ids;
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const auto& tags=mesh.node_boundary_tags[i];
            for(int tag:tags) {
                const auto it=std::find(config.dirichlet_tags.begin(),config.dirichlet_tags.end(),tag);
                if(it==config.dirichlet_tags.end())
                    throw std::runtime_error("Manufactured Poisson requires Dirichlet data on every exterior face");
                available[it-config.dirichlet_tags.begin()]=1;
            }
            if(i<mesh.owned_nodes&&!tags.empty()) {
                dofs.dirichlet_nodes.push_back(static_cast<LocalId>(i));
                dofs.dirichlet_values.push_back(exact_value(config.exact_solution,mesh.nodes[i].position));
                if(!std::isfinite(dofs.dirichlet_values.back())) throw std::runtime_error("Non-finite boundary value");
            }
        }
    });
    collective::check(comm,MPI_Allreduce(available.data(),global.data(),static_cast<int>(global.size()),MPI_INT,MPI_MAX,comm));
    if(std::find(global.begin(),global.end(),0)!=global.end()) throw std::runtime_error("Dirichlet physical tag absent from mesh");
    return dofs;
}

template<class T>
auto element_system(const VolumeGeometry<T>& geometry,double diffusivity,double source)
{
    if constexpr(T::affine) {
        // Preserve the exact simplex moments and operation order of the Tet4 kernel.
        return poisson_element(geometry,diffusivity,source);
    } else {
        using Layout=NodalLayout<T,1>;
        LinearElementSystem<Layout> element{};
        for_each_volume_point<T>(geometry,[&](const auto& q) {
            for(int a=0;a<T::nodes;++a) {
                element.load[a]+=q.weight*q.value[a]*source;
                for(int b=0;b<T::nodes;++b)
                    element.stiffness[Layout::matrix(a,b)]+=q.weight*diffusivity*volume_dot(q.gradient[a],q.gradient[b]);
            }
        });
        return element;
    }
}

// The low-order simplex assembly rule does not integrate squared quadratic
// errors. Keep Gauss-4 Duffy here, and use the physical mapped rule elsewhere.
void evaluate_errors(const MeshPartition& mesh,const MechanicsCells<>& cells,
                     ExactSolution solution,PoissonResult& result)
{
    double l2_squared=0.,h1_squared=0.;
    const auto accumulate=[&](double weight,const Point& x,double value,const Point& gradient) {
        const double error=value-exact_value(solution,x);
        l2_squared+=weight*error*error;
        const auto exact_grad=exact_gradient(solution,x);
        for(int d=0;d<Space3::dimension;++d)
            h1_squared+=weight*(gradient[d]-exact_grad[d])*(gradient[d]-exact_grad[d]);
    };
    cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& geometry) {
        using T=decltype(tag);
        std::array<double,T::nodes> u;
        for(int a=0;a<T::nodes;++a) u[a]=result.linear.values[nodes[a]];
        result.volume+=geometry.volume;
        if constexpr(T::affine) {
            Point gradient{};
            double average=0.;
            for(int a=0;a<T::nodes;++a) {
                average+=u[a]*T::mean_weight;
                for(int d=0;d<Space3::dimension;++d) gradient[d]+=u[a]*geometry.gradients[a][d];
            }
            result.solution_integral+=geometry.volume*average;
            for(const auto& q:ErrorQuadrature::points) {
                Point x{};
                double value=0.;
                for(int a=0;a<T::nodes;++a) {
                    value+=q.shape[a]*u[a];
                    for(int d=0;d<Space3::dimension;++d) x[d]+=q.shape[a]*mesh.nodes[nodes[a]].position[d];
                }
                accumulate(geometry.volume*q.weight,x,value,gradient);
            }
        } else {
            for_each_volume_point<T>(geometry,[&](const auto& q) {
                Point gradient{};
                double value=0.;
                for(int a=0;a<T::nodes;++a) {
                    value+=q.value[a]*u[a];
                    for(int d=0;d<Space3::dimension;++d) gradient[d]+=(u[a]-u[0])*q.gradient[a][d];
                }
                result.solution_integral+=q.weight*value;
                accumulate(q.weight,q.position,value,gradient);
            });
        }
    });
    result.l2_error=std::sqrt(l2_squared);
    result.h1_seminorm_error=std::sqrt(h1_squared);
    if(!std::isfinite(result.volume)||!std::isfinite(result.solution_integral)||
       !std::isfinite(result.l2_error)||!std::isfinite(result.h1_seminorm_error))
        throw std::runtime_error("Non-finite manufactured-solution diagnostic");
}

} // namespace

PoissonResult solve_poisson(MPI_Comm communicator, const MeshPartition& mesh,
                            const Config& config, bool full_diagnostics)
{
    PoissonResult result;
    auto start = Clock::now();
    const auto dofs = make_dofs(communicator, mesh, config);
    result.constrained_dofs = dofs.dirichlet_nodes.size();
    MechanicsCells<> cells;
    AlgebraLayout layout;
    collective::local_stage(communicator,"Poisson mesh geometry",[&] {
        cells.prepare(mesh);
        layout=make_field_layout(mesh,1,{{"scalar",{0}}});
    });
    LinearSystem system(communicator, layout);
    result.prepare_seconds = seconds(start);
    start = Clock::now();
    const double source = config.exact_solution == ExactSolution::quadratic ? -12.0 * config.diffusivity : 0.0;
    if (!std::isfinite(source)) throw std::runtime_error("Non-finite Poisson source");
    std::vector<PetscInt> boundary_ids;
    collective::local_stage(communicator,"Poisson volume assembly",[&] {
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& geometry) {
            using T=decltype(tag);
            std::array<PetscInt,T::nodes> indices;
            for(int a=0;a<T::nodes;++a)
                indices[a]=static_cast<PetscInt>(dofs.local_to_algebra[nodes[a]]);
            const auto element=element_system<T>(geometry,config.diffusivity,source);
            for(double value:element.stiffness)
                if(!std::isfinite(value)) throw std::runtime_error("Non-finite element stiffness");
            for(double value:element.load)
                if(!std::isfinite(value)) throw std::runtime_error("Non-finite element load");
            system.add(T::nodes,indices.data(),element.stiffness.data(),element.load.data());
        });
        for(auto local:dofs.dirichlet_nodes)
            boundary_ids.push_back(static_cast<PetscInt>(dofs.local_to_algebra[local]));
    });
    system.constrain(boundary_ids,dofs.dirichlet_values);
    if(config.inspect) {
        ProblemPlan plan;plan.model="poisson";plan.native_entry="solve_poisson";
        plan.fields={{"scalar","",1,static_cast<GlobalId>(mesh.owned_nodes),true}};
        plan.owned_constraints=boundary_ids.size();
        for(std::size_t i=0;i<layout.diagonal.size();++i)plan.owned_graph_entries+=layout.diagonal[i]+layout.off_diagonal[i];
        plan.preconditioner="Jacobi default; native PETSc options apply at solve";
        plan.stages_evaluated=1;
        plan.output=config.output;plan.relative_tolerance=config.solver.relative_tolerance;plan.absolute_tolerance=config.solver.absolute_tolerance;
        emit_problem_plan(communicator,mesh,plan);return result;
    }
    result.assembly_seconds = seconds(start);
    start = Clock::now();
    result.linear = system.solve(config.solver, full_diagnostics);
    result.solve_seconds = seconds(start);
    start = Clock::now();
    collective::local_stage(communicator,"Poisson diagnostics",[&] {
        result.exact_values.reserve(mesh.nodes.size());
        for(const auto& node:mesh.nodes) result.exact_values.push_back(exact_value(config.exact_solution,node.position));
        for(std::size_t i=0;i<dofs.dirichlet_nodes.size();++i)
            result.boundary_max_error=std::max(result.boundary_max_error,
                std::abs(result.linear.values[dofs.dirichlet_nodes[i]]-dofs.dirichlet_values[i]));
        evaluate_errors(mesh,cells,config.exact_solution,result);
    });
    double local[] = {result.volume, result.solution_integral, result.l2_error*result.l2_error,
                      result.h1_seminorm_error*result.h1_seminorm_error, static_cast<double>(result.constrained_dofs)};
    double global[5]{};
    collective::check(communicator,MPI_Allreduce(local,global,5,MPI_DOUBLE,MPI_SUM,communicator));
    for(double value:global) if(!std::isfinite(value))
        throw std::runtime_error("Non-finite global Poisson diagnostic");
    result.volume = global[0]; result.solution_integral = global[1];
    result.l2_error = std::sqrt(global[2]); result.h1_seminorm_error = std::sqrt(global[3]);
    result.constrained_dofs = static_cast<std::size_t>(global[4]);
    double maximum = 0.0;
    collective::check(communicator,MPI_Allreduce(&result.boundary_max_error,&maximum,1,MPI_DOUBLE,MPI_MAX,communicator));
    result.boundary_max_error = maximum;
    result.error_seconds = seconds(start);
    return result;
}
} // namespace eonsim
