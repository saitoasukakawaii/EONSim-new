#pragma once
/** Private assembly bridge for the existing P1/Q1 and Tri3/P2 drivers.
 * The plan owns fixed geometry, resolved boundary data and algebra indices.
 * The workspace owns only disposable trial contributions, never time history.
 */
#include "eonsim/scalar_space.hpp"
#include "eonsim/scalar_operators.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/problem_plan.hpp"
#include "scalar_material_plan.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace eonsim::scalar_detail {

/// Work must be local: no MPI/PETSc collectives inside the callback. All ranks
/// finish the same error reduction before proceeding to collective operations.
template<class Work>
void local_stage(MPI_Comm comm,const std::string& phase,const Work& work) {
    int rank;MPI_Comm_rank(comm,&rank);
    std::string error;
    try {work();}catch(const std::exception& e){error=e.what();}
    int failed=error.empty()?std::numeric_limits<int>::max():rank,first;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);
    if(first==std::numeric_limits<int>::max())return;
    int length=static_cast<int>(error.size());MPI_Bcast(&length,1,MPI_INT,first,comm);
    error.resize(length);MPI_Bcast(error.data(),length,MPI_CHAR,first,comm);
    throw std::runtime_error(phase+" failed on rank "+std::to_string(first)+": "+error);
}

struct ScalarAssemblyCell {
    ScalarCellQuadrature quadrature;
    std::array<ScalarDiffusion2D,16> diffusivities{}; ///< Validated physical-XY point tensors.
    std::array<double,2> diffusion_divergence{}; ///< div(K), prepared only when manufactured forcing needs it.
    std::array<double,16> capacities{}; ///< Positive static values in the unchanged quadrature order.
    std::array<double,16> reactions{}; ///< Nonnegative static spatial bases, excluded from the history load.
    std::array<Point,4> xyz{};
    std::array<PetscInt,6> ids{};
};

struct ScalarAssemblyBoundary {
    ScalarBoundaryQuadrature quadrature;
    std::array<ScalarDiffusion2D,4> diffusivities{}; ///< Adjacent-cell law at the oriented edge points.
    std::array<double,4> robin_coefficients{}; ///< Positive spatial Robin bases; zero for non-Robin traces.
    std::array<Point,2> endpoints{};
    std::array<PetscInt,6> ids{};
    std::size_t cell=0;
    int local_edge=0;
    int tag=0;
};

struct ScalarDirichletDof {
    std::size_t local=0;
    std::vector<int> tags; ///< Original boundary-tag order, Dirichlet only.
};

struct ScalarAssemblyPlan {
    std::map<int,ScalarBoundary> boundaries;
    ScalarMaterialPlan materials;
    std::vector<ScalarAssemblyCell> cells;
    std::vector<ScalarAssemblyBoundary> traces; ///< Original exterior-edge order.
    std::vector<ScalarDirichletDof> dirichlet; ///< Owned DoFs only.
    std::vector<PetscInt> fixed;
    bool affine_robin=false; ///< Any configured Robin gradient; identity includes all resolved boundary laws.
    bool time_robin=false; ///< Any configured Robin time table, including zero/one tables.
    bool nullspace=false; ///< Steady, no Dirichlet, and zero effective t=0 reaction/Robin on actual support.
};

/// Collective preparation; layout construction remains outside the local stage.
/// No repartitioning/renumbering. Rebuild when geometry, space or config changes.
ScalarAssemblyPlan prepare_scalar_assembly(MPI_Comm comm,const ScalarSpace2D& space,
                                            const Scalar2DConfig& config);

struct ScalarAssemblyWorkspace {
    explicit ScalarAssemblyWorkspace(const ScalarAssemblyPlan& plan);
    std::vector<ScalarLocalSystem> contributions; ///< Cells, then natural traces.
    std::vector<double> values;
    std::vector<std::array<double,16>> reactions; ///< Disposable stage values; empty on the historical no-table path.
};

inline void emit_scalar_plan(MPI_Comm comm,const ScalarSpace2D& space,const Config& config,
                             const ScalarAssemblyPlan& prepared,const AlgebraLayout& layout,
                             double time,std::uint64_t signature,bool evaluated=true) {
    ProblemPlan plan;plan.model="scalar2d";plan.native_entry=space.quadratic()?"solve_scalar_p2":"solve_scalar2d";
    plan.fields={{"scalar",space.quadratic()?"Tri3/P2 nodal":"Tri3/P1 and Quad4/Q1",1,static_cast<GlobalId>(space.owned_size())}};
    plan.owned_constraints=prepared.fixed.size();
    for(std::size_t i=0;i<layout.diagonal.size();++i)plan.owned_graph_entries+=layout.diagonal[i]+layout.off_diagonal[i];
    plan.preconditioner="Jacobi default; native PETSc options apply at solve";
    plan.gauge=prepared.nullspace?"physical scalar integral zero":"none";
    const auto scheme=config.time_integration.scheme;
    plan.time_scheme=!config.scalar2d.transient?"steady":(scheme==TimeScheme::backward_euler?"be":(scheme==TimeScheme::bdf2?"bdf2":"generalized_alpha"));
    plan.evaluation_time=time;plan.events=config.time_control.events;plan.restart_supported=config.scalar2d.transient;
    plan.stages_evaluated=evaluated?1:0;
    plan.restart_signature=std::to_string(signature);plan.output=config.output;
    plan.relative_tolerance=config.solver.relative_tolerance;plan.absolute_tolerance=config.solver.absolute_tolerance;
    emit_problem_plan(comm,space.mesh(),plan);
}

/** Evaluate and validate all local trial data before any PETSc insertion.
 * Concrete driver callbacks retain their source/flux arithmetic and time layers:
 * source(ci,point,K,capacity,reaction)/natural(ei,point,K,robin) use the stage time;
 * essential uses the endpoint time. Templates
 * inline these two real callers without virtual/function-pointer qpoint dispatch.
 * reference is null for steady problems; otherwise effective_dt is the positive
 * time-mapping scale. Constant cells retain one capacity/effective_dt division;
 * affine cells use the cached point capacity for both their mass matrix and
 * history load. Reaction and Robin terms contribute only to the matrix evaluated at
 * the current solve's stage. Reaction time factors use time and share cached
 * values with manufactured forcing and diagnostics. Robin factors are evaluated
 * once per trace, with the same point value used by its matrix and natural/MMS
 * callback. Alpha lifting uses the accepted field.
 * load_only is valid only for a confirmed operator cache hit.
 * A failed call leaves disposable workspace data and never publishes a system.
 */
template<class Source,class Natural,class Essential>
void evaluate_scalar_assembly(MPI_Comm comm,const ScalarSpace2D& space,
                              const ScalarAssemblyPlan& plan,ScalarAssemblyWorkspace& workspace,
                              double effective_dt,const std::vector<double>* reference,
                              const std::vector<double>& accepted,bool stage,double alpha_f,
                              const Source& source,const Natural& natural,const Essential& essential,double time=0,
                              bool load_only=false) {
    local_stage(comm,space.quadratic()?"P2 assembly data":"Scalar assembly data",[&] {
        for(auto& item:workspace.contributions) {
            item.load_only=load_only;
            if(!load_only)item.matrix.fill(0);
            item.rhs.fill(0);
        }
        std::size_t slot=0;
        for(std::size_t ci=0;ci<plan.cells.size();++ci) {
            auto& element=workspace.contributions[slot++];
            const auto& capacity=plan.materials.cell_capacities[ci];
            const bool constant_capacity=capacity.is_constant();
            const double constant_mass=reference&&constant_capacity?capacity.constant()/effective_dt:0;
            const auto dofs=space.cell_dofs(ci);
            std::array<double,6> local_reference{};
            if(reference)for(std::size_t i=0;i<dofs.size();++i)local_reference[i]=(*reference)[dofs[i]];
            const auto& data=plan.cells[ci];
            const auto& reaction=plan.materials.cell_reactions[ci];
            const bool timed_reaction=static_cast<bool>(reaction.time_series());
            const double reaction_factor=timed_reaction?reaction.time_factor(time):1;
            if(timed_reaction)for(int a=0;a<space.mesh().cells2[ci].vertices;++a) {
                // Interior integration points cannot detect an overflow at a
                // closed-cell extremum of the affine spatial base times T(t).
                const double value=reaction.evaluate(data.xyz[a][0],data.xyz[a][1])*reaction_factor;
                if(!(value>=0)||!std::isfinite(value))
                    throw std::runtime_error("Scalar reaction must be nonnegative and finite at the solve stage");
            }
            for(std::size_t qi=0;qi<data.quadrature.points.size();++qi) {
                const auto& point=data.quadrature.points[qi];
                const double point_capacity=data.capacities[qi];
                double point_reaction=data.reactions[qi];
                if(timed_reaction) {
                    point_reaction*=reaction_factor;
                    if(!(point_reaction>=0)||!std::isfinite(point_reaction))
                        throw std::runtime_error("Scalar reaction must be nonnegative and finite at the solve stage");
                }
                if(!workspace.reactions.empty())workspace.reactions[ci][qi]=point_reaction;
                const double mass_coefficient=constant_capacity?constant_mass:
                    (reference?point_capacity/effective_dt:0);
                const auto& point_diffusivity=data.diffusivities[qi];
                add_scalar_volume_point(element,point,point_diffusivity,mass_coefficient,
                                        source(ci,point,point_diffusivity,point_capacity,point_reaction),reference?local_reference.data():nullptr,
                                        point_reaction);
            }
        }
        for(std::size_t ei=0;ei<plan.traces.size();++ei) {
            const auto& trace=plan.traces[ei];const auto& bc=plan.boundaries.at(trace.tag);
            if(bc.type==ScalarBoundary::Type::dirichlet)continue;
            auto& element=workspace.contributions[slot++];
            const bool timed_robin=bc.type==ScalarBoundary::Type::robin&&static_cast<bool>(bc.robin_coefficient.time_series());
            const double robin_factor=timed_robin?bc.robin_coefficient.time_factor(time):1;
            if(timed_robin)for(const auto& endpoint:trace.endpoints) {
                // A finite interior trace value cannot rule out overflow at a
                // closed-edge extremum. Zero factors do not skip base validation.
                const double value=bc.robin_coefficient.evaluate(endpoint[0],endpoint[1])*robin_factor;
                if(!(value>=0)||!std::isfinite(value))
                    throw std::runtime_error("Scalar Robin coefficient must be nonnegative and finite at the solve stage");
            }
            for(std::size_t qi=0;qi<trace.quadrature.points.size();++qi) {
                const auto& point=trace.quadrature.points[qi];
                double robin=trace.robin_coefficients[qi];
                if(timed_robin) {
                    robin*=robin_factor;
                    if(!(robin>=0)||!std::isfinite(robin))
                        throw std::runtime_error("Scalar Robin coefficient must be nonnegative and finite at the solve stage");
                }
                add_scalar_boundary_point(element,point,natural(ei,point,trace.diffusivities[qi],robin),robin);
            }
        }
        for(std::size_t i=0;i<plan.dirichlet.size();++i) {
            const auto& dof=plan.dirichlet[i];bool prescribed=false;double value=0;
            for(int tag:dof.tags) {
                const double next=essential(plan.boundaries.at(tag),space.point(dof.local));
                if(!std::isfinite(next))throw std::runtime_error("Non-finite scalar Dirichlet value");
                if(prescribed&&std::abs(value-next)>1e-12*std::max({1.,std::abs(value),std::abs(next)}))
                    throw std::runtime_error(space.quadratic()?"Conflicting P2 Dirichlet data":"Conflicting Dirichlet corner values");
                prescribed=true;value=next;
            }
            workspace.values[i]=stage?(1-alpha_f)*accepted[dof.local]+alpha_f*value:value;
            if(!std::isfinite(workspace.values[i]))throw std::runtime_error("Non-finite scalar Dirichlet lifting");
        }
        for(const auto& item:workspace.contributions) {
            if(!load_only)for(double x:item.matrix)if(!std::isfinite(x))throw std::runtime_error("Non-finite scalar matrix");
            for(double x:item.rhs)if(!std::isfinite(x))throw std::runtime_error("Non-finite scalar load");
        }
    });
}

/// Call only after evaluate_scalar_assembly succeeds on every rank. Preserve
/// cell/trace insertion order; LinearSystem owns symmetric lifting/nullspace.
void insert_scalar_assembly(LinearSystem& system,const ScalarAssemblyPlan& plan,
                            const ScalarAssemblyWorkspace& workspace);

} // namespace eonsim::scalar_detail
