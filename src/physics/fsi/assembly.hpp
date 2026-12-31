#pragma once
#include "assembly_events.hpp"
#include "assembly_plan.hpp"
#include "coo_tiles.hpp"
#include "boundary.hpp"
#include "state.hpp"
#include "rcr_coupling.hpp"
#include "../../core/gpu_device.hpp"
#include "eonsim/fsi_element.hpp"
#include "eonsim/motion.hpp"
#include <memory>

namespace eonsim::fsi_detail {
class GpuVolumeBatch;
struct VolumeResult;
struct FsiVolumeStorage;
enum class FsiBatchFailure { none,worker,insert,worker_fatal,insert_fatal };
/// One agreed execution protocol per communicator, fixed for all attempts.
struct FsiExecutionOptions {
    gpu::Options gpu;
    PetscBool direct_vms=PETSC_FALSE,high_order=PETSC_FALSE;
    PetscBool finite_difference=PETSC_FALSE,coo=PETSC_FALSE,coo_runs=PETSC_TRUE,residual_coo=PETSC_TRUE;
    PetscBool coo_tiles=PETSC_FALSE;
    PetscBool matrix_free=PETSC_FALSE,reduced_pc=PETSC_FALSE,partial_assembly=PETSC_FALSE;
    PetscBool action_simd=PETSC_FALSE,action_overlap=PETSC_FALSE,overlap=PETSC_FALSE;
    PetscBool assembly_report=PETSC_FALSE,step_timing=PETSC_FALSE,verify_projection_action=PETSC_FALSE;
    PetscInt threads=1,writers=0,power_audit_step=0,weak_form_step=0;
    std::string weak_form_prefix;
    bool pcd=false;
    FsiBatchFailure batch_failure=FsiBatchFailure::none;
    std::string failure_name;
};
FsiExecutionOptions read_fsi_execution(MPI_Comm comm,const MeshPartition& mesh,const Config& config);

/// Scratch and frozen action data live for the complete nonlinear time session.
/// Worker buffers are private; all PETSc insertion remains on the main thread.
struct FsiAssemblyWorkspace {
    std::shared_ptr<GpuVolumeBatch> gpu_volumes;
    static constexpr std::size_t batch_size=64;
    std::vector<double> assembly_state,element_residual,element_tangent,action_state,action_direction;
    // Fixed reduced rows and local direction slots; refresh numerical entries at every Newton freeze.
    struct PortActionEntry { PetscInt row,local_column; double value; };
    std::vector<PortActionEntry> port_action;
    std::vector<FsiElementLinearization> fluid_action_cache;
    std::vector<SolidElementLinearization> solid_action_cache;
    std::vector<std::size_t> fluid_cache_slot,solid_cache_slot;
    // Partial assembly holds geometry and physical coefficients at points
    // in the same typed order as FsiVolumeStorage. No dense cell Jacobians.
    std::tuple<std::vector<MappedActionPoint<Pyramid5Topology>>,std::vector<MappedActionPoint<Prism6Topology>>,
               std::vector<MappedActionPoint<Hex8Topology>>,std::vector<MappedActionPacket<Pyramid5Topology>>,
               std::vector<MappedActionPacket<Prism6Topology>>,std::vector<MappedActionPacket<Hex8Topology>>> mapped_cache;
    template<class T> MappedActionPacket<T>* mapped_packets(std::size_t flow,bool high) {
        return std::get<std::vector<MappedActionPacket<T>>>(mapped_cache).data()+flow*MappedActionPacket<T>::count(high);
    }
    template<class T> MappedActionPoint<T>* mapped_points(std::size_t flow,bool high) {
        return std::get<std::vector<MappedActionPoint<T>>>(mapped_cache).data()+flow*MappedActionPoint<T>::count(high);
    }
    std::size_t mapped_bytes() const noexcept {
        return std::apply([](const auto&... v){return ((v.capacity()*sizeof(v[0]))+...);},mapped_cache);
    }
    // Vector headers are mutated by assign() in parallel. Keep those for
    // different workers on separate cache lines, even for residual-only calls.
    struct alignas(64) WorkerScratch {std::vector<double> residual,tangent;};
    std::vector<WorkerScratch> workers;
    FsiCooTiles tiles;
    std::size_t batch_stride=0;
    // Uninitialized padding is never read. Only successful worker batches
    // publish cell.active.dofs() residuals and its square tangent per slot.
    std::unique_ptr<double[]> batch_residual,batch_tangent;
    FsiAssemblyEvents events;
    const FsiAssemblyEvents unmeasured;
    bool batch_failure_injected=false,batch_failure_reported=false;
    int actual_team=1;
    bool team_reported=false,direct_reported=false;
    int batch_failure_thread=-1,batch_failure_team=0;
    std::size_t batch_failure_batch=0;
    bool verify_worker_failure,verify_insert_failure;
    unsigned long long prepared_action_cells=0,cached_action_cells=0,simd_action_batches=0,full_action_batches=0;
    unsigned long long mapped_action_packets=0;
    bool action_ready=false;
    FsiAssemblyWorkspace(MPI_Comm comm,const MeshPartition& mesh,const ReducedLayout& reduced,
        const std::vector<bool>& fluid_cell,const std::vector<bool>& solid_cell,
        const FsiAssemblyPlan& assembly_plan,const FsiExecutionOptions& options,bool assembly_report);
    void inject_batch_failure(const FsiExecutionOptions& options,std::size_t begin);
};

/// A concrete borrowed view of one trial time stage. No history is committed by
/// residual, tangent or exact-action evaluation. Callbacks must not outlive it.
template<bool Elastic> struct FsiStepAssembly {
    using Layout=CoupledComponents<Space3::dimension,Elastic>;
    static constexpr int nc=Layout::components;
    static constexpr std::size_t batch_size=FsiAssemblyWorkspace::batch_size;
    const MeshPartition& mesh;
    const ReducedLayout& reduced;
    const FsiConfig& f;
    const std::vector<bool>& fluid_cell;
    const std::vector<bool>& solid_cell;
    const std::vector<FsiElementData>& data;
    const std::vector<Tet4Geometry>& solid_geometry;
    const FsiVolumeStorage& volumes;
    const std::vector<std::size_t>& support_offsets;
    const std::vector<CellWallSupport>& support_faces;
    const FsiAssemblyPlan& assembly_plan;
    FsiCouplingPattern cell_blocks;
    const std::vector<std::size_t>& halo_slots;
    const std::vector<Point>& inlet_values;
    const std::vector<bool>& inlet_nodes;
    const std::vector<double>& reference_d;
    const std::vector<double>& reference_physical;
    const RigidState& reference_body;
    const std::vector<RcrStage>& outlet_stages;
    double stage_inlet_scale,mesh_dt,solid_dt;
    const FsiExecutionOptions& options;
    NonlinearSystem& system;
    FsiAssemblyWorkspace& workspace;
    const FsiAcceptedState& accepted_state;
    const FsiKinematics& maps;
    const std::vector<int>& young_group; // -1 = fallback scalar, otherwise index into f.young_groups.
    const std::vector<double>* owned_young=nullptr; // rank-local physical coefficients in mesh cell order
    const FsiConfig::YoungGroup* group_at(std::size_t e) const {
        const int i=young_group.empty()?-1:young_group[e];
        return i<0?nullptr:&f.young_groups.at(static_cast<std::size_t>(i));
    }
    double cell_density(std::size_t e,double fallback) const {
        const auto* g=group_at(e);
        return g?g->density.value_or(fallback):fallback;
    }
    double cell_poisson(std::size_t e) const {
        const auto* g=group_at(e);
        return g?g->poisson.value_or(f.poisson):f.poisson;
    }
    SolidLaw cell_law(std::size_t e) const {
        const auto* g=group_at(e);
        return g?g->law.value_or(f.solid_law):f.solid_law;
    }
    double cell_young(std::size_t e,double fallback) const {
        if(owned_young)return owned_young->at(e);
        const int group=young_group.empty()?-1:young_group[e];
        return group<0?fallback:f.young_groups.at(static_cast<std::size_t>(group)).value;
    }

    Tet4Vector::State<double> gradient_reference(std::size_t e,
        const Tet4Vector::State<double>& stage,const Tet4Vector::State<double>& absolute) const;
    void expand_slot(const std::vector<double>& x,std::vector<double>& full,std::size_t i) const;
    void expand_into(const std::vector<double>& x,std::vector<double>& full,bool owned_only=false) const;
    std::vector<double> expand(const std::vector<double>& x) const;
    void local_residual(std::size_t e,const std::vector<double>& full,bool tangent,
        FsiCellComponents active,std::vector<double>& r,std::vector<double>& j,const FsiAssemblyEvents& log,
        bool exact_tangent=false,const FsiStageParameters* parameters=nullptr,double* batch_target=nullptr,
        const VolumeResult* volume=nullptr,bool direct_kernel=false) const;
    void mapped_local(std::size_t e,const std::vector<double>& full,FsiCellComponents active,
        double* result,double* tangent,const FsiAssemblyEvents& log,
        const std::vector<double>* direction=nullptr,const FsiStageParameters* parameters=nullptr,
        const VolumeResult* volume=nullptr) const;
    void assemble_phase(const std::vector<double>& x,Vec r,Mat j,
        const std::vector<std::size_t>* cells,bool owned_phase);
    void prepare_action(const std::vector<double>& x);
    void action_phase(const std::vector<double>& direction,
        Vec output,const std::vector<std::size_t>* cells,bool owned_phase);
    /// Verification-only collective on a solved projected state: exact global
    /// action versus assembled element tangents and an independent central residual difference.
    std::array<double,3> verify_projected_action(MPI_Comm,const std::vector<double>& x,const std::string& field);
};
// Reference-only stage observer. Reassemble exact reduced derivatives, with
// frozen time/history and no dependence on the nonlinear PC's stored matrix.
struct FsiHistoryInputs {
    const TimeDerivative& derivative;
    const FsiTrialState<true>& trial;
    const std::vector<double>& endpoint_physical;
    const std::vector<OutletState>& endpoint_outlets;
    bool local_actions=false,recompute=false;
};
void observe_history_linearization(MPI_Comm,const FsiStepAssembly<true>&,
    const std::vector<double>&,const FsiHistoryInputs&,FsiStageLinearizationView,const FsiStageObserver&);
void observe_stage_linearization(MPI_Comm,const FsiStepAssembly<true>&,
    const std::vector<double>&,int step,int attempt,double evaluation_time,double dt,
    double pressure,const FsiStageObserver&,const FsiHistoryInputs* history=nullptr);
extern template struct FsiStepAssembly<false>;
extern template struct FsiStepAssembly<true>;

} // namespace eonsim::fsi_detail
