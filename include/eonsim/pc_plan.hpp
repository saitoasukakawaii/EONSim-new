#pragma once
#include "eonsim/linear_system.hpp"
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string_view>
namespace eonsim {
/** Immutable owned-only indices. parent_rows address the immediate parent Mat;
 * root_rows preserve provenance. begin/global describe this node's submatrix.
 * No borrowed PETSc handles: a plan can outlive a solve's SNES/PC.
 */
struct PcBlock {
    std::string name;
    bool schur=false, nodal_schur=false, coupled_velocity=false, twolevel_velocity=false;
    bool gamg_velocity=false, boomeramg_velocity=false, rigid_velocity_modes=false;
    bool field_amg_velocity=false;
    // 1 probes row provenance, 2 attaches rigid modes, 3 selects aggregate AMG
    // during planning, 4 uses rigid RAS, 5 applies bounded two-sided correction,
    // 6 selects PETSc HPDDM on the structure principal block.
    int solid_modes=0;
    std::vector<std::array<double,6>> solid_candidates;
    std::vector<unsigned char> solid_interface;
    // Opt-in field-local interpolation hints in the reduced leaf's actual row order.
    // Component 3 marks an auxiliary port, outside the nodal pressure space.
    int near_modes=0;
    std::vector<unsigned char> near_components;
    std::vector<std::array<double,3>> near_coordinates;
    bool monolithic_mg=false;
    std::vector<DofKey> monolithic_semantics;
    std::vector<std::array<double,3>> monolithic_coordinates;
    std::vector<unsigned char> monolithic_interface;
    int pressure_schur=0; ///< 0=native/nodal; 3=LSC, 4=BFBt, 5=physical PCD, 6=structural compliance.
    std::vector<std::vector<PetscInt>> pressure_fluid_groups,pressure_structure_groups; ///< Root rows.
    bool interface_patch=false,patch_single_precision=false;
    PetscInt patch_overlap=1,patch_maximum_size=256,patch_refinement_steps=3;
    double patch_refinement_tolerance=1e-10,patch_damping=1.;
    std::vector<DofKey> patch_semantics;
    std::vector<unsigned char> patch_interface;
    // Optional outer port Schur action. The sole child describes the reindexed
    // bulk matrix; boundary-pressure rows retain their full-matrix provenance.
    bool rcr_ports=false;
    std::vector<PetscInt> rcr_port_rows;
    PetscInt velocity_aggregate_nodes=0; ///< Positive selects graph aggregates plus a GAMG coarse solve.
    // Added-mass retains full fluid saddle-point blocks with an approximate inverse action.
    // fluid_response defaults to PREONLY; explicit FGMRES keeps its bounded budget.
    // structure_response selects the historical iterative solve preconditioned by A11.
    bool added_mass_schur=false, fluid_response=false, structure_response=false;
    // USER structural P uses local mixed fluid inverses; its default action is PREONLY.
    bool nodal_structure_schur=false;
    PetscInt begin=0,global=0;
    std::vector<PetscInt> parent_rows,root_rows;
    std::vector<PcBlock> children;
    const PcBlock& child(std::string_view role) const {
        const PcBlock* found=nullptr;
        for(const auto& c:children) if(c.name==role) {
            if(found) throw std::runtime_error("Duplicate PC role "+c.name+" under "+name);
            found=&c;
        }
        if(!found) throw std::runtime_error("Missing PC role "+std::string(role)+" under "+name);
        return *found;
    }
    PcBlock& child(std::string_view role) {
        return const_cast<PcBlock&>(static_cast<const PcBlock&>(*this).child(role));
    }
    // Mathematical elimination order is independent of how a plan is stored.
    // PETSc returns sub-KSPs in the IS registration order defined here.
    const PcBlock& split(std::size_t index) const {
        if(index>=children.size()) throw std::out_of_range("Invalid PC split");
        for(const auto& c:children) {
            if(children.size()==3&&c.name=="fluid")
                return child(index==0?"fluid":index==1?"solid":"mesh");
            if(children.size()==3&&c.name=="velocity")
                return child(index==0?"velocity":index==1?"pressure":"mesh");
            if(children.size()==2&&c.name=="pressure")
                return child(index==0?"velocity":"pressure");
            if(children.size()==2&&c.name=="dynamics")
                return child(index==0?"dynamics":"mesh");
            if(children.size()==2&&c.name=="fluid_interior")
                return child(index==0?"fluid_interior":"structure");
            if(children.size()==2&&c.name=="fluid")
                return child(index==0?"fluid":"structure");
        }
        return children[index]; // Other ordered recipes, including user-defined sweeps.
    }
    // Owned velocity-submatrix numbering, grouped by canonical entity/mode/space.
    std::vector<std::vector<PetscInt>> velocity_groups;
    // Owned full-fluid numbering: active velocity and pressure of one entity/mode/space.
    // RCR boundary pressures have separate identities and form scalar groups.
    std::vector<std::vector<PetscInt>> fluid_groups;
    std::vector<DofKey> velocity_semantics; ///< Leaf row order, for the coupled coarse space.
    std::vector<std::array<double,3>> velocity_reference_coordinates; ///< Same owned row order; reference geometry only.
    bool nodal_correction=false; ///< Correct LOWER fluid velocity with the current nodal H.
    bool nodal_trace=false; ///< Root applies the matching interface pressure load reduction.
    // Stored on the fluid Schur node. Rows index the root, groups index the compact trace.
    std::vector<PetscInt> trace_rows;
    std::vector<std::vector<PetscInt>> trace_groups;
    // Optional full solid block numbering for the wall response polynomial.
    std::vector<std::vector<PetscInt>> wall_groups;
    // Optional owned metadata for geometric interface probes. Pressure rows
    // use the pressure child order; a boundary pressure has no spatial point.
    std::vector<unsigned char> trace_components,trace_pressure_vertex;
    std::vector<std::array<double,3>> trace_reference_coordinates,trace_pressure_coordinates;
    bool nodal_upper=false; ///< Apply current H only to the independent FULL backsolve.
    bool apply_nodal_velocity_inverse=false; ///< Physics fluid Schur uses its current H for A00 solves.
    bool requires_unscaled_parent=false; ///< H is formed from the original matrix on this node's path.
};
/// Collective preparation; rejects unsupported recipe/layout consistently before IS creation.
PcBlock make_pc_plan(MPI_Comm comm,const AlgebraLayout& layout,const std::string& recipe);
/// Collective on a configured GAMG coarse KSP. Inspect the current assembled operator
/// before each use. The caller has already resolved explicit coarse options.
PetscErrorCode configure_measured_coarse(KSP coarse);
/// Changes when a caller overwrites or clears a previously injected GAMG option.
std::uint64_t pc_plan_coarse_options_generation();
/// Completed solves on a measured coarse KSP, or -1 when uninstrumented.
PetscErrorCode measured_coarse_calls(KSP ksp,PetscInt* calls,PetscInt* pairs=nullptr,PetscInt* retained=nullptr);
/// Collective configuration-only validation, including an exactly converged initial state.
void validate_pc_plan_options(MPI_Comm comm,KSP solver,const PcBlock& plan);
/** Numeric state for the user Schur matrices. The plan itself still owns no PETSc
 * handles. Keep this object alive for the configured KSP and refresh after every
 * successful, constrained Jacobian assembly by default. Adaptive PC reuse may
 * retain these USER matrices with the rest of P until its next chosen numerical
 * refresh; the root Jacobian still changes on every Newton correction. The
 * matrix graph must stay fixed.
 */
struct PcSchurUpdates {
    // Optional current COO leaves in compact field numbering. Only called
    // between Newton corrections. Returned matrices are borrowed and may
    // change at the next linearization, so retained PCs own their snapshots.
    enum class Leaf { Velocity, Gradient, Divergence, Pressure, Solid, Mesh };
    using BlockSource=std::function<Mat(Leaf)>;
    std::vector<std::function<void(Mat)>> refreshers;
    // Optional observer of every constrained Newton tangent, including
    // corrections which deliberately retain the previous numerical PC.
    std::function<void(Mat)> inspect;
    /// Executed between Newton corrections, before the independent observer.
    std::function<void(Mat,bool)> advance;
    // M5 receives the one-use initial-tangent flag to avoid a duplicate build.
    std::function<void(bool,bool)> advance_split;
    std::function<void(Vec,PetscInt,double)> accepted_load;
    std::function<void()> split_statistics;
    BlockSource native_block;
    void refresh(Mat matrix) const { for(const auto& update:refreshers) update(matrix); }
};
/// Collective, assembled AIJ; creates fresh IS/PC objects, never changes physical fields or root numbering.
/// Nodal pressure/structure recipes require a fresh updates object and numeric refresh.
void configure_pc_plan(MPI_Comm comm,KSP solver,Mat matrix,const PcBlock& plan,PcSchurUpdates* updates=nullptr);
// Explicit four-field FSI sweep. Both operators are native MATNEST.
void configure_split_fsi(MPI_Comm,KSP,Mat,Mat,const PcBlock&,PcSchurUpdates&);
} // namespace eonsim
