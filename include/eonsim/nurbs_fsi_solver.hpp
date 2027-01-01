#pragma once
/** @file Distributed, conforming NURBS FSI with the native Newton/MatShell driver. */
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/nurbs_fsi.hpp"

namespace eonsim::iga {

/// Each pair is integrated by exactly one rank. local[i] is an owned+ghost
/// slot of AlgebraLayout for FsiPatch slot i. Conforming neighbors identify
/// matching field coefficients by assigning the same global algebra row.
struct LocalFsiPatch {
    FsiPatch patch;
    std::vector<PetscInt> local;
};

/** All stationary faces of one RCR tag are integrated on exactly one rank.
 * Weights are (local owned+ghost velocity slot, signed flux coefficient).
 * Map fixed_flux_weights() through each patch's connectivity and include
 * every face once. Repeated slots on seams are summed. The port rank must
 * have all supporting slots in its halo. Keep the outlet geometry fixed.
 */
struct LocalFsiRcr {
    RcrOutlet outlet;
    double capacitor; ///< Accepted capacitor pressure. Supply the initial value at step one.
    std::vector<std::pair<PetscInt,double>> weights;
    double time=0.; ///< End of the trial step for the distal pressure signal.
};

struct FsiRcrSample {
    int tag;
    double flow,pressure,capacitor;
};

namespace detail { class TensorPc; }

/// Controls only the preconditioner. The full coupled J is always matrix-free.
enum class FsiPreconditioner {
    diagonal,   ///< Lumped field scaling.
    low_order,  ///< Auxiliary trilinear operator P_Q1.
    greville,   ///< Explicit C_0^T P_Q1 C_dt.
    tensor,     ///< Q1 PC between inverse Greville maps. No projected graph.
    vector_jacobi, ///< Same positive field scaling as diagonal, stored as a Vec without AIJ.
    block_mg    ///< Tensor transfers, Q1 velocity/pressure/mesh sweeps and GAMG.
};

struct FsiStepResult {
    NonlinearResult nonlinear;       ///< Synchronized solution and raw reactions.
    std::vector<FsiHistory> next;    ///< Candidate histories, in local patch order.
    std::vector<FsiRcrSample> next_ports; ///< Candidate observations in local port order.
    PetscInt tensor_pc_applications=0; ///< Successful factorized PC applications during this solve.
    /// Last Q1 PC setup used in this solve. One for single-level, zero if unused.
    PetscInt fluid_levels=0,solid_levels=0,pressure_levels=0,mesh_levels=0;
    PetscInt velocity_levels=0; ///< Maximum of fluid and solid levels.
    /// Local costs of the Q1 block PC only, excluding both tensor transfers.
    PetscInt q1_full_products=0,q1_row_products=0;
    double q1_setup_seconds=0.,q1_apply_seconds=0.;
    /// Port responses rebuilt per PC refresh, applications per Krylov vector.
    /// Q1 product counts include the response solves used to build the update.
    PetscInt rcr_pc_updates=0,rcr_pc_applications=0,rcr_pc_responses=0;
    /// Global integrals for the next step, present only in lagged-flow mode.
    std::optional<FsiFlowNorms> next_flow{};
    /// Extra solid-block products and sub-PC applications, including port responses.
    PetscInt solid_corrections=0;
};

/** Collective on a borrowed communicator. Layout and connectivity are fixed
 * for the session. The caller supplies conforming patch traces, ownership and
 * disjoint physical fields. Choose the same P on all ranks. Diagonal scaling
 * works with -pc_type jacobi. Vector Jacobi requires it. Sparse AIJ choices support local
 * factorization, e.g. -pc_type bjacobi -sub_pc_type ilu. Use FGMRES for J.
 * In tensor mode -pc_type acts on the Q1 matrix. Shared values are averaged,
 * and the transpose distributes a dual load by the same multiplicities. For
 * arbitrary point constraints the masked inverse is an approximation.
 * block_mg takes the same transfers and derives its split from patch slots,
 * independently of physical convergence labels. Use -pc_type none and set
 * -nurbs_{fluid,solid,pressure,mesh}_pc_type for individual Q1 inverses.
 * The wall momentum block owns the common fluid-solid velocity.
 * Set -nurbs_solid_sweeps 1..4 at creation to choose the number of sub-PC
 * applications per wall visit. The default is one. Each additional pass
 * corrects the residual of the constrained Q1 wall block by Richardson.
 * By default block_mg caches row submatrices. To save storage and perform
 * full residual products instead, set -nurbs_q1_full_residual true at creation.
 * In tensor and block_mg modes fixed outlets enable the coupled low-rank
 * PC correction. Set -nurbs_rcr_pc false to disable only the correction.
 * A common velocity between a rigid patch and a wall must be clamped.
 * Destroy before PetscFinalize. A rank may own no patches.
 */
class FsiSolver {
public:
    FsiSolver(MPI_Comm comm,AlgebraLayout layout,std::vector<LocalFsiPatch> patches,
              FsiPreconditioner preconditioner=FsiPreconditioner::diagonal);

    /** One backward Euler step. accepted is read-only and must agree on shared
     * controls. initial is in owned+ghost order. constraints are owned global
     * rows with corresponding prescribed values. owned_load is empty or one
     * external load per owned row, already summed across patches, in owner order.
     * The residual subtracts this load once, before replacing constraint rows.
     * Fixed RCR outlets are condensed into the residual and exact Jv. They do
     * not add a dense graph to the approximate volume PC. For flow-based
     * stabilization set parameters.lagged_flow.emplace() at startup on all
     * ranks. Commit next, next_ports and parameters.lagged_flow = next_flow
     * together only on acceptance. No input history is changed.
     */
    FsiStepResult solve(const FsiParameters& parameters,const std::vector<FsiHistory>& accepted,
                        const SolverConfig& config,const std::vector<double>& initial,
                        const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
                        const std::vector<double>& owned_load={},
                        const std::vector<LocalFsiRcr>& ports={});
private:
    MPI_Comm comm_;
    std::vector<LocalFsiPatch> patches_;
    std::vector<std::vector<PetscInt>> rows_;
    PetscInt owned_=0;
    std::vector<PetscInt> local_to_global_;
    // Only one sparse representation is populated. Greville owns its CSR.
    std::vector<LowOrderPattern> patterns_;
    std::vector<GrevillePreconditioner> greville_;
    const LowOrderPattern& sparse_pattern(std::size_t k) const;
    bool vector_jacobi_=false;
    std::shared_ptr<detail::TensorPc> tensor_;
    std::unique_ptr<NonlinearSystem> system_;
};

} // namespace eonsim::iga
