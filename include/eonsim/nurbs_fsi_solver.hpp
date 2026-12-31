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
    PetscInt tensor_pc_applications=0; ///< Successful factorized PC applications during this solve.
    /// Last Q1 PC setup used in this solve. One for single-level, zero if unused.
    PetscInt fluid_levels=0,solid_levels=0,pressure_levels=0,mesh_levels=0;
    PetscInt velocity_levels=0; ///< Maximum of fluid and solid levels.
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
     * No history is changed on failure. Commit next only after accepting the step.
     */
    FsiStepResult solve(const FsiParameters& parameters,const std::vector<FsiHistory>& accepted,
                        const SolverConfig& config,const std::vector<double>& initial,
                        const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
                        const std::vector<double>& owned_load={});
private:
    MPI_Comm comm_;
    std::vector<LocalFsiPatch> patches_;
    std::vector<std::vector<PetscInt>> rows_;
    std::vector<PetscInt> owned_rows_;
    // Only one sparse representation is populated. Greville owns its CSR.
    std::vector<LowOrderPattern> patterns_;
    std::vector<GrevillePreconditioner> greville_;
    const LowOrderPattern& sparse_pattern(std::size_t k) const;
    bool vector_jacobi_=false;
    std::shared_ptr<detail::TensorPc> tensor_;
    std::unique_ptr<NonlinearSystem> system_;
};

} // namespace eonsim::iga
