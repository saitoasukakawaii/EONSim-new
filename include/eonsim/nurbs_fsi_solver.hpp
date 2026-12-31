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

struct FsiStepResult {
    NonlinearResult nonlinear;       ///< Synchronized solution and raw reactions.
    std::vector<FsiHistory> next;    ///< Candidate histories, in local patch order.
};

/** Collective on a borrowed communicator. Layout and connectivity are fixed
 * for the session. The caller supplies conforming patch traces, ownership and
 * disjoint physical fields. The solver builds its own diagonal AIJ graph for P.
 * Use FGMRES with -pc_type jacobi. J is the exact coupled shell action.
 * Destroy before PetscFinalize. A rank may own no patches.
 */
class FsiSolver {
public:
    FsiSolver(MPI_Comm comm,AlgebraLayout layout,std::vector<LocalFsiPatch> patches);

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
    std::unique_ptr<NonlinearSystem> system_;
};

} // namespace eonsim::iga
