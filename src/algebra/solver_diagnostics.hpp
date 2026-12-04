#pragma once
#include <petscksp.h>
#include <string>

// Internal diagnostics; no change to the public nonlinear-system interface.
namespace eonsim::solver_diagnostics {
void verify_operator_permutation(MPI_Comm comm,Mat matrix,Vec residual);
std::string local_solver_report(KSP ksp,int rank);
} // namespace eonsim::solver_diagnostics
