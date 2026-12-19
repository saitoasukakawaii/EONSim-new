#include "eonsim/linear_system.hpp"

namespace eonsim {

// Shared by discrete layouts and solvers; keeping the error translation below
// both modules avoids a reverse FEM-to-solver link dependency.
void check_petsc(PetscErrorCode error, const char* operation)
{
    if (!error) return;
    const char* message = nullptr;
    (void)PetscErrorMessage(error, &message, nullptr);
    throw std::runtime_error(std::string(operation) + ": " + (message ? message : "PETSc failure"));
}

} // namespace eonsim
