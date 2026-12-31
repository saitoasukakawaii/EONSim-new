#pragma once
#include "eonsim/linear_system.hpp"

namespace eonsim::blocked {
// Collective on comm. Null means the original AIJ operator. Otherwise the
// returned PETSc matrix owns its storage and is valid after refresh(). The
// caller retains the AIJ matrix for assembly, preconditioning and diagnostics.
PetscOwner<Mat,MatDestroy> create(MPI_Comm comm,const AlgebraLayout& layout,bool matrix_free=false);

// Collective. Repack after final assembly, elimination and diagonal replacement.
// Input and output share the owned row/column numbering, not their values.
void refresh(Mat action,Mat assembled);
} // namespace eonsim::blocked
