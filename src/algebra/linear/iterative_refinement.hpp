#pragma once
// Original owned-row snapshot and direct correction refinement; imported columns only, no global gather.
#include "eonsim/linear_system.hpp"

namespace eonsim::nonlinear_detail {
struct OriginalRows {
    MPI_Comm comm;
    PetscOwner<Mat,MatDestroy> merged;
    Mat local=nullptr;
    PetscOwner<Vec,VecDestroy> imported;
    PetscOwner<VecScatter,VecScatterDestroy> import;
    OriginalRows(Mat a,Vec x);
    double measure(Vec b,Vec x,Vec residual,double* backward);
};

void refine_direct_correction(KSP ksp,Vec b,Vec x,PetscInt budget,PetscReal rtol,PetscReal atol);
}
