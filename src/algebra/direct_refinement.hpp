#pragma once
#include <petscksp.h>

namespace eonsim::nonlinear_detail {
double measure_original_rows(Mat a,Vec b,Vec x,double* backward);
void refine_direct_correction(KSP ksp,Vec b,Vec x,PetscInt budget,PetscReal rtol,PetscReal atol);
} // namespace eonsim::nonlinear_detail
