#pragma once
#include <petscksp.h>

namespace eonsim::nonlinear_detail {
void configure_outer_fgmres(KSP ksp,bool eligible,double strict_rtol=-1);
}
