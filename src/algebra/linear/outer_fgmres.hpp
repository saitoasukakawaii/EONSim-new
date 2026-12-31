#pragma once
#include <petscksp.h>
#include <vector>

namespace eonsim::nonlinear_detail {
void configure_outer_fgmres(KSP ksp,bool eligible,const std::vector<unsigned char>& fields={},double strict_rtol=-1);
}
