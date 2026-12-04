#pragma once
#include "eonsim/fsi.hpp"

namespace eonsim::fsi_detail {
double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward);
} // namespace eonsim::fsi_detail
