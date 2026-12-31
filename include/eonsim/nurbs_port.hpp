#pragma once
/** @file Signed velocity-to-flow map on a stationary NURBS port. */
#include "eonsim/nurbs.hpp"
#include <utility>

namespace eonsim::iga {

/// Integrate R_a n_i dA over one clamped face (axis 0,1,2 for u,v,w).
/// The normal is outward and upper selects the maximum knot. Return nonzero
/// entries sorted by patch-local FsiPatch velocity slot 4*a+i. Sum all
/// participating faces, including repeated contributions to common rows.
/// Q = g^T u and the pressure term in the momentum residual is +g p.
/// Use only on fixed faces. A moving face requires updating area and tangent.
std::vector<std::pair<std::size_t,double>> fixed_flux_weights(const Patch&,int axis,bool upper);

} // namespace eonsim::iga
