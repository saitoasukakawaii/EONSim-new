#pragma once
/** @file Local two-field Galerkin operators on first-order volume cells. */
#include "eonsim/heat_mass3d_config.hpp"
#include "eonsim/mesh.hpp"
#include <array>

namespace eonsim {
/** Packed, node-major [T0,C0,T1,C1,...]. For N vertices the row strides
 * of matrix and mass are 2N and N, respectively. The consistent scalar mass
 * is the physical integral of Ni*Nj, without capacity or time factors.
 */
struct HeatMassElement {
    std::array<double,256> matrix{};
    std::array<double,16> rhs{};
    std::array<double,64> mass{};
};

/** Assemble A*[T,C] = rhs for steady or backward Euler transport.
 * previous is the accepted nodal state and is ignored in steady mode.
 * Pass zero previous to prepare a time-independent load for repeated steps.
 * A prescribed velocity enters in advective form. Both reaction derivatives
 * are implicit, with equal and opposite rates in the T and C balances after
 * scaling C by heat_release. Throws on invalid geometry or nonfinite results.
 */
HeatMassElement heat_mass_volume(const HeatMass3DConfig& config,
                                 const std::array<Point,8>& xyz,int vertices,
                                 const std::array<double,16>& previous);

/// Add diag(heat_capacity,1)*M*previous/dt once to a fresh copy of the static RHS.
void add_heat_mass_history(const HeatMass3DConfig& config,int vertices,
                           const std::array<double,16>& previous,
                           const std::array<double,64>& mass,std::array<double,16>& rhs);

/// Add inward Neumann flux or h*(ambient - field) to component 0 (T) or 1 (C).
/// Use the same certified cell and local face numbering as the volume operator.
/// Dirichlet data are handled by global row/column elimination.
void add_heat_mass_boundary(HeatMassElement& element,const std::array<Point,8>& xyz,
                            int vertices,int face,int component,const ScalarBoundary3D& bc);
} // namespace eonsim
