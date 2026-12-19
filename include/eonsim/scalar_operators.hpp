#pragma once
/** @file Local scalar diffusion/mass/reaction and natural/Robin boundary contributions.
 * Callers evaluate forcing/material data and own global assembly and history.
 * These routines never allocate, communicate or commit an accepted state.
 */
#include "eonsim/scalar_element.hpp"
#include "eonsim/scalar_material.hpp"
#include <array>

namespace eonsim {

struct ScalarLocalSystem {
    explicit ScalarLocalSystem(int count);
    int dofs;
    bool load_only=false; ///< Leave matrix untouched when its assembled value is already cached.
    std::array<double,36> matrix{}; ///< Packed row-major dofs by dofs.
    std::array<double,6> rhs{};
};

/// Add w[k grad(N_i).grad(N_j)+(m+r) N_i N_j] and w N_i f.
/// A non-null reference adds m sum_j(N_j reference_j) to f before integration.
/// Reaction r contributes only to the matrix, never to the history load.
/// A null reference leaves the RHS unchanged while retaining the mass matrix.
/// Points come from validated quadrature data; cached basis arrays are not
/// rescanned in this update path. Dynamic scalar inputs must be finite.
void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             double diffusivity,double mass_coefficient,double source,
                             const double* reference=nullptr,double reaction_coefficient=0);

/// Add w[grad(N_i).K.grad(N_j)+(m+r) N_i N_j] with a prepared SPD material.
/// Isotropic K dispatches to the scalar overload, preserving its arithmetic.
void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             const ScalarDiffusion2D& diffusivity,double mass_coefficient,
                             double source,const double* reference=nullptr,double reaction_coefficient=0);

/// Add w alpha N_i N_j and w N_i g for k grad(u).n + alpha u = g.
void add_scalar_boundary_point(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,
                               double load,double robin_coefficient);

} // namespace eonsim
