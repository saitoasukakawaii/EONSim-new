#pragma once
/** @file Fixed-grid temperature and concentration data, independent of MPI/PETSc. */
#include "eonsim/scalar3d_config.hpp"

namespace eonsim {
/** Volumetric heat capacity, thermal conductivity and mass diffusivity are positive.
 * R = rate * (C - equilibrium_offset - equilibrium_slope*T) consumes concentration
 * and supplies heat_release*R per unit volume. Velocity is prescribed and constant.
 * For each field the Neumann value is inward diffusive flux. The Robin value is
 * ambient temperature or concentration, multiplied by the transfer coefficient.
 */
struct HeatMass3DConfig {
    double heat_capacity=1, conductivity=1, diffusivity=1;
    std::array<double,3> velocity{};
    double rate=0, heat_release=0, equilibrium_slope=0, equilibrium_offset=0;
    ScalarFunction3D heat_source, mass_source;
    std::vector<ScalarBoundary3D> temperature_boundaries, concentration_boundaries;
    bool transient=false;
    double dt=0; ///< Fixed backward Euler step in transient mode.
    int steps=0;
    ScalarFunction3D initial_temperature, initial_concentration;
};
} // namespace eonsim
