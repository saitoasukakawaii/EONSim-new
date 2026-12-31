#pragma once
/** @file Monolithic small-strain thermomechanical equilibrium and heat balance. */
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/vtu.hpp"

namespace eonsim {
struct ThermoelasticResult {
    NonlinearResult nonlinear; ///< Local final [ux,uy,uz,T-Tref] and unmodified residuals.
    std::vector<PointField> fields; ///< Absolute temperature (K), displacement (m), reactions (N and W).
    std::vector<CellField> cell_fields; ///< Volume means of stress (Pa) and Fourier heat flux (W/m²).
    double min_temperature=0,max_temperature=0,max_displacement=0;
};

/// Collective. Start stress-free at Tref, apply the constant data at the first step.
/// Fixed-step backward Euler uses the last jointly accepted state for both rates.
/// Only local owned and synchronized ghost values are retained. No file I/O.
ThermoelasticResult solve_thermoelastic(MPI_Comm comm,const MeshPartition& mesh,const Config& config);
}
