#pragma once
// Construct and audit transfers. A returned Transfer transfers ownership to
// the hierarchy; numerical refresh and cycle application remain its callers.
#include "data.hpp"
#include "../fsi_mg_options.hpp"

namespace eonsim::fsi_mg_detail {
Transfer tentative_transfer(MPI_Comm comm,Mat matrix,const LevelData& fine,
    const Options& options,Vec physical_test_weights);
void minimize_transfer_energy(MPI_Comm comm,Mat matrix,const LevelData& fine,
    Transfer& transfer,PetscInt steps,bool saddle_point=false);
void audit_pressure_pairs(MPI_Comm comm,Mat coarse,Transfer& transfer);
} // namespace eonsim::fsi_mg_detail
