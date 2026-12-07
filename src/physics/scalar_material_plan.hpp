#pragma once
/** Private preparation shared by the P1/Q1 and Tri3/P2 scalar drivers. */
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include <mpi.h>
#include <map>
#include <vector>

namespace eonsim::scalar_detail {

struct ScalarMaterialPlan {
    std::map<int,ScalarDiffusion2D> regions;
    std::vector<ScalarDiffusion2D> cells; ///< Existing local cell order; no field or mesh copies.
    std::map<int,double> capacity_regions;
    std::vector<double> cell_capacities; ///< Same local cell order; finite, positive, time-independent.
    std::map<int,double> reaction_regions;
    std::vector<double> cell_reactions; ///< Same local cell order; finite, nonnegative, time-independent.
    bool isotropic=true; ///< Includes the configured fallback, even if every cell overrides it.
};

/// Local preparation only. Names resolve in dimension two; unlisted tags use
/// each coefficient's configured fallback. Distinct names for the same tag
/// within one coefficient map are rejected; diffusion, capacity and reaction may overlap.
ScalarMaterialPlan prepare_scalar_materials(const MeshPartition& mesh,const Scalar2DConfig& config);

/// One presence reduction per sorted union of configured tags. Empty local regions are
/// valid; three empty coefficient maps perform no collective. Call after local errors
/// have been handled by the driver's existing preparation protocol.
void verify_scalar_material_regions(MPI_Comm comm,const MeshPartition& mesh,const ScalarMaterialPlan& plan);

/// Canonical tensor coefficients and resolved region identities for the new
/// material signature domains. Legacy isotropic signatures bypass this helper.
void append_scalar_material_signature(std::vector<double>& parameters,const ScalarDiffusion2D& fallback,
                                      const ScalarMaterialPlan& plan);

/// Only called in the regional-capacity signature domain. Records the fallback
/// and sorted resolved overrides, including ones absent from this rank's cells.
void append_scalar_capacity_signature(std::vector<double>& parameters,double fallback,
                                      const ScalarMaterialPlan& plan);

/// Records the reaction fallback and all sorted resolved overrides, even zero
/// entries and defaults unused by actual cells. Signed zeros are equivalent.
void append_scalar_reaction_signature(std::vector<double>& parameters,double fallback,
                                      const ScalarMaterialPlan& plan);

} // namespace eonsim::scalar_detail
