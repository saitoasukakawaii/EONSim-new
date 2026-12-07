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
    bool isotropic=true; ///< Includes the configured fallback, even if every cell overrides it.
};

/// Local preparation only. Names resolve in dimension two; unlisted tags use
/// the configured fallback. Distinct names for the same tag are rejected.
ScalarMaterialPlan prepare_scalar_materials(const MeshPartition& mesh,const Scalar2DConfig& config);

/// One presence reduction per sorted configured tag. Empty local regions are
/// valid; an empty region map performs no collective. Call after local errors
/// have been handled by the driver's existing preparation protocol.
void verify_scalar_material_regions(MPI_Comm comm,const MeshPartition& mesh,const ScalarMaterialPlan& plan);

/// Canonical tensor coefficients and resolved region identities for the new
/// material signature domains. Legacy isotropic signatures bypass this helper.
void append_scalar_material_signature(std::vector<double>& parameters,const ScalarDiffusion2D& fallback,
                                      const ScalarMaterialPlan& plan);

} // namespace eonsim::scalar_detail
