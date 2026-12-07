#pragma once
/** Private preparation shared by the P1/Q1 and Tri3/P2 scalar drivers. */
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include <mpi.h>
#include <map>
#include <vector>

namespace eonsim::scalar_detail {

struct ScalarMaterialPlan {
    std::map<int,ScalarDiffusionLaw2D> regions;
    std::vector<ScalarDiffusionLaw2D> cells; ///< Existing local cell order; actual support is checked during preparation.
    std::map<int,ScalarCapacity2D> capacity_regions;
    std::vector<ScalarCapacity2D> cell_capacities; ///< Actual support is checked in geometry preparation.
    std::map<int,ScalarReaction2D> reaction_regions;
    std::vector<ScalarReaction2D> cell_reactions; ///< Actual support is checked in geometry preparation.
    std::map<int,ScalarFunction> source_regions; ///< Known volume loads, independent of all material maps.
    std::vector<ScalarFunction> cell_sources; ///< Owned copies in local cell order; empty when no overrides are configured.
    bool isotropic=true; ///< Includes the configured fallback, even if every cell overrides it.
    bool affine_diffusion=false; ///< Any configured nonzero derivative, including unused fallbacks/regions.
    bool affine_capacity=false; ///< Any configured nonzero gradient, including unused fallbacks/regions.
    bool affine_reaction=false; ///< Any configured nonzero gradient, including unused fallbacks/regions.
    bool time_reaction=false; ///< Any configured reaction table, including unused fallbacks and all-one factors.
};

/// Local preparation only. Names resolve in dimension two; unlisted tags use
/// each coefficient's configured fallback. Distinct names for the same tag
/// within one map are rejected; diffusion, capacity, reaction and source may overlap.
/// Sources are selected here, but evaluated only at the solve's stage time.
ScalarMaterialPlan prepare_scalar_materials(const MeshPartition& mesh,const Scalar2DConfig& config);

/// One presence reduction per sorted union of configured tags. Empty local regions are
/// valid; all four empty maps perform no collective. Call after local errors
/// have been handled by the driver's existing preparation protocol.
void verify_scalar_material_regions(MPI_Comm comm,const MeshPartition& mesh,const ScalarMaterialPlan& plan);

/// Historical constant-tensor coefficients and resolved region identities.
/// Legacy isotropic signatures bypass this helper; callers ensure constant laws.
void append_scalar_material_signature(std::vector<double>& parameters,const ScalarDiffusionLaw2D& fallback,
                                      const ScalarMaterialPlan& plan);

/// Complete symmetric K0/Gx/Gy triples, followed by each sorted resolved tag and
/// its nine coefficients. Includes configured fallbacks unused by actual cells.
void append_scalar_affine_diffusion_signature(std::vector<double>& parameters,const ScalarDiffusionLaw2D& fallback,
                                              const ScalarMaterialPlan& plan);

/// Historical constant-capacity parameter sequence for capacity/reaction domains.
/// Records the fallback and sorted overrides, including ones absent from this rank.
void append_scalar_capacity_signature(std::vector<double>& parameters,const ScalarCapacity2D& fallback,
                                      const ScalarMaterialPlan& plan);

/// Affine-capacity domain: complete intercept/XY-gradient triples for the fallback
/// and every sorted override. Zero gradients and signed zeros are canonical.
void append_scalar_affine_capacity_signature(std::vector<double>& parameters,const ScalarCapacity2D& fallback,
                                             const ScalarMaterialPlan& plan);

/// Records the reaction fallback and all sorted resolved overrides, even zero
/// entries and defaults unused by actual cells. Signed zeros are equivalent.
void append_scalar_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                      const ScalarMaterialPlan& plan);

/// Complete reaction intercept/XY-gradient triples for the fallback and every
/// sorted override; used only by the affine-reaction signature domain.
void append_scalar_affine_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                             const ScalarMaterialPlan& plan);

/// Complete spatial reaction identity followed by fallback/region table sizes
/// and every sample in the same sorted tag order. No table differs from all ones.
void append_scalar_time_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                           const ScalarMaterialPlan& plan);

} // namespace eonsim::scalar_detail
