#pragma once
// Private hierarchy metadata. The original owned row order, field semantics,
// and PETSc owners are shared without copying them at module boundaries.
#include "eonsim/monolithic_fsi_mg.hpp"
#include <array>
#include <utility>

namespace eonsim::fsi_mg_detail {
inline constexpr std::size_t candidate_count=36;
using Candidate=std::array<double,candidate_count>;
struct LevelData {
    std::vector<Candidate> candidates;
    std::vector<std::vector<PetscInt>> blocks;
    std::vector<DofKey> semantics;
    std::vector<unsigned char> trace,active;
    std::vector<int> origin_rank;
};
inline bool is_pressure(const DofKey& key) {
    return key.quantity==DofQuantity::pressure&&key.kind!=DofEntity::boundary;
}
struct PressurePair {
    // Initially aggregate-basis indices; made global coarse indices below.
    std::vector<PetscInt> pressure_columns,velocity_columns;
    std::vector<std::vector<double>> pressure_combinations;
    std::vector<double> expected_coupling,row_norms;
    double coupling_scale=1.,minimum_singular=0.;
};
struct Transfer {
    PetscOwner<Mat,MatDestroy> matrix;
    LevelData coarse;
    std::vector<unsigned char> anchors;
    std::vector<unsigned char> fixed_columns;
    std::vector<PressurePair> pressure_pairs;
    MonolithicFsiMgLevelStats stats;
    bool energy_completed=false;
    std::vector<std::pair<PetscInt,PetscInt>> aggregate_columns;
    std::vector<std::vector<PetscInt>> aggregate_rows;
};
} // namespace eonsim::fsi_mg_detail
