#pragma once
#include "eonsim/monolithic_fsi_mg.hpp"
#include "fsi_mg_options.hpp"
#include <array>
#include <utility>
#include <vector>

namespace eonsim::fsi_mg_detail {
constexpr std::size_t candidate_count=36;
using Candidate=std::array<double,candidate_count>;
struct LevelData {
    std::vector<Candidate> candidates;
    std::vector<std::vector<PetscInt>> blocks;
    std::vector<DofKey> semantics;
    std::vector<unsigned char> trace,active;
    std::vector<int> origin_rank;
};
bool is_pressure(const DofKey& key);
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
LevelData fine_data(MPI_Comm comm,Mat matrix,const std::vector<DofKey>& semantics,
    const std::vector<std::array<double,3>>& coordinates,const std::vector<unsigned char>& trace,bool enrich);
void minimize_transfer_energy(MPI_Comm comm,Mat matrix,const LevelData& fine,Transfer& transfer,PetscInt steps,bool saddle_point=false);
Transfer tentative_transfer(MPI_Comm comm,Mat matrix,const LevelData& fine,const Options& o,Vec physical_test_weights);
void audit_pressure_pairs(MPI_Comm comm,Mat coarse,Transfer& transfer);
} // namespace eonsim::fsi_mg_detail
