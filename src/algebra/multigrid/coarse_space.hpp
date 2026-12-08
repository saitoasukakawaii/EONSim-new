#pragma once
// Physical candidates and aggregate-local enrichment; no hierarchy ownership.
#include "data.hpp"

namespace eonsim::fsi_mg_detail {
inline long double dot(const std::vector<double>& x,const std::vector<double>& y) {
    long double result=0;
    for(std::size_t i=0;i<x.size();++i) result+=static_cast<long double>(x[i])*y[i];
    return result;
}

bool append_basis(std::vector<double> candidate,std::vector<std::vector<double>>& basis);
LevelData fine_data(MPI_Comm comm,Mat matrix,const std::vector<DofKey>& semantics,
    const std::vector<std::array<double,3>>& coordinates,const std::vector<unsigned char>& trace,bool enrich);
// Aggregate-local spectral enrichment uses the complete mixed principal block
// (including pressure and off-diagonal physical couplings), row-scaled before
// forming its positive normal energy. It is a local low-energy proxy, not a
// global eigenvalue computation or a claimed inf-sup certificate.
PetscInt spectral_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis,bool complement);
// Typed enrichment never introduces pressure values in a primal column.
// The full coupled Galerkin operator still includes both offdiagonal blocks.
PetscInt saddle_spectral_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,PetscInt maximum,double threshold,std::vector<std::vector<double>>& basis,bool complement);
double paired_minimum_singular(const std::vector<double>& matrix,std::size_t n);
PressurePair pressure_enrichment(Mat matrix,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,const std::vector<double>& test_weights,PetscInt maximum,
    std::vector<std::vector<double>>& basis,bool saddle_point=false);
// Both modes include off-rank primal support. Strict QR may fill the pressure
// space. The compressed mode keeps physical candidates and adds leading left
// singular vectors of the remaining local divergence image.
PetscInt enrich_pressure_image(Mat divergence,PetscInt begin,const std::vector<PetscInt>& rows,
    const LevelData& fine,std::vector<std::vector<double>>& basis,PetscInt budget,bool& saturated);
Candidate candidate_scales(MPI_Comm comm,const LevelData& data);
} // namespace eonsim::fsi_mg_detail
