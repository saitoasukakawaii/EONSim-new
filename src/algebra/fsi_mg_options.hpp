#pragma once
#include "eonsim/fsi_level_smoother.hpp"
#include <stdexcept>
#include <string>

// Private, collectively validated hierarchy configuration.
namespace eonsim::fsi_mg_detail {
inline void check(MPI_Comm comm,bool valid,const std::string& message) {
    int bad=!valid,any=0;
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Monolithic FSI MG validation communication failed");
    if(any) throw std::runtime_error("Monolithic FSI MG: "+message);
}
struct Options {
    PetscInt aggregate_nodes=12,aggregate_rows=192,max_levels=8,coarse_limit=96;
    PetscInt energy_steps=1,spectral_modes=2,pre_smooth=1,post_smooth=1,coarse_processes=1;
    PetscInt spectral_refresh_period=0,coarse_patch_overlap=0,pressure_image_modes=0,coarse_rows_per_rank=0;
    double spectral_tolerance=.1,max_coarse_ratio=1.,solid_rtol=1e-12;
    bool single_precision=false,report=false,field_scaling=false,fsi_candidates=false,native_fp32=false,w_cycle=false,k_cycle=false;
    bool complement_spectral=false,pressure_supremizers=false,saddle_point=false,divergence_preserving=false,divergence_commuting=false;
    bool distributed_aggregation=false,adaptive_hierarchy=false,reuse_hierarchy=false;
    bool matrix_free_fine=false,communication_avoiding=false;
    bool profile_levels=false,probe_first_cycle=false,minimize_prolongation=false,solid_block_return=false,solid_iterative=false,solid_near_nullspace=false;
    PetscInt probe_application=0,export_level_mask=0,alternative_level=-1,alternative_kind=0;
    PetscInt hierarchy_max_age=8,adaptive_interval=16;
    double hierarchy_drift=.2,adaptive_threshold=.9,maximum_complexity=8.;
    FsiLevelSmootherOptions smoother;
};
Options options(MPI_Comm comm,const std::string& prefix);
} // namespace eonsim::fsi_mg_detail
