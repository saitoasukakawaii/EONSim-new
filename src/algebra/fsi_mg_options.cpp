#include "fsi_mg_options.hpp"
#include "eonsim/linear_system.hpp"
#include <cmath>
#include <cstring>
#include <utility>
#include <vector>

namespace eonsim::fsi_mg_detail {
Options options(MPI_Comm comm,const std::string& prefix) {
    Options o; const auto base="-"+prefix+"monolithic_mg_";
    for(const auto& entry:std::vector<std::pair<const char*,PetscInt*>>{
        {"aggregate_nodes",&o.aggregate_nodes},{"aggregate_rows",&o.aggregate_rows},
        {"max_levels",&o.max_levels},{"coarse_limit",&o.coarse_limit},
        {"energy_steps",&o.energy_steps},{"spectral_modes",&o.spectral_modes},
        {"pre_smooth",&o.pre_smooth},{"post_smooth",&o.post_smooth},
        {"coarse_processes",&o.coarse_processes},{"patch_overlap",&o.smoother.patches.overlap},
        {"spectral_refresh_period",&o.spectral_refresh_period},
        {"coarse_patch_overlap",&o.coarse_patch_overlap},
        {"patch_maximum_size",&o.smoother.patches.maximum_size},
        {"polynomial_degree",&o.smoother.polynomial_degree},
        {"schur_iterations",&o.smoother.schur_iterations},{"hierarchy_max_age",&o.hierarchy_max_age},
        {"adaptive_interval",&o.adaptive_interval},{"pressure_image_modes",&o.pressure_image_modes},
        {"coarse_rows_per_rank",&o.coarse_rows_per_rank},{"probe_application",&o.probe_application},{"export_level_mask",&o.export_level_mask},
        {"alternative_level",&o.alternative_level},{"alternative_kind",&o.alternative_kind}})
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,(base+entry.first).c_str(),entry.second,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+"spectral_tolerance").c_str(),&o.spectral_tolerance,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+"eigenvalue_ratio").c_str(),&o.smoother.eigenvalue_ratio,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+"patch_damping").c_str(),&o.smoother.patches.damping,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+"patch_strength").c_str(),&o.smoother.patches.strength_threshold,nullptr));
    PetscBool single=PETSC_FALSE,report=PETSC_FALSE,scaling=PETSC_FALSE,candidates=PETSC_FALSE,native=PETSC_FALSE,adaptive=PETSC_FALSE;
    PetscBool supremizers=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"single_precision").c_str(),&single,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_report",&report,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"field_scaling").c_str(),&scaling,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"fsi_candidates").c_str(),&candidates,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"native_fp32").c_str(),&native,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"adaptive_patches").c_str(),&adaptive,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+"pressure_supremizers").c_str(),&supremizers,nullptr));
    o.single_precision=single||native; o.report=report; o.smoother.patches.single_precision=o.single_precision;
    o.field_scaling=scaling;o.fsi_candidates=candidates;o.native_fp32=native;
    o.pressure_supremizers=supremizers;
    for(const auto& entry:std::vector<std::pair<const char*,bool*>>{
        {"complement_spectral",&o.complement_spectral},{"saddle_point",&o.saddle_point},{"divergence_preserving",&o.divergence_preserving},
        {"divergence_commuting",&o.divergence_commuting},
        {"distributed_aggregation",&o.distributed_aggregation},{"adaptive_hierarchy",&o.adaptive_hierarchy},
        {"reuse_hierarchy",&o.reuse_hierarchy},{"matrix_free_fine",&o.matrix_free_fine},
        {"braess_local_fields",&o.smoother.braess_local_fields},
        {"communication_avoiding",&o.communication_avoiding},{"profile_levels",&o.profile_levels},
        {"probe_first_cycle",&o.probe_first_cycle},{"minimize_prolongation",&o.minimize_prolongation},{"solid_block_return",&o.solid_block_return},
        {"solid_iterative",&o.solid_iterative},{"solid_near_nullspace",&o.solid_near_nullspace}}) {
        PetscBool value=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,(base+entry.first).c_str(),&value,nullptr));
        *entry.second=value;
    }
    for(const auto& entry:std::vector<std::pair<const char*,double*>>{
        {"braess_alpha",&o.smoother.braess_alpha},{"hierarchy_drift",&o.hierarchy_drift},
        {"adaptive_threshold",&o.adaptive_threshold},{"maximum_complexity",&o.maximum_complexity}})
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+entry.first).c_str(),entry.second,nullptr));
    // Preserve collective configuration when one process cannot parse its local option.
    if(PetscOptionsGetReal(nullptr,nullptr,(base+"solid_rtol").c_str(),&o.solid_rtol,nullptr))
        o.solid_rtol=-1.;
    PetscBool coarse_explicit=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,(base+"coarse_processes").c_str(),&coarse_explicit));
    if(!coarse_explicit&&(o.saddle_point||o.distributed_aggregation)) o.coarse_processes=0;
    // An enriched local basis has a finite rank floor. Stop before another
    // level costs almost as much as its parent without reducing the problem.
    if(o.fsi_candidates) o.max_coarse_ratio=.8;
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,(base+"max_coarse_ratio").c_str(),&o.max_coarse_ratio,nullptr));
    o.smoother.patches.adaptive=adaptive;o.smoother.patches.native_storage=native;
    char type[64]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"smoother").c_str(),type,sizeof(type),&set));
    if(set) o.smoother.kind=type;
    char cycle[16]="v";
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"cycle").c_str(),cycle,sizeof(cycle),nullptr));
    o.w_cycle=std::strcmp(cycle,"w")==0;
    o.k_cycle=std::strcmp(cycle,"k")==0;
    const PetscInt values[]={o.aggregate_nodes,o.aggregate_rows,o.max_levels,o.coarse_limit,o.energy_steps,
        o.spectral_modes,o.pre_smooth,o.post_smooth,o.coarse_processes,o.single_precision?1:0,
        o.smoother.patches.overlap,o.smoother.patches.maximum_size,o.smoother.polynomial_degree,
        o.smoother.kind=="vanka"?1:o.smoother.kind=="chebyshev"?2:o.smoother.kind=="block_chebyshev"?3:o.smoother.kind=="braess_sarazin"?4:
        o.smoother.kind=="vanka_multiplicative"?5:o.smoother.kind=="vanka_colored"?6:0,
        o.spectral_refresh_period,o.report?1:0,o.coarse_patch_overlap,o.field_scaling?1:0,
        o.fsi_candidates?1:0,o.native_fp32?1:0,o.smoother.patches.adaptive?1:0,
        o.k_cycle?3:o.w_cycle?2:std::strcmp(cycle,"v")==0?1:0,o.pressure_supremizers?1:0,
        o.saddle_point?1:0,o.divergence_preserving?1:0,o.distributed_aggregation?1:0,
        o.adaptive_hierarchy?1:0,o.reuse_hierarchy?1:0,o.matrix_free_fine?1:0,
        o.communication_avoiding?1:0,o.hierarchy_max_age,o.adaptive_interval,o.smoother.schur_iterations,
        o.divergence_commuting?1:0,o.pressure_image_modes,o.coarse_rows_per_rank,
        o.smoother.braess_local_fields?1:0,o.profile_levels?1:0,o.probe_first_cycle?1:0,o.probe_application,o.minimize_prolongation?1:0,o.export_level_mask,o.alternative_level,o.alternative_kind,o.solid_block_return?1:0,o.solid_iterative?1:0,o.solid_near_nullspace?1:0,o.complement_spectral?1:0};
    constexpr int option_count=static_cast<int>(sizeof(values)/sizeof(values[0]));
    PetscInt minimum[option_count]{},maximum[option_count]{};
    MPI_Allreduce(values,minimum,option_count,MPIU_INT,MPI_MIN,comm);
    MPI_Allreduce(values,maximum,option_count,MPIU_INT,MPI_MAX,comm);
    bool valid=true; for(int i=0;i<option_count;++i) valid=valid&&minimum[i]==maximum[i];
    valid=valid&&o.aggregate_nodes>=2&&o.aggregate_nodes<=128&&o.aggregate_rows>=8&&o.aggregate_rows<=512&&
        o.max_levels>=1&&o.max_levels<=20&&o.coarse_limit>=1&&o.energy_steps>=0&&o.energy_steps<=3&&
        o.spectral_modes>=0&&o.spectral_modes<=8&&o.pre_smooth>=0&&o.post_smooth>=0&&
        o.pre_smooth+o.post_smooth>0&&o.pre_smooth<=8&&o.post_smooth<=8&&o.coarse_processes>=0&&values[13]!=0&&
        o.coarse_rows_per_rank>=0&&(!o.coarse_rows_per_rank||o.coarse_processes==0)&&
        o.spectral_refresh_period>=0&&o.spectral_refresh_period<=1000000&&
        o.coarse_patch_overlap>=0&&o.coarse_patch_overlap<=2&&values[21]!=0&&
        (!o.complement_spectral||o.spectral_modes>0)&&
        (!o.pressure_supremizers||(o.fsi_candidates&&o.spectral_modes>0))&&
        (!o.solid_iterative||o.solid_block_return)&&
        (!o.solid_near_nullspace||o.solid_iterative)&&
        (!o.solid_block_return||(!o.single_precision&&!o.matrix_free_fine&&!o.alternative_kind))&&
        o.alternative_level>=-1&&o.alternative_level<20&&o.alternative_kind>=0&&o.alternative_kind<=2&&
        ((o.alternative_kind==0&&o.alternative_level==-1)||(o.alternative_kind>0&&o.alternative_level>=0&&
         (o.export_level_mask&(1<<o.alternative_level))&&!o.minimize_prolongation))&&
        o.export_level_mask>=0&&o.export_level_mask<(1<<20)&&(!o.export_level_mask||o.probe_first_cycle)&&
        o.probe_application>=0&&(!o.probe_first_cycle||(!o.single_precision&&!o.matrix_free_fine))&&
        (!o.native_fp32||o.smoother.kind.find("vanka")==0)&&
        (!o.smoother.patches.adaptive||o.smoother.kind.find("vanka")==0)&&
        (!o.divergence_preserving||(o.saddle_point&&!o.single_precision))&&
        (!o.divergence_commuting||o.divergence_preserving)&&
        o.pressure_image_modes>=0&&o.pressure_image_modes<=8&&
        (!o.pressure_image_modes||(o.saddle_point&&!o.divergence_commuting&&
          !o.divergence_preserving&&o.energy_steps==0&&!o.reuse_hierarchy))&&
        (!o.reuse_hierarchy||(!o.native_fp32&&!o.smoother.patches.adaptive))&&
        (o.smoother.kind!="braess_sarazin"||o.saddle_point)&&
        o.hierarchy_max_age>=1&&o.hierarchy_max_age<=1000000&&
        o.adaptive_interval>=1&&o.adaptive_interval<=1000000&&
        o.smoother.schur_iterations>=1&&o.smoother.schur_iterations<=32;
    const double real[]={o.spectral_tolerance,o.smoother.eigenvalue_ratio,o.smoother.patches.damping,o.max_coarse_ratio,
        o.smoother.braess_alpha,o.hierarchy_drift,o.adaptive_threshold,o.maximum_complexity,o.solid_rtol};
    constexpr int real_count=sizeof(real)/sizeof(real[0]);
    double min_real[real_count]{},max_real[real_count]{};
    MPI_Allreduce(real,min_real,real_count,MPI_DOUBLE,MPI_MIN,comm);
    MPI_Allreduce(real,max_real,real_count,MPI_DOUBLE,MPI_MAX,comm);
    for(int i=0;i<real_count;++i) valid=valid&&std::isfinite(real[i])&&min_real[i]==max_real[i];
    valid=valid&&o.spectral_tolerance>=0&&o.spectral_tolerance<=1&&
        o.smoother.eigenvalue_ratio>0&&o.smoother.eigenvalue_ratio<1&&
        o.max_coarse_ratio>0&&o.max_coarse_ratio<=1&&o.smoother.braess_alpha>0&&
        o.hierarchy_drift>0&&o.hierarchy_drift<=1&&o.adaptive_threshold>0&&
        o.maximum_complexity>=1.&&o.solid_rtol>0.&&o.solid_rtol<1.;
    check(comm,valid,"inconsistent or out-of-range hierarchy options");
    return o;
}
} // namespace eonsim::fsi_mg_detail
