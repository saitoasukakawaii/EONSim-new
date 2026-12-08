#include "hierarchy.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>

namespace eonsim::fsi_mg_detail {
PetscErrorCode Hierarchy::export_solid_failure(const Level& fine,Vec rhs) {
    PetscFunctionBeginUser;
    const auto name=prefix+"mg-app"+std::to_string(stats.applications)+"-level0-solid-failure.bin";
    PetscOwner<PetscViewer,PetscViewerDestroy> file;
    PetscCall(open_binary_archive(name,file.put()));
    PetscCall(ISView(fine.solid_rows.get(),file.get()));
    PetscCall(VecView(rhs,file.get()));
    PetscCall(VecView(fine.solid_delta.get(),file.get()));
    if(configuration.field_scaling) {
        for(Vec scale:{left_scale.get(),right_scale.get()}) {
            Vec solid_scale=nullptr;
            PetscCall(VecGetSubVector(scale,fine.solid_rows.get(),&solid_scale));
            const auto written=VecView(solid_scale,file.get());
            PetscCall(VecRestoreSubVector(scale,fine.solid_rows.get(),&solid_scale));
            PetscCall(written);
        }
    } else {
        PetscOwner<Vec,VecDestroy> ones;
        PetscCall(VecDuplicate(rhs,ones.put()));
        PetscCall(VecSet(ones.get(),1.));
        PetscCall(VecView(ones.get(),file.get()));
        PetscCall(VecView(ones.get(),file.get()));
    }
    PetscCall(PetscViewerDestroy(file.put()));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::report_solid_return(Level& fine,Vec rhs,bool capture,bool failed,
                                  KSPConvergedReason reason,int failure) {
    PetscFunctionBeginUser;
    PetscOwner<Vec,VecDestroy> defect;
    PetscCall(VecDuplicate(rhs,defect.put()));
    PetscCall(MatMult(fine.solid_matrix.get(),fine.solid_delta.get(),defect.get()));
    PetscCall(VecAYPX(defect.get(),-1.,rhs));
    PetscReal bnorm=0.,rnorm=0.;
    PetscInt its=0;
    PetscCall(VecNorm(rhs,NORM_2,&bnorm));
    PetscCall(VecNorm(defect.get(),NORM_2,&rnorm));
    PetscCall(KSPGetIterationNumber(fine.solid_solver.get(),&its));
    if(failed&&(configuration.export_level_mask&1)) PetscCall(export_solid_failure(fine,rhs));
    PetscCall(PetscPrintf(comm,"%s rhs=%.17g residual=%.17g its=%" PetscInt_FMT
        " reason=%d pc_failure=%d application=%" PetscInt_FMT "\n",
        capture?"mg_solid_defect":"mg_solid_failure",
        double(bnorm),double(rnorm),its,int(reason),failure,stats.applications));
    PetscFunctionReturn(PETSC_SUCCESS);
}

void Hierarchy::report() {
    if(!configuration.report) return;
    PetscInt coarse_rows=0;
    EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&coarse_rows,nullptr));
    EONSIM_PETSC(PetscPrintf(comm,
        "pc_monolithic_mg prefix=%s levels=%" PetscInt_FMT " coarse_processes=%" PetscInt_FMT
        " single_precision=%d refreshes=%" PetscInt_FMT " hierarchy_rebuilds=%" PetscInt_FMT
        " smoother=%s field_scaling=%d fsi_candidates=%d native_fp32=%d cycle=%s"
        " max_coarse_ratio=%.17g weak_coarsening_stop_rows=%" PetscInt_FMT
        " weak_coarsening_proposed_rows=%" PetscInt_FMT " pressure_supremizers=%d"
        " saddle_point=%d divergence_preserving=%d divergence_commuting=%d distributed_aggregation=%d adaptive_hierarchy=%d"
        " reuse_hierarchy=%d matrix_free_fine=%d communication_avoiding=%d"
        " operator_complexity=%.17g interpolation_complexity=%.17g complexity_stop_rows=%" PetscInt_FMT
        " transfer_setup_generation=%" PetscInt_FMT
        " pressure_image_modes=%" PetscInt_FMT " coarse_rows_per_rank=%" PetscInt_FMT
        " coarsest_rows=%" PetscInt_FMT " complement_spectral=%d\n",
        prefix.empty()?"-":prefix.c_str(),stats.levels,stats.coarse_processes,
        stats.single_precision?1:0,stats.refreshes,stats.hierarchy_rebuilds,configuration.smoother.kind.c_str(),
        stats.field_scaling?1:0,stats.fsi_candidates?1:0,stats.native_fp32?1:0,stats.k_cycle?"k":stats.w_cycle?"w":"v",
        configuration.max_coarse_ratio,stats.weak_coarsening_stop_rows,stats.weak_coarsening_proposed_rows,
        stats.pressure_supremizers?1:0,stats.saddle_point?1:0,stats.divergence_preserving?1:0,stats.divergence_commuting?1:0,
        stats.distributed_aggregation?1:0,stats.adaptive_hierarchy?1:0,stats.reuse_hierarchy?1:0,
        stats.matrix_free_fine?1:0,configuration.communication_avoiding?1:0,stats.operator_complexity,
        stats.interpolation_complexity,
        stats.complexity_stop_rows,stats.hierarchy_rebuilds,configuration.pressure_image_modes,
        configuration.coarse_rows_per_rank,coarse_rows,configuration.complement_spectral?1:0));
    for(std::size_t i=0;i<stats.transfers.size();++i) {
        const auto& level=stats.transfers[i];
        EONSIM_PETSC(PetscPrintf(comm,
            "pc_monolithic_mg_level level=%zu rows=%" PetscInt_FMT " coarse_rows=%" PetscInt_FMT
            " spectral_modes=%" PetscInt_FMT " reproduction_error=%.17g energy_before=%.17g energy_after=%.17g"
            " pressure_supremizer_modes=%" PetscInt_FMT " pressure_paired_aggregates=%" PetscInt_FMT
            " pressure_pair_min_singular=%.17g pressure_pair_relative_change=%.17g"
            " pressure_rows=%" PetscInt_FMT " coarse_pressure_rows=%" PetscInt_FMT
            " distributed_aggregates=%" PetscInt_FMT " migrated_rows=%" PetscInt_FMT
            " divergence_constraints=%" PetscInt_FMT " divergence_nullity=%" PetscInt_FMT
            " divergence_updates=%" PetscInt_FMT " divergence_change=%.17g divergence_update_norm=%.17g"
            " divergence_commuting_defect=%.17g compatible_pressure_modes=%" PetscInt_FMT
            " saturated_pressure_aggregates=%" PetscInt_FMT
            " operator_nnz=%.0f coarse_operator_nnz=%.0f interpolation_nnz=%.0f\n",
            i,level.rows,level.coarse_rows,level.spectral_modes,level.reproduction_error,level.energy_before,level.energy_after,
            level.pressure_supremizer_modes,level.pressure_paired_aggregates,
            level.pressure_pair_min_singular,level.pressure_pair_relative_change,
            level.pressure_rows,level.coarse_pressure_rows,level.distributed_aggregates,level.migrated_rows,
            level.divergence_constraints,level.divergence_nullity,level.divergence_updates,
            level.divergence_change,level.divergence_update_norm,level.divergence_commuting_defect,
            level.compatible_pressure_modes,level.saturated_pressure_aggregates,
            level.operator_nnz,level.coarse_operator_nnz,level.interpolation_nnz));
    }
    int rank=0; MPI_Comm_rank(comm,&rank);
    EONSIM_PETSC(PetscSynchronizedPrintf(comm,
        "pc_monolithic_mg_storage rank=%d fp32_value_bytes=%zu retained_fp64_operator_bytes=%zu released_fp64_operator_bytes=%zu\n",
        rank,stats.fp32_value_bytes,stats.retained_fp64_operator_bytes,stats.released_fp64_operator_bytes));
    for(std::size_t i=0;i+1<levels.size();++i) {
        const auto smoother=query_fsi_level_smoother_stats(levels[i].smoother);
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "pc_monolithic_mg_smoother rank=%d level=%zu patches=%" PetscInt_FMT
            " patch_overlap=%" PetscInt_FMT " largest_patch=%" PetscInt_FMT
            " patch_rows=%" PetscInt_FMT " covered_owned_rows=%" PetscInt_FMT
            " interface_patches=%" PetscInt_FMT " factor_batches=%" PetscInt_FMT
            " numeric_factorizations=%" PetscInt_FMT " cached_factorizations=%" PetscInt_FMT
            " fp32_patches=%" PetscInt_FMT " polynomial_degree=%" PetscInt_FMT " eigenvalue_upper=%.17g"
            " expanded_patches=%" PetscInt_FMT " core_patches=%" PetscInt_FMT
            " retained_fp64_patch_bytes=%zu fp32_patch_bytes=%zu factor_bytes=%zu"
            " native_sparse_patches=%" PetscInt_FMT " native_dense_patches=%" PetscInt_FMT
            " native_index_bytes=%zu primal_rows=%" PetscInt_FMT " pressure_rows=%" PetscInt_FMT
            " schur_iterations=%" PetscInt_FMT " schur_budget=%" PetscInt_FMT " schur_applications=%" PetscInt_FMT
            " colors=%" PetscInt_FMT " color_stages=%" PetscInt_FMT " residual_products=%" PetscInt_FMT "\n",
            rank,i,smoother.patches.patches,smoother.patches.overlap,smoother.patches.largest_patch,
            smoother.patches.patch_rows,smoother.patches.covered_owned_rows,smoother.patches.interface_patches,
            smoother.patches.factor_batches,smoother.patches.numeric_factorizations,
            smoother.patches.cached_factorizations,smoother.patches.fp32_patches,
            smoother.polynomial_degree,smoother.eigenvalue_upper,smoother.patches.expanded_patches,
            smoother.patches.core_patches,smoother.patches.retained_fp64_matrix_bytes,smoother.patches.fp32_matrix_bytes,
            smoother.patches.factor_bytes,smoother.patches.native_sparse_patches,smoother.patches.native_dense_patches,
            smoother.patches.native_index_bytes,smoother.primal_rows,smoother.pressure_rows,
            smoother.schur_iterations,smoother.schur_budget,smoother.schur_applications,smoother.patches.colors,
            smoother.patches.color_stages,smoother.patches.residual_products));
    }
    EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
}

PetscErrorCode Hierarchy::probe(std::size_t index,const char* stage,Vec rhs,Vec solution) {
    PetscFunctionBeginUser;
    auto& level=levels[index];
    Vec result=level.probe_residual.get();
    PetscCall(MatMult(level.matrix.get(),solution,result));
    PetscCall(VecAYPX(result,-1.,rhs));
    const PetscScalar* entries=nullptr;
    PetscCall(VecGetArrayRead(result,&entries));
    PetscReal local[7]{},global[7]{};
    for(std::size_t i=0;i<level.data.semantics.size();++i) {
        const auto value=PetscAbsScalar(entries[i]);
        local[field(level.data.semantics[i])]+=value*value;
    }
    PetscCall(VecRestoreArrayRead(result,&entries));
    PetscCallMPI(MPI_Allreduce(local,global,7,MPIU_REAL,MPI_SUM,comm));
    for(auto& sum:global) sum=std::sqrt(sum);
    PetscCall(PetscPrintf(comm,"mg_cycle_probe prefix=%s application=%" PetscInt_FMT " level=%zu stage=%s"
        " velocity=%.16e pressure=%.16e solid=%.16e mesh=%.16e body=%.16e boundary=%.16e other=%.16e\n",
        prefix.c_str(),configuration.probe_application,index,stage,global[0],global[1],global[2],global[3],global[4],global[5],global[6]));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::open_binary_archive(const std::string& name,PetscViewer* file) {
    PetscFunctionBeginUser;
    PetscCall(PetscViewerCreate(comm,file));
    PetscCall(PetscViewerSetType(*file,PETSCVIEWERBINARY));
    PetscCall(PetscViewerBinarySetUseMPIIO(*file,PETSC_TRUE));
    PetscCall(PetscViewerFileSetMode(*file,FILE_MODE_WRITE));
    PetscCall(PetscViewerFileSetName(*file,name.c_str()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
// One archive per stage, written collectively on the original communicator.
// Its PETSc binary stream order is consumed by the frozen replay diagnostic.

PetscErrorCode Hierarchy::export_stage(std::size_t index,const char* stage,Vec rhs,Vec solution) {
    PetscFunctionBeginUser;
    auto& level=levels[index];
    const auto stem=prefix+"mg-app"+std::to_string(configuration.probe_application)
        +"-level"+std::to_string(index);
    PetscOwner<PetscViewer,PetscViewerDestroy> file;
    PetscCall(open_binary_archive(stem+"-"+stage+".bin",file.put()));
    if(std::strcmp(stage,"initial")==0) {
        PetscCall(MatView(level.matrix.get(),file.get()));
        if(level.prolongation.get()) PetscCall(MatView(level.prolongation.get(),file.get()));
        PetscCall(VecView(rhs,file.get()));
        PetscOwner<Vec,VecDestroy> ones;
        PetscCall(VecDuplicate(rhs,ones.put()));
        PetscCall(VecSet(ones.get(),1.));
        PetscCall(VecView(level.restriction_weights.get()?level.restriction_weights.get():ones.get(),file.get()));
        PetscCall(VecView(index==0&&configuration.field_scaling?left_scale.get():ones.get(),file.get()));
        PetscCall(VecView(index==0&&configuration.field_scaling?right_scale.get():ones.get(),file.get()));
        int rank=0;
        PetscCallMPI(MPI_Comm_rank(comm,&rank));
        PetscInt begin=0,end=0;
        PetscCall(VecGetOwnershipRange(rhs,&begin,&end));
        std::ofstream rows(stem+"-rank"+std::to_string(rank)+".tsv");
        rows<<"row\towner\tactive\tdomain\tquantity\tkind\tentity\tcomponent\tmode\tspace\tfield\n";
        for(PetscInt row=begin;row<end;++row) {
            const auto i=static_cast<std::size_t>(row-begin);
            const auto& key=level.data.semantics[i];
            rows<<row<<'\t'<<rank<<'\t'<<int(level.data.active[i])<<'\t'<<int(key.domain)<<'\t'
                <<int(key.quantity)<<'\t'<<int(key.kind)<<'\t'<<key.entity<<'\t'<<key.component
                <<'\t'<<key.mode<<'\t'<<key.space<<'\t'<<field(key)<<'\n';
        }
        rows.close();
        int local=rows.fail()?1:0,failed=0;
        PetscCallMPI(MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm));
        PetscCheck(!failed,comm,PETSC_ERR_FILE_WRITE,"Cannot write MG row semantics");
    } else {
        PetscCall(VecView(solution,file.get()));
        PetscCall(VecView(level.probe_residual.get(),file.get()));
    }
    PetscCall(PetscViewerDestroy(file.put()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace eonsim::fsi_mg_detail
