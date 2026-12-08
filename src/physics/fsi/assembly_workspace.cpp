#include "assembly.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace eonsim::fsi_detail {

FsiAssemblyWorkspace::FsiAssemblyWorkspace(MPI_Comm comm,const MeshPartition& mesh,const ReducedLayout& reduced,
    const std::vector<bool>& fluid_cell,const std::vector<bool>& solid_cell,
    const FsiAssemblyPlan& assembly_plan,const FsiExecutionOptions& options,bool assembly_report)
    : assembly_state(mesh.nodes.size()*reduced.components),
      worker_residual(options.threads),worker_tangent(options.threads),
      batch_residual(options.threads>1&&!options.residual_coo?batch_size*Tet4Topology::nodes*reduced.components:0),
      batch_tangent(options.threads>1?batch_size*Tet4Topology::nodes*reduced.components*Tet4Topology::nodes*reduced.components:0),
      verify_worker_failure(options.batch_failure==FsiBatchFailure::worker||options.batch_failure==FsiBatchFailure::worker_fatal),
      verify_insert_failure(options.batch_failure==FsiBatchFailure::insert||options.batch_failure==FsiBatchFailure::insert_fatal) {
    const int nc=reduced.components,dofs=Tet4Topology::nodes*nc;
    const auto& layout=reduced.algebra;
    if(options.matrix_free) {
        action_state.resize(mesh.nodes.size()*nc); action_direction.resize(action_state.size());
        for(const auto& port:reduced.outlets)
            outlet_jacobian_entries(reduced,port,nullptr,1.,0.,0.,mesh.rank==mesh.ranks-1,
                [&](PetscInt row,PetscInt column,double) {
                    port_action.push_back({row,fsi_local_index(layout,column),0.});
                });
    }
    if(options.partial_assembly) {
        fluid_cache_slot.resize(mesh.cells.size());
        solid_cache_slot.resize(mesh.cells.size());
        std::size_t fluid_count=0, solid_count=0;
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            if(fluid_cell[e]) fluid_cache_slot[e]=fluid_count++;
            if(solid_cell[e]) solid_cache_slot[e]=solid_count++;
        }
        fluid_action_cache.resize(fluid_count);
        solid_action_cache.resize(solid_count);
    }
    element_residual.reserve(dofs); element_tangent.reserve(dofs*dofs);
    // A bounded batch avoids storing one dense tangent for every local element.
    // Only pure kernels and disjoint buffer writes execute on worker threads.
    for(PetscInt t=0;t<options.threads;++t) {
        worker_residual[t].reserve(dofs); worker_tangent[t].reserve(dofs*dofs);
    }
    if(assembly_report) {
        const unsigned long long bytes=assembly_plan.residual_entries*sizeof(PetscScalar);
        unsigned long long total=0,maximum=0;
        MPI_Reduce(&bytes,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        MPI_Reduce(&bytes,&maximum,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,0,comm);
        const auto compact=options.coo?0:std::count_if(assembly_plan.cells.begin(),assembly_plan.cells.end(),
            [](const auto& cell) {return cell.compact_aij;});
        const unsigned long long contribution_counts[]{static_cast<unsigned long long>(assembly_plan.coo_contributions),
            static_cast<unsigned long long>(assembly_plan.value_slots.size()*sizeof(std::uint32_t)),
            static_cast<unsigned long long>(compact),options.coo?0:static_cast<unsigned long long>(assembly_plan.cells.size()-compact)};
        unsigned long long totals[4]{};
        MPI_Reduce(contribution_counts,totals,4,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        EONSIM_PETSC(PetscPrintf(comm,"fsi_execution_plan residual_coo=%d residual_value_bytes=%llu residual_value_bytes_max=%llu threads_requested=%d batch_cells=%zu coo_contributions=%llu coo_scatter_bytes=%llu aij_block_cells=%llu aij_dense_fallback_cells=%llu\n",
            int(options.residual_coo),total,maximum,int(options.threads),options.threads>1?batch_size:std::size_t(1),totals[0],totals[1],totals[2],totals[3]));
    }
    events.register_for_log_view();
}

void FsiAssemblyWorkspace::inject_batch_failure(const FsiExecutionOptions& options,std::size_t begin) {

    batch_failure_injected=true;
    batch_failure_batch=begin/batch_size;
#ifdef _OPENMP
    batch_failure_thread=omp_get_thread_num(); batch_failure_team=omp_get_num_threads();
#else
    batch_failure_thread=0; batch_failure_team=1;
#endif
    if(options.batch_failure==FsiBatchFailure::worker_fatal||options.batch_failure==FsiBatchFailure::insert_fatal)
        throw std::runtime_error("Injected fatal FSI batch failure");
    throw StepRejected("Injected recoverable FSI batch failure");
}

} // namespace eonsim::fsi_detail
