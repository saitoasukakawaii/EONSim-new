#include "../../core/kernel_threads.hpp"
#include "assembly.hpp"
#ifdef EONSIM_HAVE_CUDA
#include "gpu_volume.hpp"
#endif
#include "../fsi_output_stage.hpp"
#include <cstdint>
#include <iterator>
#include <limits>
#include "eonsim/time_step.hpp"
#include "eonsim/meshopt_kernels.hpp"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace eonsim::fsi_detail {

FsiExecutionOptions read_fsi_execution(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    FsiExecutionOptions o;
    o.gpu=gpu::options(comm);
    PetscBool action_overlap_set=PETSC_FALSE,snes_mf=PETSC_FALSE,snes_mf_operator=PETSC_FALSE;
    const auto& f=config.fsi;
    // Parsing can fail on a single rank. No layout construction, PETSc setup or
    // diagnostic collective may start until every rank has left this stage.
    fsi_output_detail::output_stage(comm,"execution options",[&] {
        validate_rheology(f.rheology,f.viscosity);
        if(f.mesh_hyperelastic&&(!f.mesh_hyperelastic->valid()||!f.elastic||f.domains.solid_mesh.empty()||
           mesh.reference_projection||f.mesh_elasticity_poisson||f.mesh_diffusion_power||f.mesh_diffusion_tensor))
            throw std::runtime_error("Nonlinear ALE requires conforming elastic dual-domain FSI and excludes other mesh laws");
        if(f.mesh_elasticity_poisson&&(f.mesh_diffusion_power||f.mesh_diffusion_tensor))
            throw std::runtime_error("FSI mesh diffusion and step elasticity are mutually exclusive");
        if(f.mesh_diffusion_power&&(!std::isfinite(*f.mesh_diffusion_power)||*f.mesh_diffusion_power<0||*f.mesh_diffusion_power>2))
            throw std::runtime_error("Invalid FSI mesh diffusion power");
        if(f.mesh_diffusion_tensor)meshopt::validate_metric(*f.mesh_diffusion_tensor);
        const auto flag=[](const char* name,PetscBool& value) {
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,name,&value,nullptr));
        };
        flag("-fsi_direct_vms",o.direct_vms);
        flag("-fsi_mapped_high_order",o.high_order);
        flag("-fsi_fd_tangent",o.finite_difference);
        flag("-fsi_coo",o.coo);
        flag("-fsi_coo_runs",o.coo_runs);
        flag("-fsi_coo_tiles",o.coo_tiles);
        flag("-fsi_residual_coo",o.residual_coo);
        flag("-fsi_assembly_report",o.assembly_report);
        flag("-fsi_step_timing",o.step_timing);
        flag("-fsi_overlap",o.overlap);
        flag("-fsi_matrix_free",o.matrix_free);
        flag("-fsi_reduced_pc",o.reduced_pc);
        flag("-fsi_partial_assembly",o.partial_assembly);
        if(o.partial_assembly&&f.svfsi_grad_div)
            throw std::runtime_error("fsi.svfsi_grad_div does not support -fsi_partial_assembly");
        flag("-fsi_matrix_free_simd",o.action_simd);
        flag("-verify_reference_projection_action",o.verify_projection_action);
        flag("-snes_mf",snes_mf);
        flag("-snes_mf_operator",snes_mf_operator);
        o.action_overlap=o.overlap;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matrix_free_overlap",&o.action_overlap,&action_overlap_set));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_power_audit_step",&o.power_audit_step,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_weak_form_step",&o.weak_form_step,nullptr));
        if(o.weak_form_step) {
            if(o.weak_form_step< -1)
                throw std::runtime_error("-fsi_weak_form_step expects -1 (all), 0 (off) or a positive physical step");
            char prefix[PETSC_MAX_PATH_LEN]{};
            EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-linear_evidence_prefix",prefix,sizeof(prefix),nullptr));
            o.weak_form_prefix=prefix;
            if(o.weak_form_prefix.empty()||o.weak_form_prefix.size()>=sizeof(prefix)-1)
                throw std::runtime_error("FSI weak-form export requires a nonempty, untruncated -linear_evidence_prefix");
            // The independent verifier has one wall/fluid momentum map and homogeneous fixed slots.
            if(!f.elastic||f.domains.solid_mesh.empty()||mesh.reference_projection||f.inlet||f.inlet_flow||
               !f.domains.rcr_outlets.empty()||!f.domains.wall_supports.empty()||f.domains.pressure_tags.empty()||
               config.time_integration.scheme!=TimeScheme::generalized_alpha||!f.svfsi_time_integration||
               f.solid_law!=SolidLaw::nhk_m94||!f.mesh_elasticity_poisson||!f.regular_tet_stabilization||
               f.grad_div_viscosity!=0||f.svfsi_grad_div)
                throw std::runtime_error("FSI weak-form export requires conforming dual-domain svFSI alpha, nHK/M94, "
                    "regular Tet, elastic ALE and pressure loading without inlet velocity, RCR or wall supports");
        }
        // Preserve the FSI diagnostic for an explicit legacy request. Portable
        // settings still use the shared conflict and team fallback checks.
        PetscBool portable_assembly=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-eon_threads_assembly",&portable_assembly));
        if(portable_assembly) EONSIM_PETSC(kernel_threads("-eon_threads_assembly","-fsi_threads",&o.threads));
        else EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_threads",&o.threads,nullptr));
        if(o.threads<1||o.threads>256) throw std::runtime_error("-fsi_threads must be between 1 and 256");
        EONSIM_PETSC(kernel_threads("-eon_threads_write","-eon_p0_write_threads",&o.writers,o.threads,true));
        if(o.coo_tiles) {
            PetscInt nest=0;
            EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&nest,nullptr));
            if(nest==5||!o.coo||!o.coo_runs||!o.residual_coo||o.threads<2||o.overlap||
               mesh.reference_projection||o.matrix_free||o.finite_difference)
                throw std::runtime_error("-fsi_coo_tiles needs threaded assembled analytic COO runs and "
                    "residual COO without overlap, reference projection or native MatNest");
        }
        char approximation[32]{},mode[32]{};
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_schur_approx",approximation,sizeof(approximation),nullptr));
        o.pcd=std::string(approximation)=="pcd";
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-verify_fsi_batch_failure",mode,sizeof(mode),nullptr));
        o.failure_name=mode;
        if(o.failure_name=="worker") o.batch_failure=FsiBatchFailure::worker;
        else if(o.failure_name=="insert") o.batch_failure=FsiBatchFailure::insert;
        else if(o.failure_name=="worker_fatal") o.batch_failure=FsiBatchFailure::worker_fatal;
        else if(o.failure_name=="insert_fatal") o.batch_failure=FsiBatchFailure::insert_fatal;
        else if(!o.failure_name.empty()) throw std::runtime_error("Unknown -verify_fsi_batch_failure mode");
        if(o.batch_failure!=FsiBatchFailure::none&&o.threads==1)
            throw std::runtime_error("-verify_fsi_batch_failure requires multiple FSI threads");
#ifndef _OPENMP
        if(o.threads!=1) throw std::runtime_error("-fsi_threads > 1 requires an OpenMP-enabled build");
#endif
        if(o.threads>1) {
            int provided; MPI_Query_thread(&provided);
            if(provided<MPI_THREAD_FUNNELED) throw std::runtime_error("FSI threads require MPI_THREAD_FUNNELED");
        }
    });
    const std::int64_t local[]{
        !f.initial_field_file.empty(),static_cast<int>(f.solid_law),static_cast<int>(f.rheology.model),
        o.direct_vms,o.finite_difference,o.coo,o.coo_runs,o.coo_tiles,o.residual_coo,o.assembly_report,o.step_timing,o.overlap,
        o.matrix_free,o.reduced_pc,o.partial_assembly,o.action_simd,o.action_overlap,action_overlap_set,
        o.verify_projection_action,o.power_audit_step,o.weak_form_step,o.threads,o.writers,static_cast<int>(o.batch_failure),
        o.pcd,snes_mf,snes_mf_operator,mesh.general3d,o.high_order,mesh.reference_projection,f.elastic,config.inspect,
        static_cast<int>(config.time_integration.scheme),!config.restart.empty(),!config.checkpoint.empty(),
        config.stop_after,f.steps,config.time_control.max_retries,f.output_interval,f.checkpoint_interval,f.pressure_face_history,
        static_cast<std::int64_t>(config.time_control.events.size()),static_cast<std::int64_t>(config.time_control.step_sizes.size()),
        !f.domains.solid_mesh.empty(),f.mesh_elasticity_poisson.has_value(),f.backflow_stabilization>0,f.backflow_on_rcr,
        f.mesh_diffusion_power.has_value(),f.mesh_diffusion_tensor.has_value(),f.mesh_hyperelastic.has_value(),
        f.inlet.has_value(),f.inlet_flow.has_value(),f.svfsi_time_integration,f.svfsi_grad_div,f.endpoint_rcr,f.residual_vms,
        std::any_of(f.domains.rcr_outlets.begin(),f.domains.rcr_outlets.end(),[](const auto& outlet){return outlet.moving_plane_axis>=0;}),
        static_cast<std::int64_t>(f.domains.rcr_outlets.size()),
        static_cast<std::int64_t>(f.domains.wall_supports.size()),static_cast<std::int64_t>(f.domains.pressure_tags.size())};
    constexpr auto count=std::size(local);
    std::int64_t low[count],high[count];
    MPI_Allreduce(local,low,count,MPI_INT64_T,MPI_MIN,comm);
    MPI_Allreduce(local,high,count,MPI_INT64_T,MPI_MAX,comm);
    if(!std::equal(low,low+count,high)) throw std::runtime_error("FSI execution options differ between ranks");
    if(mesh.general3d&&o.weak_form_step)
        throw std::runtime_error("Independent weak-form export currently requires a native Tet4 partition");
    if(mesh.general3d&&f.mesh_hyperelastic)
        throw std::runtime_error("The nonlinear ALE tetrahedral quality guard requires a native Tet4 partition");
    if(o.direct_vms&&(!f.residual_vms||!fsi_direct_vms_available()||o.finite_difference||o.matrix_free||o.reduced_pc))
        throw std::runtime_error("-fsi_direct_vms requires assembled AVX2 residual VMS with exact Jacobian");
    if(o.weak_form_step) {
        // The normal linear evidence check runs inside solve(), after these shards are written.
        char root[PETSC_MAX_PATH_LEN]{};
        std::copy(o.weak_form_prefix.begin(),o.weak_form_prefix.end(),root);
        collective::check(comm,MPI_Bcast(root,sizeof(root),MPI_CHAR,0,comm));
        fsi_output_detail::output_stage(comm,"weak-form prefix",[&] {
            if(o.weak_form_prefix!=root) throw std::runtime_error("Linear evidence prefixes differ between ranks");
        });
    }
    const auto& control=config.time_control;
    std::vector<double> time{f.dt,control.minimum_dt,control.reduction,config.time_integration.rho_infinity};
    append_rheology_signature(time,f.rheology);
    append_solid_coefficients(time,f.solid_law,f.solid_coefficients);
    if(f.mesh_hyperelastic){const auto& m=*f.mesh_hyperelastic;time.insert(time.end(),{m.poisson,m.weight_power,m.min_relative_volume,m.min_mean_ratio,
        double(m.linear_path_guard),m.soft_min_mean_ratio,m.quality_step_reduction});}
    if(f.mesh_diffusion_power)time.push_back(*f.mesh_diffusion_power);
    if(f.mesh_diffusion_tensor)time.insert(time.end(),f.mesh_diffusion_tensor->begin(),f.mesh_diffusion_tensor->end());
    time.insert(time.end(),control.events.begin(),control.events.end());
    time.insert(time.end(),control.step_sizes.begin(),control.step_sizes.end());
    if(time.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("FSI time schedule exceeds MPI count range");
    auto reference=time;
    MPI_Bcast(reference.data(),static_cast<int>(reference.size()),MPI_DOUBLE,0,comm);
    int differ=reference!=time;
    MPI_Allreduce(MPI_IN_PLACE,&differ,1,MPI_INT,MPI_MAX,comm);
    if(differ) throw std::runtime_error("FSI time controls differ between ranks or solid coefficients differ or fluid rheology differs");
    if(o.power_audit_step< -1)
        throw std::runtime_error("-fsi_power_audit_step must agree on all ranks (-1 all, 0 off, positive accepted step)");
    if(o.power_audit_step&&(!f.elastic||mesh.reference_projection))
        throw std::runtime_error("Signed interface power audit requires conforming elastic FSI");
    if(o.verify_projection_action&&(!o.matrix_free||!mesh.reference_projection))
        throw std::runtime_error("Projected action verification requires projected exact matrix-free FSI");
    if((o.matrix_free&&o.finite_difference)||(!o.matrix_free&&(o.reduced_pc||o.partial_assembly||o.action_simd||
       (action_overlap_set&&o.action_overlap)))||(o.action_simd&&!o.partial_assembly))
        throw std::runtime_error("FSI reduced PC/partial assembly/SIMD require exact matrix-free; SIMD requires partial assembly, and FD tangent is incompatible");
    if((f.mesh_elasticity_poisson||f.mesh_hyperelastic||f.backflow_stabilization>0)&&(snes_mf||snes_mf_operator))
        throw std::runtime_error("Use -fsi_matrix_free for exact mesh elasticity and pressure-face backflow actions");
    if(f.rheology.model!=ViscosityModel::constant) {
        if(o.gpu.fsi_assembly||o.pcd||o.weak_form_step)
            throw std::runtime_error("Non-Newtonian FSI requires CPU assembly without PCD or the constant-mu weak-form export");
        if(mesh.general3d&&o.action_simd)
            throw std::runtime_error("Non-Newtonian mapped FSI requires -fsi_matrix_free_simd false");
    }
    if(o.pcd&&mesh.reference_projection)
        throw std::runtime_error("Reference projection FSI does not yet support PCD pressure auxiliary operators");
    if(o.gpu.fsi_assembly) {
        if(o.direct_vms) throw std::runtime_error("Choose either GPU assembly or direct CPU VMS");
        if(o.finite_difference||o.matrix_free||snes_mf||snes_mf_operator||o.threads!=1)
            throw std::runtime_error("-fsi_gpu_assembly requires an assembled analytic Jacobian and -fsi_threads 1");
        o.gpu.device=gpu::select_device(comm,o.gpu,"fsi_volume");
    }
    return o;
}

FsiAssemblyWorkspace::FsiAssemblyWorkspace(MPI_Comm comm,const MeshPartition& mesh,const ReducedLayout& reduced,
    const std::vector<bool>& fluid_cell,const std::vector<bool>& solid_cell,
    const FsiAssemblyPlan& assembly_plan,const FsiExecutionOptions& options,bool assembly_report)
    : assembly_state(mesh.nodes.size()*reduced.components),
      workers(options.threads>1?options.threads:0),
      verify_worker_failure(options.batch_failure==FsiBatchFailure::worker||options.batch_failure==FsiBatchFailure::worker_fatal),
      verify_insert_failure(options.batch_failure==FsiBatchFailure::insert||options.batch_failure==FsiBatchFailure::insert_fatal) {
    if(options.writers&&!assembly_plan.run_scatter)
        EONSIM_PETSC(PetscPrintf(comm,"optimization_fallback kernel=write effective=standard reason=no contiguous COO runs\n"));
    const int dofs=FsiCellComponents::max_dofs;
#ifdef EONSIM_HAVE_CUDA
    if(options.gpu.fsi_assembly)
        fsi_output_detail::output_stage(comm,"CUDA FSI workspace",[&] {
            std::array<std::size_t,9> counts{};
            for(std::size_t e=0;e<fluid_cell.size();++e)
                if(fluid_cell[e])++counts.at(assembly_plan.cells[e].active.nodes);
            gpu_volumes=std::make_shared<GpuVolumeBatch>(options.gpu.device,counts[4],counts,options.high_order);
        });
#endif
    const auto& layout=reduced.algebra;
    if(options.matrix_free) {
        action_direction.resize(assembly_state.size());
        if(!options.partial_assembly||mesh.general3d) action_state.resize(assembly_state.size());
        for(const auto& port:reduced.outlets)
            outlet_jacobian_entries(reduced,port,nullptr,1.,0.,0.,mesh.rank==mesh.ranks-1,
                [&](PetscInt row,PetscInt column,double) {
                    port_action.push_back({row,fsi_local_index(layout,column),0.});
                });
    }
    if(options.partial_assembly) {
        fluid_cache_slot.resize(assembly_plan.cells.size());
        solid_cache_slot.resize(assembly_plan.cells.size());
        std::size_t fluid_count=0,solid_count=0;
        std::array<std::size_t,9> mapped_fluid{};
        for(std::size_t e=0;e<assembly_plan.cells.size();++e) {
            const auto active=assembly_plan.cells[e].active;
            if(active.nodes!=Tet4Topology::nodes) {
                if(fluid_cell[e])++mapped_fluid[active.nodes];
                continue;
            }
            if(fluid_cell[e]) fluid_cache_slot[e]=fluid_count++;
            if(solid_cell[e]) solid_cache_slot[e]=solid_count++;
        }
        fluid_action_cache.resize(fluid_count);
        solid_action_cache.resize(solid_count);
        for(int n:{5,6,8})if(mapped_fluid[n])on_mapped_volume(n,[&](auto tag) {
            const auto allocate=[&](auto& v) {
                using PointData=typename std::decay_t<decltype(v)>::value_type;
                v.resize(mapped_fluid[n]*PointData::count(options.high_order));
            };
            using T=decltype(tag);
            if(options.action_simd)allocate(std::get<std::vector<MappedActionPacket<T>>>(mapped_cache));
            else allocate(std::get<std::vector<MappedActionPoint<T>>>(mapped_cache));
        });
    }
    element_residual.reserve(dofs);
    if(workers.empty()) element_tangent.reserve(dofs*dofs);
    else {
        // Separate fluid and wall domains never form a joint 40x40 tangent.
        // Use the widest actual cell and retain bounded, disjoint worker slots.
        for(const auto& cell:assembly_plan.cells)
            batch_stride=std::max(batch_stride,static_cast<std::size_t>(cell.active.dofs()));
        const auto slots=std::min(options.coo_tiles?FsiCooTiles::tile:batch_size,assembly_plan.cells.size());
        if(options.coo_tiles) fsi_output_detail::output_stage(comm,"FSI COO tiles",[&] {
            if(!assembly_plan.run_scatter)
                throw std::runtime_error("FSI COO tiles require a compact run map");
            tiles.build(assembly_plan.cells,assembly_plan.runs,batch_stride,workers.size());
        });
        // C++17 new[] without () leaves scalar storage untouched. Static
        // worker copies provide the first useful writes, allowing first-touch
        // page placement where the OS and thread affinity support it.
        if(slots) {
            if(!options.residual_coo) batch_residual.reset(new double[slots*batch_stride]);
            batch_tangent.reset(new double[slots*batch_stride*batch_stride]);
        }
        for(auto& worker:workers) {
            worker.residual.reserve(batch_stride);
            worker.tangent.reserve(batch_stride*batch_stride);
        }
    }
    if(assembly_report) {
        const unsigned long long bytes=assembly_plan.residual_entries*sizeof(PetscScalar);
        unsigned long long total=0,maximum=0;
        MPI_Reduce(&bytes,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        MPI_Reduce(&bytes,&maximum,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,0,comm);
        const auto compact=options.coo?0:std::count_if(assembly_plan.cells.begin(),assembly_plan.cells.end(),
            [](const auto& cell) {return cell.compact_aij;});
        const unsigned long long scatter=assembly_plan.value_slots.size()*sizeof(std::uint32_t)
            +assembly_plan.runs.capacity()*sizeof(FsiAssemblyPlan::Run);
        const unsigned long long map_bytes=scatter+assembly_plan.tangent_slots.size()*sizeof(std::uint16_t)
            +assembly_plan.tangent_weights.size()*sizeof(double);
        const unsigned long long contribution_counts[]{static_cast<unsigned long long>(assembly_plan.coo_contributions),
            scatter,static_cast<unsigned long long>(compact),options.coo?0:static_cast<unsigned long long>(assembly_plan.cells.size()-compact),
            static_cast<unsigned long long>(assembly_plan.runs.size()),map_bytes};
        unsigned long long totals[6]{};
        MPI_Reduce(contribution_counts,totals,6,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
        if(options.coo_tiles) {
            const unsigned long long local[]{static_cast<unsigned long long>(assembly_plan.cells.size()),
                static_cast<unsigned long long>(tiles.spans.size()),
                tiles.spans.size()*sizeof(FsiCooTiles::Span)+tiles.offsets.size()*sizeof(std::size_t)};
            unsigned long long global[3]{};
            MPI_Reduce(local,global,3,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
            EONSIM_PETSC(PetscPrintf(comm,"fsi_coo_tiles workers=%d tile=%zu cells=%llu runs=%llu map_bytes=%llu\n",
                int(options.threads),FsiCooTiles::tile,global[0],global[1],global[2]));
        }
        EONSIM_PETSC(PetscPrintf(comm,"fsi_execution_plan residual_coo=%d residual_value_bytes=%llu residual_value_bytes_max=%llu threads_requested=%d batch_cells=%zu coo_contributions=%llu coo_scatter_bytes=%llu aij_block_cells=%llu aij_dense_fallback_cells=%llu coo_runs=%d coo_segments=%llu coo_map_bytes=%llu\n",
            int(options.residual_coo),total,maximum,int(options.threads),
            options.coo_tiles?FsiCooTiles::tile:(options.threads>1?batch_size:std::size_t(1)),totals[0],totals[1],totals[2],totals[3],
            int(assembly_plan.run_scatter),totals[4],totals[5]));
    }
    events.register_for_log_view();
}

void FsiAssemblyWorkspace::inject_batch_failure(const FsiExecutionOptions& options,std::size_t begin) {

    batch_failure_injected=true;
    batch_failure_batch=begin/(options.coo_tiles?FsiCooTiles::tile:batch_size);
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
