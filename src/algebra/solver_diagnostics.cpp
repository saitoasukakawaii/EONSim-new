#include "solver_diagnostics.hpp"
#include "preconditioner/pc_internal.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/pc_plan.hpp"
#include "eonsim/rcr_port_pc.hpp"
#include "eonsim/interface_patch_pc.hpp"
#include "eonsim/pressure_schur_pc.hpp"
#include "eonsim/monolithic_fsi_mg.hpp"
#include "eonsim/deflated_fgmres.hpp"
#include <cmath>
#include <cstring>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eonsim::solver_diagnostics {
// 显式的小算例诊断：检验真实已装配 J/R 的跨 rank 置换，不修改生产布局。
// VecPermute 不支持非本地置换，故向量使用同一 IS 的分布式 scatter。
void verify_operator_permutation(MPI_Comm comm,Mat matrix,Vec residual) {
    PetscInt begin,end,size;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetSize(matrix,&size,nullptr));
    std::vector<PetscInt> reverse;
    for(PetscInt i=begin;i<end;++i) reverse.push_back(size-1-i);
    PetscOwner<IS,ISDestroy> source,destination;
    EONSIM_PETSC(ISCreateGeneral(comm,end-begin,reverse.data(),PETSC_COPY_VALUES,source.put()));
    EONSIM_PETSC(ISCreateStride(comm,end-begin,begin,1,destination.put()));
    PetscOwner<Mat,MatDestroy> permuted;
    EONSIM_PETSC(MatPermute(matrix,source.get(),source.get(),permuted.put()));
    PetscOwner<Vec,VecDestroy> direction,action,mapped_direction,mapped_action,actual,mapped_residual;
    EONSIM_PETSC(MatCreateVecs(matrix,direction.put(),action.put()));
    EONSIM_PETSC(VecDuplicate(direction.get(),mapped_direction.put()));
    EONSIM_PETSC(VecDuplicate(action.get(),mapped_action.put()));
    EONSIM_PETSC(VecDuplicate(action.get(),actual.put()));
    EONSIM_PETSC(VecDuplicate(action.get(),mapped_residual.put()));
    PetscOwner<VecScatter,VecScatterDestroy> scatter;
    EONSIM_PETSC(VecScatterCreate(direction.get(),source.get(),mapped_direction.get(),destination.get(),scatter.put()));
    const auto map=[&](Vec from,Vec to) {
        EONSIM_PETSC(VecScatterBegin(scatter.get(),from,to,INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(scatter.get(),from,to,INSERT_VALUES,SCATTER_FORWARD));
    };
    PetscScalar* values;
    EONSIM_PETSC(VecGetArray(direction.get(),&values));
    for(PetscInt i=begin;i<end;++i) values[i-begin]=std::sin(.37*(i+1))+.2*std::cos(.13*(i+1));
    EONSIM_PETSC(VecRestoreArray(direction.get(),&values));
    EONSIM_PETSC(MatMult(matrix,direction.get(),action.get()));
    map(direction.get(),mapped_direction.get()); map(action.get(),mapped_action.get());
    EONSIM_PETSC(MatMult(permuted.get(),mapped_direction.get(),actual.get()));
    PetscReal scale,error;
    EONSIM_PETSC(VecNorm(mapped_action.get(),NORM_INFINITY,&scale));
    EONSIM_PETSC(VecAXPY(actual.get(),-1,mapped_action.get()));
    EONSIM_PETSC(VecNorm(actual.get(),NORM_INFINITY,&error));
    if(!std::isfinite(scale)||!std::isfinite(error)||error>1e-11*(1+scale)) throw std::runtime_error("Assembled Jacobian permutation mismatch");
    map(residual,mapped_residual.get());
    EONSIM_PETSC(VecScatterBegin(scatter.get(),mapped_residual.get(),actual.get(),INSERT_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecScatterEnd(scatter.get(),mapped_residual.get(),actual.get(),INSERT_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecAXPY(actual.get(),-1,residual));
    PetscReal residual_error;
    EONSIM_PETSC(VecNorm(actual.get(),NORM_INFINITY,&residual_error));
    if(!std::isfinite(residual_error)||residual_error!=0) throw std::runtime_error("Assembled residual permutation mismatch");
    // 已知离散解的右端 J*v，检查真实切线的置换线性求解，而非只比较矩阵尺寸。
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetOperators(solver.get(),permuted.get(),permuted.get()));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPPREONLY));
    PC pc; EONSIM_PETSC(KSPGetPC(solver.get(),&pc));
    EONSIM_PETSC(PCSetType(pc,PCLU));
    EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERSUPERLU_DIST));
    const auto solve_checked=[&](Vec rhs,Vec solution) {
        const auto solve_error=KSPSolve(solver.get(),rhs,solution);
        KSPConvergedReason reason=KSP_CONVERGED_ITERATING;
        PCFailedReason pc_failure=PC_NOERROR;
        const auto reason_error=KSPGetConvergedReason(solver.get(),&reason);
        const auto pc_error=PCGetFailedReason(pc,&pc_failure);
        // PETSc 3.19 PREONLY 可在局部 PC 失败后返回不同 reason；进入后续规约前共同拒绝。
        int failed=solve_error||reason_error||pc_error||reason<=0||pc_failure!=PC_NOERROR,any_failed=0;
        MPI_Allreduce(&failed,&any_failed,1,MPI_INT,MPI_MAX,comm);
        if(any_failed) throw std::runtime_error("Assembled permutation reference solve failed");
    };
    solve_checked(mapped_action.get(),actual.get());
    EONSIM_PETSC(VecAXPY(actual.get(),-1,mapped_direction.get()));
    PetscReal solution_error; EONSIM_PETSC(VecNorm(actual.get(),NORM_INFINITY,&solution_error));
    if(!std::isfinite(solution_error)||solution_error>2e-8)
        throw std::runtime_error("Assembled permutation solve mismatch");
    // 同一因子求解真实 Newton 右端；逆映射后由原始 J/R 验证修正方程。
    solve_checked(mapped_residual.get(),actual.get());
    EONSIM_PETSC(VecScatterBegin(scatter.get(),actual.get(),direction.get(),INSERT_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecScatterEnd(scatter.get(),actual.get(),direction.get(),INSERT_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(MatMult(matrix,direction.get(),action.get()));
    EONSIM_PETSC(VecAXPY(action.get(),-1,residual));
    PetscReal correction_error,residual_scale;
    EONSIM_PETSC(VecNorm(action.get(),NORM_2,&correction_error));
    EONSIM_PETSC(VecNorm(residual,NORM_2,&residual_scale));
    if(!std::isfinite(correction_error)||correction_error>1e-8+1e-7*residual_scale)
        throw std::runtime_error("Permuted Newton correction fails original equations");
    EONSIM_PETSC(PetscPrintf(comm,"operator_permutation dofs=%" PetscInt_FMT " action_error=%.17g residual_error=%.17g solution_error=%.17g correction_error=%.17g\n",size,double(error),double(residual_error),double(solution_error),double(correction_error)));
}
namespace {
// 只读取已存在的求解器；尤其不调用 PCSetUp 或会创建新对象的 PCMGGetSmootherUp。
PetscErrorCode describe_solver(KSP ksp,int rank,const std::string& path,
                               std::set<KSP>& visited,std::ostringstream& out)
{
    if(!ksp||!visited.insert(ksp).second) return PETSC_SUCCESS;
    PC pc; KSPType kt; PCType pt; const char* prefix=nullptr;
    KSPConvergedReason reason; PCFailedReason failure;
    PetscInt iterations; PetscReal norm; KSPNormType norm_type;
    PetscCall(KSPGetType(ksp,&kt)); PetscCall(KSPGetPC(ksp,&pc)); PetscCall(PCGetType(pc,&pt));
    PetscCall(KSPGetOptionsPrefix(ksp,&prefix)); PetscCall(KSPGetConvergedReason(ksp,&reason));
    PetscCall(PCGetFailedReason(pc,&failure)); PetscCall(KSPGetIterationNumber(ksp,&iterations));
    PetscCall(KSPGetResidualNorm(ksp,&norm)); PetscCall(KSPGetNormType(ksp,&norm_type));
    // KSPGetOperators can create an absent matrix: inspect presence before borrowing it.
    PetscBool operator_set=PETSC_FALSE;
    PetscInt rows=-1,columns=-1,local_rows=-1,local_columns=-1;
    PetscCall(KSPGetOperatorsSet(ksp,&operator_set,nullptr));
    if(operator_set) {
        Mat matrix=nullptr;
        PetscCall(KSPGetOperators(ksp,&matrix,nullptr));
        PetscCall(MatGetSize(matrix,&rows,&columns));
        PetscCall(MatGetLocalSize(matrix,&local_rows,&local_columns));
    }
    int comm_size=0;
    PetscCallMPI(MPI_Comm_size(PetscObjectComm(reinterpret_cast<PetscObject>(ksp)),&comm_size));
    PetscReal rtol=0,atol=0,dtol=0;
    PetscInt max_it=0,calls=-1,pairs=-1,retained=-1;
    PetscCall(KSPGetTolerances(ksp,&rtol,&atol,&dtol,&max_it));
    PetscCall(measured_coarse_calls(ksp,&calls,&pairs,&retained));
    // KSP totals belong to this local object, even if a replacement
    // later receives the same prefix. Shared Schur handles are visited once.
    PetscObjectId id;
    PetscInt total;
    PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(ksp),&id));
    PetscCall(KSPGetTotalIterations(ksp,&total));
    out<<"solver_node rank="<<rank<<" path="<<path<<" prefix="<<(prefix&&*prefix?prefix:"-")
       <<" ksp="<<(kt?kt:"unset")<<" pc="<<(pt?pt:"unset")
       <<" ksp_reason="<<reason<<" ksp_reason_name="<<KSPConvergedReasons[reason]
       <<" pc_reason="<<failure<<" pc_reason_name="<<PCFailedReasons[failure]
       <<" comm_size="<<comm_size<<" operator_set="<<operator_set<<" operator_rows="<<rows<<" operator_columns="<<columns
       <<" operator_local_rows="<<local_rows<<" operator_local_columns="<<local_columns
       <<" rtol="<<rtol<<" atol="<<atol<<" dtol="<<dtol<<" max_it="<<max_it<<" measured_calls="<<calls<<" verified_child_calls="<<pairs<<" retained_coarse_calls="<<retained
       <<" ksp_object_id="<<id<<" total_iterations="<<total
       <<" last_iterations="<<iterations<<" reported_norm="<<norm<<" norm_type="<<norm_type<<'\n';
    if(!pt) return PETSC_SUCCESS;
    std::vector<std::pair<std::string,KSP>> children;
    PetscInt count=0; KSP* sub=nullptr;
    if(std::strcmp(pt,PCFIELDSPLIT)==0) {
        PCCompositeType split_type;
        PetscCall(PCFieldSplitGetType(pc,&split_type));
        if(split_type==PC_COMPOSITE_SCHUR) {
            // The ordinary getter returns the interior A00 solve, which can
            // differ from the factor's main solve. Keep field0/field1 stable
            // and expose distinct auxiliary contexts without setting them up.
            PetscCall(PCFieldSplitSchurGetSubKSP(pc,&count,&sub));
            if(count>0) children.emplace_back("field0",sub[0]);
            if(count>1) children.emplace_back("field1",sub[1]);
            KSP main=count>0?sub[0]:nullptr,upper=count>2?sub[2]:nullptr;
            PetscCall(PetscFree(sub));
            Mat schur_matrix=nullptr; KSP inner=nullptr;
            PetscCall(PCFieldSplitSchurGetS(pc,&schur_matrix));
            if(schur_matrix) {
                const auto error=MatSchurComplementGetKSP(schur_matrix,&inner);
                PetscCall(PCFieldSplitSchurRestoreS(pc,&schur_matrix));
                if(error) return error;
            }
            if(inner&&inner!=main) children.emplace_back("inner",inner);
            if(upper&&upper!=main&&upper!=inner) children.emplace_back("upper",upper);
        } else {
            PetscCall(PCFieldSplitGetSubKSP(pc,&count,&sub));
            for(PetscInt i=0;i<count;++i) children.emplace_back("field"+std::to_string(i),sub[i]);
            PetscCall(PetscFree(sub));
        }
        // FieldSplit arrays belong to the caller; all child KSPs are borrowed.
    } else if(std::strcmp(pt,PCTELESCOPE)==0) {
        // Local borrowed handle. Ranks outside the reduced communicator have no child.
        KSP inner=nullptr;
        PetscCall(PCTelescopeGetKSP(pc,&inner));
        if(inner) children.emplace_back("telescope",inner);
    } else if(std::strcmp(pt,PCSHELL)==0) {
        PetscObject fields=nullptr;
        PetscCall(PetscObjectQuery(reinterpret_cast<PetscObject>(pc),pc_detail::trace_fields_key,&fields));
        if(fields) {
            PetscCall(PCFieldSplitGetSubKSP(reinterpret_cast<PC>(fields),&count,&sub));
            for(PetscInt i=0;i<count;++i) children.emplace_back("trace/field"+std::to_string(i),sub[i]);
            PetscCall(PetscFree(sub));
        }
        if(KSP bulk=deflated_fgmres_bulk_solver(pc)) children.emplace_back("deflated_bulk",bulk);
        DeflatedFgmresStats deflated;
        if(query_deflated_fgmres_stats(pc,deflated))
            out<<"deflated_fgmres_stats rank="<<rank<<" path="<<path<<" capacity="<<deflated.capacity
               <<" vectors="<<deflated.vectors<<" refreshes="<<deflated.refreshes
               <<" projections="<<deflated.projections<<" applications="<<deflated.applications
               <<" projected_applications="<<deflated.projected_applications
               <<" candidates="<<deflated.candidates<<" rank_drops="<<deflated.rank_drops
               <<" spectral_updates="<<deflated.spectral_updates<<" operator_actions="<<deflated.operator_actions
               <<" projection_reductions="<<deflated.projection_reductions
               <<" failure_reductions="<<deflated.failure_reductions
               <<" batched_norms="<<deflated.batched_norms
               <<" smallest_response="<<deflated.smallest_retained_response
               <<" largest_response="<<deflated.largest_retained_response<<'\n';
        if(KSP bulk=rcr_port_bulk_solver(pc)) children.emplace_back("rcr_bulk",bulk);
        if(KSP bulk=interface_patch_bulk_solver(pc)) children.emplace_back("interface_bulk",bulk);
        if(KSP auxiliary=pressure_schur_auxiliary_solver(pc)) children.emplace_back("pressure_aux",auxiliary);
        if(KSP coarse=monolithic_fsi_mg_coarse_solver(pc)) children.emplace_back("monolithic_coarse",coarse);
        MonolithicFsiMgStats multigrid;
        if(query_monolithic_fsi_mg_stats(pc,multigrid))
        {
            PetscInt schur_applications=0,zero_lift_skips=0,vanka_color_stages=0,vanka_residual_products=0;
            for(const auto& smoother:multigrid.smoothers) {
                schur_applications+=smoother.schur_applications;
                zero_lift_skips+=smoother.zero_lift_skips;
                vanka_color_stages+=smoother.patches.color_stages;
                vanka_residual_products+=smoother.patches.residual_products;
            }
            out<<"monolithic_mg_stats rank="<<rank<<" path="<<path<<" levels="<<multigrid.levels
               <<" applications="<<multigrid.applications<<" refreshes="<<multigrid.refreshes
               <<" coarse_processes="<<multigrid.coarse_processes<<" fp32="<<multigrid.single_precision
               <<" cycle="<<(multigrid.k_cycle?"k":multigrid.w_cycle?"w":"v")
               <<" level_matvecs="<<multigrid.level_matvecs<<" zero_start_skips="<<multigrid.zero_start_skips
               <<" coarse_revisits="<<multigrid.coarse_revisits
               <<" coarse_solves="<<multigrid.coarse_solves<<" coarse_iterations="<<multigrid.coarse_iterations
               <<" smoother_applications="<<multigrid.smoother_applications
               <<" coarse_krylov_directions="<<multigrid.coarse_krylov_directions
               <<" coarse_krylov_rank_drops="<<multigrid.coarse_krylov_rank_drops
               <<" coarse_krylov_rejections="<<multigrid.coarse_krylov_rejections
               <<" coarse_krylov_reductions="<<multigrid.coarse_krylov_reductions
               <<" coarse_krylov_max_residual_ratio="<<multigrid.coarse_krylov_max_residual_ratio
               <<" fp32_value_bytes="<<multigrid.fp32_value_bytes
               <<" matrix_free_fine_actions="<<multigrid.matrix_free_fine_actions
               <<" fine_bootstrap_actions="<<multigrid.fine_bootstrap_actions
               <<" hierarchy_rebuilds="<<multigrid.hierarchy_rebuilds
               <<" divergence_rebuilds="<<multigrid.divergence_rebuilds
               <<" drift_rebuilds="<<multigrid.drift_rebuilds
               <<" age_rebuilds="<<multigrid.age_rebuilds
               <<" unchanged_divergence_reuses="<<multigrid.unchanged_divergence_reuses
               <<" hierarchy_reuses="<<multigrid.hierarchy_reuses<<" symbolic_reuses="<<multigrid.symbolic_reuses
               <<" adaptive_rebuilds="<<multigrid.adaptive_rebuilds<<" adaptive_probes="<<multigrid.adaptive_probes
               <<" batched_reduction_groups="<<multigrid.batched_reduction_groups
               <<" operator_complexity="<<multigrid.operator_complexity
               <<" hierarchy_numeric_drift="<<multigrid.hierarchy_numeric_drift
               <<" adaptive_residual_ratio="<<multigrid.adaptive_residual_ratio
               <<" schur_applications="<<schur_applications
               <<" braess_zero_lift_skips="<<zero_lift_skips
               <<" vanka_color_stages="<<vanka_color_stages
               <<" vanka_residual_products="<<vanka_residual_products<<'\n';
        }
        InterfacePatchPcStats patch_stats;
        if(query_interface_patch_pc_stats(pc,patch_stats))
            out<<"interface_patch_stats rank="<<rank<<" path="<<path<<" patches="<<patch_stats.patches
               <<" largest_patch="<<patch_stats.largest_patch<<" rebuilds="<<patch_stats.rebuilds
               <<" applications="<<patch_stats.applications<<" fp32="<<patch_stats.fp32_patches
               <<" fp64="<<patch_stats.fp64_patches<<" setup_fallbacks="<<patch_stats.setup_fallbacks
               <<" apply_fallbacks="<<patch_stats.apply_fallbacks<<" refinements="<<patch_stats.refinements
               <<" factor_batches="<<patch_stats.factor_batches<<" numeric_factorizations="<<patch_stats.numeric_factorizations
               <<" cached_factorizations="<<patch_stats.cached_factorizations
               <<" factor_bytes="<<patch_stats.factor_bytes<<'\n';
        RcrPortPcStats stats;
        if(query_rcr_port_pc_stats(pc,stats))
            out<<"rcr_port_stats rank="<<rank<<" path="<<path<<" ports="<<stats.ports
               <<" rebuilds="<<stats.rebuilds<<" responses="<<stats.response_solves
               <<" setup_reductions="<<stats.setup_reductions<<" applications="<<stats.applications
               <<" apply_reductions="<<stats.apply_reductions
               <<" exact_bulk_actions="<<stats.exact_bulk_actions<<'\n';
    } else if(std::strcmp(pt,PCASM)==0||std::strcmp(pt,PCBJACOBI)==0) {
        if(std::strcmp(pt,PCASM)==0) { PetscCall(PCASMGetSubKSP(pc,&count,nullptr,&sub)); }
        else { PetscCall(PCBJacobiGetSubKSP(pc,&count,nullptr,&sub)); }
        for(PetscInt i=0;i<count;++i) children.emplace_back("local"+std::to_string(i),sub[i]);
        // ASM/BJacobi 的数组也为借用，不能释放。
    } else if(std::strcmp(pt,PCMG)==0||std::strcmp(pt,PCGAMG)==0) {
        PetscCall(PCMGGetLevels(pc,&count));
        for(PetscInt level=0;level<count;++level) {
            KSP smoother; PetscCall(PCMGGetSmoother(pc,level,&smoother));
            children.emplace_back(level?"down"+std::to_string(level):"coarse",smoother);
        }
    }
    for(const auto& child:children) {
        const auto child_path=path+"/"+child.first;
        const auto error=describe_solver(child.second,rank,child_path,visited,out);
        if(error) out<<"solver_node_unavailable rank="<<rank<<" path="<<child_path<<" petsc_error="<<error<<'\n';
    }
    return PETSC_SUCCESS;
}
} // namespace

std::string local_solver_report(KSP ksp,int rank)
{
    std::ostringstream out; out<<std::setprecision(16);
    std::set<KSP> visited;
    // 部分 setup 失败时子求解器可能尚不存在；诊断失败不能覆盖原求解失败。
    const auto handler_error=PetscPushErrorHandler(PetscReturnErrorHandler,nullptr);
    if(handler_error) return "solver_node_unavailable rank="+std::to_string(rank)+" error=handler\n";
    const auto error=describe_solver(ksp,rank,"root",visited,out);
    const auto pop_error=PetscPopErrorHandler();
    if(error||pop_error) out<<"solver_node_unavailable rank="<<rank<<" path=root petsc_error="<<(error?error:pop_error)<<'\n';
    return out.str();
}
} // namespace eonsim::solver_diagnostics
